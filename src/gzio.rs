//! # gzio — gzip transparent streams over child processes, no crates
//!
//! The crate's zero-dependency rule rules out `flate2`; but every host
//! that has a genome FASTA has `gzip`, and most have `pigz` (parallel
//! gzip, ~10x faster on this box's 32 cores). So gzip support arrives
//! at the EDGES of the existing I/O, exactly where FASTA bytes already
//! flow: we pipe the file through `gzip -dc`'s stdout for reading and
//! through `gzip -c`'s stdin for writing, using only `std::process`.
//!
//! ## Why child processes beat the flate2 crate here
//!
//! * System `gzip`/`pigz` DEFLATE is C code; `flate2`'s pure-Rust
//!   default backend (`miniz_oxide`) is roughly parity with single-core
//!   gzip, so the crate buys portability, not speed — and portability
//!   is already covered by the fallback ladder below.
//! * `pigz` multi-threads both directions. The 3.3 GB genome and the
//!   26 GB BED are big enough that compression, not scanning, would
//!   otherwise set wall-clock time.
//!
//! ## Selection
//!
//! `VCID_GZIP` (explicit binary) > `pigz` (if on PATH) > `gzip`.
//!
//! ## Exit-status contract
//!
//! A compressor that dies mid-write (disk full, SIGPIPE) MUST NOT be
//! mistaken for success, so writers must be finalized through
//! [`GzWriter::finish`] (or [`crate::discover::BedSink::finish`]),
//! which waits for the child and propagates its exit status as an
//! error.

use std::io::{self, BufReader, BufWriter, Write};
use std::path::Path;
use std::process::{Child, ChildStdin, ChildStdout, Command, ExitStatus, Stdio};

/// Resolve the compressor binary (see module docs for precedence).
fn compressor() -> String {
    if let Ok(bin) = std::env::var("VCID_GZIP") {
        return bin;
    }
    // Probe pigz by spawning it with --version; fall back to gzip.
    if Command::new("pigz")
        .arg("--version")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .is_ok_and(|mut c| c.wait().is_ok_and(|s| s.success()))
    {
        return "pigz".to_string();
    }
    "gzip".to_string()
}

/// Spawn `bin -dc path` and hand back its stdout (the decompressed
/// bytes). The caller owns the returned `Child` and MUST reap it via
/// [`reap`] after draining stdout, or the process lingers as a zombie
/// until this one exits.
pub fn spawn_decompress(path: &Path) -> io::Result<(Child, ChildStdout)> {
    let mut child = Command::new(compressor())
        .args(["-dc", &path.to_string_lossy()])
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .spawn()?;
    let out = child
        .stdout
        .take()
        .ok_or_else(|| io::Error::other("gzip child stdout missing"))?;
    Ok((child, out))
}

/// Wait for a decompressor we spawned and turn a nonzero exit into an
/// error (`gzip -d` exits 2 on corrupt/truncated input — the classic
/// silent-truncation failure this guards).
pub fn reap(child: &mut Child, what: &str) -> io::Result<ExitStatus> {
    let status = child.wait()?;
    if !status.success() {
        return Err(io::Error::other(format!("{what} failed: {status}")));
    }
    Ok(status)
}

/// A gzipped writer: bytes go to `gzip -c > path`'s stdin. Wrap it in a
/// `BufWriter` yourself (it is unbuffered by design, and stdin writes
/// per tract would be pathological).
#[derive(Debug)]
pub struct GzWriter {
    child: Child,
    stdin: ChildStdin,
}

impl GzWriter {
    pub fn create(path: &Path) -> io::Result<Self> {
        let file = std::fs::File::create(path)?;
        let mut child = Command::new(compressor())
            .args(["-c"])
            .stdin(Stdio::piped())
            .stdout(Stdio::from(file))
            .spawn()?;
        let stdin = child
            .stdin
            .take()
            .ok_or_else(|| io::Error::other("gzip child stdin missing"))?;
        Ok(GzWriter { child, stdin })
    }

    /// Close stdin (flushes DEFLATE final block), reap, and propagate
    /// the compressor's exit status. Forgetting this call leaves the
    /// file truncated — that is why it is not merely `Drop`.
    pub fn finish(mut self) -> io::Result<ExitStatus> {
        self.stdin.flush()?;
        drop(self.stdin); // EOF signals "that is all" to gzip
        reap(&mut self.child, "gzip writer")
    }
}

impl Write for GzWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.stdin.write(buf)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.stdin.flush()
    }
}

/// Decompress `gz` into `plain` through the compressor's `-d` mode,
/// fully streaming (no tempfile). Used by the verification tests.
pub fn decompress_to_file(gz: &Path, plain: &Path) -> io::Result<()> {
    let (mut child, out) = spawn_decompress(gz)?;
    let mut src = BufReader::with_capacity(1 << 20, out);
    let mut dst = BufWriter::new(std::fs::File::create(plain)?);
    io::copy(&mut src, &mut dst)?;
    dst.flush()?;
    reap(&mut child, "gzip decompress")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("vcid_gzio_{name}"))
    }

    fn payload() -> Vec<u8> {
        // Synthetic "genome-ish" content: compressible, and big enough
        // to span many gzip 64 KiB DEFLATE blocks.
        let base = b"ACGTAAGGTTCCA";
        let mut v: Vec<u8> = Vec::with_capacity(400_000);
        for i in 0..30_000 {
            v.extend_from_slice(&base[i % base.len()..]);
            v.extend_from_slice(&base[..(i + 5) % base.len()]);
            if i % 997 == 0 {
                v.push(b'N');
            }
            v.push(b'\n');
        }
        v
    }

    #[test]
    fn gz_roundtrip_through_child_processes() {
        let data = payload();
        let gzp = tmp("rt.gz");
        let plain = tmp("rt.out");
        {
            let mut w = BufWriter::new(GzWriter::create(&gzp).unwrap());
            w.write_all(&data).unwrap();
            w.flush().unwrap();
            w.into_inner().unwrap().finish().unwrap(); // must propagate exit status
        }
        assert!(std::fs::metadata(&gzp).unwrap().len() < data.len() as u64 / 10,
            "bed-like text must compress hard");
        decompress_to_file(&gzp, &plain).unwrap();
        assert_eq!(std::fs::read(&plain).unwrap(), data);
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(plain).ok();
    }

    #[test]
    fn truncated_gz_is_an_error_not_silence() {
        // gzip -d exits nonzero on a truncated stream; that MUST surface
        // as Err (this is the silent-truncation guard for genome runs).
        let data = payload();
        let gzp = tmp("trunc.gz");
        {
            let mut w = BufWriter::new(GzWriter::create(&gzp).unwrap());
            w.write_all(&data).unwrap();
            w.flush().unwrap();
            w.into_inner().unwrap().finish().unwrap();
        }
        let mut bytes = std::fs::read(&gzp).unwrap();
        bytes.truncate(bytes.len() / 2);
        let bad = tmp("trunc2.gz");
        std::fs::write(&bad, &bytes).unwrap();
        let out = tmp("trunc.out");
        assert!(decompress_to_file(&bad, &out).is_err(), "truncated gz must fail");
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(bad).ok();
        std::fs::remove_file(out).ok();
    }
}
