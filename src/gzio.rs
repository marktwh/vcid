//! # gzio — embedded, parallel gzip (no child processes, no C toolchains)
//!
//! ## Why this module replaced the compressor-ladder design
//!
//! The original implementation shelled out to `pigz`/`gzip` (see git
//! history and `PLANS/embedded-gzip-windows.md`): it was fast, but it
//! made every platform without a `gzip` binary (notably bare Windows)
//! unable to run `.gz` jobs at all, and it put child-process exit
//! status on the critical path of every genome-scale run. This module
//! keeps the two properties that design bought — (1) correctness under
//! failure, (2) multithreaded compression — and implements them
//! in-process with pure-Rust crates only:
//!
//! * `flate2` with the pure-Rust backend (`miniz_oxide`): no zlib, no
//!   C toolchain anywhere, cross-compiles to `x86_64-pc-windows-gnu`
//!   unchanged.
//! * Parallelism via **gzip member composition**: each fixed-size chunk
//!   of the input stream is compressed independently as a *complete,
//!   standalone gzip member* (own deflate stream, own CRC32, own
//!   ISIZE), and the file is the byte-wise concatenation of the
//!   members. RFC 1952 §2.2 sanctions this explicitly, so `zcat`,
//!   `gzip -t`, `pigz`, R and pandas read the result transparently —
//!   we ship standard `.gz`, never a custom format. This is the same
//!   parallelisation strategy `pigz` itself uses.
//!
//! ## Format contract (what `--gz` output guarantees)
//!
//! 1. `gzip -t` / `pigz -t` pass on every file we write with
//!    [`GzWriter::finish`].
//! 2. The DECOMPRESSED stream is byte-identical to what the plain
//!    (uncompressed) pipeline would have written — the anchor property
//!    tested by `discover::bed_sink_gz_and_plain_are_byte_identical`.
//!    The *compressed* bytes legitimately differ from pigz's
//!    single-stream output (per-member dictionaries, ~1–2 % larger);
//!    equivalence is asserted on decompressed bytes only. Output is
//!    still deterministic: member boundaries are a pure function of
//!    the input length (fixed chunk size), so the same input compresses
//!    to the same bytes at any thread count.
//! 3. A truncated or corrupt stream is a **hard error**, never a short
//!    read — enforced twice: flate2 fails on bad CRC32 / mid-deflate
//!    truncation, and [`reap`] additionally refuses files where the
//!    decoder stopped while raw input remained (the member-tail
//!    truncation a member-wise reader could otherwise swallow).
//!
//! ## Writer shape: worker pool + ordered collector
//!
//! ```text
//! caller ──(seq, 2 MiB chunk)──▶ bounded jobs queue ──▶ N worker threads
//!                                                        compress chunk seq
//!                                                        into member seq
//!                                   bounded results ◀── (seq, member) any order
//!                                            │
//!                                   collector thread: writes members to the
//!                                   file STRICTLY in seq order (head-of-line
//!                                   reorder buffer), then flushes.
//! ```
//! Ordering by explicit sequence numbers (not stage pipelines) keeps
//! the file byte-deterministic no matter which worker finishes first.
//! Backpressure is doubly bounded (jobs queue and results queue): a
//! slow disk stalls the collector, which stalls workers, which stall
//! the caller. Memory is bounded by `(jobs + results + reorder) ×
//! GZ_CHUNK` regardless of output size. [`GzWriter::finish`] closes the
//! input, joins everyone, and propagates the FIRST failure — IO error
//! or worker panic (worker results travel as `io::Result`; nothing is
//! unwrapped inside a worker).
//!
//! ## Decompression is deliberately single-threaded
//!
//! Measured 2026-12-05: pure-Rust decompression sustains ~310 MB/s
//! against a scanner that spends ~327 s per GRCh38 pass — parallel
//! decompression would buy ~1 % of wall clock. When that ratio changes,
//! see plan phase 6 (member-index sidecar).

use flate2::read::MultiGzDecoder;
use flate2::Compression;
use std::collections::BTreeMap;
use std::io::{self, BufReader, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};
use std::sync::mpsc::{self, SyncSender};
use std::sync::Arc;
use std::thread::JoinHandle;

/// Input bytes per gzip member. 2 MiB is the plan's agreed default:
/// compressible enough for good dictionary reuse within a member,
/// small enough that all workers stay fed and memory stays bounded.
/// A writer `flush` commits the current partial chunk early, so
/// members can be *smaller* than this — never larger.
const GZ_CHUNK: usize = 2 << 20;

/// Compression worker threads: `VCID_GZ_WORKERS` override (benchmarks,
/// and the byte-identity-at-any-thread-count proof), else cgroup-aware
/// parallelism (respects the container's `cpu.max` quota), never < 1.
/// Note the determinism invariant: member boundaries depend only on
/// input length, so the COMPRESSED bytes do not depend on this value
/// at all (asserted by `output_identical_across_worker_counts`).
fn worker_count() -> usize {
    if let Ok(v) = std::env::var("VCID_GZ_WORKERS") {
        if let Ok(n) = v.trim().parse::<usize>() {
            if n >= 1 {
                return n;
            }
        }
    }
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .max(1)
}

/// Queue depths (chunks in flight per direction). 2× workers keeps
/// compressors fed without buffering megabytes ahead of the disk.
fn queue_depth() -> usize {
    2 * worker_count()
}

// ---------------------------------------------------------------------------
// Decompression side
// ---------------------------------------------------------------------------

/// Shared state between the read stream and the handle [`reap`]
/// finalises. All consumers in this crate stream on one thread, so
/// `Rc<RefCell>` is sufficient — and it lets `spawn_decompress` keep
/// the exact `(handle, stream)` tuple shape that five call sites
/// destructure, unchanged from the old child-process design.
struct DecState {
    /// Multi-member gzip reader over a buffered raw file. `Multi` (not
    /// plain `GzDecoder`) because OUR writer emits many members —
    /// the round-trip contract depends on it.
    dec: MultiGzDecoder<BufReader<std::fs::File>>,
    /// True file length, for the truncation check in [`reap`].
    file_len: u64,
    path: PathBuf,
}

/// The opaque handle [`reap`] finalises. Mirrors the old `Child` slot.
pub struct Decompressor {
    shared: std::rc::Rc<std::cell::RefCell<DecState>>,
}

/// The byte stream carrying decompressed data to the caller.
pub struct GzStream {
    shared: std::rc::Rc<std::cell::RefCell<DecState>>,
}

impl Read for GzStream {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let shared = std::rc::Rc::clone(&self.shared);
        let mut st = shared.borrow_mut();
        // Annotate every error with the file name: a bare flate2
        // "corrupt deflate stream" would not say WHICH of the several
        // gz inputs on a genome run failed.
        st.dec.read(buf).map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("{}: gz decode: {e}", st.path.display()),
            )
        })
    }
}

/// Open `path` for streaming gz decompression. Usage contract: drain
/// the [`GzStream`] to EOF, then [`reap`] — which verifies the stream
/// terminated cleanly AND consumed the whole raw file (truncation
/// guard, module docs item 3).
pub fn spawn_decompress(path: &Path) -> io::Result<(Decompressor, GzStream)> {
    let file = std::fs::File::open(path)?;
    let file_len = file.metadata()?.len();
    let shared = std::rc::Rc::new(std::cell::RefCell::new(DecState {
        dec: MultiGzDecoder::new(BufReader::with_capacity(1 << 20, file)),
        file_len,
        path: path.to_path_buf(),
    }));
    Ok((
        Decompressor {
            shared: std::rc::Rc::clone(&shared),
        },
        GzStream { shared },
    ))
}

/// Finalise a decompressor: drain any remaining bytes (flate2 defers
/// CRC/trailer errors to the reads that reach them), then assert the
/// decoder consumed the entire raw file. A nonzero result means the
/// input MUST be treated as failed — the silent-truncation contract
/// inherited unchanged from the child-process design (this call is
/// what `gzip -d`'s exit status used to provide).
pub fn reap(d: &mut Decompressor, what: &str) -> io::Result<()> {
    let mut st = d.shared.borrow_mut();
    // 1. Drain to EOF, surfacing any deferred decode/CRC error.
    let mut sink = [0u8; 8192];
    loop {
        match st.dec.read(&mut sink) {
            Ok(0) => break,
            Ok(_) => {}
            Err(e) => {
                return Err(io::Error::new(
                    e.kind(),
                    format!("{}: {what} failed: {e}", st.path.display()),
                ))
            }
        }
    }
    // 2. The decoder stops at the last member's trailer. If raw bytes
    //    remain unconsumed, the file held a truncated or malformed
    //    member — e.g. a tail chopped between the final deflate block
    //    and the CRC/ISIZE trailer — that member-wise decoding would
    //    otherwise present as a clean, short stream. Refuse it loudly.
    //    (stream_position() is LOGICAL: it discounts bytes still
    //    sitting in the BufReader, exactly what this check needs.
    //    get_mut(): the position read mutates the BufReader.)
    let pos = st.dec.get_mut().stream_position()?;
    if pos != st.file_len {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!(
                "{}: {what} failed: gz stream ended at byte {pos} of {} — truncated",
                st.path.display(),
                st.file_len
            ),
        ));
    }
    Ok(())
}

/// Decompress `gz` into `plain`, fully streaming. Used by the
/// verification tests and the `--gz` regression tooling.
pub fn decompress_to_file(gz: &Path, plain: &Path) -> io::Result<()> {
    let (mut d, out) = spawn_decompress(gz)?;
    let mut src = BufReader::with_capacity(1 << 20, out);
    let mut dst = BufWriter::new(std::fs::File::create(plain)?);
    io::copy(&mut src, &mut dst)?;
    dst.flush()?;
    reap(&mut d, "gz decompress")?;
    Ok(())
}

// ---------------------------------------------------------------------------
// Compression side: worker pool + ordered collector
// ---------------------------------------------------------------------------

/// Compress one chunk into a COMPLETE standalone gzip member (header +
/// deflate stream + CRC32 + ISIZE trailer). Entirely inside one worker:
/// CRC is per member, so there is no cross-thread CRC accumulation —
/// and no shared deflate state. `finish()` here is the chunk-boundary
/// correctness pivot: the next worker starts a fresh member and never
/// continues this one's deflate stream.
fn compress_member(chunk: &[u8]) -> io::Result<Vec<u8>> {
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), Compression::default());
    enc.write_all(chunk)?;
    enc.finish()
}

/// One result travelling down to the collector. Errors ride the same
/// channel as data so a compressor failure reaches the writer exactly
/// once, in order with respect to the members before it.
enum MemberResult {
    Ok(u64, Vec<u8>),
    Err(io::Error),
}

/// A gzipped writer whose output is a concatenation of gzip members
/// compressed on a pool of worker threads and written in strict input
/// order. Implements `io::Write` with the same contract as the old
/// child-process writer: wrap it in a `BufWriter` yourself, and you
/// MUST call [`GzWriter::finish`] — that is the commit point joining
/// the workers and surfacing their first failure (disk full, panic,
/// closed downstream) as an error. Dropping without `finish` is NOT
/// silently complete: the file decodes to a strict prefix of the
/// intended bytes (enforced by test), so byte-comparison contracts
/// downstream catch an uncommitted run.
#[derive(Debug)] // fields (channels, handles, PathBuf) are all Debug;
                 // BufWriter::into_inner().unwrap() in callers needs it.
pub struct GzWriter {
    /// Input end of the jobs pipeline; `None` after `finish()`.
    jobs: Option<SyncSender<(u64, Vec<u8>)>>,
    /// Partial chunk owned by the caller thread.
    cur: Vec<u8>,
    /// Sequence number the NEXT chunk will carry. Also the total
    /// member count after the last chunk is sent.
    seq: u64,
    workers: Vec<JoinHandle<()>>,
    collector: Option<JoinHandle<io::Result<()>>>,
    /// Members the collector actually wrote (read after joining).
    written: Arc<AtomicU64>,
    path: PathBuf,
}

impl GzWriter {
    /// Create `path` (bad paths error HERE, synchronously) and spin up
    /// the worker pool + collector.
    pub fn create(path: &Path) -> io::Result<Self> {
        let file = std::fs::File::create(path)?;
        let n = worker_count();

        // Jobs: caller -> workers. Results: workers -> collector.
        // Both bounded: the whole pipeline has a fixed memory ceiling.
        let (jobs_tx, jobs_rx) = mpsc::sync_channel::<(u64, Vec<u8>)>(queue_depth());
        let jobs_rx = std::sync::Arc::new(std::sync::Mutex::new(jobs_rx)); // shared by workers
        let (res_tx, res_rx) = mpsc::sync_channel::<MemberResult>(queue_depth());

        // Workers: pull (seq, chunk), compress into member seq, hand
        // it on. Every worker holds a clone of res_tx; the collector
        // observes end-of-results as "all workers exited", which is
        // exactly when the jobs channel closed AND everyone drained.
        let workers = (0..n)
            .map(|_| {
                let jobs_rx = std::sync::Arc::clone(&jobs_rx);
                let res_tx = res_tx.clone();
                std::thread::spawn(move || loop {
                    // Lock only to TAKE a job, never while compressing.
                    let job = match jobs_rx.lock() {
                        Ok(guard) => match guard.recv() {
                            Ok(job) => job,
                            Err(_) => break, // jobs closed: clean end
                        },
                        Err(_) => break, // poisoned mutex: stop quietly;
                    };
                    let (seq, chunk) = job;
                    let out = match compress_member(&chunk) {
                        Ok(member) => MemberResult::Ok(seq, member),
                        Err(e) => MemberResult::Err(io::Error::new(
                            e.kind(),
                            format!("gz member {seq}: {e}"),
                        )),
                    };
                    if res_tx.send(out).is_err() {
                        break; // collector is gone (it already has an error)
                    }
                })
            })
            .collect();
        drop(res_tx); // our copy: results channel now closes with workers

        // Collector: writes members to the file STRICTLY in seq order.
        // Out-of-order arrivals wait in a small reorder buffer; the
        // first error (from anywhere) stops writing and becomes the
        // run's error. `written` publishes the committed member count
        // so finish() can assert completeness independently.
        let written = Arc::new(AtomicU64::new(0));
        let written2 = Arc::clone(&written);
        let collector = std::thread::spawn(move || {
            let mut w = BufWriter::with_capacity(1 << 20, file);
            let mut next_seq: u64 = 0;
            let mut reorder: BTreeMap<u64, Vec<u8>> = BTreeMap::new();
            let mut first_err: Option<io::Error> = None;
            while let Ok(item) = res_rx.recv() {
                match item {
                    MemberResult::Ok(seq, member) => {
                        reorder.insert(seq, member);
                        // Flush the committed prefix in order.
                        while let Some(m) = reorder.remove(&next_seq) {
                            if let Err(e) = w.write_all(&m) {
                                first_err.get_or_insert(e);
                                break;
                            }
                            written2.fetch_add(1, AtomicOrdering::Relaxed);
                            next_seq += 1;
                        }
                        if first_err.is_some() {
                            break;
                        }
                    }
                    MemberResult::Err(e) => {
                        first_err.get_or_insert(e);
                        break; // upstream senders notice the drop and stop
                    }
                }
            }
            // All senders dropped: if members are still parked in the
            // reorder buffer, a worker vanished without reporting
            // (panic) — the file is missing a middle member. Loud.
            if first_err.is_none() && !reorder.is_empty() {
                first_err = Some(io::Error::other(format!(
                    "gz writer: {} member(s) lost (a compressor thread exited without reporting)",
                    reorder.len()
                )));
            }
            // Flush the 1 MiB buffer — error-checked: a failed final
            // flush fails the run even if every member "wrote".
            if let Err(e) = w.flush() {
                first_err.get_or_insert(e);
            }
            drop(w);
            match first_err {
                None => Ok(()),
                Some(e) => Err(e),
            }
        });

        Ok(GzWriter {
            jobs: Some(jobs_tx),
            cur: Vec::with_capacity(GZ_CHUNK),
            seq: 0,
            workers,
            collector: Some(collector),
            written,
            path: path.to_path_buf(),
        })
    }

    /// Hand complete chunks to the pool while the partial buffer holds
    /// at least one full chunk. `flush_partial` also commits the tail
    /// (used by `Write::flush` and `finish`).
    fn pump(&mut self, flush_partial: bool) -> io::Result<()> {
        let jobs = self
            .jobs
            .as_ref()
            .ok_or_else(|| io::Error::other(format!("{}: gz writer already finished", self.path.display())))?;
        while self.cur.len() >= GZ_CHUNK {
            let chunk: Vec<u8> = self.cur.drain(..GZ_CHUNK).collect();
            let r = jobs.send((self.seq, chunk));
            self.seq += 1; // counted even on failure: seq == members committed to
            if r.is_err() {
                return Err(self.broken());
            }
        }
        if flush_partial && !self.cur.is_empty() {
            let chunk = std::mem::take(&mut self.cur);
            let r = jobs.send((self.seq, chunk));
            self.seq += 1;
            if r.is_err() {
                return Err(self.broken());
            }
        }
        Ok(())
    }

    /// Error for "pipeline died mid-write". The ROOT cause lives in the
    /// collector/worker results; `finish()` (or `Drop`) surfaces it.
    fn broken(&self) -> io::Error {
        io::Error::new(
            io::ErrorKind::BrokenPipe,
            format!(
                "{}: gz writer pipeline stopped mid-write (a worker or the file failed)",
                self.path.display()
            ),
        )
    }

    /// The commit point: flush the tail chunk, close the jobs channel,
    /// join workers and collector, propagate the first error —
    /// including a member-count mismatch (defence in depth against any
    /// bookkeeping bug: every chunk handed to `send` must correspond
    /// to one member written).
    pub fn finish(mut self) -> io::Result<()> {
        let mut first_err: Option<io::Error> = self.pump(true).err();
        // Zero-byte outputs: emit ONE empty-content member so even an
        // empty table is a valid gzip file (what a single pigz stream
        // produced for the empty case). Concatenations of real members
        // never take this path: seq > 0 by then.
        if self.seq == 0 {
            if let Some(jobs) = self.jobs.as_ref() {
                if jobs.send((0, Vec::new())).is_ok() {
                    self.seq = 1;
                }
            }
        }
        drop(self.jobs.take()); // close input -> workers drain and exit

        for w in self.workers.drain(..) {
            if let Err(p) = w.join() {
                first_err.get_or_insert_with(|| {
                    io::Error::other(format!(
                        "gz compressor worker panicked: {}",
                        panic_text(&p)
                    ))
                });
            }
        }
        if let Some(c) = self.collector.take() {
            match c.join() {
                Ok(Ok(())) => {}
                Ok(Err(e)) => {
                    first_err.get_or_insert(e);
                }
                Err(p) => {
                    first_err.get_or_insert_with(|| {
                        io::Error::other(format!("gz collector thread panicked: {}", panic_text(&p)))
                    });
                }
            }
        }
        let written = self.written.load(AtomicOrdering::Relaxed);
        if first_err.is_none() && written != self.seq {
            first_err = Some(io::Error::other(format!(
                "{}: gz writer committed {written} of {} members",
                self.path.display(),
                self.seq
            )));
        }
        match first_err {
            None => Ok(()),
            Some(e) => Err(e),
        }
    }
}

/// Render a panic payload (usually `&str`/`String`) for an io::Error.
fn panic_text(p: &Box<dyn std::any::Any + Send>) -> String {
    if let Some(s) = p.downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = p.downcast_ref::<String>() {
        s.clone()
    } else {
        "unknown".to_string()
    }
}

impl Write for GzWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.cur.extend_from_slice(buf);
        self.pump(false)?;
        Ok(buf.len())
    }
    /// Commits the current partial chunk as its own (smaller) member.
    /// The 1 MiB `BufWriter` in `BedSink` bounds how often this fires,
    /// hence bounded member-count overhead.
    fn flush(&mut self) -> io::Result<()> {
        self.pump(true)
    }
}

impl Drop for GzWriter {
    /// A dropped-without-finish writer must not race the caller: join
    /// the threads so the prefix file is COMPLETE (as members) and
    /// closed by the time Drop returns — the test asserting "dropped
    /// file decodes short" is then deterministic. Errors are dropped
    /// here by design: `finish()` is the checked path.
    fn drop(&mut self) {
        drop(self.jobs.take());
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        if let Some(c) = self.collector.take() {
            let _ = c.join();
        }
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("vcid_gzio_{name}"))
    }

    fn payload() -> Vec<u8> {
        // Synthetic "genome-ish" content: compressible, and big enough
        // to span many gzip members at 2 MiB (and DEFLATE blocks).
        let base = b"ACGTAAGGTTCCA";
        let mut v: Vec<u8> = Vec::with_capacity(6_000_000);
        for i in 0..400_000 {
            v.extend_from_slice(&base[i % base.len()..]);
            v.extend_from_slice(&base[..(i + 5) % base.len()]);
            if i % 997 == 0 {
                v.push(b'N');
            }
            v.push(b'\n');
        }
        v
    }

    /// Write `data` through a fresh GzWriter and finish cleanly.
    fn write_gz(path: &Path, data: &[u8]) {
        let mut w = BufWriter::new(GzWriter::create(path).unwrap());
        w.write_all(data).unwrap();
        w.flush().unwrap();
        w.into_inner().unwrap().finish().unwrap();
    }

    #[test]
    fn gz_roundtrip_parallel_members() {
        let data = payload();
        let gzp = tmp("rt.gz");
        let plain = tmp("rt.out");
        write_gz(&gzp, &data);
        assert!(
            std::fs::metadata(&gzp).unwrap().len() < data.len() as u64 / 10,
            "bed-like text must compress hard"
        );
        decompress_to_file(&gzp, &plain).unwrap();
        assert_eq!(std::fs::read(&plain).unwrap(), data);
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(plain).ok();
    }

    #[test]
    fn truncated_gz_is_an_error_not_silence() {
        // The silent-truncation guard for genome runs: chopping the
        // file mid-deflate-stream MUST surface as Err on read/reap.
        let data = payload();
        let gzp = tmp("trunc.gz");
        write_gz(&gzp, &data);
        let mut bytes = std::fs::read(&gzp).unwrap();
        bytes.truncate(bytes.len() / 2);
        let bad = tmp("trunc2.gz");
        std::fs::write(&bad, &bytes).unwrap();
        let out = tmp("trunc.out");
        assert!(
            decompress_to_file(&bad, &out).is_err(),
            "truncated gz must fail, got a silent short read"
        );
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(bad).ok();
        std::fs::remove_file(out).ok();
    }

    #[test]
    fn member_tail_truncation_is_caught_by_position_check() {
        // Harder case flate2 alone can miss: valid members followed by
        // a final member whose deflate stream is complete but whose
        // CRC/ISIZE tail is chopped. reap()'s position-vs-EOF check is
        // what catches this class.
        let data = payload();
        let gzp = tmp("tail.gz");
        write_gz(&gzp, &data);
        let bytes = std::fs::read(&gzp).unwrap();
        // Find the last member start (1f 8b 08 after a trailer) crudely:
        // just shave the last 4 bytes — inside the final trailer.
        let bad = tmp("tail2.gz");
        std::fs::write(&bad, &bytes[..bytes.len() - 4]).unwrap();
        let out = tmp("tail.out");
        assert!(
            decompress_to_file(&bad, &out).is_err(),
            "member-tail truncation must be an error"
        );
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(bad).ok();
        std::fs::remove_file(out).ok();
    }

    #[test]
    fn bit_corruption_mid_stream_is_detected_by_crc() {
        // Flip a byte deep inside the compressed payload: some member's
        // CRC32 must disagree on read.
        let data = payload();
        let gzp = tmp("corrupt.gz");
        write_gz(&gzp, &data);
        let mut bytes = std::fs::read(&gzp).unwrap();
        let mid = bytes.len() / 2;
        bytes[mid] ^= 0xFF;
        let bad = tmp("corrupt2.gz");
        std::fs::write(&bad, &bytes).unwrap();
        let out = tmp("corrupt.out");
        // Either the decode errors outright, or (if the flipped byte
        // happened to land in a deflate site that decodes to garbage)
        // the bytes differ from the payload — both are detected;
        // silence-with-identical-bytes is what must never happen.
        match decompress_to_file(&bad, &out) {
            Err(_) => {}
            Ok(()) => {
                let got = std::fs::read(&out).unwrap();
                assert_ne!(got, data, "corruption decoded as if intact");
            }
        }
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(bad).ok();
        std::fs::remove_file(out).ok();
    }

    #[test]
    fn chunk_boundary_straddles_are_byte_identical() {
        // Writes that straddle GZ_CHUNK boundaries in adversarial
        // sizes: the decompressed bytes must equal the input exactly.
        let mut data: Vec<u8> = Vec::new();
        for i in 0..(2 * GZ_CHUNK / 7 + 1000) {
            data.extend_from_slice(format!("{i:07}\n").as_bytes());
        }
        let gzp = tmp("straddle.gz");
        {
            let mut w = GzWriter::create(&gzp).unwrap();
            // Chunked writes of 3, 7, GZ_CHUNK-1, GZ_CHUNK+41 bytes.
            let sizes = [3usize, 7, GZ_CHUNK - 1, GZ_CHUNK + 41];
            let mut off = 0;
            let mut k = 0;
            while off < data.len() {
                let n = sizes[k % sizes.len()].min(data.len() - off);
                w.write_all(&data[off..off + n]).unwrap();
                off += n;
                k += 1;
            }
            w.finish().unwrap();
        }
        let back = tmp("straddle.out");
        decompress_to_file(&gzp, &back).unwrap();
        assert_eq!(std::fs::read(&back).unwrap(), data);
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(back).ok();
    }

    #[test]
    fn output_deterministic_across_finish_paths() {
        // Same input bytes -> identical compressed output (the
        // determinism invariant holds for the gz pipeline too: member
        // boundaries depend only on input length).
        let data = payload();
        let a = tmp("det_a.gz");
        let b = tmp("det_b.gz");
        write_gz(&a, &data);
        {
            // Different WRITE SIZES, same bytes: a single write_all
            // versus dribbles around the chunk boundary.
            let mut w = GzWriter::create(&b).unwrap();
            let mut off = 0;
            while off < data.len() {
                let n = (500_000).min(data.len() - off);
                w.write_all(&data[off..off + n]).unwrap();
                off += n;
            }
            w.finish().unwrap();
        }
        assert_eq!(std::fs::read(&a).unwrap(), std::fs::read(&b).unwrap());
        std::fs::remove_file(a).ok();
        std::fs::remove_file(b).ok();
    }

    #[test]
    fn drop_without_finish_is_detectably_incomplete() {
        // A writer dropped mid-run leaves a decodable but SHORT file
        // (complete members only) — never indistinguishable from the
        // full output. Byte comparison downstream is the contract.
        let data = payload();
        let gzp = tmp("drop.gz");
        {
            let mut w = GzWriter::create(&gzp).unwrap();
            // Write more than one chunk worth, drop without finish().
            w.write_all(&data).unwrap();
        } // Drop joins threads: file contents are settled now.
        let back = tmp("drop.out");
        decompress_to_file(&gzp, &back).unwrap_or(()); // may error or decode short
        let got = std::fs::read(&back).unwrap_or_default();
        assert_ne!(got.len(), data.len(), "dropped writer looked complete");
        assert!(data.starts_with(&got), "partial output must be a prefix");
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(back).ok();
    }

    #[test]
    fn empty_input_is_a_valid_gz() {
        // Edge: zero bytes -> exactly one empty-content member: a
        // standard (nonzero) gzip file that decodes to nothing,
        // matching what the old single-stream pigz writer produced.
        let gzp = tmp("empty.gz");
        GzWriter::create(&gzp).unwrap().finish().unwrap();
        assert!(std::fs::metadata(&gzp).unwrap().len() > 0, "empty gz must still be a valid gzip member");
        let back = tmp("empty.out");
        decompress_to_file(&gzp, &back).unwrap();
        assert_eq!(std::fs::read(&back).unwrap().len(), 0);
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(back).ok();
    }

    #[test]
    fn multi_member_stream_reads_as_one() {
        // Explicit multi-member round trip: concatenate independent
        // single-member gz files (as our workers produce) and confirm
        // one MultiGzDecoder sees the joined plaintext — the property
        // RFC 1952 §2.2 buys us.
        let gzp = tmp("members.gz");
        let parts: Vec<Vec<u8>> = (0..5)
            .map(|i| format!("member {i} text line\n").repeat(1000).into_bytes())
            .collect();
        {
            let mut out = std::fs::File::create(&gzp).unwrap();
            for part in &parts {
                let member = compress_member(part).unwrap();
                out.write_all(&member).unwrap();
            }
        }
        let back = tmp("members.out");
        decompress_to_file(&gzp, &back).unwrap();
        let mut want = Vec::new();
        for p in &parts {
            want.extend_from_slice(p);
        }
        assert_eq!(std::fs::read(&back).unwrap(), want);
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(back).ok();
    }

    #[test]
    fn output_identical_across_worker_counts() {
        // THE determinism guard for the parallel writer: compressed
        // bytes must not depend on thread count. Workers run in any
        // order; the collector writes strictly by seq and members are
        // independent, so identity must be exact, byte for byte.
        // (Concurrent tests may observe this env mid-flight; harmless:
        // every worker count yields these same bytes.)
        let data = payload();
        std::env::set_var("VCID_GZ_WORKERS", "1");
        let a = tmp("threads1.gz");
        write_gz(&a, &data);
        std::env::set_var("VCID_GZ_WORKERS", "4");
        let b = tmp("threads4.gz");
        write_gz(&b, &data);
        std::env::remove_var("VCID_GZ_WORKERS");
        assert_eq!(
            std::fs::read(&a).unwrap(),
            std::fs::read(&b).unwrap(),
            "compressed output must be a pure function of the input"
        );
        std::fs::remove_file(a).ok();
        std::fs::remove_file(b).ok();
    }

    #[test]
    #[ignore = "performance probe: cargo test --release -- --ignored --nocapture"]
    fn gz_writer_throughput_probe() {
        // Wall-clock throughput of the parallel member writer on a
        // ~512 MiB bed-like payload (repeated BED-shaped lines).
        let mut base = Vec::with_capacity(1 << 20);
        for i in 0..(1 << 15) {
            base.extend_from_slice(format!("chrX\t{}\t{}\t.\t0\t+\n", i * 100, i * 100 + 90).as_bytes());
        }
        let mut data = Vec::with_capacity(512 << 20);
        while data.len() < (512 << 20) {
            data.extend_from_slice(&base);
        }
        let gzp = tmp("bench.gz");
        let t0 = std::time::Instant::now();
        write_gz(&gzp, &data);
        let dt = t0.elapsed().as_secs_f64();
        let mbs = data.len() as f64 / (1 << 20) as f64 / dt;
        println!(
            "GZWRITER_MBPS={mbs:.1} ({} MiB in {dt:.2}s, output {} MiB)",
            data.len() >> 20,
            std::fs::metadata(&gzp).unwrap().len() >> 20
        );
        std::fs::remove_file(gzp).ok();
    }
}
