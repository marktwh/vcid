//! # fasta — minimal, dependency-free FASTA reader for the discovery scan
//!
//! Parses a FASTA file into a CHROM REGISTRY: sequences in file order,
//! names verbatim from header lines (no `chr` prefix munging — the
//! scanner never edits reference names, writers take them as-is).
//!
//! Encoding: each base becomes a byte 0..=3 (A,C,G,T — the alphabet
//! module's order). ANY other character (N, R, whitespace remnants…)
//! becomes [`SENTINEL`], which compares equal only to itself and the
//! scanner explicitly refuses sentinel==sentinel matches, so ambiguous
//! bases break every tract cleanly at their edges (exact-match contract).
//!
//! Header conventions honoured (samtools-style): duplicate sequence
//! names get `#2`, `#3`, … appended; the token after the first
//! whitespace on a header line is dropped (description field).
//!
//! Memory note (genome scale): one byte per base — the human genome
//! lands at ~3 GB RAM. Adequate for v1; a 2-bit packed variant is a
//! straightforward follow-up if it matters (the scan pass wants flat
//! bytes anyway).

use crate::gzio;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

/// Non-ACGT placeholder; never participates in a match (see module docs).
pub const SENTINEL: u8 = 0xFE;

pub struct Chrom {
    /// Reference name, verbatim (first token of the header line).
    pub name: String,
    /// Base codes 0..=3 / SENTINEL, length = sequence length.
    pub seq: Vec<u8>,
}

/// Map one ASCII character to its code, or SENTINEL.
#[inline]
fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => SENTINEL,
    }
}

/// Parse a FASTA file into the chrom registry (file order = chrom index).
///
/// `.gz` inputs are streamed through the compressor child (see
/// [`crate::gzio`]) — true streaming, no temp file, no memory blow-up:
/// a 1 GB genome gz decompresses as it parses. The decompressor is
/// reaped after the read, so a corrupt/truncated gz surfaces as an
/// error instead of a silently short genome.
pub fn parse_fasta<P: AsRef<Path>>(path: P) -> io::Result<Vec<Chrom>> {
    let path = path.as_ref();
    if path.extension().is_some_and(|e| e == "gz") {
        let (mut child, out) = gzio::spawn_decompress(path)?;
        let mut reader = BufReader::with_capacity(1 << 20, out);
        let chroms = parse_reader(&mut reader)?;
        gzio::reap(&mut child, "gzip decompress")?;
        return Ok(chroms);
    }
    let file = File::open(path)?;
    let mut reader = BufReader::new(file);
    parse_reader(&mut reader)
}

/// `--chromsizes`: stream a FASTA (plain or `.gz`) and return
/// `(name, base_count)` per record in file order — WITHOUT holding the
/// sequences (the `--discover` parser materialises 3 GB; this one
/// counts). Deflines are not trusted for lengths (they vary by
/// producer); bases are counted. The decompressor is consumed to
/// completion and reaped (truncation is an error, never a short chrom).
pub fn chromsizes<P: AsRef<Path>>(path: P) -> io::Result<Vec<(String, u64)>> {
    let path = path.as_ref();
    if path.extension().is_some_and(|e| e == "gz") {
        let (mut child, out) = gzio::spawn_decompress(path)?;
        let mut reader = BufReader::with_capacity(1 << 20, out);
        let sizes = chromsizes_reader(&mut reader)?;
        gzio::reap(&mut child, "chromsizes gzip decompress")?;
        return Ok(sizes);
    }
    let file = File::open(path)?;
    let mut reader = BufReader::new(file);
    chromsizes_reader(&mut reader)
}

/// Line loop for [`chromsizes`], shared by plain and gz paths.
fn chromsizes_reader<R: BufRead>(reader: &mut R) -> io::Result<Vec<(String, u64)>> {
    let mut out: Vec<(String, u64)> = Vec::new();
    let mut line = String::new();
    let mut cur: Option<(String, u64)> = None;
    while {
        line.clear();
        reader.read_line(&mut line)? > 0
    } {
        let l = line.trim_end_matches(['\n', '\r']);
        if let Some(header) = l.strip_prefix('>') {
            if let Some(c) = cur.take() {
                out.push(c);
            }
            let base = header.split_whitespace().next().unwrap_or("");
            if base.is_empty() {
                return Err(io::Error::new(io::ErrorKind::InvalidData, format!("FASTA header with no name: {header:?}")));
            }
            cur = Some((base.to_string(), 0));
        } else if !l.is_empty() {
            let c = cur.as_mut().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "FASTA sequence line before any header")
            })?;
            c.1 += l.len() as u64;
        }
    }
    if let Some(c) = cur {
        out.push(c);
    }
    Ok(out)
}

/// Line loop split out so plain and gz paths share one parser.
fn parse_reader<R: BufRead>(reader: &mut R) -> io::Result<Vec<Chrom>> {
    let mut chroms: Vec<Chrom> = Vec::new();
    let mut name_counts: std::collections::HashMap<String, u32> = std::collections::HashMap::new();
    let mut line = String::new();
    let mut cur: Option<Chrom> = None;

    while {
        line.clear();
        reader.read_line(&mut line)? > 0
    } {
        let l = line.trim_end_matches(['\n', '\r']);
        if let Some(header) = l.strip_prefix('>') {
            if let Some(c) = cur.take() {
                chroms.push(c);
            }
            let base = header.split_whitespace().next().unwrap_or("");
            // Empty or anonymous headers are an error: BED output would
            // be unusable without names.
            assert!(!base.is_empty(), "FASTA header with no name: {header:?}");
            let count = name_counts.entry(base.to_string()).or_insert(0);
            *count += 1;
            let name = if *count == 1 {
                base.to_string()
            } else {
                format!("{base}#{count}")
            };
            cur = Some(Chrom { name, seq: Vec::new() });
        } else if l.is_empty() {
            continue;
        } else {
            let c = cur.as_mut().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "FASTA sequence line before any header")
            })?;
            c.seq.reserve(l.len());
            c.seq.extend(l.bytes().map(code));
        }
    }
    if let Some(c) = cur {
        chroms.push(c);
    }
    assert!(
        chroms.len() < u16::MAX as usize,
        "chrom registry overflow: {} sequences (u16 limit)",
        chroms.len()
    );
    Ok(chroms)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write_tmp(name: &str, content: &str) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("pv_fasta_{name}.fa"));
        std::fs::write(&p, content).unwrap();
        p
    }

    #[test]
    fn parses_wrapped_multiline_and_case() {
        let p = write_tmp("wrap", ">chr1 desc here\nacgt\nACGt\n>chr2\nAAAA\n");
        let chroms = parse_fasta(&p).unwrap();
        assert_eq!(chroms.len(), 2);
        assert_eq!(chroms[0].name, "chr1"); // description token dropped
        assert_eq!(chroms[0].seq, vec![0, 1, 2, 3, 0, 1, 2, 3]);
        assert_eq!(chroms[1].name, "chr2");
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn ambiguous_bases_become_sentinel() {
        let p = write_tmp("amb", ">x\nANNT\n");
        let chroms = parse_fasta(&p).unwrap();
        assert_eq!(chroms[0].seq, vec![0, SENTINEL, SENTINEL, 3]);
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn duplicate_names_get_samtools_suffix() {
        let p = write_tmp("dup", ">chr1\nA\n>chr1\nC\n>chr1\nG\n");
        let chroms = parse_fasta(&p).unwrap();
        let names: Vec<&str> = chroms.iter().map(|c| c.name.as_str()).collect();
        assert_eq!(names, ["chr1", "chr1#2", "chr1#3"]);
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn crlf_fasta_parses_identically_plain_and_gz() {
        // Phase 4 of PLANS/embedded-gzip-windows.md: Windows-produced
        // FASTAs carry \r\n. parse_reader trims both line terminators,
        // so a CRLF file must parse to EXACTLY the byte-equivalent LF
        // result — on the plain path AND the embedded-gz path.
        let crlf = ">chr1 desc\r\nACGt\r\nAAAA\r\n>chr2\r\nacgt\r\n";
        let lf = ">chr1 desc\nACGt\nAAAA\n>chr2\nacgt\n";

        let want = {
            let p = write_tmp("crlf_ref", lf);
            let c = parse_fasta(&p).unwrap();
            std::fs::remove_file(p).ok();
            c
        };

        // Plain path (.fa)
        let p = write_tmp("crlf_plain", crlf);
        let plain = parse_fasta(&p).unwrap();
        std::fs::remove_file(p).ok();
        assert_eq!(plain.len(), want.len());
        for (a, b) in plain.iter().zip(&want) {
            assert_eq!(a.name, b.name);
            assert_eq!(a.seq, b.seq, "CRLF leaked into sequence bytes");
        }

        // Gz path (.fa.gz written by our own embedded writer)
        let gp = std::env::temp_dir().join(format!("pv_fasta_crlf_gz_{}.fa.gz", std::process::id()));
        {
            use crate::gzio::GzWriter;
            use std::io::Write;
            let mut w = GzWriter::create(&gp).unwrap();
            w.write_all(crlf.as_bytes()).unwrap();
            w.finish().unwrap();
        }
        let gz = parse_fasta(&gp).unwrap();
        std::fs::remove_file(&gp).ok();
        for (a, b) in gz.iter().zip(&want) {
            assert_eq!(a.name, b.name);
            assert_eq!(a.seq, b.seq, "CRLF leaked through the gz path");
        }
    }
}
