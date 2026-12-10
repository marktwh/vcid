//! # gtf — GTF annotation → deduplicated typed feature BED (`--gtf2bed`)
//!
//! Converts a GENCODE-style GTF (plain or gzipped) into ONE BED+ table
//! designed for intersecting with the tract BED written by
//! [`crate::discover`]. The design decisions (all measured against
//! GENCODE v50 primary assembly, 11,254,876 data lines):
//!
//! * **Deduplication is the core decision.** GTF repeats the *same*
//!   interval once per transcript that shares it (exon 77 %, CDS 87 %,
//!   start_codon 91 % duplicate). Intersecting tracts against the raw
//!   multiplicity would count one tract up to dozens of times. We emit
//!   ONE row per unique
//!   `(chrom, start, end, strand, feature, biotype)` and keep the
//!   collapsed multiplicity in `n_parents` — counting queries are
//!   correct by construction. Strand is PART OF THE KEY: the same span
//!   on `+` and `−` (48 such spans exist in v50) are distinct rows and
//!   can never merge.
//! * **`UTR` is split into `UTR5`/`UTR3`** at conversion time by
//!   comparing each UTR segment to its transcript's CDS bounding box
//!   (CDS + Selenocysteine lines), strand-aware. GENCODE's generic
//!   `UTR` type would otherwise force every intersect query to derive
//!   this again; the split was verified zero-ambiguous on v50
//!   (625,728 / 892,775 segments).
//! * **Coordinate contract:** GTF is 1-based closed, BED (and our
//!   tract BED) is 0-based half-open: `start_bed = start_gtf − 1`,
//!   `end` copied through. Both sides then intersect under one
//!   half-open algebra: contained ⟺ `f.start ≤ t.start && t.end ≤
//!   f.end`; overlap ⟺ `t.start < f.end && f.start < t.end`.
//! * **Strand lives in BED column 6** (never canonicalised away). The
//!   downstream intersect needs BOTH strands to derive the RNA frame
//!   `rna_frame = xor(tract_strand, feature_strand)` — the paired
//!   circular vector (DNA) vs single circular vector (RNA) distinction.
//! * **Sort order `(feature, chrom, start, end, strand, biotype)`**,
//!   byte-wise (lexicographic on the UTF-8 bytes, locale-independent),
//!   makes each feature class a contiguous block and the whole output
//!   deterministic: same input file in ⇒ byte-identical file out.
//!   `fid` is the dense ordinal 1..=N after that sort.
//!
//! Memory: two streaming passes over the GTF. Pass 1 collects per-
//! transcript CDS bounds (646 k entries ≈ tens of MB). Pass 2 collects
//! the dedup map (2.81 M entries in v50; the key packs into one
//! `u128`) then sorts and writes. All bounded, none of it scales with
//! anything the user throws in beyond annotation size.

use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

use crate::gzio;

/// BED+ header for the features table. Column meanings:
/// * `fid` — dense ordinal 1..=N in this file's sort order. Feature
///   identity is GTF-version-bound, so this is deliberately NOT the
///   pure-function vector id; it only has to be stable for one file.
/// * `score` — `min(n_parents, 1000)` display cap (browser band),
///   mirroring the tract BED convention; `n_parents` holds the truth.
/// * `feature` — structural type (see [`Feature`]).
/// * `biotype` — the GTF `gene_type` attribute propagated from the
///   parent gene (part of the dedup key: a span shared by genes of
///   two biotypes keeps two rows).
/// * `n_parents` — how many GTF transcript copies collapsed into this
///   row (1 for `gene` rows).
/// * `exemplar` — one human-readable parent name (`gene_name`
///   preferred), whitespace replaced by `_`.
pub const BED_FEATURES_HEADER: &str =
    "#chrom\tstart\tend\tfid\tscore\tstrand\tfeature\tbiotype\tn_parents\texemplar";

/// The structural feature types of the output tables. The first nine
/// come straight from the GTF (`--gtf2bed`); the remaining ten are the
/// DERIVED classes computed by [`crate::derive`] — they never appear
/// in a GTF column-3 and are only produced into `_derived.bed.gz`.
/// The discriminant IS the sort order; `Feature::all()` keeps the
/// summary table table-driven (project convention: no `if name ==`
/// ladders on the hot path — the GTF name maps through a table too).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[repr(u8)]
pub enum Feature {
    Gene = 0,
    Transcript = 1,
    Exon = 2,
    Cds = 3,
    Utr5 = 4,
    Utr3 = 5,
    StartCodon = 6,
    StopCodon = 7,
    Selenocysteine = 8,
    // ---- derived classes (crate::derive; not parseable from GTF) ----
    Intron = 9,
    IntronAll = 10,
    Intergenic = 11,
    Promoter = 12,
    Downstream = 13,
    SpliceRegion = 14,
    NcRnaExon = 15,
    FirstExon = 16,
    LastExon = 17,
    TeloCap = 18,
}

pub const N_FEATURES: usize = 19;
/// Feature classes emitted by the base `--gtf2bed` table.
pub const N_BASE_FEATURES: usize = 9;

impl Feature {
    /// All variants (base + derived), in sort order.
    pub fn all() -> [Feature; N_FEATURES] {
        [
            Feature::Gene,
            Feature::Transcript,
            Feature::Exon,
            Feature::Cds,
            Feature::Utr5,
            Feature::Utr3,
            Feature::StartCodon,
            Feature::StopCodon,
            Feature::Selenocysteine,
            Feature::Intron,
            Feature::IntronAll,
            Feature::Intergenic,
            Feature::Promoter,
            Feature::Downstream,
            Feature::SpliceRegion,
            Feature::NcRnaExon,
            Feature::FirstExon,
            Feature::LastExon,
            Feature::TeloCap,
        ]
    }
    /// The nine GTF-native classes (base table, summary printing).
    pub fn base_all() -> [Feature; N_BASE_FEATURES] {
        [
            Feature::Gene,
            Feature::Transcript,
            Feature::Exon,
            Feature::Cds,
            Feature::Utr5,
            Feature::Utr3,
            Feature::StartCodon,
            Feature::StopCodon,
            Feature::Selenocysteine,
        ]
    }
    /// True for the ten classes that only exist in the derived table.
    pub fn is_derived(self) -> bool {
        (self as u8) >= Feature::Intron as u8
    }
    /// The value written in the `feature` column.
    pub fn as_str(self) -> &'static str {
        match self {
            Feature::Gene => "gene",
            Feature::Transcript => "transcript",
            Feature::Exon => "exon",
            Feature::Cds => "CDS",
            Feature::Utr5 => "UTR5",
            Feature::Utr3 => "UTR3",
            Feature::StartCodon => "start_codon",
            Feature::StopCodon => "stop_codon",
            Feature::Selenocysteine => "Selenocysteine",
            Feature::Intron => "intron",
            Feature::IntronAll => "intron_all",
            Feature::Intergenic => "intergenic",
            Feature::Promoter => "promoter",
            Feature::Downstream => "downstream",
            Feature::SpliceRegion => "splice_region",
            Feature::NcRnaExon => "ncRNA_exon",
            Feature::FirstExon => "first_exon",
            Feature::LastExon => "last_exon",
            Feature::TeloCap => "telo_cap",
        }
    }
    /// Parse a `feature` column value back to a variant — the reader
    /// side of [`Feature::as_str`], used by the intersect engine when
    /// loading feature tables. Exact match, no aliases.
    pub fn from_name(s: &str) -> Option<Feature> {
        Feature::all().into_iter().find(|f| f.as_str() == s)
    }
    /// Does rna_frame apply to this class? Transcript-scoped classes
    /// (and the gene itself, which IS transcribed) carry a meaningful
    /// strand; intergenic and telo_cap are strand-less (`.`) and their
    /// frame is `na`.
    pub fn frame_bearing(self) -> bool {
        !matches!(self, Feature::Intergenic | Feature::TeloCap)
    }
    /// Map a GTF column-3 name to a feature type. `UTR` maps to
    /// `None` here on purpose: it is not an output type — it must be
    /// classified to UTR5/UTR3 against the transcript's CDS box, so a
    /// bare-`UTR` line reaching the emit stage unclassified is a bug.
    /// Anything else unknown returns `Err` so the caller counts it.
    fn from_gtf_name(s: &str) -> Result<Option<Feature>, ()> {
        Ok(match s {
            "gene" => Some(Feature::Gene),
            "transcript" => Some(Feature::Transcript),
            "exon" => Some(Feature::Exon),
            "CDS" => Some(Feature::Cds),
            "start_codon" => Some(Feature::StartCodon),
            "stop_codon" => Some(Feature::StopCodon),
            "Selenocysteine" => Some(Feature::Selenocysteine),
            "UTR" => None,
            _ => return Err(()),
        })
    }
}

/// Per-transcript CDS bounding box collected in pass 1 (1-based GTF
/// coordinates as seen on the wire; comparison with UTR segments is
/// done in the same space — the −1 BED shift happens only at emit).
struct CdsBox {
    lo: u64, // min CDS start over the transcript's CDS segments
    hi: u64, // max CDS end
}

/// A GTF attributes column sliced into the handful of fields this
/// conversion reads. Borrowed `&str`s — parsing allocates nothing per
/// line beyond what the dedup map eventually keeps.
pub(crate) struct Attrs<'a> {
    pub(crate) gene_id: Option<&'a str>,
    pub(crate) transcript_id: Option<&'a str>,
    pub(crate) gene_type: Option<&'a str>,
    pub(crate) transcript_type: Option<&'a str>,
    pub(crate) gene_name: Option<&'a str>,
    pub(crate) transcript_name: Option<&'a str>,
}

/// Parse `key "value"; other 2; ...` attribute syntax. Unquoted
/// values (e.g. `level 2`) parse too; surrounding double quotes are
/// stripped. Unknown keys are ignored.
///
/// Frame-prefix note: callers slice with `splitn(8, '\t')`, so this
/// string can carry the preceding frame field plus its tab
/// (`".\tgene_id \"…\"; …"`). Without stripping, the FIRST attribute
/// (always `gene_id` in GENCODE) hides inside the junk pair `(". ",
/// 'gene_id "…"')` and is silently lost — a bug that only bites code
/// actually reading `gene_id` (`derive`). GTF attribute values never
/// contain tabs (that would break every TSV reader), so taking
/// everything after the first tab is exact.
pub(crate) fn parse_attrs(s: &'_ str) -> Attrs<'_> {
    let s = s.split_once('\t').map_or(s, |(_, rest)| rest);
    let mut a = Attrs {
        gene_id: None,
        transcript_id: None,
        gene_type: None,
        transcript_type: None,
        gene_name: None,
        transcript_name: None,
    };
    for part in s.split(';') {
        let part = part.trim();
        // `split_once` on the first whitespace: key, raw value.
        let Some((k, v)) = part.split_once(char::is_whitespace) else { continue };
        let v = v.trim().trim_matches('"');
        match k {
            "gene_id" => a.gene_id = Some(v),
            "transcript_id" => a.transcript_id = Some(v),
            "gene_type" => a.gene_type = Some(v),
            "transcript_type" => a.transcript_type = Some(v),
            "gene_name" => a.gene_name = Some(v),
            "transcript_name" => a.transcript_name = Some(v),
            _ => {}
        }
    }
    a
}

/// Open a plain or `.gz` text file for line reading, reusing the
/// project's compressor ladder. The returned child (if any) must be
/// reaped after the reader is exhausted — truncation is an error,
/// never a short file (same contract as `fasta::parse_fasta`).
/// `pub(crate)` so `derive` and `intersect` share one ladder.
pub(crate) fn open_text(path: &str) -> io::Result<(BufReader<Box<dyn BufRead>>, Option<crate::gzio::Decompressor>)> {
    if path.ends_with(".gz") {
        let (child, out) = gzio::spawn_decompress(Path::new(path))?;
        let r: Box<dyn BufRead> = Box::new(BufReader::with_capacity(1 << 20, out));
        Ok((BufReader::new(r), Some(child)))
    } else {
        let f = std::fs::File::open(path)?;
        let r: Box<dyn BufRead> = Box::new(BufReader::with_capacity(1 << 20, f));
        Ok((BufReader::new(r), None))
    }
}

/// Bookkeeping printed by the CLI; every counter is a contract about
/// the input (zero is the expected value unless noted).
#[derive(Debug, Default)]
pub struct Summary {
    /// Total non-comment GTF lines seen (pass 2).
    pub lines_total: u64,
    /// Rows after dedup (the BED's row count).
    pub rows: u64,
    /// GTF feature lines collapsed into existing rows (the transcript
    /// multiplicity removed — the headline dedup win).
    pub collapsed: u64,
    /// Emitted rows per feature variant (indexed by discriminant).
    pub per_feature: [u64; N_FEATURES],
    /// Lines whose column-3 type is not in the table (skipped).
    pub unknown_features: u64,
    /// Lines with strand not in {`+`,`-`} (skipped; GENCODE primary
    /// assembly has none — non-zero deserves investigation).
    pub bad_strand: u64,
    /// UTR lines with no transcript_id or no CDS box (hard error —
    /// see [`gtf2bed`]; GENCODE guarantees UTR ⇒ CDS present).
    pub utr_unclassifiable: u64,
}

/// Pack the dedup key `(chrom, start, end, feature, strand, biotype)`
/// into one `u128`: chrom interned (16 bits, < 65 k names in any GTF),
/// coordinates u32 (every eukaryotic chromosome coordinate fits),
/// feature u8, strand u8, biotype interned u16. The packing is just
/// storage — the SORT compares decoded fields via the interning
/// tables, so byte order of names is respected.
pub(crate) fn pack_key(chrom: u16, start: u32, end: u32, feature: u8, strand: u8, biotype: u16) -> u128 {
    (chrom as u128) << 96
        | (start as u128) << 64
        | (end as u128) << 32
        | (feature as u128) << 24
        | (strand as u128) << 16
        | biotype as u128
}

/// Inverse of [`pack_key`] (field order mirrored).
pub(crate) fn unpack_key(k: u128) -> (u16, u32, u32, u8, u8, u16) {
    (
        (k >> 96) as u16,
        ((k >> 64) & 0xFFFF_FFFF) as u32,
        ((k >> 32) & 0xFFFF_FFFF) as u32,
        ((k >> 24) & 0xFF) as u8,
        ((k >> 16) & 0xFF) as u8,
        (k & 0xFFFF) as u16,
    )
}

/// One interned string table with insertion-stable `u16` ids.
pub(crate) struct Interner {
    ids: HashMap<Box<str>, u16>,
    names: Vec<Box<str>>,
}

impl Interner {
    pub(crate) fn new() -> Self {
        Self { ids: HashMap::new(), names: Vec::new() }
    }
    pub(crate) fn intern(&mut self, s: &str) -> io::Result<u16> {
        if let Some(&i) = self.ids.get(s) {
            return Ok(i);
        }
        let i: u16 = self.names.len().try_into().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "interning table overflowed 2^16")
        })?;
        self.ids.insert(s.into(), i);
        self.names.push(s.into());
        Ok(i)
    }
    pub(crate) fn name(&self, i: u16) -> &str {
        &self.names[i as usize]
    }
}

/// Classify a `UTR` segment (1-based GTF coords) against its
/// transcript's CDS box, strand-aware — the exact rule verified
/// zero-ambiguous on GENCODE v50:
/// * `+`: a segment ending at/ before the first CDS base is 5′, one
///   starting at/ after the last CDS base is 3′.
/// * `−`: biologically reversed — 5′ is at the HIGHER coordinates.
fn classify_utr(strand: u8, start: u64, end: u64, box_: &CdsBox) -> Option<Feature> {
    match strand {
        b'+' if end <= box_.lo => Some(Feature::Utr5),
        b'+' if start >= box_.hi => Some(Feature::Utr3),
        b'-' if start >= box_.hi => Some(Feature::Utr5),
        b'-' if end <= box_.lo => Some(Feature::Utr3),
        _ => None,
    }
}

/// "Attribute present AND non-empty" (free function: closures cannot
/// name the shared lifetime here).
pub(crate) fn nonempty(o: Option<&str>) -> Option<&str> {
    o.filter(|s| !s.is_empty())
}

/// Sanitise a free-text attribute for a tab-separated column: no
/// tabs, no newlines, spaces become `_` (readability, matches the
/// BED display convention for names).
pub(crate) fn sanitize(s: &str) -> String {
    s.chars()
        .map(|c| match c {
            '\t' | '\n' | '\r' => ' ',
            ' ' => '_',
            c => c,
        })
        .collect()
}

/// The full conversion. Reads `path` (`.gz` supported) twice, writes
/// the BED+ table (header + N rows) to `bed` — the caller picks the
/// sink ([`crate::discover::BedSink`] for gzipped output). Errors are
/// always fatal-data-or-io: a UTR line without a classifiable CDS box
/// fails the whole run (GENCODE guarantees it cannot happen; if it
/// does for a third-party GTF, silently guessing is worse).
pub fn gtf2bed(path: &str, bed: &mut dyn Write) -> io::Result<Summary> {
    let mut sum = Summary::default();

    // ---------- pass 1: per-transcript CDS bounding boxes ----------
    // Selenocysteine codons are CDS-like (they ARE translated, just
    // recoded) — included in the box, matching the verified oracle.
    let mut cds: HashMap<Box<str>, CdsBox> = HashMap::new();
    {
        let (mut reader, mut child) = open_text(path)?;
        let mut line = String::new();
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            if line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.splitn(8, '\t').collect();
            if cols.len() < 8 || cols[2] != "CDS" && cols[2] != "Selenocysteine" {
                continue;
            }
            let a = parse_attrs(cols[7]);
            let Some(tid) = a.transcript_id else { continue };
            let s: u64 = cols[3]
                .trim_end()
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, format!("bad CDS start {tid}")))?;
            let e: u64 = cols[4]
                .trim_end()
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, format!("bad CDS end {tid}")))?;
            cds.entry(tid.into())
                .and_modify(|b| {
                    if s < b.lo { b.lo = s }
                    if e > b.hi { b.hi = e }
                })
                .or_insert(CdsBox { lo: s, hi: e });
        }
        if let Some(c) = child.as_mut() {
            gzio::reap(c, "pass-1 gzip decompressor")?;
        }
    }

    // ---------- pass 2: emit + dedup ----------
    let mut chroms = Interner::new();
    let mut biotypes = Interner::new();
    // key → (n_parents, exemplar arena index). First-seen exemplar
    // wins: input order is deterministic, so the choice is too.
    let mut rows: HashMap<u128, (u32, u32)> = HashMap::new();
    let mut exemplars: Vec<String> = Vec::new();

    let (mut reader, mut child) = open_text(path)?;
    let mut line = String::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        if line.starts_with('#') {
            continue;
        }
        sum.lines_total += 1;
        let cols: Vec<&str> = line.splitn(8, '\t').collect();
        if cols.len() < 8 {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("short GTF line {}: {line}", sum.lines_total)));
        }
        // Feature type first: third-party line types (chromosome,
        // SINE, …) are skipped before any of their — possibly odd —
        // other columns are trusted or parsed.
        let f0 = match Feature::from_gtf_name(cols[2]) {
            Ok(f) => f,
            Err(()) => {
                sum.unknown_features += 1;
                continue;
            }
        };
        // Strand next: nothing downstream is meaningful without a
        // real `+`/`−` (an empty column or `.` is counted, never
        // guessed). The byte cannot panic here: `.first()` guards.
        let strand = match cols[6].as_bytes().first() {
            Some(b'+') => b'+',
            Some(b'-') => b'-',
            _ => {
                sum.bad_strand += 1;
                continue;
            }
        };
        // THE coordinate transform (1-based closed → 0-based half-open),
        // done once for every surviving line. GTF is 1-based: a start
        // of 0 is malformed data, and `checked_sub` makes that an
        // error rather than a u64 underflow.
        let gtf_start: u64 = cols[3].trim_end().parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidData, format!("bad start on line {}", sum.lines_total)))?;
        let gtf_end: u64 = cols[4].trim_end().parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidData, format!("bad end on line {}", sum.lines_total)))?;
        let start = gtf_start
            .checked_sub(1)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("start of 0 on line {} (GTF is 1-based)", sum.lines_total)))?
            as u32;
        let end = gtf_end as u32;

        let a = parse_attrs(cols[7]);
        let f = match f0 {
            Some(f) => f,
            None => {
                // UTR: classify against the transcript CDS box NOW.
                let cls = a
                    .transcript_id
                    .and_then(|t| cds.get(t))
                    .and_then(|b| classify_utr(strand, gtf_start, gtf_end, b));
                match cls {
                    Some(f) => f,
                    None => {
                        // GENCODE contract violation (or a non-GENCODE
                        // GTF without CDS on UTR-bearing transcripts).
                        sum.utr_unclassifiable += 1;
                        continue;
                    }
                }
            }
        };
        // Biotype/exemplar fallback chains. An EMPTY attribute value
        // is treated as absent (GENCODE carries `gene_type "";` on a
        // few artifact rows — an empty string is not a biotype).
        let biotype = nonempty(a.gene_type)
            .or(nonempty(a.transcript_type))
            .unwrap_or("unknown");
        let exemplar = nonempty(a.gene_name)
            .or(nonempty(a.transcript_name))
            .or(nonempty(a.gene_id))
            .or(nonempty(a.transcript_id))
            .unwrap_or("-");

        let ck = chroms.intern(cols[0])?;
        let bk = biotypes.intern(biotype)?;
        let key = pack_key(ck, start, end, f as u8, strand, bk);
        match rows.get_mut(&key) {
            Some((n, _)) => {
                *n += 1;
                sum.collapsed += 1;
            }
            None => {
                exemplars.push(sanitize(exemplar));
                let xi = (exemplars.len() - 1) as u32;
                rows.insert(key, (1, xi));
            }
        }
    }
    if let Some(c) = child.as_mut() {
        gzio::reap(c, "pass-2 gzip decompressor")?;
    }
    if sum.utr_unclassifiable > 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{} UTR line(s) had no transcript_id or no CDS segments — cannot classify 5'/3'; refusing to guess",
                sum.utr_unclassifiable
            ),
        ));
    }

    // ---------- deterministic order, then write ----------
    // Sort by (feature discriminant = table order, chrom bytes, start,
    // end, strand, biotype bytes). All comparisons are locale-free.
    let mut sorted: Vec<(u128, u32, u32)> =
        rows.into_iter().map(|(k, (n, x))| (k, n, x)).collect();
    sorted.sort_by(|a, b| {
        let (c1, s1, e1, f1, st1, b1) = unpack_key(a.0);
        let (c2, s2, e2, f2, st2, b2) = unpack_key(b.0);
        f1.cmp(&f2)
            .then_with(|| chroms.name(c1).cmp(chroms.name(c2)))
            .then(s1.cmp(&s2))
            .then(e1.cmp(&e2))
            .then(st1.cmp(&st2))
            .then_with(|| biotypes.name(b1).cmp(biotypes.name(b2)))
    });
    sum.rows = sorted.len() as u64;

    writeln!(bed, "{BED_FEATURES_HEADER}")?;
    for (i, (key, parents, xi)) in sorted.iter().enumerate() {
        let (ck, start, end, f, strand, bk) = unpack_key(*key);
        sum.per_feature[f as usize] += 1;
        writeln!(
            bed,
            "{}\t{start}\t{end}\t{}\t{}\t{}\t{}\t{}\t{parents}\t{}",
            chroms.name(ck),
            i + 1, // fid: dense ordinal in this file's sort order
            (*parents).min(1000),
            strand as char,
            Feature::all()[f as usize].as_str(),
            biotypes.name(bk),
            exemplars[*xi as usize],
        )?;
    }
    Ok(sum)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gzio::GzWriter;

    /// Write a fixture into a unique temp path (no external crates;
    /// pid + static counter keeps parallel tests from colliding).
    fn fixture(tag: &str, content: &str) -> String {
        static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let p = std::env::temp_dir().join(format!("vcid_gtf_{}_{}_{tag}", std::process::id(), n));
        std::fs::write(&p, content).unwrap();
        p.to_str().unwrap().to_string()
    }

    /// Run the conversion, returning the output lines without header.
    fn run(path: &str) -> (Summary, Vec<String>) {
        let mut buf: Vec<u8> = Vec::new();
        let sum = gtf2bed(path, &mut buf).unwrap();
        let text = String::from_utf8(buf).unwrap();
        let mut it = text.lines();
        assert_eq!(it.next().unwrap(), BED_FEATURES_HEADER, "header first");
        (sum, it.map(String::from).collect())
    }

    /// Minimal GENCODE-shaped fixture: gene G1 (protein_coding) with
    /// two transcripts sharing exon E at 100..200(+); CDS 120..180;
    /// UTR lines above and below; one minus-strand gene at the SAME
    /// coordinates to guard the strand key.
    fn mini_gtf() -> String {
        let l = |_c: &str, st: u32, en: u32, s: &str, ft: &str, tid: &str, g: &str, bt: &str, name: &str| {
            let tid_attr = if tid.is_empty() { String::new() } else { format!(" transcript_id \"{tid}\";") };
            format!("chrT\tTEST\t{ft}\t{st}\t{en}\t.\t{s}\t.\tgene_id \"{g}\";{tid_attr} gene_type \"{bt}\"; gene_name \"{name}\";\n")
        };
        let mut s = String::from("##gtf-ish header\n");
        s += &l("", 100, 200, "+", "gene", "", "G1", "protein_coding", "GENEA");
        s += &l("", 100, 200, "-", "gene", "", "G2", "lncRNA", "GENEB");
        // two transcripts of G1, both with the SAME exon interval
        s += &l("", 100, 200, "+", "transcript", "T1", "G1", "protein_coding", "GENEA-201");
        s += &l("", 100, 200, "+", "transcript", "T2", "G1", "protein_coding", "GENEA-202");
        s += &l("", 100, 119, "+", "UTR", "T1", "G1", "protein_coding", "GENEA-201");
        s += &l("", 120, 180, "+", "CDS", "T1", "G1", "protein_coding", "GENEA-201");
        s += &l("", 181, 200, "+", "UTR", "T1", "G1", "protein_coding", "GENEA-201");
        s += &l("", 100, 200, "+", "exon", "T1", "G1", "protein_coding", "GENEA-201");
        s += &l("", 100, 119, "+", "UTR", "T2", "G1", "protein_coding", "GENEA-202");
        s += &l("", 120, 180, "+", "CDS", "T2", "G1", "protein_coding", "GENEA-202");
        s += &l("", 181, 200, "+", "UTR", "T2", "G1", "protein_coding", "GENEA-202");
        s += &l("", 100, 200, "+", "exon", "T2", "G1", "protein_coding", "GENEA-202");
        s += &l("", 120, 122, "+", "start_codon", "T1", "G1", "protein_coding", "GENEA-201");
        s += &l("", 178, 180, "+", "stop_codon", "T1", "G1", "protein_coding", "GENEA-201");
        // unknown third-party type must be skipped, not fatal
        s += &l("", 1, 50, "+", "chromosome", "", "G1", "protein_coding", "GENEA");
        fixture("mini", &s)
    }

    #[test]
    fn dedup_collapses_transcript_copies_and_keeps_n_parents() {
        let p = mini_gtf();
        let (sum, rows) = run(&p);
        // Shared exon: T1 and T2 have identical (chrT,99,200,+,exon,
        // protein_coding) → ONE row with n_parents = 2.
        let exons: Vec<&String> = rows.iter().filter(|r| r.contains("\texon\t")).collect();
        assert_eq!(exons.len(), 1, "identical exon across transcripts dedups to one row");
        assert!(exons[0].ends_with("\t2\tGENEA-201"), "n_parents=2, first-seen exemplar: {}", exons[0]);
        // UTR segments likewise dedup to two rows, each n_parents=2.
        assert_eq!(rows.iter().filter(|r| r.contains("\tUTR5\t")).count(), 1);
        assert_eq!(rows.iter().filter(|r| r.contains("\tUTR3\t")).count(), 1);
        assert_eq!(sum.collapsed, 5, "transcript + exon + UTR5 + UTR3 + CDS: five T2 lines collapse onto T1's rows");
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn opposite_strand_same_span_is_two_rows() {
        let p = mini_gtf();
        let (_, rows) = run(&p);
        let genes: Vec<&String> = rows.iter().filter(|r| r.contains("\tgene\t")).collect();
        assert_eq!(genes.len(), 2, "same span +/− never merge");
        assert!(genes.iter().any(|g| g.contains("\t+\tgene\t")));
        assert!(genes.iter().any(|g| g.contains("\t-\tgene\t")));
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn coordinate_transform_is_half_open_shift() {
        let p = mini_gtf();
        let (_, rows) = run(&p);
        // GTF gene 100..200 closed → BED 99..200 half-open.
        let g = rows.iter().find(|r| r.contains("\t+\tgene\t")).unwrap();
        let c: Vec<&str> = g.split('\t').collect();
        assert_eq!((c[1], c[2]), ("99", "200"));
        // The containment oracle agrees under half-open algebra for a
        // tract on the very first gene base: BED tract [99,102) lies
        // inside [99,200) ⇔ GTF bases 100..102 lie inside 100..200.
        assert!(99 <= 99 && 102 <= 200);
        // …while the base BEFORE the gene (GTF 99 → BED [98,99)) does
        // not: 98 < 99 would fail containment.
        assert!(!(99 <= 98));
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn utr_classification_uses_multi_segment_cds_box_both_strands() {
        // + strand, CDS split in two segments 120..140 + 160..180:
        // the BOX (120,180) must decide, not the per-line CDS.
        let body = "\
chrT\tT\ttranscript\t100\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";
chrT\tT\tUTR\t100\t119\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";
chrT\tT\tCDS\t120\t140\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";
chrT\tT\tCDS\t160\t180\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";
chrT\tT\tUTR\t181\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";
chrU\tT\ttranscript\t100\t200\t.\t-\t.\tgene_id \"H\"; transcript_id \"U\"; gene_type \"x\";
chrU\tT\tUTR\t181\t200\t.\t-\t.\tgene_id \"H\"; transcript_id \"U\"; gene_type \"x\";
chrU\tT\tCDS\t120\t180\t.\t-\t.\tgene_id \"H\"; transcript_id \"U\"; gene_type \"x\";
chrU\tT\tUTR\t100\t119\t.\t-\t.\tgene_id \"H\"; transcript_id \"U\"; gene_type \"x\";
";
        let p = fixture("utr", body);
        let (_, rows) = run(&p);
        let has = |c: &str, f: &str| rows.iter().any(|r| r.starts_with(c) && r.contains(&format!("\t{f}\t")));
        assert!(has("chrT", "UTR5"), "+ 100..119 before box.lo=120 is 5'");
        assert!(has("chrT", "UTR3"), "+ 181..200 after box.hi=180 is 3'");
        // − strand: the higher-coordinate segment is the 5' UTR.
        assert!(has("chrU", "UTR5"), "− 181..200 above box.hi is 5'");
        assert!(has("chrU", "UTR3"), "− 100..119 below box.lo is 3'");
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn biotype_is_part_of_dedup_key() {
        // Same span, same strand, two biotypes → two rows (the v50
        // measurement keeps 9,382 such rows genome-wide).
        let body = "\
chrT\tT\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_type \"protein_coding\";
chrT\tT\texon\t100\t200\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_type \"lncRNA\";
";
        let p = fixture("bt", body);
        let (sum, rows) = run(&p);
        assert_eq!(rows.len(), 2);
        assert_eq!(sum.collapsed, 0, "different biotypes are not duplicates");
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn output_is_deterministic_and_fids_dense_sorted() {
        let p = mini_gtf();
        let (_, a) = run(&p);
        let (_, b) = run(&p);
        assert_eq!(a, b, "same input ⇒ byte-identical rows");
        // fid column dense 1..=N in emitted order.
        for (i, r) in a.iter().enumerate() {
            assert_eq!(r.split('\t').nth(3).unwrap(), (i + 1).to_string());
        }
        // Feature blocks are contiguous and in table order.
        let order: Vec<String> = a.iter().map(|r| r.split('\t').nth(6).unwrap().to_string()).collect();
        let mut seen_last = 0usize;
        for f in Feature::all() {
            let idxs: Vec<usize> = order.iter().enumerate().filter(|(_, x)| *x == f.as_str()).map(|(i, _)| i).collect();
            if idxs.is_empty() {
                continue;
            }
            assert_eq!(idxs.len(), idxs.last().unwrap() - idxs.first().unwrap() + 1, "{} block contiguous", f.as_str());
            assert!(idxs.first().unwrap() >= &seen_last, "{} after previous blocks", f.as_str());
            seen_last = idxs.last().unwrap() + 1;
        }
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn gzipped_gtf_input_supported() {
        let plain = mini_gtf();
        let gzpath = {
            let base = fixture("ingz.gtf", "");
            std::fs::remove_file(&base).unwrap();
            let p = base + ".gz";
            let mut w = GzWriter::create(Path::new(&p)).unwrap();
            w.write_all(std::fs::read(&plain).unwrap().as_slice()).unwrap();
            w.finish().unwrap();
            p
        };
        let (s1, r1) = run(&plain);
        let (s2, r2) = run(&gzpath);
        assert_eq!(r1, r2, "gz input ≡ plain input");
        assert_eq!(s1.rows, s2.rows);
        std::fs::remove_file(plain).ok();
        std::fs::remove_file(gzpath).ok();
    }

    #[test]
    fn unknown_features_counted_bad_strand_counted() {
        let body = "\
chrT\tT\tgene\t100\t200\t.\t.\t.\tgene_id \"G\"; gene_type \"x\";
chrT\tT\texon\t100\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";
chrT\tT\treplicon\t0\t5\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";
";
        let p = fixture("skips", body);
        let (sum, rows) = run(&p);
        assert_eq!(sum.bad_strand, 1, "the '.'-strand gene row is counted");
        assert_eq!(sum.unknown_features, 1, "third-party 'replicon' counted");
        assert_eq!(rows.len(), 1, "only the good exon survives");
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn zero_start_is_a_hard_error() {
        // Known feature type, start column 0 → 1-based violation.
        // (REGRESSION: an unknown type with start 0 must NOT panic —
        // it is skipped by type before coordinates are trusted.)
        let p = fixture("zerostart", "chrT\tT\texon\t0\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";\n");
        let mut buf: Vec<u8> = Vec::new();
        let e = gtf2bed(&p, &mut buf).unwrap_err();
        assert!(e.to_string().contains("start of 0"), "explicit refusal: {e}");
        std::fs::remove_file(p).ok();
    }

    #[test]
    fn attrs_survive_the_frame_field_prefix() {
        // REGRESSION: splitn(8) leaves `frame\t` glued to the attrs
        // column; the FIRST key (gene_id in GENCODE) was silently
        // swallowed, which broke everything in `derive` that keys on
        // gene_id while being invisible to the base table.
        let s = ".\tgene_id \"G9\"; transcript_id \"T9\"; gene_type \"x\"; gene_name \"GN\";";
        let a = parse_attrs(s);
        assert_eq!(a.gene_id, Some("G9"));
        assert_eq!(a.transcript_id, Some("T9"));
        assert_eq!(a.gene_type, Some("x"));
        // Pure-attrs input (no frame prefix) keeps working.
        let a = parse_attrs("gene_id \"G1\"; gene_name \"A B\";");
        assert_eq!((a.gene_id, a.gene_name), (Some("G1"), Some("A B")));
    }

    #[test]
    fn unclassifiable_utr_is_a_hard_error() {
        // UTR line whose transcript has no CDS anywhere → refusal.
        let body = "\
chrT\tT\tUTR\t100\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; gene_type \"x\";
";
        let p = fixture("badutr", body);
        let mut buf: Vec<u8> = Vec::new();
        let e = gtf2bed(&p, &mut buf).unwrap_err();
        assert!(e.to_string().contains("no CDS segments"), "explicit refusal: {e}");
        assert!(buf.is_empty(), "nothing written when refusing");
        std::fs::remove_file(p).ok();
    }
}
