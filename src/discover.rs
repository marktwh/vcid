//! # discover — grow a vector library by scanning a sequence at n = 1, 2, 3, …
//!
//! The experiment this module implements: scan one (test) sequence with
//! INCREASING repeat-unit length n, minting deterministic ids for every
//! distinct Vec1 encountered, and stop once nothing has been found for
//! [`DEFAULT_GAP`] successive values of n. It is the cheap, self-contained
//! sibling of the full `paired_vectors` scanner: no pregenerated
//! classifier, no registry, no parallelism — a single linear pass per n.
//!
//! ## Cost reality (measured, see the session's experiment)
//!
//! Every pass costs O(sequence length); a stop rule therefore only saves
//! the CHEAP tail (background tract counts decay as 0.75 · L · 4⁻ⁿ, so
//! high-n passes find almost nothing and are the fastest to classify).
//! The rule's real risk is not cost but COMPLETENESS: a real long-period
//! array (say period 24) sitting behind a long stretch with no period
//! 12–23 tracts is never reached. The report says explicitly which
//! reason stopped the loop, so a `Gap` stop is always visible.
//!
//! ## Contracts (unchanged from the scanner)
//!
//! 1. **Exact matches only** (sentinel/ambiguous bases break tracts),
//! 2. **maximal regions only** (per period),
//! 3. **≥ 2 repeat units** per tract,
//! 4. a region is reported only at its MINIMAL period (no proper
//!    divisor of n is also a period of the whole region), so every
//!    reported word is primitive and every id mints cleanly.
//!
//! ## ids
//!
//! Each tract's period word is classified by `canonical::orbit_key` and
//! given the deterministic id from [`crate::rank::id_of_word`] — two
//! different genomes scanned independently mint the SAME id for the same
//! novel vector, which is the point of building the library this way.
//! Per-period memoisation matters: a genome-scale pass at n = 1 finds
//! millions of tracts but only a handful of distinct vectors.

use std::collections::{BTreeMap, HashMap};
use std::io::{self, Write};

use crate::alphabet::to_acgt;
use crate::canonical::orbit_key;
use crate::fasta::{Chrom, SENTINEL};
use crate::rank::id_of_word;

/// Stop after this many consecutive empty periods (CLI can override).
pub const DEFAULT_GAP: usize = 3;
/// Hard ceiling on n even if the gap rule never fires: the id block
/// arithmetic is u128-scoped (rank::block_len asserts n ≤ 62).
pub const NMAX_LIMIT: usize = 62;

/// One maximal exact tract, reported at its minimal period.
#[derive(Debug, Clone)]
pub struct Tract {
    /// Index into the chrom registry.
    pub chrom: usize,
    /// 0-based inclusive start.
    pub start: usize,
    /// 0-based EXCLUSIVE end (BED convention straight through).
    pub end: usize,
    /// Minimal period = repeat-unit length n.
    pub period: usize,
    /// Deterministic id of the canonical Vec1 (pure function; no registry).
    pub id: u128,
    /// Whole copies: floor(length / period).
    pub copies: usize,
    /// `Vec1[(offset + i) % n]` regenerates the tract on `forward`;
    /// the reverse strand reads the complement back from `end`.
    pub offset: usize,
    /// True when the forward strand spells rotations of the canonical.
    pub forward: bool,
}

/// Per-n line of the scan report.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PeriodReport {
    pub period: usize,
    pub tracts: usize,
    pub bases: usize,
    /// Vectors seen for the first time at this period.
    pub new_vectors: usize,
}

/// Why the increasing-n loop ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StopReason {
    /// `gap` consecutive periods with zero tracts (the requested rule).
    Gap,
    /// Hit the ceiling `nmax` first (gap never filled).
    Nmax,
}

#[derive(Debug)]
pub struct Discovery {
    pub reports: Vec<PeriodReport>,
    /// Retained tract records — EMPTY in streaming mode (genome scale:
    /// ~8e8 tracts ≈ 45 GB; the BED sink consumes them per period
    /// instead). Populated only via `discover()`/keep mode.
    pub tracts: Vec<Tract>,
    /// Deterministic id → (period, canonical Vec1 bytes). Sorted by id.
    /// NOTE: ids embed the length block, so equal ids cannot arise from
    /// two different vectors — this map is the library.
    pub library: BTreeMap<u128, (usize, Vec<u8>)>,
    /// Last period actually scanned.
    pub stopped_at: usize,
    pub stop_reason: StopReason,
}

/// Does region `[a, b)` have period `d`? (used for the minimality filter)
fn region_has_period(seq: &[u8], a: usize, b: usize, d: usize) -> bool {
    (a + d..b).all(|i| seq[i] == seq[i - d])
}

/// Proper divisors of `n`, ascending (candidate smaller periods).
fn proper_divisors(n: usize) -> Vec<usize> {
    (1..n).filter(|d| n % d == 0).collect()
}

/// Locate the canonical placement: return `(offset, forward)` obeying
/// the tract decode contract, anchored at the region start:
/// * forward: `seq[start + i] == key[(offset + i) % n]`
/// * reverse: `seq[start + i] == complement(key[(offset - i) % n])`
///   (legacy Vec2 rule: reverse tracts read the canonical backwards,
///   letter-wise complemented — memory: `comp(Vec1[(off−i)%n])`).
///
/// Exactly one branch succeeds: `key` is the orbit winner of `word`,
/// i.e. either a rotation of `word` (forward) or a rotation of
/// `revcomp(word)` (reverse, which rearranges to the (off−i) form).
fn canonical_placement(key: &[u8], word: &[u8]) -> (usize, bool) {
    let n = key.len();
    for off in 0..n {
        if (0..n).all(|j| word[j] == key[(off + j) % n]) {
            return (off, true);
        }
    }
    for off in 0..n {
        if (0..n).all(|j| word[j] == 3 - key[(off + n - j % n) % n]) {
            return (off, false);
        }
    }
    unreachable!("orbit_key winner must place the word on one of the two strands")
}

/// One linear pass at period `n`: maximal exact regions of minimal
/// period `n` with ≥ 2 units, already carrying deterministic ids.
///
/// Algorithm: position `i` "matches" when `seq[i] == seq[i - n]`
/// (sentinels never match: `ACGTN` breaks every tract). A maximal run
/// of `m ≥ n` matches covering positions `[st .. st + m)` certifies
/// the region `[st, st + m + n)` has period `n`, and maximality of the
/// run makes the region maximal.
pub fn detect_period(chrom: usize, seq: &[u8], n: usize, memo: &mut HashMap<Vec<u8>, (u128, usize, bool)>) -> Vec<Tract> {
    let mut out = Vec::new();
    if seq.len() < 2 * n {
        return out;
    }
    let mut run = 0usize; // consecutive matches ending at i
    for i in n..seq.len() {
        let a = seq[i];
        // SENTINEL equality would match itself — the exact-match
        // contract says ambiguous bases break tracts instead.
        run = if a == seq[i - n] && a != SENTINEL { run + 1 } else { 0 };
        // Close a streak when the NEXT position breaks or the sequence
        // ends: emit the region certified by `run`.
        let ends_here = run >= n && (i + 1 == seq.len() || {
            let nx = seq[i + 1];
            !(nx == seq[i + 1 - n] && nx != SENTINEL)
        });
        if !ends_here {
            continue;
        }
        // A match at position j links j-n with j, so a run covering
        // [p0..p1] certifies the region [p0 - n, p1 + 1) of length
        // run + n (>= 2n): the n extra bases stick out LEFT.
        let start = i - run + 1 - n;
        let end = i + 1; // exclusive
        // Minimal-period filter: a proper divisor period means a
        // shorter-n pass already reported this region.
        if proper_divisors(n).iter().any(|&d| region_has_period(seq, start, end, d)) {
            continue;
        }
        let word = seq[start..start + n].to_vec();
        let (id, offset, forward) = *memo.entry(word).or_insert_with_key(|w| {
            let key = orbit_key(w);
            let id = id_of_word(w).expect("minimal-period word is primitive");
            let (off, fwd) = canonical_placement(&key, w);
            (id, off, fwd)
        });
        out.push(Tract {
            chrom,
            start,
            end,
            period: n,
            id,
            copies: (end - start) / n,
            offset,
            forward,
        });
    }
    out
}

/// The increasing-n scan with the stop rule, tracts RETAINED (test /
/// small-sequence mode: everything fits in memory and `disc.tracts`
/// is the full record).
pub fn discover(chroms: &[Chrom], gap: usize, nmax: usize) -> Discovery {
    discover_impl(chroms, gap, nmax, true, None, &mut |_| {})
}

/// Genome-scale variant: each tract row is streamed to `bed` the
/// moment it is found and NOT retained (a human-genome run mints
/// ~10⁹ tracts ≈ tens of GB if kept). The BED header line is the
/// caller's job (write `bed_header` first). `progress` receives each
/// completed PeriodReport, so a long run prints live.
pub fn discover_streaming(chroms: &[Chrom], gap: usize, nmax: usize, bed: &mut dyn std::io::Write, progress: &mut dyn FnMut(&PeriodReport)) -> Discovery {
    discover_impl(chroms, gap, nmax, false, Some(bed), progress)
}

/// BED column header shared by both writing modes.
pub const BED_HEADER: &str = "#chrom\tstart\tend\tid\tscore\tstrand\tperiod\tcopies\toffset";

/// Output sink for BED rows: plain file or gzip (chosen by a `.gz`
/// suffix on the path). Streams through the compressor child — for a
/// 26 GB genome BED that is the difference between keeping a second
/// 26 GB around and not (gzip takes ~6x less space on this format).
///
/// `finish()` is mandatory: it flushes the buffer, closes the
/// compressor's stdin, and propagates the child's exit status, so a
/// compressor killed mid-run (disk full) is an error, not a truncated
/// file reported as success.
pub enum BedSink {
    Plain(std::io::BufWriter<std::fs::File>),
    Gz(std::io::BufWriter<crate::gzio::GzWriter>),
}

impl BedSink {
    pub fn create(path: &str) -> io::Result<Self> {
        if path.ends_with(".gz") {
            Ok(BedSink::Gz(std::io::BufWriter::with_capacity(
                1 << 20,
                crate::gzio::GzWriter::create(std::path::Path::new(path))?,
            )))
        } else {
            Ok(BedSink::Plain(std::io::BufWriter::with_capacity(
                1 << 20,
                std::fs::File::create(path)?,
            )))
        }
    }

    pub fn finish(self) -> io::Result<()> {
        match self {
            BedSink::Plain(mut w) => w.flush(),
            BedSink::Gz(w) => w.into_inner()?.finish().map(|_| ()),
        }
    }
}

impl io::Write for BedSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            BedSink::Plain(w) => w.write(buf),
            BedSink::Gz(w) => w.write(buf),
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        match self {
            BedSink::Plain(w) => w.flush(),
            BedSink::Gz(w) => w.flush(),
        }
    }
}

/// One tract as a data row (no newline) — single source of truth for
/// both the retained and streaming writers.
fn bed_row<W: std::io::Write + ?Sized>(w: &mut W, chroms: &[Chrom], t: &Tract) -> std::io::Result<()> {
    writeln!(
        w,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        chroms[t.chrom].name,
        t.start,
        t.end,
        t.id,
        t.copies.min(1000),
        if t.forward { '+' } else { '-' },
        t.period,
        t.copies,
        t.offset,
    )
}

fn discover_impl(chroms: &[Chrom], gap: usize, nmax: usize, keep: bool, mut sink: Option<&mut dyn std::io::Write>, progress: &mut dyn FnMut(&PeriodReport)) -> Discovery {
    assert!(gap >= 1, "gap must count at least one empty period");
    assert!((1..=NMAX_LIMIT).contains(&nmax), "nmax must be in 1..={NMAX_LIMIT} (u128 id block scope)");
    let mut disc = Discovery {
        reports: Vec::new(),
        tracts: Vec::new(),
        library: BTreeMap::new(),
        stopped_at: 0,
        stop_reason: StopReason::Nmax,
    };
    let mut empty_streak = 0usize;
    for n in 1..=nmax {
        let mut memo: HashMap<Vec<u8>, (u128, usize, bool)> = HashMap::new();
        let mut new_here = 0usize;
        let mut report = PeriodReport { period: n, tracts: 0, bases: 0, new_vectors: 0 };
        for (ci, c) in chroms.iter().enumerate() {
            for t in detect_period(ci, &c.seq, n, &mut memo) {
                report.tracts += 1;
                report.bases += t.end - t.start;
                if !disc.library.contains_key(&t.id) {
                    let key = orbit_key(&chroms[t.chrom].seq[t.start..t.start + t.period]);
                    disc.library.insert(t.id, (n, key));
                    new_here += 1;
                }
                if let Some(w) = sink.as_mut() {
                    bed_row(w, chroms, &t).expect("write tract row");
                }
                if keep {
                    disc.tracts.push(t);
                }
            }
        }
        report.new_vectors = new_here;
        if report.tracts == 0 {
            empty_streak += 1;
        } else {
            empty_streak = 0;
        }
        progress(&report);
        disc.reports.push(report);
        disc.stopped_at = n;
        if empty_streak >= gap {
            disc.stop_reason = StopReason::Gap;
            break;
        }
    }
    disc
}

// ------------------------------------------------------------------ writers

/// Tract table: **BED6 column order kept intact** (`chrom start end
/// name score strand`) so bedtools/UCSC readers see a standard BED —
/// followed by three BED+ extension columns (the bedtools
/// extra-column convention) carrying the remaining fields as plain
/// integers instead of the old string-packed `TRCT;id=..;p=..` name.
///
/// Column meanings (tab-separated, one header line prefixed `#`,
/// ignored by bedtools and by polars `comment = "#"`):
/// * `name` = the deterministic id itself (decimal; `word_of_id`
///   decodes the Vec1 by pure unranking — no lookup needed),
/// * `score` = display copies capped at 1000 (browser colour band);
/// * `copies` = the TRUE whole-copy count (score is lossy above 1000),
/// * `period` = repeat-unit length n (technically derivable from the
///   id's length block, spelled out here so a dataframe needs no
///   block-ladder logic),
/// * `offset` = decode anchor: forward `Vec1[(off+i)%n]`, reverse
///   `comp(Vec1[(off−i)%n])`, both anchored at `start`.
///
/// This is the "dataframe shape": one typed scalar per column, no
/// per-row decoration (394 MB → ~half on the 30 Mb demo; polars
/// dictionary-encodes the repeated `chrom` on load).
pub fn write_bed(disc: &Discovery, chroms: &[Chrom], path: &str) -> std::io::Result<()> {
    use std::io::Write;
    let mut w = BedSink::create(path)?;
    writeln!(w, "{BED_HEADER}")?;
    for t in &disc.tracts {
        bed_row(&mut w, chroms, t)?;
    }
    w.finish()
}

/// Library CSV sorted by id: `id,n,Vec1`.
pub fn write_library_csv(disc: &Discovery, path: &str) -> std::io::Result<()> {
    use std::io::Write;
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    writeln!(w, "id,n,Vec1")?;
    for (id, (n, key)) in &disc.library {
        writeln!(w, "{id},{n},{}", to_acgt(key))?;
    }
    w.flush()
}

// -------------------------------------------------------------------- tests

#[cfg(test)]
mod tests {
    use super::*;
    use crate::canonical::revcomp; // tests only: the lib code itself never needs it

    struct Lcg(u64);
    impl Lcg {
        fn nxt(&mut self) -> u64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            self.0
        }
        fn base(&mut self) -> u8 {
            // High bits: low bits of an LCG mod 4 have period 4.
            ((self.nxt() >> 40) & 3) as u8
        }
    }

    fn random_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut r = Lcg(seed);
        (0..len).map(|_| r.base()).collect()
    }

    /// Independent oracle: start-anchored maximal regions instead of
    /// the sliding match-run. Same contract: exact, maximal, ≥ 2n,
    /// minimal period. Written from the definition, not from `detect_period`.
    fn naive_tracts(seq: &[u8], n: usize) -> Vec<(usize, usize)> {
        let mut found = Vec::new();
        if seq.len() < 2 * n {
            return found;
        }
        for a in 0..=seq.len().saturating_sub(2 * n) {
            // region must not extend left with period n (a + n < len
            // is guaranteed here, so the left probe is in bounds)
            let left_ok = a == 0 || seq[a - 1] != seq[a - 1 + n] || seq[a - 1] == SENTINEL;
            if !left_ok {
                continue;
            }
            let mut e = a + n;
            while e < seq.len() && seq[e] == seq[e - n] && seq[e] != SENTINEL {
                e += 1;
            }
            if e - a >= 2 * n && !proper_divisors(n).iter().any(|&d| region_has_period(seq, a, e, d)) {
                found.push((a, e));
            }
        }
        found
    }

    #[test]
    fn detector_matches_naive_oracle() {
        for seed in [11u64, 202, 3003] {
            let seq = random_seq(900, seed);
            for n in 1..=6 {
                let mut memo = HashMap::new();
                let fast: Vec<(usize, usize)> =
                    detect_period(0, &seq, n, &mut memo).into_iter().map(|t| (t.start, t.end)).collect();
                assert_eq!(fast, naive_tracts(&seq, n), "detector vs naive at n={n} seed={seed}");
            }
        }
    }

    fn one_chrom_disc(seq: Vec<u8>, gap: usize, nmax: usize) -> (Discovery, Vec<Chrom>) {
        let chroms = vec![Chrom { name: "test".into(), seq }];
        (discover(&chroms, gap, nmax), chroms)
    }

    #[test]
    fn planted_tracks_mint_deterministic_ids() {
        // Random background + planted period-5, period-9 and period-12
        // arrays; the p=9 one is planted as revcomp(rotations) so the
        // reverse-strand placement path is exercised too.
        let mut seq = random_seq(40_000, 4242);
        let w5: Vec<u8> = "AGCTA".bytes().map(|b| match b { b'A' => 0, b'C' => 1, b'G' => 2, _ => 3 }).collect();
        let w9 = "CAGTTCGGA".bytes().map(|b| match b { b'A' => 0, b'C' => 1, b'G' => 2, _ => 3 }).collect::<Vec<u8>>();
        let w12 = "TTGCTGGATCGA".bytes().map(|b| match b { b'A' => 0, b'C' => 1, b'G' => 2, _ => 3 }).collect::<Vec<u8>>();
        // (deliberately primitive: TTGCTG×2 would be absorbed into
        // period 3 by the minimality filter — see the non-minimal test.)
        // NOTE on strands: `forward` says which strand spells the
        // CANONICAL vector. orbit_key(CAGTTCGGA) wins on the
        // complement side (TCCGAACTG rotates smaller), so an array of
        // revcomp(w9) is the FORWARD canonical spelling, while the
        // canonicals of AGCTA and TTGCTGGATCGA live on their own side.

        let p5 = 5_000;
        for k in 0..30 {
            for j in 0..5 {
                seq[p5 + k * 5 + j] = w5[j];
            }
        }
        let p9 = 15_000;
        let rc9 = revcomp(&w9);
        for k in 0..20 {
            for j in 0..9 {
                seq[p9 + k * 9 + j] = rc9[j];
            }
        }
        let p12 = 30_000;
        for k in 0..15 {
            for j in 0..12 {
                seq[p12 + k * 12 + j] = w12[j];
            }
        }
        // A fourth array of w9 ITSELF (non-canonical side) exercises
        // the reverse placement branch.
        let p9b = 35_000;
        for k in 0..18 {
            for j in 0..9 {
                seq[p9b + k * 9 + j] = w9[j];
            }
        }

        let (disc, chroms) = one_chrom_disc(seq.clone(), 6, 20);
        // Each planted array must appear exactly, with the pure-function id.
        // (pos, planted word, copies); the expected `forward` flag is
        // DERIVED, not hand-asserted: forward iff the orbit winner is
        // a rotation of the planted word itself (else of its
        // complement). The decode loop re-checks placement base-wise.
        // `word` here is what the GENOME spells at that spot (p9 plants
        // the complement!) — ids are orbit-invariant, strand flags are not.
        for (pos, word, copies) in [(p5, &w5, 30), (p9, &rc9, 20), (p12, &w12, 15), (p9b, &w9, 18)] {
            let want_id = id_of_word(word).expect("planted words are primitive");
            let hits: Vec<&Tract> = disc.tracts.iter().filter(|t| t.id == want_id && t.start == pos).collect();
            assert_eq!(hits.len(), 1, "planted word at {pos} found once");
            let t = hits[0];
            assert_eq!(t.copies, copies, "copies at {pos}");
            assert_eq!(t.period, word.len());
            let k = orbit_key(word);
            let canon_on_word_side = (0..word.len()).any(|r| (0..word.len()).all(|i| word[(r + i) % word.len()] == k[i]));
            assert_eq!(t.forward, canon_on_word_side, "strand at {pos}");
            assert_eq!((t.end - t.start) / t.period, copies);
            // Decode contract (start-anchored): forward reads
            // Vec1[(off+i)%n]; reverse reads comp(Vec1[(off−i)%n])
            // (legacy backwards convention).
            for i in 0..(t.end - t.start) {
                let key = &disc.library[&t.id].1;
                let want = if t.forward {
                    key[(t.offset + i) % t.period]
                } else {
                    3 - key[(t.offset + t.period - i % t.period) % t.period]
                };
                assert_eq!(chroms[0].seq[t.start + i], want, "decode at {pos} offset {i}");
            }
        }
    }

    #[test]
    fn encounter_forms_agree_independently() {
        // A second "genome": the SAME vector encountered as a different
        // rotation and on the other strand must mint the same library id.
        let w: Vec<u8> = "AGCTGCA".bytes().map(|b| match b { b'A' => 0, b'C' => 1, b'G' => 2, _ => 3 }).collect();
        let base = random_seq(500, 77);
        let mk = |arr: &[u8]| {
            let mut s = base.clone();
            for k in 0..10 {
                for j in 0..w.len() {
                    s[200 + k * w.len() + j] = arr[j];
                }
            }
            s
        };
        let rot: Vec<u8> = w[2..].iter().chain(&w[..2]).copied().collect();
        let rcw = revcomp(&w);
        let forms = vec![w.clone(), rot.clone(), rcw.clone(), revcomp(&rot)];
        let ids: Vec<u128> = forms
            .iter()
            .map(|f| {
                let (disc, _) = one_chrom_disc(mk(f), 3, 10);
                let mut seen: Vec<u128> = disc.tracts.iter().filter(|t| t.period == 7).map(|t| t.id).collect();
                seen.sort_unstable();
                seen.dedup();
                assert_eq!(seen.len(), 1, "one distinct 7-mer vector");
                seen[0]
            })
            .collect();
        assert!(ids.windows(2).all(|x| x[0] == x[1]), "all encounter forms mint the same id: {ids:?}");
    }

    #[test]
    fn stop_rule_halts_on_random_and_reports_reason() {
        // 100 kb random: expected tracts 0.75·L·4⁻ⁿ → empties begin by
        // n ≈ 8–10; the scan must halt well before the ceiling.
        let (disc, _) = one_chrom_disc(random_seq(100_000, 9), 3, 62);
        assert_eq!(disc.stop_reason, StopReason::Gap);
        assert!(disc.stopped_at <= 20, "stopped at {}, expected ≤ 20", disc.stopped_at);
        // Low periods are never empty in random sequence.
        for r in &disc.reports[..6] {
            assert!(r.tracts > 0, "period {} unexpectedly empty", r.period);
        }
        // The last `gap` reports are the empties that fired the rule.
        let tail = &disc.reports[disc.reports.len() - 3..];
        assert!(tail.iter().all(|r| r.tracts == 0));
    }

    #[test]
    fn gap_size_trades_completeness_for_cost() {
        // The documented caveat, as a test: a perfect period-17 array
        // separated from the short-period mass by a long random stretch.
        // gap=3 must MISS it; gap=8 must find it.
        let mut seq = random_seq(60_000, 5150);
        let w17: Vec<u8> = "ACGTTGACCGATTCAGT".bytes().map(|b| match b { b'A' => 0, b'C' => 1, b'G' => 2, _ => 3 }).collect();
        let pos = 50_000;
        for k in 0..12 {
            for j in 0..17 {
                seq[pos + k * 17 + j] = w17[j];
            }
        }
        let want = id_of_word(&w17).unwrap();

        // gap=3 on a 60 kb background: empties begin by n ≈ 8–10, so
        // the rule fires long before period 17 (deterministic per seed;
        // nmax 16 would also cap it, but we assert the RULE fires).
        let (tight, _) = one_chrom_disc(seq.clone(), 3, 30);
        assert_eq!(tight.stop_reason, StopReason::Gap);
        assert!(tight.stopped_at < 17, "gap=3 stops at {}, before period 17", tight.stopped_at);
        assert!(!tight.tracts.iter().any(|t| t.id == want), "gap=3 misses the array");

        // A generous gap (20) provably cannot fire before n = 17 as
        // long as no empty streak starts at n ≤ 6 (expected tract
        // counts there are ≥ 11 for this length — never empty).
        let (wide, _) = one_chrom_disc(seq, 20, 30);
        assert!(wide.tracts.iter().any(|t| t.id == want && t.copies == 12), "gap=20 reaches it");
    }

    #[test]
    fn bed_rows_are_typed_scalars_round_trip() {
        // 2 500-base homopolymer (score caps at 1000, copies column
        // must not) plus ordinary random tracts, written and re-parsed.
        let mut seq = random_seq(5000, 31337);
        for i in 1000..3500 {
            seq[i] = 0;
        }
        let (disc, chroms) = one_chrom_disc(seq, 3, 10);
        let path = std::env::temp_dir().join("vcid_bed_roundtrip.bed");
        write_bed(&disc, &chroms, path.to_str().unwrap()).unwrap();
        let txt = std::fs::read_to_string(&path).unwrap();
        let mut lines = txt.lines();
        assert_eq!(lines.next().unwrap(), "#chrom\tstart\tend\tid\tscore\tstrand\tperiod\tcopies\toffset");
        let mut saw_capped = false;
        for (t, line) in disc.tracts.iter().zip(lines) {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(f.len(), 9, "typed scalar per column");
            assert_eq!(f[0], chroms[t.chrom].name);
            assert_eq!(f[1].parse::<usize>().unwrap(), t.start);
            assert_eq!(f[2].parse::<usize>().unwrap(), t.end);
            assert_eq!(f[3].parse::<u128>().unwrap(), t.id);
            assert_eq!(f[4].parse::<usize>().unwrap(), t.copies.min(1000));
            assert_eq!(f[5].chars().next().unwrap() == '+', t.forward);
            assert_eq!(f[6].parse::<usize>().unwrap(), t.period);
            assert_eq!(f[7].parse::<usize>().unwrap(), t.copies);
            assert_eq!(f[8].parse::<usize>().unwrap(), t.offset);
            // No decoration survives anywhere in a data row.
            assert!(!line.contains(';') && !line.contains("TRCT"));
            if t.copies > 1000 {
                saw_capped = true;
                assert_eq!(f[4].parse::<usize>().unwrap(), 1000, "display score capped");
                assert_eq!(f[7].parse::<usize>().unwrap(), t.copies, "true copies uncapped");
            }
        }
        assert!(saw_capped, "homopolymer > 1000 copies exercised");
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn streaming_mode_is_identical_to_retained_output() {
        // Same scan, two modes: the streamed rows must be byte-identical
        // to what the retained writer produces, reports/library equal,
        // and the streaming Discovery must hold NO tracts in memory.
        let seq = random_seq(20_000, 424242);
        let chroms = vec![Chrom { name: "test".into(), seq }];
        let kept = discover(&chroms, 4, 12);
        let mut buf: Vec<u8> = Vec::new();
        {
            use std::io::Write;
            // Streaming mode leaves the header to the caller (same
            // contract the CLI follows) — write it for a fair compare.
            writeln!(buf, "{BED_HEADER}").unwrap();
        }
        let streamed = discover_streaming(&chroms, 4, 12, &mut buf, &mut |_| {});
        assert!(streamed.tracts.is_empty(), "streaming retains nothing");
        assert_eq!(streamed.reports, kept.reports);
        assert_eq!(streamed.library, kept.library);
        assert_eq!(streamed.stop_reason, kept.stop_reason);
        // Byte identity with the file writer.
        let path = std::env::temp_dir().join("vcid_stream_equiv.bed");
        write_bed(&kept, &chroms, path.to_str().unwrap()).unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), buf);
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn bed_sink_gz_and_plain_are_byte_identical() {
        // The gz output must decompress to EXACTLY the plain bytes —
        // this is the contract that lets the uncompressed originals be
        // deleted after a gz pipeline run.
        let seq = random_seq(20_000, 999_001);
        let chroms = vec![Chrom { name: "test".into(), seq }];
        let disc = discover(&chroms, 4, 10);
        let dir = std::env::temp_dir();
        let plain = dir.join("vcid_sink_plain.bed").to_str().unwrap().to_string();
        let gzp = dir.join("vcid_sink.bed.gz").to_str().unwrap().to_string();
        write_bed(&disc, &chroms, &plain).unwrap();
        write_bed(&disc, &chroms, &gzp).unwrap();
        let back = dir.join("vcid_sink_back.bed");
        crate::gzio::decompress_to_file(std::path::Path::new(&gzp), &back).unwrap();
        assert_eq!(
            std::fs::read(&plain).unwrap(),
            std::fs::read(&back).unwrap(),
            "gz BED must round-trip to the plain bytes"
        );
        std::fs::remove_file(plain).ok();
        std::fs::remove_file(gzp).ok();
        std::fs::remove_file(back).ok();
    }

    #[test]
    fn nonminimal_regions_reported_only_at_minimal_period() {
        // (AGCT)×10 is a period-4 array: n=4 reports it; n=8 must not
        // (period 4 is a proper divisor period of the whole region).
        let mut seq = random_seq(2000, 606);
        let unit = [0u8, 2, 1, 3]; // AGCT
        for k in 0..10 {
            for j in 0..4 {
                seq[1000 + k * 4 + j] = unit[j];
            }
        }
        let mut memo = HashMap::new();
        let t4 = detect_period(0, &seq, 4, &mut memo);
        assert!(t4.iter().any(|t| t.start == 1000 && t.copies == 10));
        let t8 = detect_period(0, &seq, 8, &mut memo);
        assert!(!t8.iter().any(|t| t.start == 1000), "non-minimal period-8 view suppressed");
    }
}
