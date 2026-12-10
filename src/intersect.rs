//! # intersect — tract stream × feature tables (`--intersect`)
//!
//! One streaming pass over a tract BED (the `--discover` output, up to
//! ~746 M rows, period-major order) against resident feature tables
//! (the `--gtf2bed` base table and optional `--derive` table, ~5 M
//! rows total — a few hundred MB indexed). Constant memory in the
//! tract count; the index is built once and every tract line probes it
//! with a binary search plus a bounded backward walk.
//!
//! ## Relation algebra (half-open, three DISJOINT strata)
//! Interaction requires `t.start < f.end && f.start < t.end` (strict —
//! touching edges do NOT interact). Then exactly one of:
//! * `Contained` — `f.start ≤ t.start && t.end ≤ f.end`
//! * `Contains`  — `t.start ≤ f.start && f.end ≤ t.end` (only 3-bp
//!   codon-scale features can ever be inside a tract; the "expansion
//!   swallowed the codon" class)
//! * `Partial`   — intersects, neither contains the other
//! The strata partition the overlap set: consumers may concatenate any
//! combination with no dedup ("containment + boundary-straddlers" is
//! just two files side by side). Every output row carries `relation`.
//!
//! ## Strand / rna_frame
//! Tract strand is `+`/`−` (the scanner never emits anything else).
//! Feature strand additionally allows `.` (unstranded derived classes:
//! intergenic, telo_cap). A `.`-feature matches a tract on EITHER
//! strand, and its frame is `na` — copying `same`/`opp` onto an object
//! with no strand would fabricate biology. Otherwise
//! `rna_frame = same` iff strands are equal, else `opp` — the DNA
//! (paired circular vector) vs RNA (single circular vector) signal.
//!
//! ## Modes (composable; none selected = `--cube`)
//! * `--cube`     `{P}_cube.csv.gz` — DISTINCT tracts per
//!   (period, feature, biotype, relation, rna_frame[, chrom]). A tract
//!   matching four transcripts of one gene contributes ONCE to that
//!   cell. BTreeMap-backed ⇒ dump order is key order ⇒ deterministic.
//! * `--annotate` `{P}_annotate.bed.gz` — input lines verbatim, in
//!   input order, plus six columns: two hex bitmasks over the 19
//!   feature classes (any-relation / containment-relation), match
//!   count, same/opp frame flags for frame-bearing matches, and one
//!   exemplar (first `gene`-class parent, else first match, else `.`).
//!   Ignores pair-level filters by design (it documents everything);
//!   joinable to the tract BED line-for-line.
//! * `--pairs`    `{P}_pairs.bed.gz` — one row per matched
//!   (tract, feature) after filters. Region-scoped is the normal use;
//!   genome-wide is opt-in and huge.
//!
//! Filters (`--period`, `--feature`, `--biotype`, `--relation`,
//! `--rna-frame`) apply to cube and pairs; tract-side screens (`--tract-period,
//! `--tract-id`, `--tract-rna-id`, `--tract-min-k`, `--tract-max-k`,
//! `--tract-min-len`, `--tract-max-len`, `--tract-region`) apply to every mode;
//! region pre-screen tract lines.
//!
//! Determinism: no HashMap reaches an output path (the index is
//! query-only; the cube is a BTreeMap; streams preserve input order).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::{self, BufRead, Write};

use crate::discover::BedSink;
use crate::gtf::{self, Feature};

/// Header of the pairs output: the tract BED's nine columns verbatim,
/// then the feature identity and the derived relation/frame.
pub const PAIRS_HEADER: &str = "#chrom\tstart\tend\tid\tscore\tstrand\tperiod\tcopies\toffset\tfid\tfeature\tbiotype\tf_strand\trelation\trna_frame";

/// Header of the cube CSV. The count column is DISTINCT tracts per
/// cell — see module docs (pair multiplicity lives in `--pairs`).
pub const CUBE_HEADER: &str = "period,feature,biotype,relation,rna_frame,n_tracts";
pub const CUBE_HEADER_CHROM: &str = "period,feature,biotype,relation,rna_frame,chrom,n_tracts";

/// The appended columns of annotate mode (following the tract header).
pub const ANNOTATE_EXTRA_HEADER: &str =
    "match_any_mask\tmatch_in_mask\tmatch_count\ttx_same\ttx_opp\texemplar";

/// The three disjoint relation strata (see module docs).
#[derive(Clone, Copy, PartialEq, Eq, Debug, PartialOrd, Ord)]
#[repr(u8)]
pub enum Relation {
    Contained = 0,
    Partial = 1,
    Contains = 2,
}

impl Relation {
    pub fn as_str(self) -> &'static str {
        match self {
            Relation::Contained => "contained",
            Relation::Partial => "partial",
            Relation::Contains => "contains",
        }
    }
    pub fn parse(s: &str) -> Option<Relation> {
        Some(match s {
            "contained" => Relation::Contained,
            "partial" => Relation::Partial,
            "contains" => Relation::Contains,
            _ => return None,
        })
    }
}

/// xor(tract_strand, feature_strand), with `na` for strand-less (`.`)
/// features — fabricating `same`/`opp` there is forbidden.
#[derive(Clone, Copy, PartialEq, Eq, Debug, PartialOrd, Ord)]
#[repr(u8)]
pub enum Frame {
    Same = 0,
    Opp = 1,
    Na = 2,
}

impl Frame {
    pub fn as_str(self) -> &'static str {
        match self {
            Frame::Same => "same",
            Frame::Opp => "opp",
            Frame::Na => "na",
        }
    }
    pub fn parse(s: &str) -> Option<Frame> {
        Some(match s {
            "same" => Frame::Same,
            "opp" => Frame::Opp,
            "na" => Frame::Na,
            _ => return None,
        })
    }
}

/// Relation of one tract to one feature under the half-open algebra;
/// `None` = disjoint (touching edges included: `[0,5)` vs `[5,9)` do
/// NOT interact).
pub fn relation(ts: u64, te: u64, fs: u64, fe: u64) -> Option<Relation> {
    if !(ts < fe && fs < te) {
        return None;
    }
    if fs <= ts && te <= fe {
        Some(Relation::Contained)
    } else if ts <= fs && fe <= te {
        Some(Relation::Contains)
    } else {
        Some(Relation::Partial)
    }
}

/// Frame of a tract/feature strand pair. `tstrand` is `+`/`-`;
/// `fstrand` also accepts `.` (→ [`Frame::Na`]).
pub fn frame_of(tstrand: u8, fstrand: u8) -> Frame {
    if fstrand == b'.' {
        Frame::Na
    } else if tstrand == fstrand {
        Frame::Same
    } else {
        Frame::Opp
    }
}

/// u32 interner (biotypes + tract chrom ids at stream time; the base
/// table's u16 interner is gtf-internal storage, this is runtime).
struct Interner32 {
    ids: HashMap<Box<str>, u32>,
    names: Vec<Box<str>>,
}

impl Interner32 {
    fn new() -> Self {
        Self { ids: HashMap::new(), names: Vec::new() }
    }
    fn intern(&mut self, s: &str) -> u32 {
        if let Some(&i) = self.ids.get(s) {
            return i;
        }
        let i = self.names.len() as u32;
        self.ids.insert(s.into(), i);
        self.names.push(s.into());
        i
    }
    fn name(&self, i: u32) -> &str {
        &self.names[i as usize]
    }
}

/// One indexed feature row (24 bytes; coordinates u32 — every
/// eukaryotic chromosome fits, enforced at load).
#[derive(Clone, Copy)]
struct Entry {
    start: u32,
    end: u32,
    /// `b'+'`, `b'-'` or `b'.'`.
    strand: u8,
    /// [`Feature`] discriminant.
    kind: u8,
    /// Interned biotype id.
    bio: u32,
    fid: u64,
    /// Interned exemplar id.
    ex: u32,
}

/// Per-chromosome index: entries sorted by (start, end) plus the
/// prefix-max-end array that makes the backward walk terminate early:
/// every entry left of position i has start ≤ start(i), so once
/// `pme[i] ≤ t.start` no further left entry can reach the tract.
struct ChromIndex {
    ent: Vec<Entry>,
    pme: Vec<u32>,
}

/// The resident feature index over ALL loaded tables. Query-only:
/// nothing here is ever iterated into an output.
pub struct Index {
    chroms: HashMap<Box<str>, ChromIndex>,
    bios: Interner32,
    exemplars: Interner32,
    rows: u64,
}

/// A probe hit: which feature, which relation.
pub struct Hit {
    pub fid: u64,
    pub kind: Feature,
    pub biotype: String,
    pub strand: u8,
    pub relation: Relation,
    pub exemplar: String,
}

impl Index {
    /// Load one or more feature BED tables (`.gz` transparent). Rows
    /// must carry the 10-column `BED_FEATURES_HEADER` schema; an
    /// unknown `feature` value is a hard error (a truncated or edited
    /// table must not half-index).
    pub fn load(paths: &[String]) -> io::Result<Index> {
        let mut idx = Index {
            chroms: HashMap::new(),
            bios: Interner32::new(),
            exemplars: Interner32::new(),
            rows: 0,
        };
        // Collect per chrom first, sort once per chrom at the end
        // (tables arrive feature-major, not coordinate-major).
        let mut raw: HashMap<String, Vec<Entry>> = HashMap::new();
        for path in paths {
            let (mut reader, mut child) = gtf::open_text(path)?;
            let mut line = String::new();
            let mut n = 0u64;
            loop {
                line.clear();
                if reader.read_line(&mut line)? == 0 {
                    break;
                }
                n += 1;
                if line.starts_with('#') {
                    continue;
                }
                let c: Vec<&str> = line.split('\t').collect();
                if c.len() < 10 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("{path}:{n}: expected 10 feature-BED columns, got {}", c.len()),
                    ));
                }
                let fid: u64 = c[3].parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("{path}:{n}: bad fid"))
                })?;
                let strand = *c[5].as_bytes().first().ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("{path}:{n}: empty strand"))
                })?;
                if strand != b'+' && strand != b'-' && strand != b'.' {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("{path}:{n}: strand {strand:?} not one of + - ."),
                    ));
                }
                let kind = Feature::from_name(c[6]).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("{path}:{n}: unknown feature class {:?}", c[6]),
                    )
                })?;
                let start: u32 = c[1].parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("{path}:{n}: bad start"))
                })?;
                let end: u32 = c[2].parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("{path}:{n}: bad end"))
                })?;
                if start >= end {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("{path}:{n}: start ≥ end"),
                    ));
                }
                let bio = idx.bios.intern(c[7]);
                // Column 9 is the exemplar (column 8 is n_parents —
                // REGRESSION caught by tests: reading 8 indexed the
                // multiplicity as the name).
                let ex = idx.exemplars.intern(c[9].trim_end());
                raw.entry(c[0].to_string()).or_default().push(Entry { start, end, strand, kind: kind as u8, bio, fid, ex });
            }
            if let Some(ch) = child.as_mut() {
                crate::gzio::reap(ch, &format!("{path} decompressor"))?;
            }
        }
        for (chrom, mut ent) in raw {
            ent.sort_unstable_by(|a, b| (a.start, a.end).cmp(&(b.start, b.end)));
            let mut pme = Vec::with_capacity(ent.len());
            let mut m = 0u32;
            for e in &ent {
                if e.end > m {
                    m = e.end;
                }
                pme.push(m);
            }
            idx.rows += ent.len() as u64;
            idx.chroms.insert(chrom.into(), ChromIndex { ent, pme });
        }
        Ok(idx)
    }

    pub fn rows(&self) -> u64 {
        self.rows
    }

    /// Every feature interacting with tract `[ts,te)`, as
    /// (index position, relation) in index order (deterministic).
    fn hits(&self, chrom: &str, ts: u64, te: u64) -> Vec<(usize, Relation)> {
        let Some(ci) = self.chroms.get(chrom) else { return Vec::new() };
        if ci.ent.is_empty() {
            return Vec::new();
        }
        // First entry with start >= te: nothing at or right of it can
        // have start < te.
        let ts32 = ts.min(u32::MAX as u64) as u32;
        let te32 = te.min(u32::MAX as u64) as u32;
        let mut hi = ci.ent.partition_point(|e| e.start < te32);
        let mut out = Vec::new();
        while hi > 0 {
            hi -= 1;
            if ci.pme[hi] <= ts32 {
                break; // nothing further left reaches ts
            }
            let e = &ci.ent[hi];
            if e.end > ts32 {
                if let Some(rel) = relation(ts, te, e.start as u64, e.end as u64) {
                    out.push((hi, rel));
                }
            }
        }
        out.sort_unstable_by_key(|(i, _)| (*i, ci.ent[*i].fid));
        out
    }

    /// Materialise one hit (string copies happen only for rows that
    /// are actually written; the stream loop keeps `(usize, Relation)`).
    fn hit_ref(&self, chrom: &str, i: usize, rel: Relation) -> Hit {
        let ci = &self.chroms[chrom];
        let e = ci.ent[i];
        Hit {
            fid: e.fid,
            kind: Feature::all()[e.kind as usize],
            biotype: self.bios.name(e.bio).to_string(),
            strand: e.strand,
            relation: rel,
            exemplar: self.exemplars.name(e.ex).to_string(),
        }
    }
}

/// Everything a run needs after CLI parsing. String-level filter
/// values are resolved against the index at run start.
pub struct Options {
    pub tracts: String,
    pub features: Vec<String>,
    pub out_prefix: String,
    pub cube: bool,
    pub annotate: bool,
    pub pairs: bool,
    pub by_chrom: bool,
    pub periods: BTreeSet<u8>,
    pub feature_names: Vec<String>,
    pub biotype_names: Vec<String>,
    pub relation: Option<Relation>,
    pub frame: Option<Frame>,
    pub region: Option<(String, u64, u64)>,
    /// Class-id pre-screen (empty = keep every class). Tokens are
    /// resolved to ids on the CLI via `resolve_class_id`, so word
    /// aliases (CTG, GCT, TGC alias CAG) arrive already unified.
    pub ids: BTreeSet<u128>,
    /// Strand-aware class pre-screen (empty = no constraint): pairs
    /// (class id, tract strand). `--tract-rna-id` words resolve via
    /// `resolve_rna_id` — forward-spelled encounter forms become
    /// (id, b'+'), reverse-complement forms (id, b'-'), and a
    /// self-reverse-complement class inserts BOTH strands.
    pub rna_ids: BTreeSet<(u128, u8)>,
    /// Repeat-unit-count range on the tract `copies` column: keeps
    /// tracts with `min <= copies <= max` (closed interval; either
    /// bound independently optional; None = unbounded on that side).
    /// This is the n in (CAG)n — the dimensionless unit count, NOT
    /// the base-pair span (copies x period) and NOT the score column
    /// (which the writer truncates at 1000).
    pub k_min: Option<u64>,
    pub k_max: Option<u64>,
    /// Feature-strand pre-filter (pair level, like `--relation`):
    /// keep pairs whose FEATURE strand is in this set (`b'+'`,
    /// `b'-'`, `b'.'`). Orthogonal to `--rna-frame`, which constrains
    /// the strand RELATION rather than either strand alone.
    pub feat_strands: BTreeSet<u8>,
    /// Base-pair span range on `end - start` (tract level): closed
    /// interval, bounds independent. NOT derivable from k x period —
    /// tracts may carry partial units at either edge, so span lies in
    /// [copies x period, copies x period + 2 (period - 1)].
    pub len_min: Option<u64>,
    pub len_max: Option<u64>,
}

/// Resolved filters (ids after interning).
struct Resolved {
    periods: BTreeSet<u8>,
    kinds: BTreeSet<u8>,
    bios: BTreeSet<u32>,
    relation: Option<Relation>,
    frame: Option<Frame>,
    region: Option<(String, u64, u64)>,
    ids: BTreeSet<u128>,
    rna_ids: BTreeSet<(u128, u8)>,
    k_min: Option<u64>,
    k_max: Option<u64>,
    fstrands: BTreeSet<u8>,
    len_min: Option<u64>,
    len_max: Option<u64>,
}

/// Run counters printed by the CLI.
#[derive(Debug, Default)]
pub struct Report {
    pub tracts_seen: u64,
    pub tracts_matched: u64,
    pub pairs: u64,
    pub pairs_by_relation: [u64; 3],
    pub cube_cells: u64,
    pub feature_rows: u64,
}

/// Resolve one `--tract-id` token to a class id. Two accepted forms:
///
/// * **A word** over ACGT in any encounter form. The id is a pure
///   function of the orbit key (min over rotations and reverse
///   complements), so CTG, GCT, TGC, CAG, AGC, GCA all resolve to
///   one class — the canonical AGC, id 17. Non-primitive words
///   (e.g. ACAC) belong to a shorter period and have no id of their
///   own: that is an error, not a silent empty filter.
/// * **A numeric class id.** Ids occupy primitive-Lyndon RANK slots,
///   which are not dense: each orbit claims one slot for its key and
///   leaves its non-canonical mates as gaps (id 19 is slot AGT, whose
///   orbit key ACT sits at id 16 — never-minted slots exist by
///   design). Validation is therefore a round trip through the
///   canonical form: unrank the id, orbit-key the word, re-mint —
///   only a slot that IS its orbit's key is accepted. Gaps are
///   rejected naming the class they belong to, so a typo cannot
///   quietly match zero tracts.
///
/// Returns `(id, canonical word in ACGT letters)`.
pub fn resolve_class_id(tok: &str) -> Result<(u128, String), String> {
    if let Ok(id) = tok.parse::<u128>() {
        return match crate::rank::word_of_id(id) {
            None => Err(format!(
                "--tract-id {tok}: no word at this id (beyond the n = 62 block ladder)"
            )),
            Some(w) => match crate::rank::id_of_word(&w) {
                Some(true_id) if true_id == id => Ok((id, crate::alphabet::to_acgt(&w))),
                // Rank-slot gap: the word here belongs to another id.
                Some(true_id) => Err(format!(
                    "--tract-id {tok}: rank-slot gap — the word in slot {tok} is {}, whose \
                     class is {true_id} (canonical {}); pass {true_id} or any encounter \
                     form of that class instead",
                    crate::alphabet::to_acgt(&w),
                    crate::alphabet::to_acgt(&crate::canonical::orbit_key(&w)),
                )),
                None => Err(format!("--tract-id {tok}: unranked to a non-primitive word (bug)")),
            },
        };
    }
    if let Some(w) = crate::alphabet::from_acgt(tok) {
        return match crate::rank::id_of_word(&w) {
            Some(id) => Ok((id, crate::alphabet::to_acgt(&crate::canonical::orbit_key(&w)))),
            None => Err(format!(
                "--tract-id {tok}: non-primitive word — a periodic word is recorded under its \
                 shorter generator (e.g. ACAC -> period 2), so it has no class id"
            )),
        };
    }
    Err(format!("--tract-id {tok}: expected a numeric class id or an ACGT word"))
}

/// A `--tract-rna-id` resolution: the class plus the tract strand(s) the
/// word's spelling selects.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RnaSel {
    pub id: u128,
    /// Canonical word (orbit key) in ACGT letters.
    pub canonical: String,
    /// `b'+'`, `b'-'`, or BOTH for a self-reverse-complement class.
    pub strands: Vec<u8>,
}

/// Resolve one `--tract-rna-id` token: a strand-aware class selection.
///
/// The scanner records a tract with strand `'+'` exactly when the
/// reference forward strand spells ROTATIONS of the class's canonical
/// key (`discover::Tract::forward`); the reverse-complement spelling
/// family then lives on `'-'`. A word therefore carries orientation:
/// CAG/AGC/GCA (one conjugacy class) select `(id, '+')` while
/// CTG/TGC/GCT select `(id, '-')`. That is the RNA-frame information
/// a bare id cannot express — one circular vector names an RNA, the
/// paired vector names a duplex — so **numeric ids are rejected**
/// with an explanatory message pointing at `--tract-id`.
///
/// Self-reverse-complement classes (canonical conjugate to its own
/// reverse complement, e.g. ACGT) have no strand distinction: both
/// strands are returned and the CLI says so.
pub fn resolve_rna_id(tok: &str) -> Result<RnaSel, String> {
    if tok.parse::<u128>().is_ok() {
        // Decode just to make the message concrete when possible.
        let hint = crate::rank::word_of_id(tok.parse::<u128>().unwrap())
            .filter(|w| crate::rank::id_of_word(w) == Some(tok.parse::<u128>().unwrap()))
            .map(|w| {
                let key = crate::canonical::orbit_key(&w);
                let rc = crate::alphabet::to_acgt(&crate::canonical::revcomp(&key));
                format!(" (class {}; pass {} for forward-spelled tracts or {rc} for their reverse complement)",
                    crate::alphabet::to_acgt(&key), crate::alphabet::to_acgt(&key))
            })
            .unwrap_or_default();
        return Err(format!(
            "--tract-rna-id {tok}{hint}: a numeric id encodes only the class — \
             the orbit key deliberately forgets WHICH STRAND spells it. \
             Pass the sequence in the orientation you mean, or use \
             --tract-id {tok} to select the class on both strands."
        ));
    }
    let Some(w) = crate::alphabet::from_acgt(tok) else {
        return Err(format!("--tract-rna-id {tok}: expected an ACGT word (strand comes from its spelling)"));
    };
    let Some(id) = crate::rank::id_of_word(&w) else {
        return Err(format!(
            "--tract-rna-id {tok}: non-primitive word — a periodic word is recorded \
             under its shorter generator (e.g. ACAC -> period 2), so it has \
             no class id; pass the generator itself"
        ));
    };
    let key = crate::canonical::orbit_key(&w);
    // Which spelling family is `tok`? forward  <=>  its minimal
    // rotation IS the canonical; reverse <=> the minimal rotation of
    // its reverse complement is the canonical. At least one holds by
    // definition of orbit_key; both hold exactly for the
    // self-reverse-complement classes.
    let forward = crate::canonical::lyndon_rep(&w) == key;
    let reverse = crate::canonical::lyndon_rep(&crate::canonical::revcomp(&w)) == key;
    let strands = match (forward, reverse) {
        (true, false) => vec![b'+'],
        (false, true) => vec![b'-'],
        // Self-conjugate class: both families coincide.
        _ => vec![b'+', b'-'],
    };
    Ok(RnaSel { id, canonical: crate::alphabet::to_acgt(&key), strands })
}

/// Introspection for the open-vocabulary `biotype` column: stream the
/// feature table(s) and return `(class, biotype, rows)` sorted by row
/// count descending — the discovery companion to `--feat-biotype`
/// (whose unknown names warn and match nothing by design). An
/// optional class filter restricts the census to one class.
pub fn list_biotypes(paths: &[String], class_filter: Option<&str>) -> io::Result<Vec<(String, String, u64)>> {
    use std::collections::BTreeMap;
    let mut m: BTreeMap<(String, String), u64> = BTreeMap::new();
    for p in paths {
        let (mut reader, _child) = gtf::open_text(p)?;
        let mut line = String::new();
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            if line.starts_with('#') {
                continue;
            }
            let c: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
            if c.len() < 8 {
                return Err(io::Error::new(io::ErrorKind::InvalidData, format!("short feature line in {p}: {line:?}")));
            }
            if class_filter.is_some_and(|cf| c[6] != cf) {
                continue;
            }
            *m.entry((c[6].to_string(), c[7].to_string())).or_insert(0) += 1;
        }
    }
    let mut v: Vec<(String, String, u64)> = m.into_iter().map(|((cl, b), n)| (cl, b, n)).collect();
    v.sort_by(|a, b| b.2.cmp(&a.2).then_with(|| a.0.cmp(&b.0)).then_with(|| a.1.cmp(&b.1)));
    Ok(v)
}

/// Parse `chr:start-end` (0-based half-open, matching every table).
pub fn parse_region(s: &str) -> io::Result<(String, u64, u64)> {
    let Some((chrom, rest)) = s.split_once(':') else {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, format!("--region expects chrom:start-end, got {s:?}")));
    };
    let Some((a, b)) = rest.split_once('-') else {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, format!("--region expects chrom:start-end, got {s:?}")));
    };
    let a: u64 = a.parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, format!("--region bad start {s:?}")))?;
    let b: u64 = b.parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, format!("--region bad end {s:?}")))?;
    if a >= b {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, format!("--region needs start < end, got {s:?}")));
    }
    Ok((chrom.to_string(), a, b))
}

/// The full intersect. Modes are independent outputs over ONE pass.
pub fn intersect(opts: &Options) -> io::Result<Report> {
    let mut report = Report::default();
    let index = Index::load(&opts.features)?;
    report.feature_rows = index.rows();

    // Resolve name-level filters against the index.
    let mut kinds: BTreeSet<u8> = BTreeSet::new();
    for f in &opts.feature_names {
        let k = Feature::from_name(f).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("--feat-class {f:?} is not a known class"))
        })?;
        kinds.insert(k as u8);
    }
    let mut bios: BTreeSet<u32> = BTreeSet::new();
    for b in &opts.biotype_names {
        match index.bios.ids.get(b.as_str()) {
            Some(&i) => {
                bios.insert(i);
            }
            None => eprintln!("warning: biotype {b:?} appears in no loaded feature table; matching nothing"),
        }
    }
    let rf = Resolved {
        periods: opts.periods.clone(),
        kinds,
        bios,
        relation: opts.relation,
        frame: opts.frame,
        region: opts.region.clone(),
            ids: opts.ids.clone(),
            rna_ids: opts.rna_ids.clone(),
            k_min: opts.k_min,
            k_max: opts.k_max,
            fstrands: opts.feat_strands.clone(),
            len_min: opts.len_min,
            len_max: opts.len_max,
    };

    // Cube: BTreeMap ⇒ key-ordered dump ⇒ deterministic without a
    // post-sort. Key (period, kind, bio, rel, frame[, tract-chrom]).
    let mut cube: BTreeMap<(u8, u8, u32, u8, u8, u32), u64> = BTreeMap::new();
    let mut tract_chroms = Interner32::new();

    // Output sinks (created only for selected modes).
    let mut cube_sink = if opts.cube { Some(BedSink::create(&format!("{}_cube.csv.gz", opts.out_prefix))?) } else { None };
    let mut ann_sink = if opts.annotate { Some(BedSink::create(&format!("{}_annotate.bed.gz", opts.out_prefix))?) } else { None };
    let mut pair_sink = if opts.pairs { Some(BedSink::create(&format!("{}_pairs.bed.gz", opts.out_prefix))?) } else { None };
    if let Some(s) = cube_sink.as_mut() {
        writeln!(s, "{}", if opts.by_chrom { CUBE_HEADER_CHROM } else { CUBE_HEADER })?;
    }
    if let Some(s) = ann_sink.as_mut() {
        writeln!(s, "{}\t{ANNOTATE_EXTRA_HEADER}", crate::discover::BED_HEADER)?;
    }
    if let Some(s) = pair_sink.as_mut() {
        writeln!(s, "{PAIRS_HEADER}")?;
    }

    let (mut reader, mut child) = gtf::open_text(&opts.tracts)?;
    let mut line = String::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        if line.starts_with('#') {
            continue; // tract header
        }
        // Trim once; annotate echoes the trimmed line (byte-identical
        // payload, normalised newline).
        let body = line.trim_end_matches(['\n', '\r']);
        report.tracts_seen += 1;
        let c: Vec<&str> = body.split('\t').collect();
        if c.len() < 9 {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("short tract line {}: {body}", report.tracts_seen)));
        }
        let ts: u64 = c[1].parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "bad tract start"))?;
        let te: u64 = c[2].parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "bad tract end"))?;
        let tstrand = *c[5].as_bytes().first().ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "empty tract strand"))?;
        let period: u8 = c[6].parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "bad tract period"))?;

        // Tract-level pre-screen (cheap; applies to every mode's
        // counting; annotate documents every LINE regardless, zeroed
        // when pre-screened out). The tract table's id column IS the
        // class id minted at discovery, so --tract-id filtering is one set
        // lookup; the parse only runs when a filter is actually set.
        let id_ok = rf.ids.is_empty()
            || c[3].parse::<u128>().is_ok_and(|v| rf.ids.contains(&v));
        // Strand-aware variant: (class, tract strand) membership. The
        // scanner records '+' exactly when the reference forward
        // strand spells rotations of the canonical key (discover.rs
        // `forward`), so a `--tract-rna-id` word selects one spelling
        // family and therefore one tract strand.
        let rna_ok = rf.rna_ids.is_empty()
            || c[3].parse::<u128>().is_ok_and(|v| rf.rna_ids.contains(&(v, tstrand)));
        // Copy-count range: the `copies` column is the exact repeat-
        // unit count (the score column is min(copies, 1000), so it
        // must NOT be used). Parse only when a bound is set.
        let k_ok = match (rf.k_min, rf.k_max) {
            (None, None) => true,
            _ => {
                let copies: u64 = c[7]
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "bad tract copies"))?;
                rf.k_min.map_or(true, |m| copies >= m) && rf.k_max.map_or(true, |m| copies <= m)
            }
        };
        // Span range: bp length of the tract itself (see Options
        // doc — partial edge units make this NOT k x period).
        let span = te - ts;
        let len_ok = rf.len_min.map_or(true, |m| span >= m)
            && rf.len_max.map_or(true, |m| span <= m);
        let kept = id_ok
            && rna_ok
            && k_ok
            && len_ok
            && (rf.periods.is_empty() || rf.periods.contains(&period))
            && match &rf.region {
                Some((rc, rs, re)) => c[0] == rc.as_str() && ts < *re && *rs < te,
                None => true,
            };

        let hits = if kept { index.hits(c[0], ts, te) } else { Vec::new() };

        // -------- annotate: every class, every relation, per tract --
        if let Some(s) = ann_sink.as_mut() {
            let mut mask_any: u64 = 0;
            let mut mask_in: u64 = 0;
            let mut count = 0u32;
            let (mut txs, mut txo) = (0u8, 0u8);
            let mut exemplar: &str = ".";
            let mut got_gene = false;
            for (i, rel) in &hits {
                let e = index.chroms[c[0]].ent[*i];
                mask_any |= 1u64 << e.kind;
                if *rel == Relation::Contained {
                    mask_in |= 1u64 << e.kind;
                }
                count += 1;
                let fr = frame_of(tstrand, e.strand);
                if Feature::all()[e.kind as usize].frame_bearing() {
                    match fr {
                        Frame::Same => txs = 1,
                        Frame::Opp => txo = 1,
                        Frame::Na => {}
                    }
                }
                if e.kind == Feature::Gene as u8 && !got_gene {
                    exemplar = index.exemplars.name(e.ex);
                    got_gene = true;
                } else if exemplar == "." {
                    exemplar = index.exemplars.name(e.ex);
                }
            }
            writeln!(
                s,
                "{body}\t{mask_any:016x}\t{mask_in:016x}\t{count}\t{txs}\t{txo}\t{exemplar}"
            )?;
        }

        if !kept {
            continue;
        }

        let mut matched_this = false;
        // -------- pairs: filtered, one row per pair -----------------
        // -------- cube: DISTINCT tracts per cell --------------------
        let mut cells: Vec<(u8, u32, u8, u8)> = Vec::new(); // (kind,bio,rel,frame) dedup
        let chrom_id = if opts.by_chrom { tract_chroms.intern(c[0]) } else { 0 };
        for (i, rel) in &hits {
            let e = index.chroms[c[0]].ent[*i];
            let fr = frame_of(tstrand, e.strand);
            let pair_ok = (rf.kinds.is_empty() || rf.kinds.contains(&e.kind))
                && (rf.bios.is_empty() || rf.bios.contains(&e.bio))
                && (rf.fstrands.is_empty() || rf.fstrands.contains(&e.strand))
                && (rf.relation.is_none_or(|r| r == *rel))
                && (rf.frame.is_none_or(|f| f == fr));
            if !pair_ok {
                continue;
            }
            matched_this = true;
            if let Some(s) = pair_sink.as_mut() {
                let h = index.hit_ref(c[0], *i, *rel);
                writeln!(
                    s,
                    "{body}\t{}\t{}\t{}\t{}\t{}\t{}",
                    h.fid,
                    h.kind.as_str(),
                    h.biotype,
                    h.strand as char,
                    h.relation.as_str(),
                    frame_of(tstrand, h.strand).as_str(),
                )?;
            }
            if opts.cube {
                let key = (e.kind, e.bio, *rel as u8, fr as u8);
                if !cells.contains(&key) {
                    cells.push(key);
                }
            }
        }
        if matched_this {
            report.tracts_matched += 1;
        }
        if opts.cube {
            for (kind, bio, rel, fr) in cells {
                *cube.entry((period, kind, bio, rel, fr, chrom_id)).or_insert(0) += 1;
            }
        }
        // Raw interaction census (unfiltered): lets the summary line
        // state strata sizes even when only --cube was asked.
        for (_, rel) in &hits {
            report.pairs_by_relation[*rel as usize] += 1;
        }
    }
    if let Some(ch) = child.as_mut() {
        crate::gzio::reap(ch, "tract BED decompressor")?;
    }

    // -------- cube dump, key order ----------------------------------
    if let Some(s) = cube_sink.as_mut() {
        let mut total = 0u64;
        if opts.by_chrom {
            for ((period, kind, bio, rel, fr, chrom), n) in &cube {
                writeln!(
                    s,
                    "{period},{},{},{},{},{},{}",
                    Feature::all()[*kind as usize].as_str(),
                    index.bios.name(*bio),
                    ["contained", "partial", "contains"][*rel as usize],
                    ["same", "opp", "na"][*fr as usize],
                    tract_chroms.name(*chrom),
                    n
                )?;
                total += 1;
            }
        } else {
            // Fold the chrom dimension away, keeping key order.
            let mut folded: BTreeMap<(u8, u8, u32, u8, u8), u64> = BTreeMap::new();
            for ((period, kind, bio, rel, fr, _), n) in &cube {
                *folded.entry((*period, *kind, *bio, *rel, *fr)).or_insert(0) += n;
            }
            for ((period, kind, bio, rel, fr), n) in &folded {
                writeln!(
                    s,
                    "{period},{},{},{},{},{}",
                    Feature::all()[*kind as usize].as_str(),
                    index.bios.name(*bio),
                    ["contained", "partial", "contains"][*rel as usize],
                    ["same", "opp", "na"][*fr as usize],
                    n
                )?;
                total += 1;
            }
        }
        report.cube_cells = total;
    }
    report.pairs = report.pairs_by_relation.iter().sum();

    // -------- finalize sinks (compressor exit status!) --------------
    if let Some(s) = cube_sink {
        s.finish()?;
    }
    if let Some(s) = ann_sink {
        s.finish()?;
    }
    if let Some(s) = pair_sink {
        s.finish()?;
    }
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(tag: &str, content: &str) -> String {
        static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let p = std::env::temp_dir().join(format!("vcid_ix_{}_{}_{tag}", std::process::id(), n));
        std::fs::write(&p, content).unwrap();
        p.to_str().unwrap().to_string()
    }

    /// Feature table rows: fid auto-assigned in input order.
    fn feats(rows: &[(&str, u64, u64, &str, &str)], tag: &str) -> String {
        let mut s = String::from("#header\n");
        for (i, (chrom, st, en, strand, spec)) in rows.iter().enumerate() {
            let (feature, biotype) = spec.split_once(',').unwrap();
            s += &format!("{chrom}\t{st}\t{en}\t{}\t50\t{strand}\t{feature}\t{biotype}\t1\tEX{i}\n", i + 1);
        }
        fixture(tag, &s)
    }

    fn tract_line(chrom: &str, s: u64, e: u64, strand: &str, period: u8) -> String {
        format!("{chrom}\t{s}\t{e}\t999\t0\t{strand}\t{period}\t1\t0")
    }

    #[test]
    fn id_resolution_unifies_alias_forms() {
        // CTG and CAG are encounter forms of ONE class: orbit
        // D3(CAG) = {CAG, AGC, GCA} rotations + their reverse
        // complements {CTG, GCT, TGC}; canonical min = AGC, id 17
        // (verified against `vcid --decode 17`). All six forms plus
        // the numeric id 17 must resolve identically. (TAC is NOT in
        // this orbit — it belongs to class 16, canonical ACT.)
        let mut ids = Vec::new();
        for w in ["CTG", "CAG", "AGC", "GCA", "TGC", "GCT", "17"] {
            let (id, canon) = resolve_class_id(w).unwrap_or_else(|e| panic!("{w}: {e}"));
            assert_eq!(id, 17, "--tract-id {w} must resolve to class 17");
            assert_eq!(canon, "AGC", "--tract-id {w} canonical form");
            ids.push(id);
        }
        assert!(ids.iter().all(|i| *i == ids[0]));
        // Rank slot 19 is AGT — inside the n=3 block but a gap (its
        // orbit key ACT is minted at 16): must be REJECTED, naming
        // the owning class, so a typo cannot silently match nothing.
        let e = resolve_class_id("19").unwrap_err();
        assert!(e.contains("16"), "gap error must name the owning class 16: {e}");
        assert!(e.contains("AGT"), "gap error must name the slot word AGT: {e}");
        // Non-primitive word: recorded under its generator, no id.
        assert!(resolve_class_id("ACAC").is_err(), "non-primitive has no class id");
        // Not a word, not a number.
        assert!(resolve_class_id("xyz").is_err());
        assert!(resolve_class_id("").is_err());
    }

    #[test]
    fn id_prescreen_filters_tracts_by_class() {
        // Two geometrically identical tracts of different classes
        // (ids 17 and 12) against one feature: the id pre-screen must
        // keep exactly the class-17 row.
        let f = feats(&[("chrT", 10, 100, "+", "gene,gp")], "idpre");
        let tracts = fixture(
            "tracts5",
            "#h\nchrT\t20\t30\t17\t0\t+\t3\t1\t0\nchrT\t20\t30\t12\t0\t+\t3\t1\t0\n",
        );
        let p = tmp_prefix("idpre");
        let rep = intersect(&Options {
            tracts,
            features: vec![f],
            out_prefix: p.clone(),
            cube: true,
            annotate: false,
            pairs: true,
            by_chrom: false,
            periods: Default::default(),
            ids: [17u128].into_iter().collect(),
            rna_ids: Default::default(),
            k_min: None,
            k_max: None,
            feat_strands: Default::default(),
            len_min: None,
            len_max: None,
            feature_names: vec![],
            biotype_names: vec![],
            relation: None,
            frame: None,
            region: None,
        })
        .unwrap();
        assert_eq!(rep.tracts_seen, 2);
        assert_eq!(rep.tracts_matched, 1, "id filter keeps class 17 only");
        let rows: Vec<String> =
            read_gz_plain(&format!("{p}_pairs.bed.gz")).lines().skip(1).map(String::from).collect();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].split('\t').nth(3).unwrap(), "17");
        std::fs::remove_file(format!("{p}_pairs.bed.gz")).ok();
        std::fs::remove_file(format!("{p}_cube.csv.gz")).ok();
    }

    #[test]
    fn rna_id_resolution_maps_spelling_to_strand_and_rejects_bare_ids() {
        // CAG/AGC/GCA are rotations of the canonical AGC: forward
        // spellings -> '+'. CTG/TGC/GCT are the reverse-complement
        // family -> '-'. All seven share class id 17.
        for w in ["CAG", "AGC", "GCA"] {
            let s = resolve_rna_id(w).unwrap_or_else(|e| panic!("{w}: {e}"));
            assert_eq!((s.id, s.canonical.as_str(), s.strands.as_slice()),
                       (17, "AGC", &[b'+'][..]), "--tract-rna-id {w}");
        }
        for w in ["CTG", "TGC", "GCT"] {
            let s = resolve_rna_id(w).unwrap_or_else(|e| panic!("{w}: {e}"));
            assert_eq!((s.id, s.canonical.as_str(), s.strands.as_slice()),
                       (17, "AGC", &[b'-'][..]), "--tract-rna-id {w}");
        }
        // A bare id carries no orientation: explanatory rejection
        // pointing at the spelling alternatives and at --tract-id.
        let e = resolve_rna_id("17").unwrap_err();
        assert!(e.contains("--tract-id 17"), "must suggest --tract-id: {e}");
        assert!(e.contains("STRAND") || e.contains("strand"), "must explain: {e}");
        assert!(e.contains("AGC") && e.contains("GCT"), "must name both spelling families: {e}");
        // A gap slot still rejects (no misleading hint required).
        assert!(resolve_rna_id("19").is_err());
        // Self-reverse-complement class: ACGT is its own reverse
        // complement -> strand indistinct, both strands kept.
        let s = resolve_rna_id("ACGT").unwrap();
        assert_eq!(s.canonical, "ACGT");
        assert_eq!(s.strands, vec![b'+', b'-']);
        // Errors mirror --tract-id: non-primitive and junk.
        assert!(resolve_rna_id("ACAC").is_err());
        assert!(resolve_rna_id("xyz").is_err());
    }

    #[test]
    fn rna_id_prescreen_selects_one_strand_of_one_class() {
        // Three overlapping tracts: class 17 on each strand, plus a
        // class 12 on '+'. (17,'+') keeps exactly the first.
        let f = feats(&[("chrT", 10, 100, "+", "gene,gp")], "rnpre");
        let tracts = fixture(
            "tracts6",
            "#h\nchrT\t20\t30\t17\t0\t+\t3\t1\t0\nchrT\t20\t30\t17\t0\t-\t3\t1\t0\nchrT\t20\t30\t12\t0\t+\t3\t1\t0\n",
        );
        let p = tmp_prefix("rnpre");
        let rep = intersect(&Options {
            tracts,
            features: vec![f],
            out_prefix: p.clone(),
            cube: true,
            annotate: false,
            pairs: true,
            by_chrom: false,
            periods: Default::default(),
            ids: Default::default(),
            rna_ids: [(17u128, b'+')].into_iter().collect(),
            k_min: None,
            k_max: None,
            feat_strands: Default::default(),
            len_min: None,
            len_max: None,
            feature_names: vec![],
            biotype_names: vec![],
            relation: None,
            frame: None,
            region: None,
        })
        .unwrap();
        assert_eq!(rep.tracts_seen, 3);
        assert_eq!(rep.tracts_matched, 1, "(17,'+') keeps exactly one tract");
        let rows: Vec<String> =
            read_gz_plain(&format!("{p}_pairs.bed.gz")).lines().skip(1).map(String::from).collect();
        assert_eq!(rows.len(), 1);
        let c: Vec<&str> = rows[0].split('\t').collect();
        assert_eq!((c[3], c[5]), ("17", "+"));
        std::fs::remove_file(format!("{p}_pairs.bed.gz")).ok();
        std::fs::remove_file(format!("{p}_cube.csv.gz")).ok();
    }

    #[test]
    fn k_range_prescreen_filters_on_copies_inclusive() {
        // Five overlapping tracts; only (id, copies) vary. One row is
        // the score-truncation trap: score = 1000 = min(copies,1000)
        // with copies = 2500 — correct filtering must use `copies`.
        let rows = [
            "chrT\t20\t30\t17\t0\t+\t3\t2\t0",     // copies 2
            "chrT\t20\t30\t17\t0\t+\t3\t5\t0",     // copies 5
            "chrT\t20\t30\t17\t0\t+\t3\t20\t0",    // copies 20
            "chrT\t20\t30\t17\t1000\t+\t3\t2500\t0", // score 1000, copies 2500
            "chrT\t20\t30\t17\t1000\t+\t3\t1000\t0", // score 1000, copies 1000
        ];
        let f = feats(&[("chrT", 10, 100, "+", "gene,gp")], "kpre");
        let run = |k_min: Option<u64>, k_max: Option<u64>| -> Vec<u64> {
            let tracts = fixture("tracts7", &format!("#h\n{}\n", rows.join("\n")));
            let p = tmp_prefix("kpre");
            let rep = intersect(&Options {
                tracts,
                features: vec![f.clone()],
                out_prefix: p.clone(),
                cube: false,
                annotate: false,
                pairs: true,
                by_chrom: false,
                periods: Default::default(),
                ids: Default::default(),
                rna_ids: Default::default(),
                k_min,
                k_max,
                feat_strands: Default::default(),
                len_min: None,
                len_max: None,
                feature_names: vec![],
                biotype_names: vec![],
                relation: None,
                frame: None,
                region: None,
            })
            .unwrap();
            assert_eq!(rep.tracts_seen, 5);
            // Recover kept copies from the pairs rows (col 8).
            let kept: Vec<u64> = read_gz_plain(&format!("{p}_pairs.bed.gz"))
                .lines()
                .skip(1)
                .map(|l| l.split('\t').nth(7).unwrap().parse().unwrap())
                .collect();
            std::fs::remove_file(format!("{p}_pairs.bed.gz")).ok();
            kept
        };
        assert_eq!(run(None, None), vec![2, 5, 20, 2500, 1000], "no bounds keeps all");
        assert_eq!(run(Some(5), Some(20)), vec![5, 20], "closed interval, endpoints inclusive");
        assert_eq!(run(Some(5), None), vec![5, 20, 2500, 1000], "min alone");
        assert_eq!(run(None, Some(5)), vec![2, 5], "max alone");
        // The decisive trap: min 1001 keeps copies 2500 (score only
        // 1000) and drops copies 1000 (score 1000): copies, not score.
        assert_eq!(run(Some(1001), None), vec![2500], "filters copies, not truncated score");
    }

    #[test]
    fn feat_strand_and_len_range_filters() {
        // Features on '+' and '-' (and a '.'-strand intergenic row);
        // tracts with spans 10, 40 and 250 bp. Verifies the
        // pair-level FEATURE-strand filter (independent of
        // --rna-frame, which constrains the relation) and the
        // tract-level bp-span interval.
        let f = feats(
            &[
                ("chrT", 10, 100, "+", "gene,gp"),
                ("chrT", 10, 100, "-", "gene,gm"),
                ("chrT", 10, 100, ".", "intergenic,none"),
            ],
            "fsp",
        );
        let tracts = fixture(
            "tracts8",
            "#h\nchrT\t20\t30\t17\t0\t+\t3\t3\t0\nchrT\t20\t60\t17\t0\t+\t3\t13\t0\nchrT\t20\t270\t17\t0\t+\t3\t83\t0\n",
        );
        let run = |fstrands: BTreeSet<u8>, len_min: Option<u64>, len_max: Option<u64>| -> Vec<(String, u64)> {
            let p = tmp_prefix("fsp");
            let rep = intersect(&Options {
                tracts: tracts.clone(),
                features: vec![f.clone()],
                out_prefix: p.clone(),
                cube: false,
                annotate: false,
                pairs: true,
                by_chrom: false,
                periods: Default::default(),
                ids: Default::default(),
                rna_ids: Default::default(),
                k_min: None,
                k_max: None,
                feat_strands: fstrands.clone(),
                len_min,
                len_max,
                feature_names: vec![],
                biotype_names: vec![],
                relation: None,
                frame: None,
                region: None,
            })
            .unwrap();
            let rows: Vec<(String, u64)> = read_gz_plain(&format!("{p}_pairs.bed.gz"))
                .lines()
                .skip(1)
                .map(|l| {
                    let c: Vec<&str> = l.split('\t').collect();
                    (c[5].to_string(), c[2].parse::<u64>().unwrap() - c[1].parse::<u64>().unwrap())
                })
                .collect();
            std::fs::remove_file(format!("{p}_pairs.bed.gz")).ok();
            assert!(rep.tracts_seen == 3);
            rows
        };
        let all = run(BTreeSet::new(), None, None);
        assert_eq!(all.len(), 9, "3 tracts x 3 strand-features");
        // Feature strand alone: keep pairs on '.'-strand features.
        let dot = run([b'.'].into_iter().collect(), None, None);
        assert_eq!(dot.len(), 3, "'.-strand features only");
        assert!(dot.iter().all(|(s, _)| s == "+"), "tract strand untouched");
        // Feature '+' alone: same 3 pairs; '-' alone: 3; disjoint.
        let fp = run([b'+'].into_iter().collect(), None, None);
        let fm = run([b'-'].into_iter().collect(), None, None);
        assert_eq!(fp.len() + fm.len() + dot.len(), all.len(), "strand partition exact");
        // bp span interval [40, 100]: only the 40-bp tract.
        let mid = run(BTreeSet::new(), Some(40), Some(100));
        assert_eq!(mid.iter().map(|(_, l)| *l).collect::<Vec<_>>(), vec![40, 40, 40]);
        // Span min alone: 250-bp tract survives on all three features.
        let big = run(BTreeSet::new(), Some(200), None);
        assert_eq!(big.len(), 3);
    }

    #[test]
    fn relation_algebra_is_exact_including_touches() {
        // contained both sides; equal interval is Contained (both
        // contain each other; Contained wins by first match).
        assert_eq!(relation(10, 20, 5, 30), Some(Relation::Contained));
        assert_eq!(relation(10, 20, 10, 20), Some(Relation::Contained));
        // tract swallows a 3-bp codon.
        assert_eq!(relation(10, 20, 12, 15), Some(Relation::Contains));
        // straddle either edge is Partial.
        assert_eq!(relation(10, 20, 15, 25), Some(Relation::Partial));
        assert_eq!(relation(10, 20, 5, 15), Some(Relation::Partial));
        // half-open touches do NOT interact.
        assert_eq!(relation(0, 5, 5, 9), None);
        assert_eq!(relation(5, 9, 0, 5), None);
    }

    #[test]
    fn frame_rules_including_dot() {
        assert_eq!(frame_of(b'+', b'+'), Frame::Same);
        assert_eq!(frame_of(b'-', b'+'), Frame::Opp);
        assert_eq!(frame_of(b'+', b'.'), Frame::Na);
        assert_eq!(frame_of(b'-', b'.'), Frame::Na);
    }

    #[test]
    fn probe_walk_finds_nested_and_straddling_features() {
        // Deeply nested starts: suffix walk must reach the big gene
        // whose start is far left but end is far right.
        let f = feats(
            &[
                ("chrT", 0, 1000, "+", "gene,g1"),
                ("chrT", 50, 60, "+", "exon,e1"),
                ("chrT", 700, 800, "-", "exon,e2"),
            ],
            "walk",
        );
        let idx = Index::load(&[f]).unwrap();
        let h = idx.hits("chrT", 55, 58);
        assert_eq!(h.len(), 2); // gene (Contained) + exon 50..60 (Contained)
        let rels: Vec<&str> = h.iter().map(|(_, r)| r.as_str()).collect();
        assert!(rels.iter().all(|r| *r == "contained"));
        // straddling a boundary
        let h = idx.hits("chrT", 58, 62);
        assert!(h.iter().any(|(_, r)| *r == Relation::Partial));
        // unknown chrom
        assert!(idx.hits("chrZ", 0, 10).is_empty());
    }

    #[test]
    fn cube_counts_distinct_tracts_not_pairs() {
        // One tract inside TWO transcript rows (same interval, two
        // fids): 2 pairs, but the (transcript, contained, same) cell
        // counts the tract ONCE.
        let f = feats(
            &[("chrT", 10, 100, "+", "transcript,tb"), ("chrT", 10, 100, "+", "transcript,tb")],
            "cubededup",
        );
        let t = fixture("tracts", &format!("#h\n{}\n", tract_line("chrT", 20, 30, "+", 4)));
        let out: String;
        {
            let p = tmp_prefix("cubededup");
            let rep = intersect(&Options {
                tracts: t.clone(),
                features: vec![f],
                out_prefix: p.clone(),
                cube: true,
                annotate: false,
                pairs: false,
                by_chrom: false,
                periods: Default::default(),
            ids: Default::default(),
            rna_ids: Default::default(),
            k_min: None,
            k_max: None,
            feat_strands: Default::default(),
            len_min: None,
            len_max: None,
                feature_names: vec![],
                biotype_names: vec![],
                relation: None,
                frame: None,
                region: None,
            })
            .unwrap();
            assert_eq!(rep.tracts_matched, 1);
            out = read_gz_plain(&format!("{p}_cube.csv.gz"));
            std::fs::remove_file(format!("{p}_cube.csv.gz")).ok();
        }
        let rows: Vec<&str> = out.lines().skip(1).collect();
        assert_eq!(rows.len(), 1, "one cell: {rows:?}");
        assert_eq!(rows[0], "4,transcript,tb,contained,same,1");
        std::fs::remove_file(t).ok();
    }

    #[test]
    fn pairs_strata_and_filters() {
        // Codon inside tract → contains; gene → contained; − exon
        // crossing edge → partial + opp frame.
        let f = feats(
            &[
                ("chrT", 0, 1000, "+", "gene,gp"),
                ("chrT", 20, 23, "-", "stop_codon,gc"),
                ("chrT", 28, 40, "-", "exon,ge"),
            ],
            "strata",
        );
        let tracts = fixture(
            "tracts2",
            &format!("#h\n{}\n", tract_line("chrT", 15, 30, "+", 3)),
        );
        // contains-filtered pairs only
        let p = tmp_prefix("contains");
        intersect(&Options {
            tracts: tracts.clone(),
            features: vec![f.clone()],
            out_prefix: p.clone(),
            cube: false,
            annotate: false,
            pairs: true,
            by_chrom: false,
            periods: Default::default(),
            ids: Default::default(),
            rna_ids: Default::default(),
            k_min: None,
            k_max: None,
            feat_strands: Default::default(),
            len_min: None,
            len_max: None,
            feature_names: vec![],
            biotype_names: vec![],
            relation: Some(Relation::Contains),
            frame: None,
            region: None,
        })
        .unwrap();
        let rows: Vec<String> = read_gz_plain(&format!("{p}_pairs.bed.gz")).lines().skip(1).map(String::from).collect();
        assert_eq!(rows.len(), 1, "exactly one 'contains' pair: {rows:?}");
        assert!(rows[0].contains("\tstop_codon\tgc\t-\tcontains\topp"), "3bp codon inside tract; minus-strand feature vs plus tract = opp (na is ONLY for '.' features): {}", rows[0]);
        std::fs::remove_file(format!("{p}_pairs.bed.gz")).ok();

        // frame filter opp
        let p = tmp_prefix("opp");
        intersect(&Options {
            tracts: tracts.clone(),
            features: vec![f],
            out_prefix: p.clone(),
            cube: false,
            annotate: false,
            pairs: true,
            by_chrom: false,
            periods: Default::default(),
            ids: Default::default(),
            rna_ids: Default::default(),
            k_min: None,
            k_max: None,
            feat_strands: Default::default(),
            len_min: None,
            len_max: None,
            feature_names: vec![],
            biotype_names: vec![],
            relation: None,
            frame: Some(Frame::Opp),
            region: None,
        })
        .unwrap();
        let rows: Vec<String> = read_gz_plain(&format!("{p}_pairs.bed.gz")).lines().skip(1).map(String::from).collect();
        // Both − strand features are 'opp' vs the + tract: codon
        // (contains) and exon (partial). Nothing else remains.
        assert!(rows.iter().all(|r| r.ends_with("\topp")), "frame filter exact: {rows:?}");
        assert_eq!(rows.len(), 2);
        std::fs::remove_file(format!("{p}_pairs.bed.gz")).ok();
        std::fs::remove_file(tracts).ok();
    }

    #[test]
    fn annotate_masks_flags_and_line_identity() {
        let f = feats(
            &[("chrT", 0, 1000, "+", "gene,gp"), ("chrT", 20, 60, "-", "exon,ge"), ("chrT", 900, 990, ".", "intergenic,none")],
            "ann",
        );
        let body = tract_line("chrT", 25, 30, "+", 2);
        let t = fixture("tracts3", &format!("#h\n{body}\n"));
        let p = tmp_prefix("ann");
        intersect(&Options {
            tracts: t.clone(),
            features: vec![f],
            out_prefix: p.clone(),
            cube: false,
            annotate: true,
            pairs: false,
            by_chrom: false,
            periods: Default::default(),
            ids: Default::default(),
            rna_ids: Default::default(),
            k_min: None,
            k_max: None,
            feat_strands: Default::default(),
            len_min: None,
            len_max: None,
            feature_names: vec![],
            biotype_names: vec![],
            relation: None,
            frame: None,
            region: None,
        })
        .unwrap();
        let out = read_gz_plain(&format!("{p}_annotate.bed.gz"));
        let mut it = out.lines();
        assert_eq!(it.next().unwrap(), format!("{}\t{ANNOTATE_EXTRA_HEADER}", crate::discover::BED_HEADER));
        let l = it.next().unwrap();
        assert!(l.starts_with(&body), "input line verbatim");
        let c: Vec<&str> = l.split('\t').collect();
        // gene(0) + exon(2) matched; containment only gene.
        assert_eq!(u64::from_str_radix(c[9], 16).unwrap(), (1 << 0) | (1 << 2));
        assert_eq!(u64::from_str_radix(c[10], 16).unwrap(), (1 << 0) | (1 << 2), "tract is contained in gene AND exon");
        assert_eq!(c[11], "2");
        assert_eq!(c[12], "1", "gene same-frame");
        assert_eq!(c[13], "1", "exon opp-frame");
        assert_eq!(c[14], "EX0", "gene exemplar wins");
        std::fs::remove_file(format!("{p}_annotate.bed.gz")).ok();
        std::fs::remove_file(t).ok();
    }

    #[test]
    fn region_and_period_prescreens() {
        let f = feats(&[("chrT", 10, 100, "+", "gene,gp")], "pre");
        let tracts = fixture(
            "tracts4",
            &format!(
                "#h\n{}\n{}\n{}\n",
                tract_line("chrT", 20, 30, "+", 3),   // in region, right period
                tract_line("chrT", 500, 510, "+", 3), // outside region
                tract_line("chrT", 20, 30, "+", 7),   // wrong period
            ),
        );
        let p = tmp_prefix("pre");
        let rep = intersect(&Options {
            tracts,
            features: vec![f],
            out_prefix: p.clone(),
            cube: true,
            annotate: false,
            pairs: true,
            by_chrom: false,
            periods: [3u8].into_iter().collect(),
            ids: Default::default(),
            rna_ids: Default::default(),
            k_min: None,
            k_max: None,
            feat_strands: Default::default(),
            len_min: None,
            len_max: None,
            feature_names: vec![],
            biotype_names: vec![],
            relation: None,
            frame: None,
            region: Some(("chrT".to_string(), 0, 400)),
        })
        .unwrap();
        assert_eq!(rep.tracts_seen, 3);
        assert_eq!(rep.tracts_matched, 1, "region+period keep exactly one tract");
        let rows: Vec<String> = read_gz_plain(&format!("{p}_pairs.bed.gz")).lines().skip(1).map(String::from).collect();
        assert_eq!(rows.len(), 1);
        std::fs::remove_file(format!("{p}_pairs.bed.gz")).ok();
        std::fs::remove_file(format!("{p}_cube.csv.gz")).ok();
    }

    #[test]
    fn unknown_feature_class_is_hard_error() {
        let f = fixture("badfeat", "#h\nchrT\t1\t2\t1\t0\t+\twobble\tb\t1\tx\n");
        let e = match Index::load(&[f.clone()]) {
            Err(e) => e,
            Ok(_) => panic!("wobble class must be refused"),
        };
        assert!(e.to_string().contains("wobble"), "names the bad class: {e}");
        std::fs::remove_file(f).ok();
    }

    #[test]
    fn region_parse_errors() {
        assert!(parse_region("chr1").is_err());
        assert!(parse_region("chr1:5").is_err());
        assert!(parse_region("chr1:9-4").is_err());
        assert_eq!(parse_region("chr1:4-9").unwrap(), ("chr1".into(), 4, 9));
    }

    // -- helpers --

    fn tmp_prefix(tag: &str) -> String {
        static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let p = std::env::temp_dir().join(format!("vcid_ixrun_{}_{}", std::process::id(), n)).join(tag);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        p.display().to_string()
    }

    fn read_gz_plain(path: &str) -> String {
        // Read a gz output back as text. Was a `gzip -dc` child (which
        // is exactly the dependency this build removes — no process
        // spawning anywhere in src/, so the binary runs on a bare
        // Windows box). Format validity against REAL tools stays
        // covered where it belongs: the external acceptance gate runs
        // `gzip -t` / `pigz -dc` on shipped outputs; and these tests
        // assert intersect BEHAVIOUR, which only needs a decoder.
        let plain = format!("{path}.dec");
        crate::gzio::decompress_to_file(std::path::Path::new(path), std::path::Path::new(&plain))
            .unwrap_or_else(|e| panic!("embedded gunzip of {path} failed: {e}"));
        let text = std::fs::read_to_string(&plain).unwrap();
        std::fs::remove_file(&plain).ok();
        text
    }
}
