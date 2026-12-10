//! # derive — algebraic feature classes from the GTF (`--gtf2bed --derive`)
//!
//! The base table (`crate::gtf`) stores only what the GTF states
//! explicitly. Biologically the more useful classes — introns,
//! intergenic space, promoters — are *relations between* the explicit
//! classes and must be computed. They are derived here, inside the GTF
//! itself, because the deduplicated base table has deliberately thrown
//! away the transcript↔exon links that intron/isoform logic needs.
//!
//! Output: the same 10-column BED+ schema as the base table, own
//! header/dense fids/sort block, into `{prefix}_derived.bed.gz`. The
//! intersect engine reads both tables identically and never learns
//! what "intron" means — derivation is pure data preparation.
//!
//! Classes (all half-open BED coordinates, same −1 shift rule):
//! * `intron`        — gap between consecutive exons of ONE transcript
//!                     (strand/biotype = parent transcript's).
//! * `intron_all`    — gene span − union(exons of ALL isoforms): bases
//!                     that are intronic in every isoform. (The dual
//!                     rollup, `intron_any`, is just interval-merge of
//!                     `intron` — a post-op, deliberately not stored.)
//! * `intergenic`    — chromosome − union(all gene spans). STRAND `.`,
//!                     biotype `none`: it is not a transcribed object.
//! * `promoter`      — k bp upstream of the TSS, strand-aware
//!                     (`+`: [gstart−k, gstart); `−`: [gend, gend+k)).
//! * `downstream`    — k bp past the TES, strand-aware (mirror rule).
//! * `splice_region` — exon extended k bp on both sides (junction
//!                     proximity; k small, default 200).
//! * `ncRNA_exon`    — exons of transcripts that have NO CDS anywhere.
//! * `first_exon` / `last_exon` — strand-aware ordinal exons.
//! * `telo_cap`      — first/last k bp of every chromosome in the
//!                     lengths file. STRAND `.`, biotype `none`.
//!
//! Chromosome lengths (complement + clamping) come from
//! `vcid --chromsizes <fasta[.gz]>` — a `name\tlen` TSV. A chrom that
//! appears in the GTF but not in the lengths file is a HARD ERROR:
//! silently skipping its intergenic complement or clamping promoters
//! differently than the reader expects is exactly the silent
//! inconsistency this project refuses.
//!
//! Determinism: every HashMap is iterated through a sorted key vector,
//! exemplars are first-seen in that iteration, and the final sort is
//! the base table's byte-wise comparator. Same inputs ⇒ identical file.

use std::collections::HashMap;
use std::io::{self, BufRead, Write};

use crate::gtf::{nonempty, open_text, pack_key, parse_attrs, sanitize, unpack_key, Feature, Interner, BED_FEATURES_HEADER, N_FEATURES};

/// Parameters of the derived classes (bp). Defaults follow common
/// GENCODE analysis conventions; override via
/// `--derive=promoter:2000,downstream:2000,splice:200,telo:10000`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DeriveSpec {
    pub promoter_bp: u64,
    pub downstream_bp: u64,
    pub splice_bp: u64,
    pub telo_bp: u64,
}

impl Default for DeriveSpec {
    fn default() -> Self {
        Self { promoter_bp: 2000, downstream_bp: 2000, splice_bp: 200, telo_bp: 10_000 }
    }
}

impl DeriveSpec {
    /// Parse `key:value` comma lists. Unknown keys / bad numbers are
    /// errors (a silently-ignored `promotr:2000` typo must not look
    /// like a successful run).
    pub fn parse(s: &str) -> io::Result<DeriveSpec> {
        let mut d = DeriveSpec::default();
        for part in s.split(',').map(str::trim).filter(|p| !p.is_empty()) {
            let Some((k, v)) = part.split_once(':') else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("--derive expects key:value pairs, got {part:?}"),
                ));
            };
            let v: u64 = v.parse().map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidInput, format!("--derive bad value {part:?}"))
            })?;
            match k {
                "promoter" => d.promoter_bp = v,
                "downstream" => d.downstream_bp = v,
                "splice" => d.splice_bp = v,
                "telo" => d.telo_bp = v,
                other => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("--derive unknown key {other:?} (promoter|downstream|splice|telo)"),
                    ))
                }
            }
        }
        Ok(d)
    }
}

/// Bookkeeping printed by the CLI.
#[derive(Debug, Default)]
pub struct DerivedSummary {
    /// BED rows written (after dedup).
    pub rows: u64,
    /// Rows per feature class, indexed by discriminant.
    pub per_feature: [u64; N_FEATURES],
    /// Transcripts seen (exon-bearing or CDS-bearing).
    pub transcripts: u64,
    /// Genes seen.
    pub genes: u64,
    /// Exon lines without a transcript_id (skipped; GENCODE: none).
    pub orphan_exons: u64,
    /// Lines with a strand outside {`+`,`-`} (skipped).
    pub bad_strand: u64,
    /// Instances collapsed by dedup (shared introns etc).
    pub collapsed: u64,
}

/// One transcript's collected state (1-based GTF coordinates until
/// emit, so no shift bugs can hide in the gap arithmetic).
struct TxAcc {
    chrom: String,
    strand: u8,
    biotype: String,
    exemplar: String,
    exons: Vec<(u64, u64)>,
    has_cds: bool,
}

impl TxAcc {
    fn new(chrom: String, strand: u8, biotype: String, exemplar: String) -> Self {
        Self { chrom, strand, biotype, exemplar, exons: Vec::new(), has_cds: false }
    }
}

/// One gene's collected state; `exons` accumulates (unsorted) exons of
/// all its transcripts, merged once before `intron_all`.
struct GeneAcc {
    chrom: String,
    strand: u8,
    biotype: String,
    exemplar: String,
    /// 1-based span; (u64::MAX, 0) until first contribution.
    lo: u64,
    hi: u64,
    exons: Vec<(u64, u64)>,
}

/// Sort + merge 1-based closed intervals (input order arbitrary).
fn merge_pairs(v: &mut Vec<(u64, u64)>) {
    v.sort_unstable();
    let mut w: Vec<(u64, u64)> = Vec::with_capacity(v.len());
    for (s, e) in v.drain(..) {
        match w.last_mut() {
            Some(last) if s <= last.1 + 1 => {
                if e > last.1 {
                    last.1 = e;
                }
            }
            _ => w.push((s, e)),
        }
    }
    *v = w;
}

/// Strand byte of a line, or None (caller counts).
fn strand_of(s: &str) -> Option<u8> {
    match s.as_bytes().first() {
        Some(b'+') => Some(b'+'),
        Some(b'-') => Some(b'-'),
        _ => None,
    }
}

/// The dedup accumulator shared by every emit site — same key packing
/// and first-seen-exemplar rule as the base table, so both tables obey
/// one contract.
struct Dedup {
    chroms: Interner,
    biotypes: Interner,
    rows: HashMap<u128, (u32, u32)>,
    exemplars: Vec<String>,
    collapsed: u64,
}

impl Dedup {
    fn new() -> Self {
        Self {
            chroms: Interner::new(),
            biotypes: Interner::new(),
            rows: HashMap::new(),
            exemplars: Vec::new(),
            collapsed: 0,
        }
    }
    fn add(&mut self, chrom: &str, start: u64, end: u64, f: Feature, strand: u8, biotype: &str, exemplar: &str) -> io::Result<()> {
        let s: u32 = start.try_into().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, format!("coordinate {start} exceeds u32 on {chrom}"))
        })?;
        let e: u32 = end.try_into().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, format!("coordinate {end} exceeds u32 on {chrom}"))
        })?;
        debug_assert!(s < e, "empty derived interval must never be added");
        let ck = self.chroms.intern(chrom)?;
        let bk = self.biotypes.intern(biotype)?;
        let key = pack_key(ck, s, e, f as u8, strand, bk);
        match self.rows.get_mut(&key) {
            Some((n, _)) => {
                *n += 1;
                self.collapsed += 1;
            }
            None => {
                self.exemplars.push(sanitize(exemplar));
                let xi = (self.exemplars.len() - 1) as u32;
                self.rows.insert(key, (1, xi));
            }
        }
        Ok(())
    }
}

/// Parse `--chromsizes` TSV (`name\tlen`, `#` comments allowed).
/// Insertion order is preserved for the telo_cap pass.
pub fn read_chromsizes(path: &str) -> io::Result<(Vec<(String, u64)>, HashMap<String, u64>)> {
    let (mut reader, mut child) = open_text(path)?;
    let mut order = Vec::new();
    let mut map = HashMap::new();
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
        let t = line.trim_end();
        if t.is_empty() {
            continue;
        }
        let Some((name, len)) = t.split_once('\t') else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("chromsizes line {n}: expected 'name<TAB>len', got {t:?}"),
            ));
        };
        let len: u64 = len.trim().parse().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, format!("chromsizes line {n}: bad length"))
        })?;
        if map.insert(name.to_string(), len).is_none() {
            order.push((name.to_string(), len));
        }
    }
    if let Some(c) = child.as_mut() {
        crate::gzio::reap(c, "chromsizes decompressor")?;
    }
    Ok((order, map))
}

/// The full derivation. One streaming pass over the GTF builds the
/// transcript/gene accumulators; all classes are then computed in
/// sorted-key iteration order and written as one BED+ table.
pub fn derive(gtf_path: &str, chromsizes_path: &str, spec: &DeriveSpec, bed: &mut dyn Write) -> io::Result<DerivedSummary> {
    let mut sum = DerivedSummary::default();
    let (chrom_order, chrom_len) = read_chromsizes(chromsizes_path)?;

    // ---------- single GTF pass: accumulate ----------
    let mut txs: HashMap<String, TxAcc> = HashMap::new();
    let mut genes: HashMap<String, GeneAcc> = HashMap::new();
    {
        let (mut reader, mut child) = open_text(gtf_path)?;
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
            if cols.len() < 8 {
                return Err(io::Error::new(io::ErrorKind::InvalidData, format!("short GTF line: {line}")));
            }
            let name = cols[2];
            // Only gene/exon/CDS-like lines matter; transcript lines
            // carry no geometry the exon set does not already give.
            if name != "gene" && name != "exon" && name != "CDS" && name != "Selenocysteine" {
                continue;
            }
            let strand = match strand_of(cols[6]) {
                Some(s) => s,
                None => {
                    sum.bad_strand += 1;
                    continue;
                }
            };
            let gs: u64 = cols[3].trim_end().parse().map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, format!("bad start: {line}"))
            })?;
            let ge: u64 = cols[4].trim_end().parse().map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, format!("bad end: {line}"))
            })?;
            let a = parse_attrs(cols[7]);
            let Some(gid) = a.gene_id else { continue };
            let biotype = nonempty(a.gene_type)
                .or(nonempty(a.transcript_type))
                .unwrap_or("unknown")
                .to_string();
            let gexemplar = nonempty(a.gene_name).or(nonempty(a.gene_id)).unwrap_or("-");
            match name {
                "gene" => {
                    let g = genes.entry(gid.to_string()).or_insert_with(|| GeneAcc {
                        chrom: cols[0].to_string(),
                        strand,
                        biotype: biotype.clone(),
                        exemplar: sanitize(gexemplar),
                        lo: u64::MAX,
                        hi: 0,
                        exons: Vec::new(),
                    });
                    if gs < g.lo {
                        g.lo = gs;
                    }
                    if ge > g.hi {
                        g.hi = ge;
                    }
                }
                "exon" => {
                    let Some(tid) = a.transcript_id else {
                        sum.orphan_exons += 1;
                        continue;
                    };
                    let texemplar = nonempty(a.transcript_name)
                        .or(nonempty(a.gene_name))
                        .or(nonempty(a.transcript_id))
                        .unwrap_or("-");
                    let t = txs.entry(tid.to_string()).or_insert_with(|| {
                        TxAcc::new(
                            cols[0].to_string(),
                            strand,
                            biotype.clone(),
                            sanitize(texemplar),
                        )
                    });
                    t.exons.push((gs, ge));
                    // Gene-level exon union feeds intron_all; the gene
                    // span grows too, so GTFs missing gene lines still
                    // derive coherently.
                    let g = genes.entry(gid.to_string()).or_insert_with(|| GeneAcc {
                        chrom: cols[0].to_string(),
                        strand,
                        biotype: biotype.clone(),
                        exemplar: sanitize(gexemplar),
                        lo: u64::MAX,
                        hi: 0,
                        exons: Vec::new(),
                    });
                    g.exons.push((gs, ge));
                    if gs < g.lo {
                        g.lo = gs;
                    }
                    if ge > g.hi {
                        g.hi = ge;
                    }
                }
                _ => {
                    // CDS / Selenocysteine: only the has_cds flag.
                    let Some(tid) = a.transcript_id else { continue };
                    let t = txs.entry(tid.to_string()).or_insert_with(|| {
                        TxAcc::new(
                            cols[0].to_string(),
                            strand,
                            biotype.clone(),
                            sanitize(nonempty(a.transcript_name).or(nonempty(a.gene_id)).unwrap_or("-")),
                        )
                    });
                    t.has_cds = true;
                }
            }
        }
        if let Some(c) = child.as_mut() {
            crate::gzio::reap(c, "derive GTF decompressor")?;
        }
    }
    sum.transcripts = txs.len() as u64;
    sum.genes = genes.len() as u64;

    // Length lookup with a hard error (see module docs).
    let clen = |chrom: &str| -> io::Result<u64> {
        chrom_len.get(chrom).copied().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("chromosome {chrom:?} in GTF but not in --chromsizes file (run: vcid --chromsizes <fasta> > lengths.tsv)"),
            )
        })
    };

    let mut dd = Dedup::new();

    // ---------- per-transcript classes, sorted tx-id order ----------
    let mut tx_ids: Vec<&String> = txs.keys().collect();
    tx_ids.sort();
    for tid in tx_ids {
        let t = &txs[tid];
        if t.exons.is_empty() {
            // CDS-only transcript with no exon lines: malformed; the
            // base table never saw it either (no exon rows).
            sum.orphan_exons += 1;
            continue;
        }
        let mut ex = t.exons.clone();
        merge_pairs(&mut ex);
        let len = clen(&t.chrom)?;
        // intron: gaps between consecutive merged exon segments.
        for w in ex.windows(2) {
            let (gs, ge) = (w[0].1 + 1, w[1].0 - 1);
            if gs <= ge {
                dd.add(&t.chrom, gs - 1, ge, Feature::Intron, t.strand, &t.biotype, &t.exemplar)?;
            }
        }
        // first/last exon, strand-aware ordinal.
        let (first, last) = if t.strand == b'+' { (ex[0], ex[ex.len() - 1]) } else { (ex[ex.len() - 1], ex[0]) };
        dd.add(&t.chrom, first.0 - 1, first.1, Feature::FirstExon, t.strand, &t.biotype, &t.exemplar)?;
        dd.add(&t.chrom, last.0 - 1, last.1, Feature::LastExon, t.strand, &t.biotype, &t.exemplar)?;
        // ncRNA exons: transcripts with no CDS anywhere.
        if !t.has_cds {
            for (s, e) in &ex {
                dd.add(&t.chrom, s - 1, *e, Feature::NcRnaExon, t.strand, &t.biotype, &t.exemplar)?;
            }
        }
        // splice region: exon extended k each side, clamped to the
        // chromosome. (1-based exon [s,e] → BED [s-1,e); extend then
        // clamp; the −1/+0 BED convention keeps this exact.)
        let k = spec.splice_bp;
        for (s, e) in &ex {
            let bs = (s - 1).saturating_sub(k);
            let be = (*e).min(len).max(bs + 1);
            dd.add(&t.chrom, bs, be, Feature::SpliceRegion, t.strand, &t.biotype, &t.exemplar)?;
        }
    }

    // ---------- per-gene classes, sorted gene-id order ----------
    let mut gene_ids: Vec<&String> = genes.keys().collect();
    gene_ids.sort();
    // chrom → merged gene spans, for the intergenic complement.
    let mut gspans: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for gid in gene_ids {
        let g = &genes[gid];
        let len = clen(&g.chrom)?;
        let (bstart, bend) = (g.lo - 1, g.hi); // BED coords of the span
        gspans.entry(g.chrom.clone()).or_default().push((bstart, bend));
        // intron_all: span − union(exons of every isoform).
        if !g.exons.is_empty() {
            let mut ex = g.exons.clone();
            merge_pairs(&mut ex);
            let mut cursor = g.lo;
            for (s, e) in &ex {
                if *s > cursor {
                    dd.add(&g.chrom, cursor - 1, *s - 1, Feature::IntronAll, g.strand, &g.biotype, &g.exemplar)?;
                }
                if *e + 1 > cursor {
                    cursor = *e + 1;
                }
            }
            if cursor <= g.hi {
                dd.add(&g.chrom, cursor - 1, g.hi, Feature::IntronAll, g.strand, &g.biotype, &g.exemplar)?;
            }
        }
        // promoter / downstream, strand-aware (BED space throughout).
        let (kp, kd) = (spec.promoter_bp, spec.downstream_bp);
        let emit2 = |dd: &mut Dedup, s: u64, e: u64, f: Feature| -> io::Result<()> {
            let e = e.min(len);
            if s < e {
                dd.add(&g.chrom, s, e, f, g.strand, &g.biotype, &g.exemplar)?;
            }
            Ok(())
        };
        if g.strand == b'+' {
            emit2(&mut dd, bstart.saturating_sub(kp), bstart, Feature::Promoter)?;
            emit2(&mut dd, bend, bend.saturating_add(kd), Feature::Downstream)?;
        } else {
            emit2(&mut dd, bend, bend.saturating_add(kp), Feature::Promoter)?;
            emit2(&mut dd, bstart.saturating_sub(kd), bstart, Feature::Downstream)?;
        }
    }

    // ---------- intergenic: complement of the gene-span union ----------
    // Chromosomes in the GTF, byte-sorted for iteration determinism.
    let mut span_chroms: Vec<&String> = gspans.keys().collect();
    span_chroms.sort();
    for chrom in span_chroms {
        let len = clen(chrom)?;
        let mut sp = gspans[chrom].clone();
        merge_pairs(&mut sp); // BED merge on half-open spans
        let mut cursor: u64 = 0;
        for (s, e) in &sp {
            if *s > cursor {
                dd.add(chrom, cursor, *s, Feature::Intergenic, b'.', "none", "intergenic")?;
            }
            if *e > cursor {
                cursor = *e;
            }
        }
        if cursor < len {
            dd.add(chrom, cursor, len, Feature::Intergenic, b'.', "none", "intergenic")?;
        }
    }

    // ---------- telo caps: every chromosome in the lengths file ----------
    let kt = spec.telo_bp;
    for (chrom, len) in &chrom_order {
        if *len == 0 {
            continue;
        }
        if *len <= 2 * kt {
            // Tiny scaffold: the two caps overlap — one whole-chrom row.
            dd.add(chrom, 0, *len, Feature::TeloCap, b'.', "none", "telo_cap")?;
        } else {
            dd.add(chrom, 0, kt, Feature::TeloCap, b'.', "none", "telo_cap")?;
            dd.add(chrom, len - kt, *len, Feature::TeloCap, b'.', "none", "telo_cap")?;
        }
    }

    // ---------- deterministic order, then write ----------
    let mut sorted: Vec<(u128, u32, u32)> = dd.rows.into_iter().map(|(k, (n, x))| (k, n, x)).collect();
    sorted.sort_by(|a, b| {
        let (c1, s1, e1, f1, st1, b1) = unpack_key(a.0);
        let (c2, s2, e2, f2, st2, b2) = unpack_key(b.0);
        f1.cmp(&f2)
            .then_with(|| dd.chroms.name(c1).cmp(dd.chroms.name(c2)))
            .then(s1.cmp(&s2))
            .then(e1.cmp(&e2))
            .then(st1.cmp(&st2))
            .then_with(|| dd.biotypes.name(b1).cmp(dd.biotypes.name(b2)))
    });
    sum.rows = sorted.len() as u64;
    sum.collapsed = dd.collapsed;

    writeln!(bed, "{BED_FEATURES_HEADER}")?;
    for (i, (key, parents, xi)) in sorted.iter().enumerate() {
        let (ck, start, end, f, strand, bk) = unpack_key(*key);
        sum.per_feature[f as usize] += 1;
        writeln!(
            bed,
            "{}\t{start}\t{end}\t{}\t{}\t{}\t{}\t{}\t{parents}\t{}",
            dd.chroms.name(ck),
            i + 1,
            (*parents).min(1000),
            strand as char,
            Feature::all()[f as usize].as_str(),
            dd.biotypes.name(bk),
            dd.exemplars[*xi as usize],
        )?;
    }
    Ok(sum)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(tag: &str, content: &str) -> String {
        static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let p = std::env::temp_dir().join(format!("vcid_drv_{}_{}_{tag}", std::process::id(), n));
        std::fs::write(&p, content).unwrap();
        p.to_str().unwrap().to_string()
    }

    fn run(gtf: &str, sizes: &str, spec: &DeriveSpec) -> (DerivedSummary, Vec<String>) {
        let gp = fixture("gtf", gtf);
        let sp = fixture("sizes", sizes);
        let mut buf: Vec<u8> = Vec::new();
        let sum = derive(&gp, &sp, spec, &mut buf).unwrap();
        std::fs::remove_file(gp).ok();
        std::fs::remove_file(sp).ok();
        let text = String::from_utf8(buf).unwrap();
        let mut it = text.lines();
        assert_eq!(it.next().unwrap(), BED_FEATURES_HEADER);
        (sum, it.map(String::from).collect())
    }

    // chrT len 1000; + gene 100..300, T1 exons 100-149,201-250 (+CDS),
    // T2 exons 100-250 (contiguous, no intron). chrU len 500; − gene
    // 200..400 single isoform exons 200-250,350-400.
    fn mini() -> (String, String) {
        let gtf = "\
chrT\tT\tgene\t100\t300\t.\t+\t.\tgene_id \"G1\"; gene_type \"protein_coding\"; gene_name \"GENEA\";
chrT\tT\texon\t100\t149\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_type \"protein_coding\"; transcript_name \"GENEA-201\";
chrT\tT\texon\t201\t250\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_type \"protein_coding\"; transcript_name \"GENEA-201\";
chrT\tT\tCDS\t110\t240\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_type \"protein_coding\";
chrT\tT\texon\t100\t250\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_type \"protein_coding\"; transcript_name \"GENEA-202\";
chrT\tT\tCDS\t110\t240\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_type \"protein_coding\";
chrU\tT\tgene\t200\t400\t.\t-\t.\tgene_id \"G2\"; gene_type \"lncRNA\"; gene_name \"GENEB\";
chrU\tT\texon\t200\t250\t.\t-\t.\tgene_id \"G2\"; transcript_id \"U1\"; gene_type \"lncRNA\"; transcript_name \"GENEB-201\";
chrU\tT\texon\t350\t400\t.\t-\t.\tgene_id \"G2\"; transcript_id \"U1\"; gene_type \"lncRNA\"; transcript_name \"GENEB-201\";
";
        let sizes = "chrT\t1000\nchrU\t500\n";
        (gtf.to_string(), sizes.to_string())
    }

    fn rows_with<'a>(rows: &'a [String], f: &str) -> Vec<&'a String> {
        rows.iter().filter(|r| r.contains(&format!("\t{f}\t"))).collect()
    }

    #[test]
    fn introns_are_transcript_scoped_gaps() {
        let (gtf, sizes) = mini();
        let (_, rows) = run(&gtf, &sizes, &DeriveSpec::default());
        let intr = rows_with(&rows, "intron");
        // T1 gap 1-based 150..200 → BED [149,200). T2 has no gap.
        // chrU − strand gap 251..349 → BED [250,349) (half-open!).
        assert_eq!(intr.len(), 2, "one intron per spliced transcript: {:?}", intr);
        let intr_t: Vec<&String> = intr.clone().into_iter().filter(|r| r.starts_with("chrT")).collect();
        assert_eq!(intr_t.len(), 1);
        let c: Vec<&str> = intr_t[0].split('\t').collect();
        assert_eq!((c[0], c[1], c[2], c[5]), ("chrT", "149", "200", "+"));
        let intr_u: Vec<&String> = intr.into_iter().filter(|r| r.starts_with("chrU")).collect();
        assert_eq!(intr_u.len(), 1);
        let c: Vec<&str> = intr_u[0].split('\t').collect();
        assert_eq!((c[1], c[2], c[5]), ("250", "349", "-"));
    }

    #[test]
    fn intron_all_is_span_minus_all_isoform_exons() {
        let (gtf, sizes) = mini();
        let (_, rows) = run(&gtf, &sizes, &DeriveSpec::default());
        let all = rows_with(&rows, "intron_all");
        // G1: union exons 100..250, span 100..300 → one tail gap
        // 251..300 → BED [250,300). The T1-only intron 150..200 is NOT
        // intron_all (T2 exonicises it).
        let g1: Vec<&String> = all.into_iter().filter(|r| r.starts_with("chrT")).collect();
        assert_eq!(g1.len(), 1);
        let c: Vec<&str> = g1[0].split('\t').collect();
        assert_eq!((c[1], c[2]), ("250", "300"));
    }

    #[test]
    fn promoter_and_downstream_follow_strand() {
        let (gtf, sizes) = mini();
        let spec = DeriveSpec { promoter_bp: 50, downstream_bp: 60, splice_bp: 200, telo_bp: 10_000 };
        let (_, rows) = run(&gtf, &sizes, &spec);
        let prom = rows_with(&rows, "promoter");
        // + gene: [99−50, 99) = [49,99).
        let p: Vec<&String> = prom.clone().into_iter().filter(|r| r.starts_with("chrT")).collect();
        assert_eq!(p.len(), 1);
        let c: Vec<&str> = p[0].split('\t').collect();
        assert_eq!((c[1], c[2]), ("49", "99"));
        // − gene: promoter is ABOVE the span end: [400, 450).
        let p: Vec<&String> = prom.clone().into_iter().filter(|r| r.starts_with("chrU")).collect();
        let c: Vec<&str> = p[0].split('\t').collect();
        assert_eq!((c[1], c[2], c[5]), ("400", "450", "-"));
        // downstream mirrors: + gene [300,360), − gene [139,199).
        let ds = rows_with(&rows, "downstream");
        let c: Vec<&str> = ds.iter().find(|r| r.starts_with("chrT")).unwrap().split('\t').collect();
        assert_eq!((c[1], c[2]), ("300", "360"));
        let c: Vec<&str> = ds.iter().find(|r| r.starts_with("chrU")).unwrap().split('\t').collect();
        assert_eq!((c[1], c[2]), ("139", "199"));
    }

    #[test]
    fn intergenic_is_dot_stranded_complement() {
        let (gtf, sizes) = mini();
        let (_, rows) = run(&gtf, &sizes, &DeriveSpec::default());
        let ig = rows_with(&rows, "intergenic");
        // chrT [0,99) + [300,1000); chrU [0,199) + [400,500).
        assert_eq!(ig.len(), 4, "two complements per chrom: {ig:?}");
        for r in &ig {
            let c: Vec<&str> = r.split('\t').collect();
            assert_eq!(c[5], ".", "intergenic carries '.' strand");
            assert_eq!(c[7], "none", "intergenic biotype is 'none'");
        }
        let t0: Vec<&String> = ig.into_iter().filter(|r| r.starts_with("chrT")).collect();
        assert!(t0.iter().any(|r| r.contains("\t0\t99\t")));
        assert!(t0.iter().any(|r| r.contains("\t300\t1000\t")));
    }

    #[test]
    fn telo_caps_merge_on_tiny_chromosomes() {
        let sizes = "chrT\t1000\nchrU\t500\n";
        let gtf = "\
chrT\tT\tgene\t100\t300\t.\t+\t.\tgene_id \"G1\"; gene_type \"x\"; gene_name \"GENEA\";
chrU\tT\tgene\t200\t400\t.\t-\t.\tgene_id \"G2\"; gene_type \"x\"; gene_name \"GENEB\";
";
        let spec = DeriveSpec { promoter_bp: 50, downstream_bp: 50, splice_bp: 200, telo_bp: 100 };
        let (_, rows) = run(gtf, sizes, &spec);
        let tc = rows_with(&rows, "telo_cap");
        // chrT: two caps [0,100),[900,1000); chrU two as well (500>200).
        assert_eq!(tc.len(), 4);
        // shrink chroms: 150-len chrom with telo 100 → single whole row.
        let (_, rows) = run(
            "chrZ\tT\tgene\t10\t20\t.\t+\t.\tgene_id \"G\"; gene_type \"x\"; gene_name \"Z\";\n",
            "chrZ\t150\n",
            &spec,
        );
        let tc: Vec<&String> = rows_with(&rows, "telo_cap");
        assert_eq!(tc.len(), 1, "overlapping caps merge to one whole-chrom row");
        assert!(tc[0].contains("\t0\t150\t"));
    }

    #[test]
    fn ncrna_exons_only_without_cds() {
        let (gtf, sizes) = mini();
        let (_, rows) = run(&gtf, &sizes, &DeriveSpec::default());
        let nc = rows_with(&rows, "ncRNA_exon");
        // Only the chrU lncRNA transcript has no CDS: 2 exons.
        assert_eq!(nc.len(), 2, "{nc:?}");
        assert!(nc.iter().all(|r| r.starts_with("chrU")));
    }

    #[test]
    fn first_last_exon_follow_strand() {
        let (gtf, sizes) = mini();
        let (_, rows) = run(&gtf, &sizes, &DeriveSpec::default());
        let fe = rows_with(&rows, "first_exon");
        // T1 (+): first 100..149 → BED [99,149). U1 (−): first is the
        // HIGH-coordinate exon 350..400 → BED [349,400).
        assert!(fe.iter().any(|r| r.starts_with("chrT") && r.contains("\t99\t149\t")));
        assert!(fe.iter().any(|r| r.starts_with("chrU") && r.contains("\t349\t400\t")));
        let le = rows_with(&rows, "last_exon");
        assert!(le.iter().any(|r| r.starts_with("chrU") && r.contains("\t199\t250\t")));
    }

    #[test]
    fn determinism_dense_fids_and_block_order() {
        let (gtf, sizes) = mini();
        let (_, a) = run(&gtf, &sizes, &DeriveSpec::default());
        let (_, b) = run(&gtf, &sizes, &DeriveSpec::default());
        assert_eq!(a, b, "same input ⇒ identical derived rows");
        for (i, r) in a.iter().enumerate() {
            assert_eq!(r.split('\t').nth(3).unwrap(), (i + 1).to_string());
        }
        // Derived blocks contiguous & in discriminant order among the
        // classes present; the global non-decreasing check below is
        // the strict form of "block order".
        let order: Vec<u8> = a
            .iter()
            .map(|r| Feature::from_name(r.split('\t').nth(6).unwrap()).unwrap() as u8)
            .collect();
        for f in Feature::all().iter().filter(|f| f.is_derived()) {
            let idx: Vec<usize> = order.iter().enumerate().filter(|(_, x)| **x == *f as u8).map(|(i, _)| i).collect();
            if idx.is_empty() {
                continue;
            }
            assert_eq!(idx.len(), idx.last().unwrap() - idx.first().unwrap() + 1, "{} contiguous", f.as_str());
        }
        // discriminants strictly non-decreasing overall:
        for w in order.windows(2) {
            assert!(w[0] <= w[1]);
        }
    }

    #[test]
    fn missing_chrom_in_sizes_is_hard_error() {
        let gtf = "chrQ\tT\tgene\t10\t20\t.\t+\t.\tgene_id \"G\"; gene_type \"x\"; gene_name \"Q\";\n";
        let gp = fixture("gtf", gtf);
        let sp = fixture("sizes", "chrT\t1000\n");
        let mut buf: Vec<u8> = Vec::new();
        let e = derive(&gp, &sp, &DeriveSpec::default(), &mut buf).unwrap_err();
        assert!(e.to_string().contains("chrQ"), "names the missing chrom: {e}");
        assert!(buf.is_empty());
        std::fs::remove_file(gp).ok();
        std::fs::remove_file(sp).ok();
    }

    #[test]
    fn spec_parses_defaults_custom_and_errors() {
        assert_eq!(DeriveSpec::parse("").unwrap(), DeriveSpec::default());
        let d = DeriveSpec::parse("promoter:500,telo:99").unwrap();
        assert_eq!((d.promoter_bp, d.telo_bp, d.splice_bp), (500, 99, 200));
        assert!(DeriveSpec::parse("promotr:500").is_err(), "typo key refused");
        assert!(DeriveSpec::parse("promoter").is_err(), "missing :value refused");
        assert!(DeriveSpec::parse("promoter:-5").is_err());
    }

    #[test]
    fn shared_introns_dedup_with_n_parents() {
        // Two transcripts of the same gene with the SAME intron: the
        // derived row carries n_parents 2.
        let gtf = "\
chrT\tT\tgene\t100\t300\t.\t+\t.\tgene_id \"G1\"; gene_type \"x\"; gene_name \"GENEA\";
chrT\tT\texon\t100\t149\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_type \"x\";
chrT\tT\texon\t201\t250\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_type \"x\";
chrT\tT\texon\t100\t149\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_type \"x\";
chrT\tT\texon\t201\t250\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_type \"x\";
";
        let (_, rows) = run(gtf, "chrT\t1000\n", &DeriveSpec::default());
        let intr = rows_with(&rows, "intron");
        assert_eq!(intr.len(), 1);
        assert!(intr[0].ends_with("\t2\tGENEA-201") || intr[0].contains("\t2\t"), "n_parents=2: {}", intr[0]);
    }

    // Compile-time mirror of the strand contract of this module:
    // '.' appears ONLY for Intergenic/TeloCap.
    #[test]
    fn dot_strand_classes_are_exactly_the_unstranded_ones() {
        assert!(!Feature::Intergenic.frame_bearing());
        assert!(!Feature::TeloCap.frame_bearing());
        for f in Feature::all() {
            if f.is_derived() && !matches!(f, Feature::Intergenic | Feature::TeloCap) {
                assert!(f.frame_bearing(), "{} must be frame-bearing", f.as_str());
            }
        }
        let _ = crate::gtf::N_BASE_FEATURES;
    }
}
