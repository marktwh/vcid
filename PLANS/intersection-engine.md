# Plan: Intersection Engine (`vcid --intersect`)

Status: **implemented 2026-12-06** — `src/derive.rs` + `src/intersect.rs`
+ `--chromsizes` in `fasta.rs`/`main.rs`; 73 tests green. Genome-scale
artifacts: `genomes/GRCh38.p14.chromsizes.tsv` (706 records, 6.6 s),
`out/gencode50_derived.bed.gz` (3,785,127 rows; base table re-verified
byte-identical after the `parse_attrs` frame-prefix fix). Validation
harness `out/oracle_chr21.sh` (bedtools, per-stratum exact key-set diff).

## Purpose
Intersect the tract BED stream (`--discover` output, ~746 M rows on
GRCh38, period-major) with the annotation tables (`--gtf2bed` output,
2.75 M dedup rows, plus a derived table). Answers: "how many n=3 tracts
are contained in protein_coding genes", "which ACT tracts sit in exons",
"all tracts within chr7:55.0–55.2 Mb", per-strand rna_frame everywhere.

Design invariants (inherited, non-negotiable):
- std-only, streaming, constant-memory over tracts (feature tables
  resident: ~5 M rows ≈ 200–400 MB).
- deterministic: single-threaded passes; map-backed outputs dumped in
  sorted key order; stream-backed outputs in input order.
- gz via the existing pigz/gzip child-process ladder only.

## Relation algebra (agreed)
Half-open intervals everywhere. For tract t, feature f (must
`t.start < f.end && f.start < t.end` to interact at all):
- `contained` — f.start ≤ t.start && t.end ≤ f.end
- `contains`  — t.start ≤ f.start && f.end ≤ t.end  (only 3-bp codon-scale
  features can participate; biologically the "expansion swallowed a codon" class)
- `partial`   — intersects, neither contains the other (boundary straddle;
  ~4–7 M pairs genome-wide vs 0.8–1.4 B contained pairs)
The three are **disjoint and exhaustive** over overlap: consumers may
concatenate strata with no dedup. Every output row/file carries `relation`.

## Strand / rna_frame
- Feature tables may carry strand `.` (unstranded: intergenic, telo_cap).
  `.` matches any tract strand; its rna_frame is `na`.
- Otherwise `rna_frame = same` iff tract_strand == feature_strand else `opp`.
  Transcript-scoped classes (transcript, exon, CDS, UTR5/3, codons,
  Selenocysteine, intron*, ncRNA_exon, first/last_exon, promoter,
  downstream, splice_region) are frame-bearing; gene too. Cube/pairs carry
  the value per row.

## Components

### A. `--chromsizes <fasta[.gz]>` (new mode, fasta.rs)
Stream FASTA records, print `name\tlen` for every record (counting bases,
not trusting deflines). Needed by `--derive` for intergenic complement and
telomere caps. One genome pass (~1–2 min single core).

### B. Derived feature table (`--gtf2bed --derive[=spec] --chromsizes F`)
Written beside the base table as `{prefix}_derived.bed.gz`, same 10-column
schema + dense fid, own sort block, `.` strand only for intergenic/telo_cap.
Class algebra computed **inside the GTF passes** (the deduped base table
has lost transcript↔exon links, so derivation reads the GTF itself):

| class | rule | strand | biotype |
|---|---|---|---|
| `intron` | gap between consecutive exons of a transcript | parent | parent gene |
| `intron_all` | gene span − union(exons of all isoforms of that gene) | gene | gene |
| `intergenic` | chromosome − union(all gene spans) | `.` | `none` |
| `promoter` | [TSS−k, TSS) strand-aware (k=promoter_bp, default 2000) | gene | gene |
| `downstream` | [TES, TES+k) strand-aware (default 2000) | gene | gene |
| `splice_region` | ±k of every exon boundary (default 200) | transcript | gene |
| `ncRNA_exon` | exon rows of transcripts with no CDS box | transcript | gene |
| `first_exon` / `last_exon` | strand-aware ordinal exon of transcript | transcript | gene |
| `telo_cap` | first/last telo_bp bases (default 10 000) of every chromosome in the lengths file | `.` | `none` |

Dedup key / exemplar / sort: exactly the base-table rules. Spec string:
`--derive=promoter:2000,downstream:2000,splice:200,telo:10000`.
Rollup note: `intron_any` = interval-merge of `intron` (a post-op, not a
stored class).

Pass-1 additions: per-transcript exon lists, per-gene merged exon union,
gene-span table (RAM estimate +~300 MB — fine; document measured peak).

### C. Intersect engine (`--intersect`, new module intersect.rs)
CLI sketch:
```
vcid --intersect <tracts.bed[.gz]> --features <a.bed.gz> [--features <b.bed.gz> ...]
     [--period N] [--feature NAME ...] [--biotype NAME ...]
     [--region chrom:start-end] [--relation contained|partial|contains|any]
     [--rna-frame same|opp|na] [--cube] [--annotate] [--pairs]
     [--out-prefix P]
```
- Index: both feature tables → per-chromosome array sorted by (start,end)
  with prefix-max-end; biotype/feature interned to u32/u8.
- Single streaming pass over the tract BED (skips `#` header); per tract:
  binary-search probe, enumerate interacting features, classify relation.
- Modes (composable; none given = `--cube`):
  - `--cube`   → `{P}_cube.csv.gz`: counts per
    (period, feature, biotype, relation, rna_frame[, chrom if --by-chrom]),
    DISTINCT tracts per cell (per-tract cell dedup), dumped sorted.
    Est. ~170 k cells / 13 MB; answers all "how many" queries with no re-run.
  - `--annotate` → `{P}_annotate.bed.gz`: tract BED verbatim in input
    order + 6 appended columns: `match_any_mask` `match_in_mask`
    (hex bitfields over the 19 feature classes), `match_count`,
    `tx_same` `tx_opp` (0/1 frame flags), `exemplar` (first gene-class
    exemplar or `.`). Same order as input → joinable by line.
  - `--pairs`  → `{P}_pairs.bed.gz`: one row per matched (tract, feature)
    pair after filters, columns: tract 9 + `fid feature biotype
    f_strand relation rna_frame`. Genome-wide allowed but opt-in
    (~2–3 B rows, est. 9–24 GB gz); region-scoped is the normal use.
- Filters apply to pairs and cube; period/region filters also pre-screen
  tract lines; annotate ignores relation/frame filters (documents all).
- Determinism: cube dump sorted by key bytes; stream modes preserve input
  order; no HashMap iteration in output paths.

### D. Verification
1. Unit tests (fixtures): derivation (intron gaps both strands,
   intron_all, intergenic `.` strand + chrom-edge intervals, promoter
   wrap-clamp, splice ±k, ncRNA_exon, first/last exon ordinal, telo caps,
   dedup/exemplars); relation algebra (contained/partial/contains,
   half-open edge-touch = no interaction); rna_frame incl. `.`→na; cube
   per-tract dedup; annotate masks; gz round-trip.
2. Structural battery on GENCODE derived table (dense fid, dup-key 0,
   strand legality incl. `.` only on intergenic/telo_cap, start<end).
3. **bedtools oracle** (install `bedtools` via apt — user-visible
   install, battle-tested independent implementation): chr21 slice of the
   tract stream vs feature+derived tables; `bedtools intersect -f 1.0`
   ≈ our `contained`, strict-vs-strict ≈ `partial`, totals reconciled to
   exact counts.
4. Independent Python brute force on a 1 Mb window (both engines' pair
   sets vs O(n·m) check).
5. Pilot numbers reported: measured pair multiplicities replace the
   planning estimates in README/handoff.

### E. Docs
README mode section + derived-class table; AGENTS.md state; handoff doc
new artifacts; memory update.

## Out of scope (deferred, documented)
- Composition fractions per tract in annotate mode (spans detail).
- `transcripts.bed.gz` BED12 table.
- pola.rs analytics layer (separate Protocol-B proposal later).
- Cytoband/centromere classes (external coordinate table, same schema).

## Order of work
A chromsizes → B derive (+tests) → C engine (+tests) → GENCODE derived
build → chr21 bedtools oracle + python spot-check → full-genome
cube+annotate run → docs.
