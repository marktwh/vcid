[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25032507.svg)](https://doi.org/10.5281/zenodo.25032507)

# vcid — deterministic ids for canonical paired repeat vectors

This crate solves one problem: **the id of a Vec1 must be a pure
function of the Vec1 itself**, at every repeat-unit length n, so that
two genomes scanned completely independently mint *identical* ids for
an identical novel Vec1 — with no shared registry, no encounter order,
and no generation of any library. On top of that determinism, ids are
byte-compact for short vectors and grow more slowly than the vectors
themselves (in bits; see the economy table below).

It is the designated successor of the v1 id scheme in
`../paired_vectors/src/idalloc.rs` (block + discovery serial), which
was deterministic only against a persisted library: two genomes
discovering the same novel Vec1 would mint different ids.

## The scheme

```
id(w) = LB(n) + rank(ĉ) + 1          ĉ = orbit_key(w),  n = |w|
```

* `orbit_key` (copied from `paired_vectors::canonical`): primitive
  root → least rotation → lexicographic winner against the
  reverse-complement side. All 2n rotational/chiral encounter forms of
  a pattern map to one canonical word.
* `rank(ĉ)` = number of **primitive Lyndon words of length n smaller
  than ĉ**, computed **without generation** via the O(n²) ranking
  algorithm of Sawada & Williams, *Practical Algorithms to Rank
  Necklaces, Lyndon Words, and de Bruijn Sequences*
  (https://socs.uoguelph.ca/~sawada/papers/ranking.pdf ; counting
  identity due to Kociumaka, Radoszewski & Rytter, CPM 2014).
* `LB(n) = Σ_{i<n} P(i)/i` = the number of primitive Lyndon words of
  all shorter lengths — a length-block base, so ids of different n
  never collide and shorter vectors keep smaller ids.
* Ids are `u128` (n ≤ 62) and stored with LEB128 varints.

Everything else (`alphabet`, `formula`, `lyndon`, `pairing`, the
canonicalisation) is copied wholesale from `paired_vectors`.

Dependency policy (user decision 2026-12-05): std-only by default;
external crates require per-use user approval via Protocol B — see
`../AGENTS.md`. The id-determinism guarantee above is the absolute
guard: approved dependencies must never enter a deterministic path.

### Why ranks over primitive Lyndon words, not over canonical vectors

Canonical vectors are the primitive Lyndon words ℓ with ℓ ≤ κ(ℓ)
(mirror-side least rotation). Counting only the canonical ones below
an arbitrary bound requires counting orbits that straddle the cut —
no closed form is known. The full Lyndon rank is polynomial, and the
cost is **exactly one density bit**: the block holds 2·B(n) entries
(mirrors pair off), so ids sit ~1 bit above the dense-orbit optimum
and within a couple of bits of the counting floor
log₂ B(n) ≈ 2n − log₂(6n). No injective scheme can asymptotically do
better than 2n − log₂(2n) bits.

A tempting Burnside digit-DP against the infinite bound (`{x : x^ω < α^ω}`)
does **not** work — that set is not rotation-invariant — and the
paper's Möbius/T identity is only valid for necklace bounds (raw
non-necklace bounds are not even divisible by n, e.g. `CA`); both
traps are exercised by the test suite and documented in `rank.rs`.

## Verification (all green: 27 tests, `cargo test`)

* **Exhaustive oracle**: for every bound word at n ≤ 6 (all 4ⁿ,
  including non-necklace bounds), `#{primitive Lyndon ℓ < bound}` from
  the ported algorithm equals brute-force enumeration — this is the
  independent oracle; the closed form P(n)/n checks the block sizes;
  the generator checks canonical ordering.
* **Prefix counts** vs brute force at n ≤ 5 (the unrank machinery).
* **Round-trip** unrank→rank over the *whole* block for n ≤ 5 and
  random ranks n ≤ 12; id→word→id over the entire generated library
  n ≤ 9.
* **Determinism**: every rotation and every revcomp-rotation of every
  library word (n ≤ 7) and of random primitive words at n = 12, 18, 24
  mints exactly one id — with a `checked ≥ 25` guard so a weak RNG
  can never make the sweep vacuous (an LCG's low bits mod 4 have
  period 4: the first version silently skipped *all* draws at
  n ∈ {12, 24}; the symbols now come from the high bits and the
  assertion proves the sweep did real work).
* **Primitivity**: powers (`AA`, `ACAC`, `GCGCGCGC`) mint no id —
  `orbit_key(w).len() == n` is *not* a primitivity test (the v1 pitfall,
  re-armed as a test here).

## Byte economy (measured, `--sizes`)

| n | max id bits | varint B | packed Vec1 B | ACGT text B |
|---|---|---|---|---|
| 4 | 7 | 1 | 1 | 4 |
| 8 | 14 | 2 | 2 | 8 |
| 12 | 21 | 3 | 3 | 12 |
| 16 | 29 | 5 | 4 | 16 |
| 24 | 44 | 7 | 6 | 24 |
| 32 | 60 | 9 | 8 | 32 |
| 60 | 115 | 17 | 15 | 60 |

* **Bits**: max id needs `2n − log₂(2n) − O(1)` bits — strictly fewer
  than the packed vector's `2n` bits for every n ≥ 3, by a margin that
  grows (this is the precise sense of "grows more slowly than the
  Vec1"; asserted in `id_bits_below_word_bits`).
* **Bytes**: varint ids beat any textual representation of the vector
  ~3.5× and grow ~3.5× more slowly. Against a *bit-packed* vector the
  varint's 7-per-8 efficiency can cost one extra byte at some n
  (e.g. n = 16: 5 B vs 4 B); if that matters, store the id as a
  packed bitfield — the scheme is bit-identical either way.
  Varints remain right for self-delimiting streams (tract lists).

## CLI

```
cargo run --release -- --self-test     # exhaustive oracles + determinism sweep
cargo run --release -- --sizes         # economy table above
cargo run --release -- --mint          # same id from 3 encounter forms + n=27 free-rank demo
cargo run --release -- --table <n≤8>   # id,Vec1 CSV with the new ids
cargo run --release -- --id <ACGT>     # mint one id (works at any n ≤ 62, no table)
cargo run --release -- --decode <id>   # id → Vec1 by pure unranking
cargo run --release -- --discover <fasta[.gz]> [--gap K] [--nmax N]
                       [--out-prefix P] [--no-bed] [--chromosomes-only] [--gz]
                                       # grow a library by scanning with
                                       # increasing n; stop after K
                                       # consecutive empty periods; .gz
                                       # input decompressed in-process
                                       # (--gz gzips the BED the same
                                       # way, parallel embedded members)
cargo run --release -- --gtf2bed <gtf[.gz]> [--out-prefix P]
                                       # GENCODE-style GTF → ONE deduped
                                       # typed feature BED+ (always gzip:
                                       # <P>_features.bed.gz) for tract
                                       # intersection; UTR split into
                                       # UTR5/UTR3; strand preserved in
                                       # column 6 (never canonicalised)
```

## Feature table (`--gtf2bed`)

`gtf.rs` converts an annotation GTF into `features.bed.gz`:
one row per unique `(chrom, start, end, strand, feature, biotype)` —
GTF repeats the same interval once per transcript (exon 77 %, CDS 87 %
duplicate), so dedup makes intersect counting correct by construction;
the collapsed multiplicity is kept in `n_parents`. Columns:
`chrom start end fid score strand feature biotype n_parents exemplar`
with `feature` ∈ {gene, transcript, exon, CDS, UTR5, UTR3,
start_codon, stop_codon, Selenocysteine} (the generic GTF `UTR` is
classified 5′/3′ against the transcript's CDS bounding box; refusal,
not guessing, if that is impossible). Coordinates are shifted to the
tract BED's 0-based half-open convention, so containment is
`f.start ≤ t.start && t.end ≤ f.end` on both sides. Output is
deterministic: same GTF in ⇒ byte-identical file out. Verified on
GENCODE v50 primary assembly against an independent Python oracle:
11,254,876 lines → 2,752,601 rows, key sets byte-identical.

```
cargo run --release -- --gtf2bed <gtf[.gz]> [--out-prefix P] \
                       [--derive[=spec]] --chromsizes <chromsizes.tsv>
cargo run --release -- --chromsizes <fasta[.gz]>        # name<TAB>bases
cargo run --release -- --intersect <tracts.bed[.gz]> --features <F> \
                       [--features <G>] [--period N] [--feature NAME] \
                       [--biotype NAME] [--region chr:s-e] \
                       [--relation contained|partial|contains] \
                       [--rna-frame same|opp|na] \
                       [--cube] [--annotate] [--pairs] [--by-chrom] \
                       [--out-prefix P]
```

## Derived classes (`--derive`)

Ten feature classes are not stated in the GTF but are algebraically
derived from it (plus a chromosome-length axis from `--chromsizes`,
itself streamed from any FASTA in ~7 s). `--derive` writes a second
table `<P>_derived.bed.gz` with the identical 10-column feature schema
and its own dense `fid`s, so the intersection engine never learns what
an intron *is* — it sees typed intervals:

| class | definition (strand-referenced) |
|---|---|
| `intron` | per-transcript gaps between consecutive exons |
| `intron_all` | gene span minus the union of ALL isoform exons (conservative) |
| `intergenic` | complement of the gene union per chromosome; strand `.` |
| `promoter` | `--promoter` bp (default 2000) upstream of each gene 5′ end |
| `downstream` | `--downstream` bp (default 2000) past each gene 3′ end |
| `splice_region` | `--splice` bp (default 200) around exon–intron junctions |
| `ncRNA_exon` | exons of transcripts with no CDS anywhere |
| `first_exon` / `last_exon` | strand-referenced terminal exons |
| `telo_cap` | `--telo` bp (default 10000) at each chromosome end; `.` |

`--derive=promoter:1000,splice:100` overrides the window spec. Strand
matters: a −-strand gene's promoter is the interval ABOVE its
annotation start, and `intron` is computed on the transcript's exon
list before any coordinate sort. GENCODE v50: 3,785,127 derived rows
in ~14 s (peak RSS ≈ base table + exon lists; fits the 5 GiB sandbox).

## Intersection engine (`--intersect`)

Streaming single pass over the tract BED against a resident, per-chrom
interval index (`(start,end,feature)` sorted + prefix-max-end cutoff;
base ∪ derived tables ≈ 6.5 M rows). Half-open geometry: touching
edges do NOT interact. Every interacting (tract, feature) pair falls
into exactly ONE relation stratum — `contained` (tract inside feature,
first-match rule: an equal span is containment), `partial` (strict
overlap both ways), `contains` (whole feature swallowed — only
codon-sized classes can participate) — so "containment + overlap" is
plain concatenation, no dedup. Outputs:

* `--cube` (default): `<P>_cube.csv.gz` — counts of DISTINCT tracts
  per `(period, feature, biotype, relation, rna_frame[, chrom])`.
* `--annotate`: `<P>_annotate.bed.gz` — every tract line extended with
  a containment-class bitmask per feature type, in-class bitsets,
  match count, transcript-spanned flags by rna frame, exemplar.
* `--pairs`: `<P>_pairs.bed.gz` — one row per interaction: the tract's
  9 columns verbatim, then `fid, feature, biotype, feature_strand,
  relation, rna_frame` (the tract's own strand is already its column 6;
  15 columns total). Pair-level containment is 3–10× the tract count
  genome-wide (~1.25 B rows on chr21 alone), so scope it with
  `--region` / `--period` unless you want the ~121 GB version.

`rna_frame = xor(tract strand, feature strand)` is the tract↔RNA
frame; `intergenic`/`telo_cap` carry `.` strand and frame `na`
(`--rna-frame na` isolates them — a free coordinate-only control).
Validation harness `out/oracle_chr21.sh` compares the engine
pair-for-pair against bedtools (three fraction modes, exact sorted
key-set diff per stratum).


## Discovery scan (`--discover`)

`discover.rs` implements the grow-the-library experiment: one linear
pass per period n = 1, 2, 3, … (shift-compare match runs), maximal
regions only, ≥ 2 units, minimal period only; every distinct vector
gets its deterministic id on the spot — no classifier, no registry.
The loop stops after `--gap` consecutive empty periods (default 3) or
at `--nmax` (default 62, the u128 block ceiling) and always reports
WHICH fired. Outputs: `<P>_library.csv` (`id,n,Vec1`, sorted by id)
and `<P>_tracts.bed` (typed BED+, see below; `--gz` writes
`<P>_tracts.bed.gz`). FASTA inputs ending in `.gz` are decompressed
in-process (`gzio.rs`: embedded `flate2`/miniz_oxide, multi-member
aware; `MultiGzDecoder`): the decoder surfaces truncation or a bad
CRC32/ISIZE as a hard error with the file name, so a corrupt/truncated
gz can never pass as a silently short genome. Writing `--gz` runs the
embedded compressor on worker threads as a sequence of complete
gzip members (RFC 1952 §2.2) — multithreaded, still standard `.gz`,
and byte-for-byte a pure function of the input at any thread count.
No child processes anywhere: the same binary works on a bare Windows
box (`x86_64-pc-windows-gnu`, static CRT). `--chromosomes-only` keeps
only true chromosomes (`chr1`–`chr22`, `chrX`, `chrY`, `chrM`),
rejecting ALT contigs, patch scaffolds, unplaced records and chrEBV.

Cost is one pass per period (~30 Mb scanned in 0.03 s per period on
the test genome), so the stop rule optimises only the cheap tail —
and it can genuinely MISS a long-period array sitting behind ≥ K
empty periods (the report prints this caveat; tests
`stop_rule_halts_on_random_and_reports_reason` and
`gap_size_trades_completeness_for_cost` pin both behaviours). Two
genomes scanned with this mode mint identical library rows for shared
novel vectors, verified end-to-end: the same planted 24-mer produced
`7066858341720,24,AAATTGGCTAACGTTCGATCCAGC` in both libraries.

The tracts table keeps **BED6 column order** (`chrom start end name
score strand`, so bedtools/UCSC parse it unchanged) plus three BED+
extension columns: `period copies offset`, all typed scalars behind a
`#`-prefixed header line (bedtools ignores it; `polars` reads with
`comment = "#"`). `name` is the integer id itself — the Vec1 decodes
by pure unranking, no lookup join required. `score` is the display
copy count capped at 1000; the true count lives uncapped in `copies`.
On the 30 Mb demo this cut the file 394 MB → **244 MB** (−38 %)
versus the old string-packed `TRCT;id=…;p=…` names, with zero
information lost (`bed_rows_are_typed_scalars_round_trip` re-parses
every field). What remains per row is mostly the decimal coordinates
themselves — further shrinkage would mean dropping a required BED
column (breaking convention) or the derivable ones; in memory polars
dictionary-encodes `chrom` and column-types the rest, so the loaded
frame is smaller than either file regardless.

Tract decode contract (start-anchored): forward
`seq[start+i] = Vec1[(off+i)%n]`; reverse
`seq[start+i] = comp(Vec1[(off−i)%n])` (legacy backwards convention).
Which strand is `forward` follows from which side of the mirror pair
`orbit_key` picked — a genome spelling `revcomp(w)` is FORWARD when
the canonical lives on the complement side.

Ranking a single word is ~1 ms at n = 27 — minting discoveries at
scan time is free.

## Relation to the v1 artifacts

The new ids **differ numerically** from `paired_vectors/out/lookup_table.csv`
(v1 used dense orbit blocks; v2 uses Lyndon blocks +1 bit). Row order
is unchanged (both schemes are lex order within a length), so v1 CSVs
are regenerated, not translated: `--table 8 > lookup_table_v2.csv`.
The scanner's integration gates (u32 id fields for the tract struct,
classifier switch to `orbit_key` + `id_of_word` beyond p = 8) are
unchanged by this work and still pending a go-ahead.

## Acknowledgments

This codebase was developed in the **Hermes Agent** environment
(Nous Research), driven by the model **Qwen 3.8 Flash Next Gufo** —
including the determinism and protocol-B workstreams, the GRCh38.p14
scan and annotation analyses, and the documents/ set. Design
decisions, approvals and the scientific direction are the author's;
the agent executed, verified against independent oracles, and
recorded every step along the way.
