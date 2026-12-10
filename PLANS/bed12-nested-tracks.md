# SHELVED PLAN — BED12 nested-block track (`transcripts.bed`)

**Status: SHELVED 2026-12-06. Plan-only; DO NOT IMPLEMENT unless the user
reopens it.** User verdict at shelving time: *"please make a plan but don't
implement it. shelve it in case it is needed but it will probably not be."*

Related decision recorded here for completeness: **an explicit
remainder/re-periodisability column was explicitly REJECTED by the user
(2026-12-06) — do not add one** to any output format, this plan or others.

## Why it exists as a possibility

The scanner emits one flat BED+ row per maximal tract of minimal period.
Nesting that is real but implicit — a period-2 `AC` array hosting embedded
period-1 `A`/`C` runs, or tandemly abutting tracts of equal period — has no
structural representation. A BED12 `transcripts.bed` (block-structured
records: `blockCount` + `blockSizes` + `blockStarts`) would let IGV-style
viewers render nested/abutting architecture directly and would make
multi-period overlap queries expressible as interval containment on a
single record.

## Design sketch (if ever implemented)

1. **Input.** The existing tract BED (`grch38_gz_tracts.bed.gz`), period-major
   order per chromosome; optionally joined line-for-line with
   `genome_annotate.bed.gz` (already joinable by row index).
2. **Grouping rule.** Within one chromosome and a chosen parent period `n_p`,
   merge tracts whose intervals are abutting (`prev.end == next.start`) or
   one containing the next, into a block record whose `chromStart/chromEnd`
   is the hull, `blockSizes`/`blockStarts` the members. Nested
   smaller-period tracts may be attached as sub-blocks when
   `per(child) | per(parent)` — the minimal-period guarantee keeps the
   relation a tree, no cycles.
3. **Mode.** `--bed12 --parent-period <n>` streaming mode in
   `src/intersect.rs` (or a new `bed12.rs`): constant memory given the
   period-major input (a merge window never exceeds the run of one parent);
   gz-in/gz-out via the existing `gzio` byte-identical paths, so Protocol B
   determinism guard applies unchanged (fixed member order, LC_ALL=C-free —
   everything numeric).
4. **Output schema.** Standard BED12: `chrom start end name score strand
   cdsStart cdsEnd blockCount blockSizes blockStarts`, `name` = parent
   tract's `id`, `strand` preserved verbatim (never canonicalised);
   plus a comment header documenting that `blockStarts` are 0-based offsets.
5. **Verification.** (a) hull/`blockSizes`/`blockStarts` arithmetic identity:
   Σ blockSizes == sum of merged tract lengths, recomputed by an awk oracle;
   (b) BED12 round-trip: explode blocks back to intervals, compare
   set-equal to input tracts for the chosen parent period; (c) byte-identical
   re-run determinism check as for every other mode.
6. **Effort.** ~1 day including tests and README section; zero risk to
   existing outputs (new mode only).

## Do-not-do reminders

- Do not silently change any existing BED+ column or the row-for-row
  joinability of `genome_annotate.bed.gz`.
- Do not add a remainder/re-periodisability column (explicit user rejection).
- Do not treat this plan as queued; it starts only on explicit user request.
