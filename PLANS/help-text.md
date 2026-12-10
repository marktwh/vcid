# PLAN — `vcid --help` (IMPLEMENTED 2026-12-07)

Status: **IMPLEMENTED 2026-12-07** after explicit user approval
("Please proceed with the --help plan"). Landed as `src/help.rs`
(SUMMARY + per-mode DETAILS, text verbatim from this plan), the central
help dispatch and `die`/`need`/`num`/`io` helpers in `main.rs`, and
`tests/help_surface.rs`. One deliberate deviation: the anti-drift check
is BEHAVIOURAL (every `--flag` token printed by `--intersect --help` is
fed to the real parser; the parser's own `unexpected argument` rejection
is the failure signal) instead of the source-grepping doc-test sketched
below — the project's rule is behaviour contracts, never source-reading
tests. Suite: 76 prior tests + 4 new = 80 green; genome-region cube and
pairs outputs re-verified byte-identical after the change (Protocol B).

## Problem

There is no help surface. Today:
- bare `vcid` and `vcid --help` both fall through to
  `unknown mode …; try --self-test/--sizes/--mint/--table/--id/--decode`
  (main.rs:192) and exit 0 — `--help` is listed nowhere;
- per-mode usage lives only in `expect("usage: …")` strings that fire
  **after** a mistake, as a panic (`thread 'main' panicked at … bad
  --region …`), not as help. Exit code on misuse is 101 (panic), not 2.

Observed user-facing symptom (2026-12-07 demo run): `--region
chr21:10,000,000-10,100,000` panics with `--region bad start` — a
question of thousands-separators that one help line would have settled.

## Design

1. **`--help` (and `-h`, and no-args)** prints the mode summary + the
   one-line-per-mode table below and exits **0**. Everything else that
   currently panics on a *missing/invalid argument* exits **2** after
   printing that mode's usage block to stderr.
2. **`vcid --intersect --help`** (help as first argument after a mode)
   prints the full intersect usage: positional args, every flag, the
   two filter tiers (tract-level pre-screen vs pair-level), the output
   file naming rule `{prefix}_{cube|annotate|pairs}.*`, and one worked
   example. Same pattern for `--discover`, `--gtf2bed`.
3. **Construction**: a `const HELP: &[(&str mode, &str usage, &str
   details)]` table in main.rs rendered by one function — matches the
   project convention (table-driven dispatch, no `if name ==` ladders).
   The existing `expect()` messages stay (they guard the library API),
   but the CLI checks presence of required args *before* calling in, so
   panics never surface to users.
4. **Text is the single source of truth mirrored from** the usage
   strings already verified against behaviour in
   `documents/vcid_intersect_guide` (2026-12-07): keep both in sync via
   a doc-test that greps the HELP table for each flag literal.

## Help text (final wording, to be pasted verbatim)

```
vcid — deterministic tandem-repeat discovery, ids and annotation joins

usage: vcid <mode> [options]

modes
  --self-test                 run the built-in test battery
  --sizes                     ladder of n, #classes B(n), id/varint bytes
  --mint                      determinism demo (encounter forms -> one id)
  --table <nmax<=8>           catalogue of every class id up to nmax
  --id <ACGT>                 canonical form + deterministic id of a word
  --decode <id>               word of a given id (rank-space walk)
  --discover <fasta[.gz]>     scan a genome for maximal exact-period tracts
        [--gap K] [--nmax N (<=62)] [--out-prefix P] [--no-bed]
        [--chromosomes-only] [--gz]
  --gtf2bed <gtf[.gz]>        GENCODE/GTF -> feature BED tables
        [--out-prefix P] [--derive[=spec]] [--chromsizes <tsv>]
  --chromsizes <fasta[.gz]>   chromosome name/length table
  --intersect <tracts.bed[.gz]>  join tracts against annotation (one pass)
        --features <bed[.gz]>    (repeatable; >=1 required)
        [modes]   --cube (default) --annotate --pairs   (composable)
                  --by-chrom     add tract-chrom dimension to the cube
        [tract pre-screen; applies to every mode]
                  --period <n>   (repeatable)
                  --region <chrom:start-end>   0-based half-open, no commas
        [pair-level filters; cube + pairs only; annotate ignores them]
                  --feature <class>  (repeatable; unknown class = error)
                  --biotype <name>   (repeatable; unknown = warn, matches nothing)
                  --relation contained|partial|contains
                  --rna-frame same|opp|na
        [output]  --out-prefix P   -> {P}_cube.csv.gz, {P}_annotate.bed.gz,
                                     {P}_pairs.bed.gz   (P default: "intersect")
        note: progress goes to stdout, data to the files; all outputs gzip.

exit codes: 0 ok/help; 2 bad arguments; 1 unexpected I/O.
```

(`.gz` inputs need `pigz` on PATH; outputs are always gzip.)

## Test plan (when implemented)

- `vcid --help` → exit 0, output contains one line per mode token.
- `vcid` (no args) → exit 0 (help), not exit 0 + cryptic unknown-mode.
- each mode missing a required arg → exit 2 + usage on stderr, no panic
  string in output (assert `!stderr.contains("panicked")`).
- `vcid --intersect --help` → contains every flag literal parsed in
  main.rs (doc-test scraping the match arms keeps help and parser from
  drifting).

## Effort / risk

~1 hour incl. tests. Zero risk to deterministic paths: pure stdout
text + exit-code normalisation; Protocol B untouched.
