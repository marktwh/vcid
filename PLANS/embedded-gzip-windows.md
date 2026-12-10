# PLAN: embedded parallel gzip + Windows build for vcid

**Status: NOT STARTED. Action only when the user asks.**
Suggested trigger phrase (any session): *"please action the embedded-gzip-windows plan for vcid"*
(see `/workspace/repeats/vcid/PLANS/` and `/workspace/repeats/AGENTS.md`).

Estimated effort (agreed 2026-12-05): ~2 focused days full tier; ~1 day minimum shippable.

## Goal
1. `vcid` binary needs **no external gzip/pigz process** on any platform (prerequisite for a bare-Windows build).
2. Compression stays **multithreaded** (do not regress to single-threaded embedded gzip).
3. Output stays standard `.gz` (readable by zcat/pigz/R/pandas); verification contract unchanged: **gz pipeline output byte-identical to plain pipeline**.

## Pre-agreed decisions (confirm still held at start)
- Break the std-only invariant for this crate: add pure-Rust crates only (`flate2` + `miniz_oxide` backend, `crc32fast`). No C toolchains.
- Accept ~1–2% larger `.gz` than pigz single-stream (per-member dictionaries).
- Decompression stays single-threaded at first: measured 310 MB/s vs the scanner's 327 s GRCh38 bottleneck → parallel decompression would buy ~1%. (Optional phase 6 below.)

## Current state this plan replaces
- `src/gzio.rs`: `spawn_decompress`/`GzWriter` shell out to pigz→gzip (env `VCID_GZIP` override); exit-status propagation is the correctness contract (`BedSink::finish`, `reap`).
- Callers: `fasta.rs::parse_fasta` (`.gz` branch), `discover.rs::BedSink::Gz`.
- 41/41 tests; `bed_sink_gz_and_plain_are_byte_identical` is the anchor equivalence test.
- Binary today: 14 MB, glibc ≥ 2.39, links only libc/libgcc_s.

## Phases

### 1 — GzReader via flate2 (2–3 h)
- Replace `spawn_decompress` with a pure-Rust `flate2::read::MultiGzDecoder` wrapped like today (same signature shape: reader + finish).
- Keep semantics: truncated/corrupt gz must be a hard error (flate2 returns Err on bad CRC/truncation — surface it with the file name).
- `MultiGzDecoder` (not `GzDecoder`) so our multi-member output from phase 2 round-trips.
- Tests: port existing gz round-trip + truncated-is-error tests; add multi-member read test.

### 2 — Parallel member-composing GzWriter (5–8 h)  ← the core
- Design: caller writes bytes → splitter emits fixed-size chunks (default 2 MiB, tunable const) → bounded `mpsc` queue → N worker threads (default `available_parallelism`) each compress one chunk as a **complete gzip member** → ordered collector writes members sequentially to the sink.
  - Concatenated gzip members are legal per RFC 1952 and transparent to standard tools; this is how we get parallel compression with no custom format.
  - Ordering: tag chunks with sequence numbers; collector writes strictly in order (backpressure via bounded queue depth ≈ 2×workers).
  - `finish()`: close input, join workers, propagate first worker error (IO **or panic** — `Result` per worker, never `unwrap` in worker), then flush sink. Same "killed compressor is an error, not a truncated file" contract.
  - CRC32/ISIZE are per-member (handled inside each worker's flate2 writer) — no cross-thread CRC accumulation needed.
- Public surface stays `GzWriter` with `io::Write` + `finish()` so `BedSink` barely changes.
- Tests: chunk-boundary fuzz (writes straddling 2 MiB), workers>1 vs workers=1 output decodes identically, mid-run `drop` without `finish` must not be silently complete, error from a bad sink fd propagates through `finish()`.

### 3 — Equivalence + perf verification (2–4 h)
- Re-run existing anchor test (`bed_sink_gz_and_plain_are_byte_identical`) — must pass unchanged.
- Output validity vs external tools: `pigz -t` and `gzip -t` on embedded-written `.gz`; `pigz -dc` vs reference bytes.
- Perf gate on ≥4 cores: BED compression throughput ≥ pigz single-thread (~45 MB/s floor here; expect multiple times that, scaling with cores).
- Then the full GRCh38 regression: scan `genomes/GRCh38.p14.genome.fa.gz` with `--gz`, expect identical to `out/grch38_gz_*` (report table, library byte-identical, decompressed BED byte-identical).
  - **Wall-clock warning:** sandbox quota was 1.0 core on 2026-12-05 → scan ~1100 s; budget 40–60 min per regression run (recheck `cat /sys/fs/cgroup/cpu.max`).
  - The existing `out/grch38_gz_*` artifacts are the reference; the uncompressed originals are deleted — regenerate reference from them, never from scratch.

### 4 — Windows target (2–4 h)
- Install (report to user): `mingw-w64` (~150 MB); optional `wine64` (~400 MB) for a runtime smoke test.
- `rustup target add x86_64-pc-windows-gnu`; `cargo build --release --target x86_64-pc-windows-gnu`; `cargo test --target ...` under wine if installed.
- Pure-Rust deps mean no C cross-toolchain beyond mingw itself.
- **FASTA CRLF:** verify `parse_reader`/gz path tolerate `\r\n` line endings (Windows-produced FASTAs); add a test fixture with CRLF. Check no `libc`-isms in path handling (std only — fine).
- Document `VCID_GZIP` as **gone** (no child processes anywhere); remove from README.

### 5 — Docs & close-out
- README: new gz story (embedded, parallel members, cross-platform), usage unchanged (`--gz`, `.fa.gz` auto-detect).
- Update `/workspace/repeats/AGENTS.md` state + this file's Status → DONE (keep file for the record).

### 6 — Deferred / optional (0.5–1 d): member-parallel DEcompression
- Only if genome decompression ever stops being ~1% of runtime. Approach: writer emits a sidecar member-index (offsets+sizes) → reader spawns per-member decoders. Alternative without sidecar: scan deflate-stream boundaries (slower, no format change). Do NOT do intra-member parallelism (LZ77 back-references make it unsound).

## Acceptance checklist (define "done")
- [ ] `cargo test` green, incl. all pre-existing 41 tests (adapted where they referenced spawn).
- [ ] `rg 'Command::new' src/` → zero hits.
- [ ] GRCh38 regression byte-identical vs `out/grch38_gz_*` references.
- [ ] `gzip -t` passes on embedded-written gz.
- [ ] Windows gnu target builds (and smoke-runs under wine if installed).
- [ ] Compression throughput gate met on a multi-core run.

## Key numbers to remember
- GRCh38 gz genome: 937,406,637 B (in `genomes/`, uncompressed deleted on 2026-12-05 after byte-identity verification).
- Reference outputs: `out/grch38_gz_tracts.bed.gz` (4,818,971,593 B), `out/grch38_gz_library.csv` (4,870,185 B), `out/grch38_gz_run.log` (62-period table, stop=nmax, 138,660 Vec1s).
- Plain-pipeline equivalence must hold exactly; chunked members change compressed bytes, so compare **decompressed** stream bytes, not gz bytes.
