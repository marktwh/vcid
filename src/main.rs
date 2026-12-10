//! vcid command line.
//!
//! Modes:
//!   --self-test          exhaustive oracle checks (also run by cargo test)
//!   --sizes              byte-economy table: id bits/bytes vs vector bits/bytes
//!   --mint               determinism demo incl. generation-free long words
//!   --help | -h          mode summary (also printed for a bare `vcid`)
//!   --table <nmax ≤ 8>   CSV dump `id,Vec1` with deterministic ids
//!   --id <ACGT word>     mint the id of one word, show its canonical form
//!   --decode <id>        id → Vec1 (pure unranking; no table needed)
//!   --discover <fasta> [--gap K] [--nmax N] [--out-prefix P]
//!                        increasing-n scan with the consecutive-empties
//!                        stop rule; writes <P>_library.csv + <P>_tracts.bed
//!   --gtf2bed <gtf[.gz]> [--out-prefix P] [--derive[=spec]]
//!                        [--chromsizes <tsv>]
//!                        GTF → deduplicated typed feature BED+ (gzip);
//!                        writes <P>_features.bed.gz (+ <P>_derived.bed.gz
//!                        with --derive, which needs --chromsizes)
//!   --chromsizes <fasta[.gz]>
//!                        stream a genome and print `name<TAB>len` per
//!                        record (input for --gtf2bed --derive)
//!   --intersect <tracts.bed[.gz]> --features <F> [--features <G> ...]
//!                        [--period N] [--feature NAME ...]
//!                        [--biotype NAME ...] [--region chr:s-e]
//!                        [--relation contained|partial|contains]
//!                        [--rna-frame same|opp|na]
//!                        [--cube] [--annotate] [--pairs] [--by-chrom]
//!                        [--out-prefix P]
//!                        streaming tract × feature intersect; writes
//!                        <P>_cube.csv.gz / <P>_annotate.bed.gz /
//!                        <P>_pairs.bed.gz (default mode: --cube)

use vcid::alphabet::{from_acgt, to_acgt};
use vcid::canonical::orbit_key;
use vcid::rank;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(String::as_str).unwrap_or("--help");
    // Central help surface (PLANS/help-text.md): --help / -h / no-args
    // print the summary and exit 0; `<mode> --help` prints that mode's
    // detailed usage and exits 0. No mode work happens before this.
    if mode == "--help" || mode == "-h" {
        print!("{}", vcid::help::SUMMARY);
        return;
    }
    if args.get(2).map(String::as_str) == Some("--help") {
        match vcid::help::mode_help(mode) {
            Some(text) => {
                print!("{text}");
                return;
            }
            None => {
                eprintln!("error: unknown mode {mode}; run 'vcid --help'");
                std::process::exit(2);
            }
        }
    }
    match mode {
        "--self-test" => self_test(),
        "--sizes" => sizes(),
        "--mint" => mint(),
        "--discover" => {
            // Minimal flag parse: positional FASTA, then key/value flags
            // in any order. Defaults: gap = discover::DEFAULT_GAP,
            // nmax = ceiling 62, prefix = "discover".
            let mut fasta: Option<String> = None;
            let mut gap = vcid::discover::DEFAULT_GAP;
            let mut nmax = vcid::discover::NMAX_LIMIT;
            let mut prefix = String::from("discover");
            let mut no_bed = false;
            let mut chroms_only = false;
            let mut gz = false;
            let mut rest = args[2..].iter();
            while let Some(a) = rest.next() {
                match a.as_str() {
                    "--gap" => gap = num(need(&mut rest, "--discover", "--gap"), "--discover", "--gap <K> (integer)"),
                    "--nmax" => nmax = num(need(&mut rest, "--discover", "--nmax"), "--discover", &format!("--nmax <N> (1..={})", vcid::discover::NMAX_LIMIT)),
                    "--out-prefix" => prefix = need(&mut rest, "--discover", "--out-prefix").clone(),
                    "--no-bed" => no_bed = true,
                    "--chromosomes-only" => chroms_only = true,
                    "--gz" => gz = true,
                    _ if fasta.is_none() && !a.starts_with("--") => fasta = Some(a.clone()),
                    other => {
                        die("--discover", &format!("unexpected argument {other}"));
                    }
                }
            }
            discover({
                if nmax == 0 || nmax > vcid::discover::NMAX_LIMIT {
                    die("--discover", &format!("--nmax must be 1..={} (u128 id block scope)", vcid::discover::NMAX_LIMIT));
                }
                fasta.unwrap_or_else(|| die("--discover", "--discover needs a positional <fasta[.gz]>"))
            }, gap, nmax, prefix, no_bed, chroms_only, gz);
        }
        "--gtf2bed" => {
            // Positional GTF (plain or .gz), optional --out-prefix,
            // --derive[=spec] (+ mandatory --chromsizes), gz.
            let mut gtf: Option<String> = None;
            let mut prefix = String::from("gencode");
            let mut derive: Option<vcid::derive::DeriveSpec> = None;
            let mut chromsizes: Option<String> = None;
            let mut rest = args[2..].iter();
            while let Some(a) = rest.next() {
                match a.as_str() {
                    "--out-prefix" => prefix = need(&mut rest, "--gtf2bed", "--out-prefix").clone(),
                    "--chromsizes" => chromsizes = Some(need(&mut rest, "--gtf2bed", "--chromsizes").clone()),
                    s if s == "--derive" => derive = Some(vcid::derive::DeriveSpec::default()),
                    s if s.starts_with("--derive=") => {
                        derive = Some(
                            vcid::derive::DeriveSpec::parse(&s["--derive=".len()..])
                                .unwrap_or_else(|e| die("--gtf2bed", &e.to_string())),
                        )
                    }
                    _ if gtf.is_none() && !a.starts_with("--") => gtf = Some(a.clone()),
                    other => {
                        die("--gtf2bed", &format!("unexpected argument {other}"));
                    }
                }
            }
            if derive.is_some() && chromsizes.is_none() {
                die("--gtf2bed", "--derive needs --chromsizes (make one with: vcid --chromsizes <fasta> > sizes.tsv)");
            }
            gtf2bed_run(gtf.unwrap_or_else(|| die("--gtf2bed", "--gtf2bed needs a positional <gtf[.gz]>")), prefix, derive, chromsizes);
        }
        "--biotypes" => {
            // Inspection companion to --feat-biotype: census the
            // open vocabulary instead of guessing it.
            let mut paths: Vec<String> = Vec::new();
            let mut cf: Option<String> = None;
            let mut rest = args[2..].iter();
            while let Some(a) = rest.next() {
                match a.as_str() {
                    "--feat-class" => {
                        let v = need(&mut rest, "--biotypes", "--feat-class").clone();
                        if vcid::gtf::Feature::from_name(&v).is_none() {
                            die("--biotypes", &format!("--feat-class {v:?} is not a known class"));
                        }
                        cf = Some(v);
                    }
                    s if !s.starts_with("--") => paths.push(s.to_string()),
                    other => die("--biotypes", &format!("unexpected argument {other}")),
                }
            }
            if paths.is_empty() {
                die("--biotypes", "--biotypes needs at least one positional <features.bed[.gz]>");
            }
            let rows = io(vcid::intersect::list_biotypes(&paths, cf.as_deref()), "census feature tables");
            println!("feature\tbiotype\trows");
            for (cl, b, n) in rows {
                println!("{cl}\t{b}\t{n}");
            }
        }
        "--chromsizes" => {
            let Some(fasta) = args.get(2) else {
                die("--chromsizes", "--chromsizes needs a positional <fasta[.gz]>");
            };
            let sizes = io(vcid::fasta::chromsizes(fasta), "read fasta");
            for (name, len) in sizes {
                println!("{name}\t{len}");
            }
        }
        "--intersect" => {
            // Streaming intersect; all flags optional except positional
            // tracts and at least one --features.
            let mut tracts: Option<String> = None;
            let mut features: Vec<String> = Vec::new();
            let mut prefix = String::from("intersect");
            let mut cube = false;
            let mut annotate = false;
            let mut pairs = false;
            let mut by_chrom = false;
            let mut periods: std::collections::BTreeSet<u8> = Default::default();
            let mut ids: std::collections::BTreeSet<u128> = Default::default();
            let mut rna_ids: std::collections::BTreeSet<(u128, u8)> = Default::default();
            let mut k_min: Option<u64> = None;
            let mut k_max: Option<u64> = None;
            let mut len_min: Option<u64> = None;
            let mut len_max: Option<u64> = None;
            let mut fstrands: std::collections::BTreeSet<u8> = Default::default();
            let mut fnames: Vec<String> = Vec::new();
            let mut bnames: Vec<String> = Vec::new();
            let mut relation: Option<vcid::intersect::Relation> = None;
            let mut frame: Option<vcid::intersect::Frame> = None;
            let mut region: Option<(String, u64, u64)> = None;
            let mut rest = args[2..].iter();
            while let Some(a) = rest.next() {
                match a.as_str() {
                    "--features" => features.push(need(&mut rest, "--intersect", "--features").clone()),
                    "--out-prefix" => prefix = need(&mut rest, "--intersect", "--out-prefix").clone(),
                    "--cube" => cube = true,
                    "--annotate" => annotate = true,
                    "--pairs" => pairs = true,
                    "--by-chrom" => by_chrom = true,
                    "--tract-period" => {
                        let n: u8 = num(need(&mut rest, "--intersect", "--tract-period"), "--intersect", "--tract-period <n> (integer)");
                        periods.insert(n);
                    }
                    "--tract-id" => {
                        // A repeat class, by word (ANY encounter form:
                        // rotation or reverse complement aliases to the
                        // orbit's canonical class) or by numeric id.
                        let tok = need(&mut rest, "--intersect", "--tract-id");
                        match vcid::intersect::resolve_class_id(tok) {
                            Ok((id, canon)) => {
                                // Resolution notice on stdout (the
                                // progress channel), so it is visible
                                // that aliases unified on one class.
                                println!("--tract-id {tok} \u{2192} class {id} (canonical {canon})");
                                ids.insert(id);
                            }
                            Err(e) => die("--intersect", &e),
                        }
                    }
                    "--tract-rna-id" => {
                        // Strand-aware class selection: the word's
                        // spelling family fixes the tract strand
                        // (forward-spelled -> '+', reverse-complement
                        // -> '-'); numeric ids are rejected because
                        // the orbit key has forgotten orientation.
                        let tok = need(&mut rest, "--intersect", "--tract-rna-id");
                        match vcid::intersect::resolve_rna_id(tok) {
                            Ok(sel) => {
                                if sel.strands.len() == 2 {
                                    println!("--tract-rna-id {tok} \u{2192} class {} (canonical {}): self-reverse-complement class, strand indistinct \u{2014} both strands kept", sel.id, sel.canonical);
                                } else {
                                    let s = sel.strands[0] as char;
                                    println!("--tract-rna-id {tok} \u{2192} class {} (canonical {}), tract strand '{s}'", sel.id, sel.canonical);
                                }
                                for s in sel.strands {
                                    rna_ids.insert((sel.id, s));
                                }
                            }
                            Err(e) => die("--intersect", &e),
                        }
                    }
                    "--tract-min-k" => {
                        // Repeat-unit count range on the tract copies
                        // column (closed interval, bounds optional).
                        let v = need(&mut rest, "--intersect", "--tract-min-k");
                        k_min = Some(num(v, "--intersect", "--tract-min-k <n> (non-negative integer)"));
                    }
                    "--tract-max-k" => {
                        let v = need(&mut rest, "--intersect", "--tract-max-k");
                        k_max = Some(num(v, "--intersect", "--tract-max-k <n> (non-negative integer)"));
                    }
                    "--tract-min-len" => {
                        // bp span range (see --tract-min-len help:
                        // span != k x period for tracts with partial
                        // edge units).
                        let v = need(&mut rest, "--intersect", "--tract-min-len");
                        len_min = Some(num(v, "--intersect", "--tract-min-len <n> (non-negative integer)"));
                    }
                    "--tract-max-len" => {
                        let v = need(&mut rest, "--intersect", "--tract-max-len");
                        len_max = Some(num(v, "--intersect", "--tract-max-len <n> (non-negative integer)"));
                    }
                    "--feat-class" => fnames.push(need(&mut rest, "--intersect", "--feat-class").clone()),
                    "--feat-strand" => {
                        // Feature strand alone (pair level); '.' is
                        // legitimate (unstranded feature classes).
                        let v = need(&mut rest, "--intersect", "--feat-strand");
                        match v.as_str() {
                            "+" | "-" | "." => {
                                fstrands.insert(v.as_bytes()[0]);
                            }
                            other => die("--intersect", &format!("--feat-strand {other:?}: expected +, - or .")),
                        }
                    }
                    "--feat-biotype" => bnames.push(need(&mut rest, "--intersect", "--feat-biotype").clone()),
                    "--relation" => {
                        let v = need(&mut rest, "--intersect", "--relation");
                        relation = Some(
                            vcid::intersect::Relation::parse(v)
                                .unwrap_or_else(|| die("--intersect", "--relation contained|partial|contains")),
                        );
                    }
                    "--rna-frame" => {
                        let v = need(&mut rest, "--intersect", "--rna-frame");
                        frame = Some(
                            vcid::intersect::Frame::parse(v)
                                .unwrap_or_else(|| die("--intersect", "--rna-frame same|opp|na")),
                        );
                    }
                    "--tract-region" => {
                        let v = need(&mut rest, "--intersect", "--tract-region");
                        region = Some(
                            vcid::intersect::parse_region(v)
                                .unwrap_or_else(|e| die("--intersect", &format!("bad --tract-region: {e}"))),
                        );
                    }
                    _ if tracts.is_none() && !a.starts_with("--") => tracts = Some(a.clone()),
                    other => {
                        die("--intersect", &format!("unexpected argument {other}"));
                    }
                }
            }
            if let (Some(a), Some(b)) = (k_min, k_max) {
                if a > b {
                    die("--intersect", &format!("--tract-min-k {a} exceeds --tract-max-k {b}: the interval [min, max] would match no tract"));
                }
            }
            if let (Some(a), Some(b)) = (len_min, len_max) {
                if a > b {
                    die("--intersect", &format!("--tract-min-len {a} exceeds --tract-max-len {b}: the interval [min, max] would match no tract"));
                }
            }
            // Class names are a closed vocabulary: validate before
            // opening any table so a typo exits 2 with usage (the
            // library's identical guard stays an internal invariant).
            for f in &fnames {
                if vcid::gtf::Feature::from_name(f).is_none() {
                    die("--intersect", &format!("--feat-class {f:?} is not a known class"));
                }
            }
            if features.is_empty() {
                die("--intersect", "--intersect needs at least one --features <bed[.gz]>");
            }
            if !cube && !annotate && !pairs {
                cube = true; // the default mode
            }
            intersect_run(vcid::intersect::Options {
                tracts: tracts.unwrap_or_else(|| die("--intersect", "--intersect needs a positional <tracts.bed[.gz]>")),
                features,
                out_prefix: prefix,
                cube,
                annotate,
                pairs,
                by_chrom,
                periods,
                feature_names: fnames,
                biotype_names: bnames,
                relation,
                frame,
                region,
                ids,
                rna_ids,
                k_min,
                k_max,
                feat_strands: fstrands,
                len_min,
                len_max,
            });
        }
        "--table" => {
            let Some(s) = args.get(2) else {
                die("--table", "--table needs <nmax (<= 8)>");
            };
            let nmax: usize = num(s, "--table", "--table <nmax (<= 8)>");
            if nmax > 8 {
                die("--table", "generation covers n <= 8; ids beyond that are minted, not enumerated");
            }
            table(nmax);
        }
        "--id" => {
            let Some(word) = args.get(2) else {
                die("--id", "--id needs an ACGT word");
            };
            if vcid::alphabet::from_acgt(word).is_none() {
                die("--id", &format!("non-ACGT word {word:?}"));
            }
            mint_one(word);
        }
        "--decode" => {
            let Some(s) = args.get(2) else {
                die("--decode", "--decode needs <id>");
            };
            let id: u128 = num(s, "--decode", "--decode <id> (non-negative integer)");
            decode(id);
        }
        other => {
            eprintln!("error: unknown mode {other}; run 'vcid --help'");
            std::process::exit(2);
        }
    }
}

/// End-to-end proof of the two headline properties, printed plainly:
/// (1) the Burnside rank matches brute force on every bound up to
/// n=6 (independent oracle); (2) all 2n encounter forms of library
/// words AND of non-generated long words (n = 12, 18, 24 — never
/// enumerated, ranked purely) mint one identical id.
fn self_test() {
    use vcid::canonical::lyndon_rep;

    // (1) oracle check, n ≤ 6, every bound word.
    for n in 1..=6usize {
        let mut lyndon: Vec<Vec<u8>> = Vec::new();
        for x in 0..4u32.pow(n as u32) {
            let mut w = vec![0u8; n];
            let mut v = x;
            for slot in w.iter_mut().rev() {
                *slot = (v % 4) as u8;
                v /= 4;
            }
            if lyndon_rep(&w) == w && rank::is_primitive(&w) {
                lyndon.push(w);
            }
        }
        lyndon.sort();
        let mut mismatches = 0;
        for x in 0..4u32.pow(n as u32) {
            let mut w = vec![0u8; n];
            let mut v = x;
            for slot in w.iter_mut().rev() {
                *slot = (v % 4) as u8;
                v /= 4;
            }
            let expect = lyndon.iter().filter(|l| l.as_slice() < w.as_slice()).count();
            if rank::primitive_less(&w) as usize != expect {
                mismatches += 1;
            }
        }
        println!(
            "n={n}: #primitive Lyndon {} (closed form {}), rank mismatches over all {} bounds: {}",
            lyndon.len(),
            rank::block_len(n),
            4u32.pow(n as u32),
            mismatches
        );
        assert_eq!(lyndon.len() as u128, rank::block_len(n));
        assert_eq!(mismatches, 0);
    }

    // (2) determinism across encounter forms, incl. n beyond generation.
    let mut rng = 0x5eed20261205u64;
    let mut next = || {
        rng = rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        rng
    };
    for n in [12usize, 18, 24, 30] {
        let mut checked = 0;
        for _ in 0..50 {
            // HIGH bits: low bits of an LCG have short period mod 4,
            // which would make draws at n divisible by 4 literal powers.
            let w: Vec<u8> = (0..n).map(|_| ((next() >> 40) & 3) as u8).collect();
            if !rank::is_primitive(&w) {
                continue;
            }
            let base = rank::id_of_word(&w).unwrap();
            for k in 0..n {
                let mut r = Vec::with_capacity(n);
                r.extend_from_slice(&w[k..]);
                r.extend_from_slice(&w[..k]);
                assert_eq!(rank::id_of_word(&r).unwrap(), base);
            }
            let rc: Vec<u8> = w.iter().rev().map(|&b| 3 - b).collect();
            for k in 0..n {
                let mut r = Vec::with_capacity(n);
                r.extend_from_slice(&rc[k..]);
                r.extend_from_slice(&rc[..k]);
                assert_eq!(rank::id_of_word(&r).unwrap(), base);
            }
            checked += 1;
        }
        assert!(checked >= 40, "rng produced too few primitive words at n={n}");
        println!(
            "n={n}: {checked} random primitive words × 2n encounter forms → identical ids (no generation used)"
        );
    }
    println!("self-test OK");
}

/// Byte-economy table: the id's varint size against the packed
/// vector's own size, over the full u128-supported range.
fn sizes() {
    println!("  n   #orbits B(n)   max id bits   varint B   packed Vec1 B   ACGT B");
    for n in [1usize, 2, 3, 4, 5, 6, 8, 9, 10, 12, 13, 16, 20, 24, 32, 40, 48, 60] {
        let max_id = rank::block_base(n) + rank::block_len(n);
        let bits = 128 - max_id.leading_zeros() as usize;
        let packed = (2 * n + 7) / 8; // 2 bits per base
        // formula::b() is scoped to n ≤ 20 (copied module); beyond that
        // the block math above is all we need, print B as "—".
        let borbits = if n <= 20 {
            vcid::formula::b(n as u64).to_string()
        } else {
            "—".to_string()
        };
        println!(
            "{n:>4}   {:>11}   {:>11}   {:>7}   {:>12}   {:>6}",
            borbits,
            bits,
            rank::varint_len(max_id),
            packed,
            n
        );
    }
}

/// The "two genomes" demo: two independent scanning processes (here:
/// two independent random draws producing the SAME word in DIFFERENT
/// encounter forms) mint the same id. Shows n = 24 — far beyond the
/// generated library — with no table at all.
fn mint() {
    let cases: [(&str, &str); 4] = [
        ("genome A encounter", "AGCTGC"),   // primitive pattern
        ("genome B encounter", "GCTGCA"),   // same orbit, different rotation
        ("revcomp encounter", "CAGCTG"),    // reverse-complement strand
        ("long word (n=27)", "TTGCTGCTGCTGGGACGTACGTACGTA"),
    ];
    for (label, s) in cases {
        mint_one_inner(label, s);
    }
}

fn mint_one(s: &str) {
    mint_one_inner("word", s);
}

fn mint_one_inner(label: &str, s: &str) {
    let word = from_acgt(s).unwrap_or_else(|| panic!("non-ACGT word {s}"));
    let key = orbit_key(&word);
    match rank::id_of_word(&word) {
        Some(id) => {
            let mut v = Vec::new();
            rank::varint_encode(id, &mut v);
            println!(
                "{label:>20}: {s:>26}  canonical {}  id {id}  varint {} B",
                to_acgt(&key),
                v.len()
            );
        }
        None => println!("{label:>20}: {s:>26}  canonical {}  id — (not primitive)", to_acgt(&key)),
    }
}

/// Materialise the id→Vec1 table for n ≤ nmax by generation (only
/// feasible to n = 8; ids themselves need no generation at ANY n).
fn table(nmax: usize) {
    assert!(nmax <= 8, "generation covers n ≤ 8; ids beyond that are minted, not enumerated");
    println!("id,Vec1");
    for n in 1..=nmax {
        vcid::pairing::for_each_paired_vector(n, |w| {
            let id = rank::id_of_word(w).unwrap();
            println!("{},{}", id, to_acgt(w));
        });
    }
}

/// Pure decoding: no table, no generation — interval-guided unrank.
fn decode(id: u128) {
    match rank::word_of_id(id) {
        Some(w) => println!("id {id} → Vec1 {} (n = {})", to_acgt(&w), w.len()),
        None => println!("id {id} is beyond the u128 block ladder (n > 62)"),
    }
}

/// Keep only true chromosomes: UCSC-style `chr1`..`chr22`, `chrX`,
/// `chrY`, `chrM`. Rejects ALT contigs, patch scaffolds, unplaced
/// contigs, chrEBV and accession-named records — everything in the
/// analysis-set download that duplicates or sits outside the primary
/// chromosomes (user directive: "don't process anything that isn't a
/// chromosome"). Hand-rolled because std has no regex.
fn is_primary_chromosome(name: &str) -> bool {
    let Some(rest) = name.strip_prefix("chr") else { return false };
    match rest {
        "X" | "Y" | "M" => true,
        other => {
            // 1..=22, no leading zeros, all ASCII digits.
            !other.is_empty()
                && other.len() <= 2
                && other.bytes().all(|b| b.is_ascii_digit())
                && other.parse::<u32>().is_ok_and(|v| (1..=22).contains(&v))
                && !(other.len() == 2 && other.starts_with('0'))
        }
    }
}

/// Bad CLI argument (exit-code contract in `help::SUMMARY`): print the
/// reason plus the offending mode's full usage, and exit 2. No library
/// `expect` is ever reached by malformed input — main validates first,
/// so users never see a panic traceback for a typo.
fn die(mode: &str, msg: &str) -> ! {
    eprintln!("error: {msg}");
    if let Some(text) = vcid::help::mode_help(mode) {
        eprint!("{text}");
    }
    std::process::exit(2);
}

/// Next positional value of a flag, or exit 2 (never `expect`).
fn need<'a>(rest: &mut impl Iterator<Item = &'a String>, mode: &str, flag: &str) -> &'a String {
    match rest.next() {
        Some(s) => s,
        None => die(mode, &format!("{flag} needs a value")),
    }
}

/// Parse a user token or exit 2 with the given message.
fn num<T: std::str::FromStr>(s: &str, mode: &str, msg: &str) -> T {
    match s.parse() {
        Ok(v) => v,
        Err(_) => die(mode, msg),
    }
}

/// Unexpected I/O failure: one clean line, exit 1 (never a traceback).
fn io<T, E: std::fmt::Display>(r: Result<T, E>, what: &str) -> T {
    match r {
        Ok(v) => v,
        Err(e) => {
            eprintln!("error: {what}: {e}");
            std::process::exit(1);
        }
    }
}

/// Increasing-n discovery scan with the consecutive-empties stop rule.
/// Prints the per-period report, the stop verdict (with the known
/// caveat), and writes the deterministic library CSV + raw tracts BED.
fn discover(path: String, gap: usize, nmax: usize, prefix: String, no_bed: bool, chroms_only: bool, gz: bool) {
    use std::io::Write;
    use std::time::Instant;
    let mut chroms = io(vcid::fasta::parse_fasta(&path), "read FASTA");
    if chroms_only {
        let before = chroms.len();
        chroms.retain(|c| is_primary_chromosome(&c.name));
        println!(
            "chromosome filter: kept {} of {before} records ({} bases)",
            chroms.len(),
            chroms.iter().map(|c| c.seq.len()).sum::<usize>()
        );
    }
    let total: usize = chroms.iter().map(|c| c.seq.len()).sum();
    // Output extension follows the --gz flag; the compressor is chosen
    // inside BedSink (embedded parallel member gzip).
    let bed_ext = if gz { "bed.gz" } else { "bed" };
    println!(
        "discovering in {} sequence(s), {total} bases — gap rule: stop after {gap} consecutive empty periods (nmax {nmax}){}",
        chroms.len(),
        if no_bed { " (no BED)" } else { "" }
    );
    let t0 = Instant::now();
    // Streams tract rows as found: constant memory even for a genome.
    let bed_path = format!("{prefix}_tracts.{bed_ext}");
    let mut bed_sink = if no_bed {
        None
    } else {
        let mut s = io(vcid::discover::BedSink::create(&bed_path), "create tracts bed");
        io(writeln!(s, "{}", vcid::discover::BED_HEADER), "bed header");
        Some(s)
    };
    let mut null = std::io::sink();
    let sink: &mut dyn Write = match bed_sink.as_mut() {
        Some(s) => s,
        None => &mut null,
    };
    println!("      n      tracts        bases  new vectors");
    let disc = vcid::discover::discover_streaming(&chroms, gap, nmax, sink, &mut |r| {
        // Live per-period progress (real genomes take minutes).
        println!("  {:>4}  {:>10}  {:>12}  {:>11}", r.period, r.tracts, r.bases, r.new_vectors);
        std::io::stdout().flush().ok();
    });
    // Mandatory finish: flushes and propagates the gzip child's exit
    // status, so a compressor killed mid-run is a hard error here, not
    // a truncated BED reported as success.
    if let Some(s) = bed_sink {
        io(s.finish(), "finalize tracts bed (gzip child)");
    }
    let dt = t0.elapsed();
    match disc.stop_reason {
        vcid::discover::StopReason::Gap => println!(
            "stopped at n = {} (gap rule). CAVEAT: a long-period array behind >= {gap} empty periods was never scanned; raise --gap or --nmax if that is a concern.",
            disc.stopped_at
        ),
        vcid::discover::StopReason::Nmax => println!(
            "stopped at nmax = {} — the gap of {gap} consecutive empties never filled.",
            disc.stopped_at
        ),
    }
    println!(
        "library: {} distinct Vec1s (ids are pure functions: a second genome mints the same ids). {:.2}s",
        disc.library.len(),
        dt.as_secs_f64()
    );
    let lib_path = format!("{prefix}_library.csv");
    io(vcid::discover::write_library_csv(&disc, &lib_path), "write library csv");
    let suffix = if no_bed { String::new() } else { format!(" and {bed_path}") };
    println!("wrote {lib_path}{suffix}");
}

/// GTF → deduplicated typed feature BED+ (always gzip — the file is
/// the standing annotation resource the intersect runs read). Prints
/// the summary table; any non-zero `bad_strand` / `unknown_features`
/// counter is surfaced loudly (GENCODE primary assembly: both zero).
fn gtf2bed_run(path: String, prefix: String, derive: Option<vcid::derive::DeriveSpec>, chromsizes: Option<String>) {
    use std::time::Instant;
    let out_path = format!("{prefix}_features.bed.gz");
    println!("gtf2bed: reading {path} (two streaming passes)");
    let t0 = Instant::now();
    let mut sink = io(vcid::discover::BedSink::create(&out_path), "create features bed");
    // gtf2bed writes the header itself (BED_FEATURES_HEADER).
    let sum = io(vcid::gtf::gtf2bed(&path, &mut sink), "convert gtf");
    io(sink.finish(), "finalize features bed (gzip child)");
    println!(
        "  {:>10} GTF lines, {:>10} collapsed by dedup, {:>10} rows written ({:.2}s)",
        sum.lines_total, sum.collapsed, sum.rows, t0.elapsed().as_secs_f64()
    );
    for f in vcid::gtf::Feature::all() {
        if sum.per_feature[f as usize] > 0 {
            println!("  {:>10}  {}", sum.per_feature[f as usize], f.as_str());
        }
    }
    if sum.bad_strand > 0 {
        println!("  WARNING: {0} line(s) had strand '.' — skipped", sum.bad_strand);
    }
    if sum.unknown_features > 0 {
        println!("  note: {0} line(s) of unrecognised feature type — skipped", sum.unknown_features);
    }
    println!("wrote {out_path}");

    // Optional second table: the algebraic classes (module `derive`).
    if let Some(spec) = derive {
        let sizes = chromsizes.expect("checked at parse: --derive requires --chromsizes");
        let derived_path = format!("{prefix}_derived.bed.gz");
        println!("derive: reading {path} + {sizes} (spec promoter:{} downstream:{} splice:{} telo:{})",
            spec.promoter_bp, spec.downstream_bp, spec.splice_bp, spec.telo_bp);
        let t1 = Instant::now();
        let mut sink = io(vcid::discover::BedSink::create(&derived_path), "create derived bed");
        let dsum = io(vcid::derive::derive(&path, &sizes, &spec, &mut sink), "derive features");
        io(sink.finish(), "finalize derived bed (gzip child)");
        println!(
            "  {:>10} transcripts, {:>10} genes, {:>10} collapsed, {:>10} rows written ({:.2}s)",
            dsum.transcripts, dsum.genes, dsum.collapsed, dsum.rows, t1.elapsed().as_secs_f64()
        );
        for f in vcid::gtf::Feature::all().into_iter().filter(|f| f.is_derived()) {
            println!("  {:>10}  {}", dsum.per_feature[f as usize], f.as_str());
        }
        if dsum.orphan_exons > 0 {
            println!("  WARNING: {} exon line(s)/transcript(s) without usable exons — skipped", dsum.orphan_exons);
        }
        if dsum.bad_strand > 0 {
            println!("  WARNING: {} line(s) with strand outside +,- — skipped", dsum.bad_strand);
        }
        println!("wrote {derived_path}");
    }
}

/// Streaming tract × feature intersect; prints the run census.
fn intersect_run(opts: vcid::intersect::Options) {
    use std::time::Instant;
    println!(
        "intersect: streaming {} against {} feature table(s)",
        opts.tracts,
        opts.features.len()
    );
    let t0 = Instant::now();
    let rep =    io(vcid::intersect::intersect(&opts), "intersect");
    println!(
        "  {:>12} feature rows indexed; full pass {:.2}s",
        rep.feature_rows,
        t0.elapsed().as_secs_f64()
    );
    println!(
        "  {:>12} tracts seen, {:>12} matched (≥1 feature), cells written: {}",
        rep.tracts_seen, rep.tracts_matched, rep.cube_cells
    );
    println!(
        "  relations (kept tracts): {} contained, {} partial, {} contains",
        rep.pairs_by_relation[0], rep.pairs_by_relation[1], rep.pairs_by_relation[2]
    );
    let mut files: Vec<String> = Vec::new();
    if opts.cube {
        files.push(format!("{}_cube.csv.gz", opts.out_prefix));
    }
    if opts.annotate {
        files.push(format!("{}_annotate.bed.gz", opts.out_prefix));
    }
    if opts.pairs {
        files.push(format!("{}_pairs.bed.gz", opts.out_prefix));
    }
    println!("wrote {}", files.join(", "));
}
