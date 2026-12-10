//! Help-surface contract (PLANS/help-text.md). Behavioural, not
//! source-reading: every claim below is checked against what the real
//! binary prints and which exit code it returns.
//!
//!  1. `--help`, `-h` and a bare `vcid` print the summary and exit 0.
//!  2. `<mode> --help` prints detailed usage (exit 0); an unknown mode
//!     with `--help` is a bad argument (exit 2).
//!  3. Every argument mistake exits 2 with an `error:` line — and never
//!     a panic (the CLI validates before the library's `expect`s).
//!  4. Drift guard: every `--flag` token printed by `--intersect --help`
//!     is fed to the real parser and must be recognised (the parser's
//!     own "unexpected argument" rejection is the failure signal).
//!     Help text and parser can therefore not diverge silently.

use std::path::PathBuf;
use std::process::{Command, Output};

fn vcid(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_vcid"))
        .args(args)
        .output()
        .expect("spawn vcid")
}

fn scratch(name: &str) -> PathBuf {
    let mut p = std::env::temp_dir();
    p.push(format!("vcid_help_surface_{}_{}", std::process::id(), name));
    // Empty files: the parser accepts them; later stages may fail,
    // which is fine — these tests assert on argument handling only.
    std::fs::write(&p, b"").expect("write scratch");
    p
}

#[test]
fn help_flags_and_bare_run_print_summary_exit0() {
    for args in [&["--help"][..], &["-h"][..], &[][..]] {
        let out = vcid(args);
        assert_eq!(out.status.code(), Some(0), "args {args:?} must exit 0");
        let text = String::from_utf8_lossy(&out.stdout);
        for mode in [
            "--self-test", "--sizes", "--mint", "--table", "--tract-id", "--decode",
            "--discover", "--gtf2bed", "--chromsizes", "--biotypes", "--intersect",
        ] {
            assert!(text.contains(mode), "summary must list {mode}");
        }
        assert!(text.contains("exit codes"), "summary must state exit codes");
    }
}

#[test]
fn mode_help_exit0_and_unknown_mode_exit2() {
    let out = vcid(&["--intersect", "--help"]);
    assert_eq!(out.status.code(), Some(0));
    let text = String::from_utf8_lossy(&out.stdout);
    for flag in ["--cube", "--annotate", "--pairs", "--by-chrom", "--tract-period",
                 "--tract-id", "--tract-rna-id", "--tract-min-k", "--tract-max-k",
                 "--tract-min-len", "--tract-max-len", "--tract-region",
                 "--feat-class", "--feat-biotype", "--feat-strand",
                 "--relation", "--rna-frame", "--out-prefix", "--features"] {
        assert!(text.contains(flag), "--intersect --help must document {flag}");
    }
    let out = vcid(&["--discover", "--help"]);
    assert_eq!(out.status.code(), Some(0));
    assert!(String::from_utf8_lossy(&out.stdout).contains("--chromosomes-only"));
    let out = vcid(&["--gtf2bed", "--help"]);
    assert_eq!(out.status.code(), Some(0));
    assert!(String::from_utf8_lossy(&out.stdout).contains("--derive"));

    let out = vcid(&["--no-such-mode", "--help"]);
    assert_eq!(out.status.code(), Some(2), "unknown mode with --help is bad args");
}

#[test]
fn misuse_exits_2_cleanly_never_panics() {
    let t = scratch("m1.bed");
    let f = scratch("m2.bed");
    let ts = t.to_str().unwrap();
    let fs = f.to_str().unwrap();
    let cases: &[&[&str]] = &[
        &["--intersect"],
        &["--intersect", ts],
        &["--intersect", ts, "--features"],
        &["--intersect", ts, "--features", fs, "--tract-region", "chr1:10,000-20,000"],
        &["--intersect", ts, "--features", fs, "--relation", "bogus"],
        &["--intersect", ts, "--features", fs, "--rna-frame", "sideways"],
        &["--intersect", ts, "--features", fs, "--tract-period", "zero"],
        &["--intersect", ts, "--features", fs, "--tract-id", "19"],
        &["--intersect", ts, "--features", fs, "--tract-id", "ACAC"],
        &["--intersect", ts, "--features", fs, "--tract-id", "xyz"],
        &["--intersect", ts, "--features", fs, "--tract-id"],
        &["--intersect", ts, "--features", fs, "--tract-rna-id"],
        &["--intersect", ts, "--features", fs, "--tract-rna-id", "17"],
        &["--intersect", ts, "--features", fs, "--tract-rna-id", "ACAC"],
        &["--intersect", ts, "--features", fs, "--tract-rna-id", "xyz"],
        &["--intersect", ts, "--features", fs, "--tract-min-k"],
        &["--intersect", ts, "--features", fs, "--tract-min-k", "abc"],
        &["--intersect", ts, "--features", fs, "--tract-max-k", "-2"],
        &["--intersect", ts, "--features", fs, "--tract-min-k", "10", "--tract-max-k", "4"],
        &["--intersect", ts, "--features", fs, "--feat-strand", "sideways"],
        &["--intersect", ts, "--features", fs, "--tract-min-len", "100", "--tract-max-len", "5"],
        &["--intersect", ts, "--features", fs, "--feat-class", "no_such_class"],
        &["--intersect", "--bogus-flag", "x"],
        &["--table"],
        &["--table", "9"],
        &["--table", "abc"],
        &["--tract-id"],
        &["--tract-id", "ACX"],
        &["--decode"],
        &["--decode", "-5"],
        &["--chromsizes"],
        &["--discover", "--gap"],
        &["--discover", "missing.fa", "--nmax", "63"],
        &["--gtf2bed", "x.gtf", "--derive"],
        &["--gtf2bed", "x.gtf", "--derive=bogus:1", "--chromsizes", "s.tsv"],
        &["--bogus-mode"],
    ];
    for args in cases {
        let out = vcid(args);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(2), "args {args:?} must exit 2, stderr: {stderr}");
        assert!(stderr.contains("error:"), "args {args:?} must print an error: line");
        assert!(!stderr.contains("panicked"), "args {args:?} must not panic: {stderr}");
        // Mode mistakes also re-print that mode's usage (help UX):
        if args[0] == "--intersect" || args[0] == "--table" || args[0] == "--discover" {
            assert!(stderr.contains("usage:") || stderr.contains("--"), "usage shown for {args:?}");
        }
    }
    let _ = std::fs::remove_file(t);
    let _ = std::fs::remove_file(f);
}

/// Drift guard: every `--flag` printed by `--intersect --help` must be
/// a flag the real parser recognises. A flag that was renamed or
/// dropped in the parser (but left in the help text) produces the
/// parser's own `unexpected argument` rejection — that is the failure.
#[test]
fn every_documented_intersect_flag_is_recognised() {
    let out = vcid(&["--intersect", "--help"]);
    assert_eq!(out.status.code(), Some(0));
    let text = String::from_utf8_lossy(&out.stdout);
    let t = scratch("d1.bed");
    let f = scratch("d2.bed");
    let mut checked = 0;
    for word in text.split_whitespace() {
        let flag = word.trim_matches(|c: char| !c.is_alphanumeric() && c != '-');
        // Mode names mentioned in prose (e.g. "census with vcid
        // --biotypes") are not intersect flags and must be skipped,
        // like the mode token --intersect itself.
        if !flag.starts_with("--") || flag == "--help" || flag == "--intersect"
            || flag == "--biotypes" || flag.len() <= 2
        {
            continue;
        }
        // Recognised either with a value (value-taking flags) or bare
        // (switches); either way "unexpected argument" must be absent.
        // Redirect output into scratch: a recognised, parseable probe
        // actually RUNS intersect, and the default --out-prefix would
        // drop files in the repo root.
        let with_val = vcid(&["--intersect", t.to_str().unwrap(), "--features",
                              f.to_str().unwrap(), flag, "x",
                              "--out-prefix", scratch("drift_out").to_str().unwrap()]);
        let wv = String::from_utf8_lossy(&with_val.stderr).into_owned();
        let recognised = !wv.contains("unexpected argument");
        let bare = if recognised {
            with_val
        } else {
            let b = vcid(&["--intersect", t.to_str().unwrap(), "--features",
                           f.to_str().unwrap(), flag,
                           "--out-prefix", scratch("drift_out").to_str().unwrap()]);
            let bs = String::from_utf8_lossy(&b.stderr).into_owned();
            assert!(!bs.contains("unexpected argument"),
                    "help documents {flag} but the parser rejects it: {bs}");
            b
        };
        assert_ne!(bare.status.code(), Some(101), "{flag} must not panic");
        checked += 1;
    }
    assert!(checked >= 10, "expected the help text to document >=10 flags, saw {checked}");
    let _ = std::fs::remove_file(t);
    let _ = std::fs::remove_file(f);
}
