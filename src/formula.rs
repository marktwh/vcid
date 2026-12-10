//! # formula — closed forms for the counts (the verification oracle)
//!
//! These are the formulas of the project write-up
//! (`documents/theorem_paired_circular_vectors.tex`, Theorem 4.1). They are
//! used in two ways:
//!
//! 1. **As a check oracle.** The generation pipeline enumerates actual
//!    objects; every run compares its per-length counts against these
//!    numbers and aborts loudly on any disagreement. A generator that
//!    silently misses or double-counts vectors is the single most damaging
//!    failure mode for the repeats project, and this catches it cheaply.
//! 2. **As a sizing oracle.** The counts tell us the dictionary budget
//!    before any memory is spent.
//!
//! ## The quantities
//!
//! * `P(n)` — words over `{A,C,G,T}^n` of **exact period n** ("primitive"
//!   words): `P(n) = sum_{d|n} mu(d) * 4^(n/d)`. This is the classical
//!   Witt/Moreau count, obtained by Möbius-inverting the partition
//!   `4^n = sum_{d|n} P(d)` (strings decompose disjointly by minimal
//!   period).
//! * `M(n) = P(n) / n` — **aperiodic necklaces**: primitive words up to
//!   rotation. (The rotation action is free on primitive words, so every
//!   orbit has size exactly n.) These are the rows of the legacy
//!   `valid_sequence_pairs.csv`.
//! * `B(n)` — **paired circular vectors**: primitive words up to rotation
//!   *and* reverse-complementation (identifying a vector with the one read
//!   off the opposite strand). The theorem:
//!
//!   ```text
//!   B(n) = P(n)/(2n)                    if n odd
//!   B(n) = P(n)/(2n) + P(n/2)/4         if n even
//!   ```
//!
//!   Equivalently `B(n) = (M(n) + A(n))/2` where `A(2m) = P(m)/2` is the
//!   number of "achiral" (self reverse-complementary up to rotation)
//!   classes and `A(odd) = 0`.
//!
//! ## Arithmetic width
//!
//! Everything is `u64`. The dominant term is `4^n`; `4^31 = 2^62` still
//! fits, and intermediate sums are bounded by `tau(n) * 4^n`. Since the
//! *generation* side is exponential and we only run to n = 8 here, we
//! assert `n <= 20` (4^20 = 2^40) to keep this module comfortably safe
//! without any checked-arithmetic gymnastics.

/// The Möbius function μ(n) by trial division.
///
/// Definition: μ(1) = 1; μ(n) = 0 if n is divisible by a square > 1;
/// otherwise μ(n) = (-1)^(number of distinct prime factors of n).
///
/// In the formulas μ is the Möbius function of the *divisibility poset* —
/// the weight that makes inclusion–exclusion over "period divides d"
/// events come out right. Trial division is fine: we call it O(sqrt n)
/// times for n ≤ 20.
pub fn mobius(n: u64) -> i64 {
    assert!(n >= 1, "mu is defined on positive integers");
    let mut m = n;
    let mut result: i64 = 1;
    let mut p: u64 = 2;
    while p * p <= m {
        if m % p == 0 {
            let mut exp = 0;
            while m % p == 0 {
                m /= p;
                exp += 1;
            }
            if exp > 1 {
                return 0; // a squared prime divides n  ->  μ(n) = 0
            }
            result = -result; // one more distinct prime factor
        }
        p += 1;
    }
    if m > 1 {
        result = -result; // the one remaining prime factor
    }
    result
}

/// All divisors of `n`, ascending. (Small n; simple O(sqrt n) collection.)
fn divisors(n: u64) -> Vec<u64> {
    let mut small = Vec::new();
    let mut large = Vec::new();
    let mut d = 1u64;
    while d * d <= n {
        if n % d == 0 {
            small.push(d);
            if d * d != n {
                large.push(n / d);
            }
        }
        d += 1;
    }
    small.extend(large.into_iter().rev());
    small
}

/// `P(n)`: number of primitive (exact-period-n) words of length n over the
/// four-letter alphabet. `4u64.pow()` cannot overflow for the `n <= 20` we
/// assert (largest single term `4^20 = 2^40`; the divisor sum adds at most
/// a dozen comparable terms with cancellation, and the final value is the
/// true non-negative count).
pub fn p(n: u64) -> u64 {
    assert!((1..=20).contains(&n), "formula module is scoped to n <= 20");
    let mut acc: i128 = 0;
    for d in divisors(n) {
        acc += mobius(d) as i128 * (4i128.pow((n / d) as u32));
    }
    assert!(acc >= 0);
    acc as u64
}

/// `M(n) = P(n)/n`: aperiodic necklaces of length n (= Lyndon words of
/// length n) over four letters.
pub fn m(n: u64) -> u64 {
    p(n) / n
}

/// `B(n)`: distinct **paired circular vectors** of length n — the quantity
/// this crate generates, and the class count χ₄(n) of
/// Bell–Bivins–Louck–Metropolis–Stein (Adv. Appl. Math. 14 (1993) 348–367);
/// see also Chen–Louck (Adv. Appl. Math. 18 (1997) 18–32), Theorem 4.2.
///
/// * odd `n`:  every orbit has size `2n` (no reflection fixes a primitive
///   word, because a reflection's axis necessarily passes through a
///   position and that position's letter would have to be its own
///   complement — impossible), so `B(n) = P(n)/2n`.
/// * even `n`: the `n/2` reflections whose axis passes only *between*
///   positions each fix exactly `P(n/2)` primitive words (the words
///   `u·ι(u)` with `u` primitive of length `n/2` — a *counting* identity,
///   not a bijection: see Remark 3.1 of the write-up), giving Burnside
///   `(P(n) + (n/2)·P(n/2)) / 2n`.
pub fn b(n: u64) -> u64 {
    if n % 2 == 1 {
        p(n) / (2 * n)
    } else {
        p(n) / (2 * n) + p(n / 2) / 4
    }
}

/// `V(n) = sum_{i=1..n} B(i)`: the cumulative vocabulary up to length n —
/// equivalently, the last id used by the length-blocked id scheme
/// (`idalloc`): length n owns the half-open block (V(n-1), V(n)].
pub fn v(n: u64) -> u64 {
    assert!((1..=20).contains(&n), "formula module is scoped to n <= 20");
    (1..=n).map(b).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mobius_known_values() {
        // First 12 values, the textbook sequence 1,-1,-1,0,-1,1,-1,0,0,1,-1,0.
        let expect = [1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0];
        for (i, e) in expect.iter().enumerate() {
            assert_eq!(mobius(i as u64 + 1), *e);
        }
    }

    #[test]
    fn counts_match_hand_computed_table() {
        // P(n), M(n), B(n) for n = 1..=12 — verified three independent ways
        // (closed form / Burnside fixed-point BFS / exhaustive brute force)
        // during the derivation, and cross-checked against the legacy
        // repeats_2025 CSV outputs for n <= 6.
        let p_expect = [
            4, 12, 60, 240, 1_020, 4_020, 16_380, 65_280, 262_080, 1_047_540, 4_194_300,
            16_772_880,
        ];
        let m_expect = [4, 6, 20, 60, 204, 670, 2_340, 8_160, 29_120, 104_754, 381_300, 1_397_740];
        let b_expect = [2, 4, 10, 33, 102, 350, 1_170, 4_140, 14_560, 52_632, 190_650, 699_875];
        for n in 1..=12u64 {
            assert_eq!(p(n), p_expect[(n - 1) as usize], "P({n})");
            assert_eq!(m(n), m_expect[(n - 1) as usize], "M({n})");
            assert_eq!(b(n), b_expect[(n - 1) as usize], "B({n})");
        }
    }

    #[test]
    fn master_partition_identity_holds() {
        // The identity the whole derivation rests on: 4^n = sum_{d|n} P(d).
        for n in 1..=14u64 {
            let sum: u64 = divisors(n).iter().map(|&d| p(d)).sum();
            assert_eq!(sum, 4u64.pow(n as u32), "4^{n} = sum P(d)");
        }
    }

    #[test]
    fn achiral_count_corollary_is_integral() {
        // A(2m) = P(m)/2 must be an integer for every m we use — cheap
        // smoke test of the integrality claim in the write-up.
        for n in (2..=16u64).step_by(2) {
            assert_eq!(p(n / 2) % 2, 0, "P({}) must be even", n / 2);
        }
    }
}
