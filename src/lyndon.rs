//! # lyndon — generation of all Lyndon words of a fixed length, in order
//!
//! A Lyndon word is a primitive word that is strictly smaller than every
//! non-trivial rotation; equivalently, it is the canonical (lex-min)
//! representative of a rotation orbit of primitive words. Generating
//! *only* the Lyndon words of length n therefore produces exactly the
//! `M(n)` aperiodic necklaces — each orbit hit exactly once — with no
//! filtering, hashing, or rotation tests anywhere in the pipeline.
//!
//! ## The algorithm: Fredricksen–Maiorana "simple" (1978)
//!
//! We use the classic recursive generation (D. Fredricksen & I. Maiorana,
//! "Necklaces with fixed content and related combinatorial problems",
//! SIAM J. Comput. 7 (1978) 17–29; the recursive form is due to Duval's
//! 1988 treatment). State: an array `a[0..=n]` and two indices:
//!
//! * `t` — the position currently being filled (1-based),
//! * `h` — the length of the current Lyndon "preperiod" `a[1..=h]`.
//!
//! At each position there are exactly two kinds of continuation:
//!
//! 1. **Copy**: `a[t] = a[t-h]` — keep repeating the preperiod (the
//!    lexicographically smallest continuation).
//! 2. **Lift**: for each letter `j > a[t-h]`: set `a[t] = j` and start a
//!    new preperiod of length `t`.
//!
//! When `t` runs past `n`, the infinite periodic word `a[1..=h]^ω` has
//! been pinned down over a full period `n`; the length-`h` preperiod
//! `a[1..=h]` is a Lyndon word whose length divides `n`, and the original
//! theorem emits it when `n mod h == 0`.
//!
//! **Filtering to exact length n.** A length-n string produced with
//! preperiod `h < n` is `v^(n/h)` for a Lyndon word `v` of length `h` —
//! *imprimitive by construction*. Therefore the Lyndon words of length
//! exactly n are precisely the emissions with `h == n`, and we emit only
//! those. This single comparison is the entire "primitivity filter":
//! primitive-ness never needs to be *tested*, it is true by construction.
//!
//! ## Efficiency
//!
//! * Emissions happen in **lexicographic order** — exploited by
//!   `pairing.rs` to deduplicate mirror pairs with no hash set.
//! * Work is **constant amortized time per emitted word** (O(1) array
//!   writes between outputs, plus O(1) amortized per recursion node); the
//!   generator touches only a single reused `n+1`-byte array — O(n) total
//!   working memory, zero allocation per word.
//! * The recursive form is used (not the iterative "successor" form)
//!   because n ≤ 8 makes recursion depth a non-issue while keeping the
//!   code literally the published algorithm.

/// Emit every Lyndon word of length exactly `n` over the alphabet
/// `0..K`, in lexicographic order, calling `f` with a slice into the
/// generator's internal buffer.
///
/// IMPORTANT CONTRACT for callers: the slice passed to `f` aliases the
/// generator's working array — it is only valid for the duration of the
/// call. Copy it (`to_vec()`) if you need to keep it. This avoids one
/// allocation per generated word for callers that stream straight to
/// output (the CSV writer does exactly this).
pub fn for_each_lyndon_word(n: usize, mut f: impl FnMut(&[u8])) {
    assert!(n >= 1, "there are no Lyndon words of length 0");
    // Index 0 is the sentinel that starts the copy-rule at t == 1
    // (a[1] := a[1-1] = a[0] = 0, the first letter of the alphabet).
    let mut a = vec![0u8; n + 1];
    gen(n, 1, 1, &mut a, &mut f);
}

/// The FKM recursive core. `t` = current (1-based) position, `h` =
/// current preperiod length. See module docs for the two continuations.
fn gen(n: usize, t: usize, h: usize, a: &mut [u8], f: &mut impl FnMut(&[u8])) {
    if t > n {
        // A full period of the periodic word a[1..=h]^ω is pinned down.
        // Emit iff the preperiod has full length — i.e. the pinned word
        // is primitive (exact period n). See module docs.
        if h == n {
            f(&a[1..=n]);
        }
        return;
    }
    // Continuation 1 (copy): extend the current preperiod. This branch
    // is taken first, which is what makes the emission order lexicographic.
    a[t] = a[t - h];
    gen(n, t + 1, h, a, f);
    // Continuation 2 (lift): raise position t above the copied letter,
    // which starts a new preperiod of length t. Each lift is
    // lexicographically larger than everything emitted so far.
    let mut j = a[t - h] + 1;
    while j < crate::alphabet::K {
        a[t] = j;
        gen(n, t + 1, t, a, f);
        j += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::canonical::min_rotation;
    use crate::formula;

    #[test]
    fn small_n_exact_sets_by_hand() {
        // Over alphabet {0,1}: Lyndon words of length 3 are 001 and 011
        // (a hand check; with K=2, M(3) = (8-2)/3 = 2).
        // Our generator is fixed to K=4, so hand-check K=4, n=2 instead:
        // primitive rotation classes: {AC,AG,AT,CG,CT,GT} -> rep words
        // 01,02,03,12,13,23 in byte codes.
        let mut got = Vec::new();
        for_each_lyndon_word(2, |w| got.push(w.to_vec()));
        assert_eq!(
            got,
            vec![
                vec![0, 1],
                vec![0, 2],
                vec![0, 3],
                vec![1, 2],
                vec![1, 3],
                vec![2, 3],
            ]
        );
        // n=1: every single letter is a Lyndon word.
        let mut one = Vec::new();
        for_each_lyndon_word(1, |w| one.push(w.to_vec()));
        assert_eq!(one, vec![vec![0], vec![1], vec![2], vec![3]]);
    }

    #[test]
    fn generator_matches_formula_and_lyndon_definition_to_n_8() {
        // Three assertions per n:
        //  (a) count == M(n) from the closed form (independent derivation),
        //  (b) every emitted word is rotation-minimal (Duval), i.e. really
        //      a Lyndon rep,
        //  (c) output is strictly lexicographically increasing.
        for n in 1..=8usize {
            let mut prev: Option<Vec<u8>> = None;
            let mut count = 0u64;
            for_each_lyndon_word(n, |w| {
                count += 1;
                assert_eq!(min_rotation(w), 0, "emitted word is not rotation-min");
                if let Some(p) = &prev {
                    assert!(&p[..] < w, "emission order not strictly increasing");
                }
                prev = Some(w.to_vec());
            });
            assert_eq!(count, formula::m(n as u64), "M({n}) mismatch");
        }
    }
}
