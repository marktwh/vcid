//! Deterministic, generation-free ids for canonical paired vectors.
//!
//! # The problem this module solves
//!
//! The v1 scheme (`paired_vectors::idalloc`) assigned ids by *block +
//! rank*, where ranks ≤ 8 came from generating the whole library and
//! discovering longer vectors took a *discovery-order serial*. That
//! breaks one crucial property: scanning genome A and genome B
//! independently could mint different ids for the same novel Vec1,
//! because the serial depends on the order words are first encountered.
//!
//! Here the id is instead a **pure function of the word**:
//!
//! ```text
//! id(w) = LB(n) + rank(ĉ) + 1
//! ```
//!
//! where `ĉ = orbit_key(w)` is the canonical representative (primitive
//! root → least rotation → lexicographic winner against the
//! reverse-complement side — see `canonical.rs`) and `rank(ĉ)` is the
//! number of **primitive Lyndon words of length n that are
//! lexicographically smaller than `ĉ`** — computed without generating
//! anything (see below). Same word ⇒ same canonical ⇒ same rank ⇒ same
//! id, in every genome, every run, in any order — no shared state, no
//! registry arbitration. Two genomes scanning the same novel Vec1
//! *cannot* disagree, because there is nothing left to decide.
//!
//! # Why rank over *primitive Lyndon words*, not over canonical vectors
//!
//! Canonical vectors (orbit keys) are exactly the primitive Lyndon
//! words `ℓ` with `ℓ ≤ κ(ℓ)`, where `κ(ℓ) = lyndon_rep(revcomp(ℓ))` is
//! the least rotation of the reverse-complement side — every orbit
//! contributes its lexicographically smaller Lyndon representative. A
//! *dense* id would need `#{canonical ℓ < w}` for arbitrary bounds `w`,
//! which requires counting orbits that straddle the cut `w` (canonical
//! side below, mirror side above — or vice versa); no digit-DP form of
//! that straddle count is known. The primitive-Lyndon rank however is
//! polynomial-time computable, so we pay **exactly one bit of density**
//! (`#{primitive Lyndon of length n} = 2·B(n)` for n ≥ 2, mirrors pair
//! off and achiral orbits are a vanishing minority) — still within a
//! couple of bits of the information-theoretic floor
//! `log₂ B(n) ≈ 2n − log₂(6n)`.
//!
//! # The ranking algorithm (Sawada–Williams)
//!
//! Ported from J. Sawada & A. Williams, *Practical Algorithms to Rank
//! Necklaces, Lyndon Words, and de Bruijn Sequences*
//! (https://socs.uoguelph.ca/~sawada/papers/ranking.pdf); the
//! underlying counting identity is due to Kociumaka, Radoszewski &
//! Rytter (CPM 2014). Define, for any bound word β of length d:
//!
//! ```text
//! T(β) = #{ x ∈ Σ^d : minrot(x) ≤ β }      (finite lexicographic)
//! ```
//!
//! the number of length-d strings whose necklace representative is ≤ β.
//! Then the number of Lyndon words of length n that are ≤ α is
//!
//! ```text
//! LynRank(α) = (1/n) · Σ_{d | n} μ(n/d) · T(α[1..d]) .
//! ```
//!
//! The intuition: Σ over divisors with μ keeps exactly the aperiodic
//! orbits, and each aperiodic orbit below α contributes n member
//! strings, hence the 1/n. (A naive Burnside directly against the
//! infinite bound `α^ω` does **not** work: `{x : x^ω < α^ω}` is not
//! rotation-invariant — shifting `x^ω` shifts its comparison against
//! `α^ω` — a fact the T(β) formulation sidesteps cleanly.)
//!
//! `T(β)` itself is computed in O(d²) after normalizing β down to the
//! largest necklace β′ ≤ β (`largest_necklace`, which terminates
//! because the longest-Lyndon-prefix length strictly decreases each
//! iteration): the DP table `B(t, j)` counts strings of length t with
//! prefix β′[1..j] in which every non-empty suffix is greater than β′,
//! and `T` is assembled from per-rotation-position blocks
//! (`A(t, j) = B(t−1, 0)·(#symbols < β′[j+1])·k^{n−t−j}` for the
//! non-wraparound case, and a suffix-overlap formula using
//! `suf(i, j)` = longest suffix of β′[i..j] that is a prefix of β′ for
//! the wraparound case). All details follow the paper's Algorithm 2 /
//! C appendix line-for-line, with the alphabet indices converted from
//! the paper's 1-based Σ = {1..k} to our 0-based 0..K−1.
//!
//! # Unranking
//!
//! Number-of-Lyndon-words-with-a-given-prefix, per the paper's §6:
//! `L_n(p) = LynRank(LargestLyndon(p·k^{n−j})) − LynRank(LargestLyndon(p·1^{n−j}))`,
//! with the `p = 1^j` special case returning only the first term. The
//! r-th word is then found with ≤ 4·n prefix queries.
//!
//! # Byte economy
//!
//! `id < LB(n) + L(n) = LB(n+1)` with `L(n) = P(n)/n ≈ 4^n/n`, so
//! `id_bits ≈ 2n − log₂(2n)` — strictly fewer bits than the packed
//! Vec1 itself (`2n` bits) for every `n ≥ 3`, which is the formal
//! sense of "the id grows more slowly than the vector" (and much
//! slower than its ACGT text). LEB128 varints then give a monotone
//! ladder measured exactly by the tests: 1 B for n ≤ 4, 2 B for 5–8,
//! 3 B for 9–12, … No injective scheme can asymptotically beat
//! 2n − log₂(2n) bits: distinguishing `≈ 4^n/(2n)` words costs that
//! much by counting.

use crate::alphabet::K;
use crate::formula::mobius;

/// All positive divisors of `n`, ascending. Periods stay small (≤ 62),
/// so the naive √n pairing walk is plenty.
pub fn divisors(n: usize) -> Vec<usize> {
    let mut small = Vec::new();
    let mut large = Vec::new();
    let mut d = 1;
    while d * d <= n {
        if n % d == 0 {
            small.push(d);
            if d * d != n {
                large.push(n / d);
            }
        }
        d += 1;
    }
    large.reverse();
    small.extend(large);
    small
}

// --------------------------------------------------------------------------
// The Sawada–Williams auxiliary scans (their Algorithm 1).
// --------------------------------------------------------------------------

/// Core Duval-style scan (paper's `Lyn`/`IsNecklace` loop): walks the
/// word tracking `p` = current longest Lyndon-prefix length; a symbol
/// greater than the one `p` back opens a longer Lyndon prefix, a
/// smaller one ENDS the scan (the word cannot be a necklace). Returns
/// `(p, ended_early)`.
fn lyn_scan(a: &[u8]) -> (usize, bool) {
    debug_assert!(!a.is_empty());
    let mut p: usize = 1;
    for i in 1..a.len() {
        if a[i] < a[i - p] {
            return (p, true);
        }
        if a[i] > a[i - p] {
            p = i + 1;
        }
    }
    (p, false)
}

/// Length of the longest prefix of `a` that is a Lyndon word.
pub fn lyn_len(a: &[u8]) -> usize {
    lyn_scan(a).0
}

/// Whether `a` is a necklace (a word that is ≤ every rotation of
/// itself, possibly periodic): the paper's test — the scan must run to
/// the end (no smaller-than-tracked symbol) AND the final Lyndon
/// prefix length must divide n (word = power of that prefix).
pub fn is_necklace(a: &[u8]) -> bool {
    let (p, early) = lyn_scan(a);
    !early && a.len() % p == 0
}

/// The lexicographically largest NECKLACE ≤ `a` (paper's
/// `LargestNecklace`): repeatedly drop the last symbol of the longest
/// Lyndon prefix by one and fill the tail with the top symbol. Each
/// iteration strictly decreases that prefix length, so the loop runs
/// ≤ n times; the all-minimum word is itself a necklace, so no symbol
/// can underflow.
pub fn largest_necklace(a: &[u8]) -> Vec<u8> {
    let mut b = a.to_vec();
    while !is_necklace(&b) {
        let p = lyn_len(&b);
        debug_assert!(b[p - 1] > 0, "necklace normalization underflow");
        b[p - 1] -= 1;
        for t in b.iter_mut().skip(p) {
            *t = K - 1;
        }
    }
    b
}

/// The lexicographically largest LYNDON word ≤ `a`, or `None` if `a`
/// is the all-minimum word (below which no Lyndon word exists) —
/// callers must special-case that prefix per the paper's §6. Same walk
/// as `largest_necklace` but iterating until the whole word is Lyndon.
pub fn largest_lyndon(a: &[u8]) -> Option<Vec<u8>> {
    let mut b = a.to_vec();
    while lyn_len(&b) != b.len() {
        let p = lyn_len(&b);
        if b[p - 1] == 0 {
            // Only reachable for the all-minimum bound (see module
            // docs): there is no Lyndon word at or below it.
            return None;
        }
        b[p - 1] -= 1;
        for t in b.iter_mut().skip(p) {
            *t = K - 1;
        }
    }
    Some(b)
}

/// `T(β) = #{x ∈ Σ^d : minrot(x) ≤ β}` — the paper's Algorithm 2
/// verbatim (alphabet converted to 0-based: `(k − a_{j+1})` becomes
/// `K−1−β[j]` = count of symbols above; `(a_{j+1} − 1)` becomes
/// `β[j]` = count of symbols below). `β` is first normalized to the
/// largest necklace ≤ it, which does not change T.
pub fn t_count(bound: &[u8]) -> u128 {
    let n = bound.len();
    let neck = largest_necklace(bound);

    // power[e] = K^e
    let mut pw = vec![1u128; n + 1];
    for e in 1..=n {
        pw[e] = pw[e - 1] * K as u128;
    }

    // B[t][j] = # strings of length t with prefix neck[0..j] in which
    // every non-empty suffix is greater than the whole necklace.
    // Recurrence (paper §2.1): B(0,0)=1; B(t,t)=0;
    // B(t,j) = B(t,j+1) + (#symbols > neck[j]) · B(t−j−1, 0).
    let mut b = vec![vec![0u128; n + 1]; n + 1];
    b[0][0] = 1;
    for t in 1..=n {
        b[t][t] = 0;
        for j in (0..t).rev() {
            b[t][j] = b[t][j + 1] + ((K - 1 - neck[j]) as u128) * b[t - j - 1][0];
        }
    }

    // suf[i][j] (1-based as in the paper) = length of the longest
    // suffix of neck[i..j] that is a prefix of neck. One Duval-style
    // scan per start i.
    let mut suf = vec![vec![0usize; n + 1]; n + 1];
    for i in 2..=n {
        let mut s = i;
        for j in i..=n {
            if neck[j - 1] > neck[j - s] {
                s = j + 1;
            }
            // Written as `j + 1 - s` (never `j - s + 1`): s may equal
            // j+1, which the C original handles with signed arithmetic
            // but Rust usize would underflow mid-expression.
            suf[i][j] = j + 1 - s;
        }
    }

    // Assemble T: the j = n block contributes the rotations of neck
    // (count = lyn_len), then one block per rotation start t and
    // matched-prefix length j.
    let mut tot = lyn_len(&neck) as u128;
    for t in 1..=n {
        for j in 0..n {
            if j + t <= n {
                // Non-wraparound: σ of length t−1 all-suffixes-greater
                // (B(t−1,0)), a symbol strictly below neck[j] (neck[j]
                // choices in 0-based), free tail of K^{n−t−j}.
                tot += b[t - 1][0] * neck[j] as u128 * pw[n - t - j];
            } else {
                // Wraparound: the prefix straddles the end; suffix
                // constraints reduce to a B-table lookup via the
                // longest prefix-matching suffix s of neck[n−t+2..j].
                let s = if j < n - t + 2 { 0 } else { suf[n - t + 2][j] };
                if neck[j] > neck[s] {
                    tot += b[n - j + s][s + 1]
                        + ((neck[j] - neck[s] - 1) as u128) * b[n - j - 1][0];
                }
            }
        }
    }
    tot
}

/// `LynRank(α)` — the number of Lyndon words of length `|α|` that are
/// **≤ α** (finite lexicographic). Valid for an arbitrary bound word:
/// the Möbius/T identity itself only holds for NECKLACE bounds (the
/// paper's `Rank` states "a valid Lyndon word or necklace" — for a
/// non-necklace bound the raw T-sum is not even divisible by n; e.g.
/// bound `CA` gives acc=5), so any bound is first pushed down to the
/// largest necklace beneath it, which changes nothing: a Lyndon word is
/// ≤ α iff it is ≤ that necklace.
pub fn rank_le(a: &[u8]) -> u128 {
    let b = largest_necklace(a);
    let n = b.len();
    let mut acc: i128 = 0;
    for d in divisors(n) {
        let mu = mobius((n / d) as u64);
        let term = t_count(&b[..d]) as i128;
        acc += match mu {
            1 => term,
            -1 => -term,
            _ => 0,
        };
    }
    debug_assert!(acc >= 0 && acc as u128 % n as u128 == 0, "T-sums not divisible by {n} for {b:?}");
    (acc / n as i128) as u128
}

/// Whether `a` is itself a Lyndon word (aperiodic necklace): the
/// longest-Lyndon-prefix scan covers the whole word exactly then.
pub fn is_lyndon(a: &[u8]) -> bool {
    lyn_len(a) == a.len()
}

/// `#{primitive Lyndon ℓ of length n : ℓ < w}` for an **arbitrary
/// bound word** `w`. The workhorse behind canonical ranks; strict
/// version of `rank_le`.
pub fn primitive_less(w: &[u8]) -> u128 {
    rank_le(w) - is_lyndon(w) as u128
}

/// Number of primitive Lyndon words of length `n` = size of id-block
/// for length `n` = `P(n)/n` (closed form, u128 range for n ≤ 62).
pub fn block_len(n: usize) -> u128 {
    assert!(n >= 1 && n <= 62, "u128 block math covers n ≤ 62");
    let mut sum: i128 = 0;
    for d in divisors(n) {
        let mu = mobius(d as u64);
        // Σ μ(d) · 4^(n/d):  4^(n/d) = 2^(2(n/d)), and n/d ≤ 62 ⇒ fits u128.
        let pw = 1u128 << (2 * (n / d));
        sum += mu as i128 * pw as i128;
    }
    // The Möbius sum is divisible by n (it is n·#Lyndon… exactly P(n)).
    (sum / n as i128) as u128
}

/// `LB(n) = Σ_{i=1}^{n−1} L(i)` — id base of the length-`n` block. Ids
/// of shorter vectors therefore never collide with longer ones, exactly
/// as in the v1 length-blocked scheme, and the ladder is monotone:
/// `id < LB(n+1)` for every word of length `n`.
pub fn block_base(n: usize) -> u128 {
    (1..n).map(block_len).sum()
}

/// Rank of a **canonical** word (orbit key) among primitive Lyndon
/// words — the in-block offset. The public entry points canonicalise
/// first, so the debug assertion never fires in normal use.
pub fn rank_canonical(canonical: &[u8]) -> u128 {
    debug_assert!(
        crate::canonical::orbit_key(canonical) == canonical,
        "rank_canonical called on non-canonical word"
    );
    primitive_less(canonical)
}

/// Whether `w` is primitive (not a power of a shorter word). Checked
/// directly against every proper divisor-period: NOTE that
/// `orbit_key(w).len() == w.len()` is NOT a primitivity test — the
/// min-rotation canonicalisation preserves length even for powers
/// (pitfall recorded in the v1 crate's tests).
pub fn is_primitive(w: &[u8]) -> bool {
    let n = w.len();
    for d in divisors(n) {
        if d < n && w.chunks(d).all(|c| c == &w[..d]) {
            return false;
        }
    }
    true
}

/// The deterministic id of `word`: canonicalise (which also selects
/// between all 2n rotational/chiral encounter forms — see
/// `canonical.rs`), reject non-primitive words, then
/// `id = LB(n) + rank(ĉ) + 1`. Returns `None` for non-ACGT symbols or
/// non-primitive words (a tract's minimal period is primitive by
/// construction, so real tracts always succeed).
pub fn id_of_word(word: &[u8]) -> Option<u128> {
    if word.is_empty() || word.len() > 62 || !is_primitive(word) {
        return None;
    }
    let key = crate::canonical::orbit_key(word);
    Some(block_base(word.len()) + rank_canonical(&key) + 1)
}

/// Number of Lyndon words of length `n` having `prefix` as prefix
/// (paper §6): rank difference between the largest Lyndon words below
/// the prefix's completion extremes. The all-minimum-prefix special
/// case drops the lower term (nothing is below A…A).
pub fn count_with_prefix(prefix: &[u8], n: usize) -> u128 {
    debug_assert!(!prefix.is_empty() && prefix.len() <= n);
    if prefix.len() == n {
        return is_lyndon(prefix) as u128;
    }
    let mut hi = prefix.to_vec();
    hi.resize(n, K - 1);
    let hi = largest_lyndon(&hi).expect("top completion is never below all-A");
    let r2 = rank_le(&hi);
    if prefix.iter().all(|&x| x == 0) {
        return r2; // §6 special case: no Lyndon word below A^j completions
    }
    let mut lo = prefix.to_vec();
    lo.resize(n, 0);
    let lo = largest_lyndon(&lo).expect("non-all-A prefix always has a Lyndon below");
    r2 - rank_le(&lo)
}

/// The `r`-th primitive Lyndon word of length `n` in lexicographic
/// order (0-based). Descends position by position, 4 prefix-count
/// queries each (`count_with_prefix`), so O(n²·τ·4·n)-ish overall —
/// milliseconds at n = 60.
pub fn unrank(n: usize, r: u128) -> Vec<u8> {
    assert!(r < block_len(n), "r outside the length-{n} block");
    let mut w: Vec<u8> = Vec::with_capacity(n);
    let mut r = r;
    while w.len() < n {
        let mut placed = false;
        for c in 0..K as u8 {
            let mut p = w.clone();
            p.push(c);
            let cnt = count_with_prefix(&p, n);
            if r < cnt {
                w = p;
                placed = true;
                break;
            }
            r -= cnt;
        }
        debug_assert!(placed, "unrank fell off the block at len {}", w.len());
    }
    debug_assert!(is_lyndon(&w));
    w
}

/// Id → (length, canonical word… or rather the primitive Lyndon word
/// with that rank — ids minted by `id_of_word` always land on
/// canonical words, and decoding recovers them exactly). Searches the
/// block ladder, then un-ranks inside the block.
pub fn word_of_id(id: u128) -> Option<Vec<u8>> {
    let mut base = 0u128;
    for n in 1..=62usize {
        let len = block_len(n);
        if id > base && id <= base + len {
            return Some(unrank(n, id - base - 1));
        }
        base += len;
    }
    None
}

// --------------------------------------------------------------------------
// Varint (LEB128) over u128: the byte-economy layer.
// --------------------------------------------------------------------------

/// Little-endian base-128 (LEB128) encoding of a `u128` id. Values
/// `id < 2^(7b)` take exactly `b` bytes: 1 B for n ≤ 4, 2 B for 5–8,
/// 3 B for 9–12, … — the id's byte length tracks `log₂ id ≈ 2n −
/// log₂(2n)` bits, i.e. grows slower than the packed vector's own
/// `2n` bits in relative terms and four times slower than its ACGT
/// text in absolute terms.
pub fn varint_encode(value: u128, out: &mut Vec<u8>) {
    let mut v = value;
    loop {
        let byte = (v & 0x7f) as u8;
        v >>= 7;
        if v == 0 {
            out.push(byte);
            return;
        }
        out.push(byte | 0x80);
    }
}

/// Decode one LEB128 varint from the front of `bytes`, returning the
/// value and the number of bytes consumed. Malformed continuations
/// (truncated input, overlong encodings beyond u128) return `None`.
pub fn varint_decode(bytes: &[u8]) -> Option<(u128, usize)> {
    let mut value: u128 = 0;
    let mut shift = 0u32;
    for (i, &b) in bytes.iter().enumerate() {
        let chunk = (b & 0x7f) as u128;
        // Reject overlong encodings: bits past 127 would silently drop.
        if shift >= 128 || (shift == 121 && chunk > 1) {
            return None;
        }
        value |= chunk << shift;
        if b & 0x80 == 0 {
            return Some((value, i + 1));
        }
        shift += 7;
    }
    None
}

/// Encoded byte length of `value` without materialising the encoding.
pub fn varint_len(value: u128) -> usize {
    let mut b = 1;
    let mut v = value >> 7;
    while v != 0 {
        b += 1;
        v >>= 7;
    }
    b
}

// ==========================================================================
// Tests
// ==========================================================================
#[cfg(test)]
mod tests {
    use super::*;
    use crate::canonical::{lyndon_rep, revcomp};
    use crate::pairing::for_each_paired_vector;

    /// Brute force: all primitive Lyndon words of length n, sorted.
    fn brute_primitive_lyndon(n: usize) -> Vec<Vec<u8>> {
        let mut all = Vec::new();
        let total = 4usize.pow(n as u32);
        for x in 0..total {
            let mut w = vec![0u8; n];
            let mut v = x;
            for slot in w.iter_mut().rev() {
                *slot = (v % 4) as u8;
                v /= 4;
            }
            if lyndon_rep(&w) == w && is_primitive(&w) {
                all.push(w);
            }
        }
        all.sort();
        all
    }

    /// The core oracle: for every bound word over lengths ≤ 6, the
    /// ported Sawada–Williams rank must agree with brute-force
    /// counting against the sorted primitive-Lyndon list (4 096 +
    /// 16 384 bounds per length). This pins the *arbitrary-bound*
    /// form, strictly stronger than pinning ranks on Lyndon words
    /// only.
    #[test]
    fn sawada_williams_matches_brute_force_all_bounds() {
        for n in 1..=7usize {
            let lyndon = brute_primitive_lyndon(n);
            let total = 4usize.pow(n as u32);
            for x in 0..total {
                let mut w = vec![0u8; n];
                let mut v = x;
                for slot in w.iter_mut().rev() {
                    *slot = (v % 4) as u8;
                    v /= 4;
                }
                let expect = lyndon.iter().filter(|l| l.as_slice() < w.as_slice()).count() as u128;
                assert_eq!(primitive_less(&w), expect, "bound {:?} n={}", w, n);
            }
        }
    }

    /// Block sizes must match the closed form L(n) = P(n)/n.
    #[test]
    fn block_len_matches_closed_form() {
        for n in 1..=12usize {
            assert_eq!(block_len(n), (crate::formula::p(n as u64) / n as u64) as u128, "L({n})");
        }
        for n in 1..=6usize {
            assert_eq!(block_len(n), brute_primitive_lyndon(n).len() as u128, "brute L({n})");
        }
    }

    /// `count_with_prefix` must agree with brute force on n ≤ 5: for
    /// every prefix of length < n, #Lyndon completions.
    #[test]
    fn prefix_counts_match_brute_force() {
        for n in 2..=5usize {
            let lyndon = brute_primitive_lyndon(n);
            for j in 1..n {
                for x in 0..4usize.pow(j as u32) {
                    let mut p = vec![0u8; j];
                    let mut v = x;
                    for slot in p.iter_mut().rev() {
                        *slot = (v % 4) as u8;
                        v /= 4;
                    }
                    let expect =
                        lyndon.iter().filter(|l| &l[..j] == p.as_slice()).count() as u128;
                    assert_eq!(count_with_prefix(&p, n), expect, "prefix {:?} n={}", p, n);
                }
            }
        }
    }

    /// Ordering property: canonical words arrive from the generator in
    /// strict lexicographic order, so their ranks must strictly
    /// increase, stay inside the block, and number exactly B(n). The
    /// block-size / count relation empirically proves the ×2 density
    /// claim: block_len(n) ≈ 2·B(n).
    #[test]
    fn canonical_ranks_strictly_increase_in_block() {
        for n in 1..=8usize {
            let mut prev: Option<u128> = None;
            let mut count = 0u64;
            for_each_paired_vector(n, |w| {
                let r = rank_canonical(w);
                if let Some(p) = prev {
                    assert!(r > p, "rank not increasing at n={}", n);
                }
                assert!(r < block_len(n), "rank escaped block n={}", n);
                prev = Some(r);
                count += 1;
            });
            assert_eq!(count, crate::formula::b(n as u64), "B({n})");
            assert!(block_len(n) <= 2 * crate::formula::b(n as u64) as u128 + 1, "density n={n}");
        }
    }

    /// Round-trip: unrank then rank must be identity over the WHOLE
    /// block for small n (every r), and over random ranks for larger n.
    #[test]
    fn unrank_round_trip() {
        for n in 1..=5usize {
            for r in 0..block_len(n) {
                let w = unrank(n, r);
                assert_eq!(primitive_less(&w), r, "round-trip n={} r={}", n, r);
                assert!(is_lyndon(&w), "unranked word not Lyndon n={n} r={r}");
            }
        }
        // Random ranks across blocks 6..=12 with a deterministic LCG.
        let mut s = 0x5dee5eedu64;
        let mut nxt = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s
        };
        for n in 6..=12usize {
            let len = block_len(n);
            for _ in 0..32 {
                let r = (nxt() as u128 * nxt() as u128) % len;
                let w = unrank(n, r);
                assert_eq!(primitive_less(&w), r, "rnd round-trip n={n}");
                assert!(is_lyndon(&w));
            }
        }
    }

    /// word_of_id ↔ id round-trip through the block ladder, over the
    /// entire generated library n ≤ 9.
    #[test]
    fn id_word_round_trip() {
        for n in 1..=9usize {
            for_each_paired_vector(n, |w| {
                let id = id_of_word(w).unwrap();
                let back = word_of_id(id).unwrap();
                assert_eq!(back, w, "canonical round-trip via id {}", id);
            });
        }
    }

    /// THE determinism property: every encounter form of a word — all
    /// rotations, both strands, all rotations of both strands — mints
    /// exactly the same id. This is what "two genomes scanned
    /// independently" needs, tested against the whole generated library
    /// plus longer non-generated lengths (12, 18, 24 — no generation
    /// involved, pure ranking).
    #[test]
    fn every_encounter_form_mints_the_same_id() {
        for n in 1..=7usize {
            for_each_paired_vector(n, |w| {
                let base = id_of_word(w).unwrap();
                let rc = revcomp(w);
                for k in 0..n {
                    let mut r = Vec::with_capacity(n);
                    r.extend_from_slice(&w[k..]);
                    r.extend_from_slice(&w[..k]);
                    assert_eq!(id_of_word(&r).unwrap(), base, "rotation id n={n} k={k}");
                    let mut rr = Vec::with_capacity(n);
                    rr.extend_from_slice(&rc[k..]);
                    rr.extend_from_slice(&rc[..k]);
                    assert_eq!(id_of_word(&rr).unwrap(), base, "revcomp-rotation id n={n} k={k}");
                }
            });
        }
        // Longer words, generation-free: random primitive words at
        // n = 12, 18, 24 must agree across all 2n encounter forms.
        // NB: take the symbol from the HIGH bits of the LCG — `nxt() % 4`
        // would cycle with period 4 in the low bits and make every draw
        // at n divisible by 4 a literal power (vacuous sweep!). The
        // `checked` assertion below catches that class of bug.
        let mut s = 0xcafe0feed0decadeu64;
        let mut nxt = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s
        };
        for n in [12usize, 18, 24] {
            let mut checked = 0;
            for _ in 0..32 {
                let w: Vec<u8> = (0..n).map(|_| ((nxt() >> 40) & 3) as u8).collect();
                if !is_primitive(&w) {
                    continue; // skip non-primitive draws
                }
                checked += 1;
                let base = id_of_word(&w).unwrap();
                for k in 0..n {
                    let mut r = Vec::with_capacity(n);
                    r.extend_from_slice(&w[k..]);
                    r.extend_from_slice(&w[..k]);
                    assert_eq!(id_of_word(&r).unwrap(), base, "n={n} rot {k}");
                }
                let rc = revcomp(&w);
                for k in 0..n {
                    let mut r = Vec::with_capacity(n);
                    r.extend_from_slice(&rc[k..]);
                    r.extend_from_slice(&rc[..k]);
                    assert_eq!(id_of_word(&r).unwrap(), base, "n={n} rc rot {k}");
                }
            }
            assert!(checked >= 25, "rng produced too few primitive words at n={n} (vacuous sweep)");
        }
    }

    /// Non-primitive words (AA = A², ACAC = (AC)², …) have no id of
    /// their own — their minimal period owns it.
    #[test]
    fn non_primitive_words_have_no_id() {
        use crate::alphabet::from_acgt;
        assert_eq!(id_of_word(&from_acgt("AA").unwrap()), None);
        assert_eq!(id_of_word(&from_acgt("ACAC").unwrap()), None);
        assert_eq!(id_of_word(&from_acgt("GCGCGCGC").unwrap()), None);
        assert!(id_of_word(&from_acgt("ACA").unwrap()).is_some());
    }

    // ------------------------------------------------------------------
    // Exhaustive injectivity proofs of the id pipeline (paper:
    // documents/id_construction_injectivity_formal.tex). The theorem
    // chain is: orbit_key is a complete invariant of D_n-orbits
    // (exhaustive here to n <= 9), rank is a strict order-embedding of
    // canonical reps into [0, L(n)) (every id checked at n <= 8), and
    // the SW algorithm computes the true Lyndon rank (bounds exhaustive
    // to n <= 7; T-sum identity itself by Sawada-Williams).
    // ------------------------------------------------------------------

    /// orbit_key induces a BIJECTION D_n-orbits -> its image, and the
    /// number of distinct keys over ALL 4^n words equals the closed
    /// form B(n). Exhaustive n <= 9 (4^9 = 262 144 words).
    #[test]
    fn orbit_key_bijection_exhaustive_n9() {
        use crate::canonical::orbit_key;
        use std::collections::HashSet;
        for n in 1..=9usize {
            let mut keys = HashSet::new();
            let total = 4usize.pow(n as u32);
            for x in 0..total {
                let mut w = vec![0u8; n];
                let mut v = x;
                for slot in w.iter_mut().rev() {
                    *slot = (v % 4) as u8;
                    v /= 4;
                }
                if is_primitive(&w) {
                    keys.insert(orbit_key(&w));
                }
            }
            assert_eq!(
                keys.len() as u64,
                crate::formula::b(n as u64),
                "distinct orbit keys != B({n})"
            );
        }
    }

    /// Every word's id equals its canonical rep's id (the id ignores
    /// the 2n encounter forms), ids are distinct across orbits, and
    /// decode inverts mint for every CANONICAL word at n <= 8 —
    /// exhaustive over all 4^8 words and all B(n) classes.
    #[test]
    fn id_exhaustive_injective_and_decodable_n8() {
        use crate::canonical::orbit_key;
        use std::collections::HashSet;
        for n in 1..=8usize {
            let mut ids = HashSet::new();
            let total = 4usize.pow(n as u32);
            for x in 0..total {
                let mut w = vec![0u8; n];
                let mut v = x;
                for slot in w.iter_mut().rev() {
                    *slot = (v % 4) as u8;
                    v /= 4;
                }
                if !is_primitive(&w) {
                    continue;
                }
                let id = id_of_word(&w).unwrap();
                assert_eq!(id, id_of_word(&orbit_key(&w)).unwrap());
                ids.insert(id);
                if orbit_key(&w) == w {
                    assert_eq!(word_of_id(id).unwrap(), w, "decode n={n} id={id}");
                }
            }
            assert_eq!(
                ids.len() as u64,
                crate::formula::b(n as u64),
                "distinct ids != B({n})"
            );
        }
    }

    /// Boundary probe at the u128 range limit: random primitive words
    /// of length 61 and 62 mint ids that survive all 2n encounter
    /// forms and sit strictly inside the length-62 block.
    #[test]
    fn id_boundary_probe_n61_n62() {
        let mut s = 0x1ce62feedu64;
        let mut nxt = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s
        };
        for n in [61usize, 62] {
            let base = block_base(n);
            let len = block_len(n);
            for _ in 0..8 {
                let w: Vec<u8> = (0..n).map(|_| ((nxt() >> 40) & 3) as u8).collect();
                if !is_primitive(&w) {
                    continue;
                }
                let id = id_of_word(&w).unwrap();
                assert!(id > base && id <= base + len, "n={n} id outside block");
                let rc = crate::canonical::revcomp(&w);
                for k in 0..n {
                    let mut r = Vec::with_capacity(n);
                    r.extend_from_slice(&w[k..]);
                    r.extend_from_slice(&w[..k]);
                    assert_eq!(id_of_word(&r).unwrap(), id, "n={n} rot {k}");
                    let mut rr = Vec::with_capacity(n);
                    rr.extend_from_slice(&rc[k..]);
                    rr.extend_from_slice(&rc[..k]);
                    assert_eq!(id_of_word(&rr).unwrap(), id, "n={n} rc-rot {k}");
                }
            }
        }
    }

    /// Varint round-trips and truncation rejection.
    #[test]
    fn varint_round_trip_and_ladder() {
        for v in [0u128, 1, 127, 128, 16383, 16384, (1 << 70) - 1, 1 << 90] {
            let mut out = Vec::new();
            varint_encode(v, &mut out);
            assert_eq!(varint_len(v), out.len(), "len {}", v);
            assert_eq!(varint_decode(&out), Some((v, out.len())), "rt {}", v);
        }
        // Truncated input must fail, not silently return a short value.
        let mut big = Vec::new();
        varint_encode(1u128 << 100, &mut big);
        assert_eq!(varint_decode(&big[..big.len() - 1]), None);
    }

    /// Byte-economy claims over the full supported range:
    /// ceil(log2 max id at n) ≤ 2n (fewer bits than the packed word),
    /// and the varint ladder 1→2→3→4→… at the cut points, each also
    /// cross-checked as ceil(bits/7).
    #[test]
    fn id_bits_below_word_bits() {
        for n in 3..=60usize {
            let max_id = block_base(n) + block_len(n); // ids ≤ this
            let bits = 128 - max_id.leading_zeros() as usize;
            assert!(bits <= 2 * n, "n={n}: id {bits} bits > packed word {}", 2 * n);
        }
        let ladder = |n: usize| varint_len(block_base(n) + block_len(n));
        let bits = |n: usize| (128 - (block_base(n) + block_len(n)).leading_zeros()) as usize;
        let check = |n: usize, want: usize| {
            assert_eq!(ladder(n), want, "ladder n={n} ({} bits)", bits(n));
            assert_eq!(ladder(n), (bits(n) + 6) / 7, "ceil(bits/7) n={n}");
        };
        check(1, 1);
        check(4, 1);
        check(5, 2);
        check(8, 2);
        check(9, 3);
        check(12, 3);
        check(13, 4);
        check(20, 6);
    }
}
