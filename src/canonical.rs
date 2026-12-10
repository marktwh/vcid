//! # canonical — rotations, reverse-complementation, and canonical names
//!
//! Two words of the same length represent the *same circular vector* iff
//! one can be reached from the other by
//!
//! * a cyclic rotation ρ (spinning the disc), and/or
//! * the reverse-complementation ι (`w ↦ complement of w read backwards`,
//!   i.e. reading the same double-helix segment off the opposite strand).
//!
//! ρ and ι generate a dihedral group of order 2n (ι² = id, ιρ = ρ⁻¹ι).
//! To *name* an orbit unambiguously — for deduplication, for CSV output,
//! and for cross-checking against other implementations — we need a
//! canonical element of each orbit. We use the **Lyndon representative**:
//! for a primitive word, the unique lexicographically smallest rotation.
//! (A Lyndon word is a primitive word that is strictly smaller than all
//! of its non-trivial rotations; primitivity gives uniqueness.)
//!
//! Note the subtlety: ι maps a Lyndon word to some rotation class, whose
//! Lyndon representative is generally *not* `ι(w)` itself — `ι(w)` is
//! primitive but rarely rotation-minimal. So every orbit bookkeeping step
//! goes through [`lyndon_rep`].

use crate::alphabet::complement;

/// Index of the lexicographically minimal rotation of `w`, via Duval's
/// minimum-representation algorithm (M. Duval, 1988).
///
/// Cost: **O(n) time, O(1) extra space**, worst-case. The algorithm scans
/// a virtual copy of `w+w` (indices mod n) maintaining a candidate answer
/// `ans` and skipping ahead in chunks using the standard two-way Duval
/// factorisation — the `while i <= k { i += j - k }` inner skip is what
/// buys the linear bound; a naive "try every start position" scan would be
/// O(n²) per word.
///
/// For a *primitive* word the minimum rotation is unique; for
/// non-primitive words this returns one of several tied minima, which is
/// still a deterministic canonical choice.
pub fn min_rotation(w: &[u8]) -> usize {
    let n = w.len();
    assert!(n > 0, "min_rotation of the empty word is undefined");
    let mut i = 0usize;
    let mut ans = 0usize;
    while i < n {
        ans = i; // best answer so far
        let mut j = i + 1; // probe position
        let mut k = i; // offset inside current candidate
        while j < 2 * n && w[k % n] <= w[j % n] {
            if w[k % n] < w[j % n] {
                // w[i..] is strictly better than the aligned competitor:
                // restart the local comparison at i.
                k = i;
            } else {
                // Equal characters: keep walking both.
                k += 1;
            }
            j += 1;
        }
        // All start positions up to k are dominated; skip past them.
        while i <= k {
            i += j - k;
        }
    }
    ans
}

/// The canonical name of the rotation orbit of `w`: its lexicographically
/// minimal rotation, as a fresh `Vec`. O(n) time.
pub fn lyndon_rep(w: &[u8]) -> Vec<u8> {
    let r = min_rotation(w);
    let n = w.len();
    // Rotate left by r: pull w[r], w[r+1], ..., wrapping.
    (0..n).map(|t| w[(r + t) % n]).collect()
}

/// Reverse-complementation ι: read `w` backwards, complementing each
/// letter. This is the "opposite strand" map. O(n).
///
/// ι is an involution (ι(ι(w)) = w) and an *anti*-automorphism of
/// concatenation: ι(xy) = ι(y)ι(x). Both facts are used in the pairing
/// proof below.
pub fn revcomp(w: &[u8]) -> Vec<u8> {
    w.iter().rev().map(|&b| complement(b)).collect()
}

/// Canonical name of the full (rotation + reverse-complement) orbit of
/// `w`: the smaller, lexicographically, of the Lyndon representatives of
/// `w` and `ι(w)`. Two words share an orbit iff they share this key.
///
/// Why the min of the two Lyndon reps and not something cleverer: within
/// a D_n orbit the only rotation-orbit representatives are `[w]` and
/// `[ι(w)]` (the two "chiral halves"), and the dihedral relations
/// ιρ = ρ⁻¹ι show there are no others. This key is what the brute-force
/// module uses, so pairing (which avoids materialising it) can be checked
/// against it directly.
pub fn orbit_key(w: &[u8]) -> Vec<u8> {
    let a = lyndon_rep(w);
    let b = lyndon_rep(&revcomp(w));
    if a <= b { a } else { b }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alphabet::from_acgt;

    #[test]
    fn min_rotation_small_hand_cases() {
        // Cases worked out by hand.
        assert_eq!(min_rotation(&from_acgt("ACGT").unwrap()), 0); // already minimal
        assert_eq!(min_rotation(&from_acgt("CGTA").unwrap()), 3); // rotation ACGT
        assert_eq!(min_rotation(&from_acgt("GTAC").unwrap()), 2);
        // Ties on non-primitive words: deterministic, still a minimum.
        assert_eq!(min_rotation(&from_acgt("ACAC").unwrap()), 0);
    }

    #[test]
    fn lyndon_rep_is_rotation_invariant_and_idempotent() {
        let w = from_acgt("TTAGGT").unwrap();
        let r = lyndon_rep(&w);
        // Rotating must not change the canonical name...
        let mut rot = w.clone();
        for _ in 0..w.len() {
            rot.rotate_left(1);
            assert_eq!(lyndon_rep(&rot), r);
        }
        // ...and applying the name to an already-minimal word is a no-op.
        assert_eq!(lyndon_rep(&r), r);
    }

    #[test]
    fn revcomp_round_trips() {
        let w = from_acgt("ACGTTGCA").unwrap();
        assert_eq!(revcomp(&revcomp(&w)), w);
        // Concatenation anti-homomorphism, on one concrete split.
        let (x, y) = w.split_at(3);
        let mut joined = revcomp(y);
        joined.extend(revcomp(x));
        assert_eq!(revcomp(&w), joined);
    }

    #[test]
    fn orbit_key_recognises_equivalent_words() {
        // CAT, ATC, TCA are one rotation orbit; each should share a key
        // with the key of the reverse complement of any member.
        let cat = from_acgt("CAT").unwrap();
        let atc = from_acgt("ATC").unwrap();
        let rcat = revcomp(&cat); // = ATG
        assert_eq!(orbit_key(&cat), orbit_key(&atc));
        assert_eq!(orbit_key(&cat), orbit_key(&rcat));
        // And distinguishes a different orbit (TAG is its own revcomp
        // class family, distinct from CAT's: keys must differ).
        let tag = from_acgt("TAG").unwrap();
        assert_ne!(orbit_key(&cat), orbit_key(&tag));
    }
}
