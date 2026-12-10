//! # alphabet — the four nucleotide "letters" as plain bytes
//!
//! ## Why this representation?
//! Every hot path in this crate (Lyndon-word generation, rotation scanning,
//! reverse-complementation) touches individual letters millions of times.
//! The cheapest thing we can do is *never* manipulate `char` or `String` in
//! those loops: each nucleotide is stored as a single `u8` in the range
//! `0..=3`, and the A/C/G/T spelling exists only at the input/output edges.
//!
//! Letter encoding (the order is also the lexicographic order used by the
//! Lyndon generator, so it must stay fixed):
//!
//! | byte | base | complement | comp. byte |
//! |------|------|------------|------------|
//! | 0    | A    | T          | 3          |
//! | 1    | C    | G          | 2          |
//! | 2    | G    | C          | 1          |
//! | 3    | T    | A          | 0          |
//!
//! Note the arithmetic coincidence `comp(b) = 3 - b`. It holds *only*
//! because we chose this particular letter ordering; the code therefore
//! routes every complement through [`complement`] / [`COMP_TABLE`] rather
//! than writing `3 - b` inline, so the ordering can be changed someday
//! without hunting through the crate for magic subtractions.

/// The DNA alphabet size. Generalising the theorem in `formula.rs` to an
/// alphabet of `2k` letters with any fixed-point-free complement involution
/// only requires changing this constant and the table below (Corollary 4.3
/// of the project write-up).
pub const K: u8 = 4;

/// Complement lookup table: `COMP_TABLE[b]` is the Watson–Crick complement
/// of base-`b`. `A↔T` (0↔3) and `C↔G` (1↔2).
///
/// The crucial mathematical property — the *only* structural fact about
/// Watson–Crick pairing that the enumeration theorem ever uses — is that
/// this involution has **no fixed points**: `COMP_TABLE[b] != b` for every
/// letter. That is why no odd-length vector can be its own reverse
/// complement (the middle letter would have to pair with itself), which
/// makes half of the Burnside fixed-point terms vanish.
pub const COMP_TABLE: [u8; K as usize] = [3, 2, 1, 0];

/// Spelling table for display only (byte index -> ASCII base).
const BASES: [u8; K as usize] = [b'A', b'C', b'G', b'T'];

/// Complement of a single letter. Panics on out-of-range input (a
/// programming error: internal letters are always `0..=3`).
#[inline]
pub fn complement(b: u8) -> u8 {
    COMP_TABLE[b as usize]
}

/// Render an internal word (slice of `0..=3` bytes) as an "ACGT" String.
/// Only used at output time; never on a hot path.
pub fn to_acgt(word: &[u8]) -> String {
    word.iter().map(|&b| BASES[b as usize] as char).collect()
}

/// Render an internal word as its letter-wise COMPLEMENT in "ACGT" form —
/// the legacy `Vec2` column convention (`map_to_vec2`): complement only,
/// no reversal. Single allocation, one pass.
pub fn to_acgt_complement(word: &[u8]) -> String {
    word.iter()
        .map(|&b| BASES[COMP_TABLE[b as usize] as usize] as char)
        .collect()
}

/// Parse an "ACGT" string (upper-case) into internal letters.
/// Returns `None` on any unexpected character — used when reading CSVs.
pub fn from_acgt(s: &str) -> Option<Vec<u8>> {
    s.bytes()
        .map(|c| match c {
            b'A' => Some(0),
            b'C' => Some(1),
            b'G' => Some(2),
            b'T' => Some(3),
            _ => None,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complement_is_fixed_point_free_involution() {
        // The mathematical hypothesis behind the whole theorem, stated and
        // tested explicitly: complement(complement(b)) == b, and no b maps
        // to itself.
        for b in 0..K {
            assert_eq!(complement(complement(b)), b);
            assert_ne!(complement(b), b, "letter {b} is its own complement!");
        }
    }

    #[test]
    fn acgt_round_trip() {
        let s = "ACGTACGT";
        let w = from_acgt(s).unwrap();
        assert_eq!(to_acgt(&w), s);
        assert!(from_acgt("ACGN").is_none());
    }
}
