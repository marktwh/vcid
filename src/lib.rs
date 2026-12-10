//! vcid — deterministic ids for canonical paired repeat vectors.
//!
//! Library surface: the module tree is copied wholesale from the
//! `paired_vectors` crate (alphabet / formula / lyndon / canonical /
//! pairing) plus the new `rank` module that turns ids into a pure
//! function of the Vec1 — so two genomes scanned independently mint
//! identical ids for identical novel vectors, at every length, with no
//! shared registry. See `rank`'s module docs for the Sawada–Williams
//! ranking port and the byte-economy analysis; `discover` grows a
//! library from a test sequence with the increasing-n scan and the
//! consecutive-empties stop rule.

pub mod alphabet;
pub mod canonical;
pub mod derive;
pub mod discover;
pub mod fasta;
pub mod formula;
pub mod gtf;
pub mod gzio;
pub mod help;
pub mod intersect;
pub mod lyndon;
pub mod pairing;
pub mod rank;
