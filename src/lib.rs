//! SWCNT rim detection from carbon coordinates.
mod atoms;
pub mod lattice;
mod motifs;
mod rim;
pub mod xyz;
pub use atoms::{AtomSite, AtomType, classify_atoms};
pub use motifs::{Motif, MotifType, classify_motifs};
pub use rim::{
    Analysis, Analyzer, AtomCounts, EdgeReport, KleinType, OuterEdgeCheck, Rim, RimAtom, analyze,
};
pub use xyz::{Atom, Frame, Frames};
