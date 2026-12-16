//! Analyze single-walled carbon nanotube rims in XYZ or LAMMPS trajectories.
//!
//! [Frames] reads snapshots in order. Its [Timeline] skips identical copies at
//! restarts and reconstructs continuous time before applying any frame skips.
//! Use one [Analyzer] per stream to reuse the previous carbon graph where possible.
//! Only [Rim::Valid] records carry accepted oriented lattice words.
//! To follow exposed hexagons and interface defects between frames, use
//! [Analyzer::analyze_with_rings] and [RingTracker].
//! For an optional aligned copy, call [Analyzer::analyze_snapshot], then
//! [Geometry::prepare_alignment] and [Aligner::align] in trajectory order.
//!
//! ```
//! use edge_analysis::{Analyzer, Frame, Frames};
//!
//! let input = include_bytes!("../tests/fixtures/rims.xyz");
//! let mut frames = Frames::new(input.as_slice());
//! let mut analyzer = Analyzer::default();
//! let mut frame = Frame::default();
//! let mut accepted = 0;
//! while frames.read_into(&mut frame)? {
//!     let analysis = analyzer.analyze(&frame, 1.85)?;
//!     for i in 0..analysis.rims.len() {
//!         let report = analysis.edge_report(i).expect("consistent perimeter");
//!         if report.valid() {
//!             accepted += 1;
//!         }
//!     }
//! }
//! assert_eq!(accepted, 6);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! For an existing lattice word, use [classify_atoms] or [classify_motifs]
//! with numeric labels from 0 to 5. They preserve the supplied starting point.

#![warn(missing_docs)]

mod atoms;
pub mod lattice;
mod motifs;
mod rim;
mod rings;
pub mod trajectory;

pub use atoms::{AtomSite, AtomType, classify_atoms};
pub use motifs::{Motif, MotifType, classify_motifs};
pub use rim::{
    Aligner, Alignment, Analysis, Analyzer, AtomCounts, EdgeReport, Geometry, KleinType,
    OuterEdgeCheck, Rim, RimAtom, TubeAtom, analyze,
};
pub use rings::{InterfaceRings, RingLifetime, RingTime, RingTracker};
/// Compatibility path for callers that imported the original XYZ reader.
pub use trajectory as xyz;
pub use trajectory::{Atom, Frame, Frames, Timeline};
