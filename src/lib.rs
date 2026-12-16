//! Analyze single-walled carbon nanotube rims in XYZ or LAMMPS trajectories.
//!
//! A **rim** follows exposed carbon bonds around the open end of a nanotube.
//! Its [edge configuration](lattice::Edge) records one incoming lattice vector
//! label per run of exposed sides on the same hexagon. The [outer motif
//! string](EdgeReport::string) records one letter per zigzag site (Z),
//! armchair pair (A) or protruding hexagon (H) on an accepted rim.
//!
//! # Analyze a trajectory
//!
//! [Frames] reads snapshots in order. Its [Timeline] skips restart copies
//! and maintains the continuous clock before frame selection. Use one
//! [Analyzer] per stream to reuse the hexagon mesh when possible. Check
//! [EdgeReport::valid] before counting edge configurations. A rejected
//! rim can still have a provisional [configuration](EdgeReport::configuration).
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
//!         let report = analysis.edge_report(i).expect("consistent rim");
//!         if report.valid() {
//!             accepted += 1;
//!         }
//!     }
//! }
//! assert_eq!(accepted, 6);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [Analysis::rim_atoms] relates each rim position to the original frame.
//! Use `frame.atom_id(atom.atom_row)` to turn a one-based input position into
//! an atom ID. Without explicit IDs, tracking assumes stable atom order.
//! To follow exposed hexagons and interface defects across frames, use
//! [Analyzer::analyze_with_rings] and [RingTracker]. For an aligned copy,
//! call [Analyzer::analyze_snapshot], then [Geometry::prepare_alignment]
//! and [Aligner::align] in trajectory order.
//!
//! # Read an edge configuration
//!
//! In frame 586 of the illustrated guide, 17 lattice vectors give chiral
//! indices (8,8). The rim has 34 atoms. Its **edge length** counts the
//! 17 outer atoms, including any [Klein sites](KleinType).
//!
//! ```
//! use edge_analysis::{classify_atoms, classify_motifs, lattice::Edge};
//!
//! let labels = [0, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 2, 1, 1, 0, 1];
//! let edge = Edge::from_labels(&labels).unwrap();
//! assert_eq!(edge.labels(), labels); // The guide starts at the canonical cut.
//! assert_eq!(edge.chirality(), (8, 8));
//! let sites = classify_atoms(&labels).unwrap();
//! assert_eq!(sites.len(), 34);
//! assert_eq!(sites.iter().filter(|s| s.mesh_degree == 2).count(), 17);
//! let motifs = classify_motifs(&labels).unwrap();
//! assert_eq!(motifs.iter().filter(|m| m.mesh_degree == 2).count(), 10);
//! let letters: String = motifs.iter().filter_map(|m| m.kind.atom_type())
//!     .map(|kind| kind.to_string()).collect();
//! assert_eq!(letters, "ZAZAAAZHZA");
//! ```
//!
//! [classify_atoms] and [classify_motifs] preserve the supplied starting
//! point. [Edge::from_labels](lattice::Edge::from_labels) chooses the
//! canonical cut. Identifying attachments also requires the carbon bonds.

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
