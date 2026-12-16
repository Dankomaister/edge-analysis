//! Infer an oriented rim from carbon coordinates without assuming a tube axis.
mod alignment;
mod bonds;
mod boundary;
mod compact;
mod defects;
mod mesh;
mod report;
mod sites;
mod trace;
mod tube;

#[cfg(test)]
mod tests;

use crate::{Frame, InterfaceRings, lattice::Edge};
pub use alignment::{Aligner, Alignment, Geometry};
use bonds::{Graph, bonds};
use mesh::Topology;
pub use report::{AtomCounts, EdgeReport};
pub use sites::{KleinType, OuterEdgeCheck, RimAtom};
use std::collections::HashSet;
use trace::trace;
pub use tube::TubeAtom;
use tube::TubeSizes;

/// Classification of one boundary loop.
#[derive(Debug)]
pub enum Rim {
    /// An accepted oriented lattice circuit and the aligned physical boundary.
    Valid {
        /// Canonical lattice word, with the original handedness.
        edge: Edge,
        /// Exposed sides of each visited hexagon, aligned with incoming labels.
        runs: Vec<usize>,
        /// One-based atom rows within this frame, in boundary order.
        atoms: Vec<usize>,
    },
    /// A nonhexagonal interface has no graphene edge word.
    /// Each ring lists one-based atom rows once, in cyclic order.
    InterfaceDefect {
        /// Deduplicated cycles in order of increasing ring size, then row order.
        rings: Vec<Vec<usize>>,
    },
    /// An otherwise intact rim contains four consecutive outer atoms.
    /// Each group lists their one-based input rows in boundary order.
    FourOuter {
        /// Groups aligned with the provisional oriented word.
        groups: Vec<[usize; 4]>,
    },
}

/// Mesh and candidate rims for one input snapshot.
#[derive(Debug)]
pub struct Analysis {
    // Diagnostic words for invalid mesh loops, never a valid assignment.
    provisional: Vec<(usize, Edge)>,
    tube: TubeSizes,
    /// Number of chordless carbon six-cycles in the frame.
    pub hexagons: usize,
    /// Candidate loops in detection order. Use the zero-based index with [Self::edge_report].
    pub rims: Vec<Rim>,
    // Number of distinct C–C bonds in at least one hexagon, indexed by
    // zero-based atom position. Measured before the lattice word is built.
    mesh_degrees: Vec<u8>,
    // C–C bonds in no hexagon, also used to test for interface rings.
    outside: Graph,
}

impl Analysis {
    /// Number of carbons in the connected component of the tube backbone,
    /// including every atom in attached chains and branches. Subtract
    /// [Self::tube_size_clean] to count the attached carbons.
    /// Both sizes are zero if there is no detected hexagon.
    pub fn tube_size(&self) -> usize {
        self.tube.total
    }

    /// Number of carbons in the largest vertex-biconnected block of the
    /// C–C graph containing a detected hexagon. For equal backbone sizes,
    /// the larger connected component supplies both counts.
    /// Fused cap and interface rings contribute their atoms. Branches
    /// attached by a single bond or through a single atom stay separate.
    pub fn tube_size_clean(&self) -> usize {
        self.tube.clean
    }
}

/// Analyze one frame using a strict carbon bond cutoff in ångströms.
/// No tube axis, handedness or number of open ends is assumed.
/// Use [Analyzer] to analyze successive frames with topology reuse.
///
/// # Errors
///
/// The cutoff must be positive with a normal finite square and each periodic
/// length must be finite and greater than twice the cutoff. All coordinates
/// must be finite and a declared ID list must have one unique ID per atom.
/// Returns a structural status for invalid input, more than four carbon
/// neighbors, a component winding around the cell, a nonmanifold mesh or
/// ambiguous orientation. An empty list of rims is a successful analysis
/// with no qualifying perimeter.
pub fn analyze(frame: &Frame, cutoff: f64) -> Result<Analysis, &'static str> {
    Analyzer::default().analyze(frame, cutoff)
}

/// Stateful variant of [`analyze`] for a series of frames. The last mesh
/// can be reused only when every ordered adjacency list matches exactly.
#[derive(Default)]
pub struct Analyzer {
    previous: Option<Topology>,
}

impl Analyzer {
    /// Recompute all bonds, periodic positions and orientation scores.
    /// The cutoff and error conditions are the same as for [crate::analyze].
    pub fn analyze(&mut self, frame: &Frame, cutoff: f64) -> Result<Analysis, &'static str> {
        self.analyze_frame(frame, cutoff, None)
            .map(|(data, _)| data)
    }

    /// Also collect the hexagons owning exposed sides of the reported rims
    /// and the nonhexagonal cycles from [Rim::InterfaceDefect]. This includes
    /// rejected rims. The keys use the current frame's IDs even when the
    /// analyzer reuses a cached mesh. See [crate::RingTracker] for an example.
    /// Errors are the same as for [Self::analyze].
    pub fn analyze_with_rings(
        &mut self,
        frame: &Frame,
        cutoff: f64,
    ) -> Result<(Analysis, InterfaceRings), &'static str> {
        self.analyze_snapshot(frame, cutoff)
            .map(|(data, rings, _)| (data, rings))
    }

    /// Like [Self::analyze_with_rings], retaining the unwrapped coordinates
    /// and mesh for optional alignment after the original frame is analyzed.
    pub fn analyze_snapshot<'a>(
        &'a mut self,
        frame: &'a Frame,
        cutoff: f64,
    ) -> Result<(Analysis, InterfaceRings, Geometry<'a>), &'static str> {
        let mut rings = InterfaceRings::default();
        let (analysis, geometry) = self.analyze_frame(frame, cutoff, Some(&mut rings))?;
        Ok((analysis, rings, geometry))
    }

    fn analyze_frame<'a>(
        &'a mut self,
        frame: &'a Frame,
        cutoff: f64,
        mut rings: Option<&mut InterfaceRings>,
    ) -> Result<(Analysis, Geometry<'a>), &'static str> {
        // Public callers can construct a Frame without passing through
        // the reader. Ring identity depends on injectivity (Rings.mapped_ids).
        if let Some(ids) = &frame.atom_ids {
            if ids.len() != frame.atoms.len() {
                return Err("invalid_atom_ids");
            }
            let mut seen = HashSet::with_capacity(ids.len());
            if ids.iter().any(|id| !seen.insert(*id)) {
                return Err("invalid_atom_ids");
            }
        }
        let (adj, xyz) = bonds(frame, cutoff)?;
        if self.previous.as_ref().is_none_or(|t| t.bonds != adj) {
            self.previous = Some(Topology::build(adj, self.previous.as_ref())?);
        }
        let topology = self.previous.as_ref().unwrap();
        let mut rims = Vec::new();
        let mut provisional = Vec::new();
        for sides in &topology.mesh.loops {
            let Some(traced) = trace(
                sides.clone(),
                &topology.faces,
                &xyz,
                &topology.outside,
                frame.atom_ids.as_deref(),
            )?
            else {
                continue;
            };
            if let Some(rings) = rings.as_deref_mut() {
                // A face can own several exposed sides and can occur on
                // more than one rim. See Rings.observed_keys_iff.
                for run in sides.chunk_by(|a, b| a.owner == b.owner) {
                    let face = topology.faces[run[0].owner];
                    rings.insert(frame, &face.map(|i| i + 1));
                }
                if let Rim::InterfaceDefect { rings: defects } = &traced.rim {
                    for rows in defects {
                        rings.insert(frame, rows);
                    }
                }
            }
            if let Some(word) = traced.provisional {
                provisional.push((rims.len(), word));
            }
            rims.push(traced.rim);
        }
        let analysis = Analysis {
            provisional,
            tube: topology.tube.sizes,
            hexagons: topology.faces.len(),
            rims,
            mesh_degrees: topology.mesh.mesh_degrees.clone(),
            outside: topology.outside.clone(),
        };
        Ok((
            analysis,
            Geometry {
                frame,
                xyz,
                topology,
            },
        ))
    }
}
