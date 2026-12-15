//! Infer an oriented rim from carbon coordinates without assuming a tube axis.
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

use crate::{Frame, lattice::Edge};
use bonds::{Graph, bonds};
use mesh::Topology;
pub use report::{AtomCounts, EdgeReport};
pub use sites::{KleinType, OuterEdgeCheck, RimAtom};
use trace::trace;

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
    tube_size: usize,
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
    /// Number of carbons in the largest vertex-biconnected block of the
    /// C–C graph containing a detected hexagon, or zero if none exists.
    /// Fused cap and interface rings contribute their atoms. Branches
    /// attached by a single bond or through a single atom stay separate.
    pub fn tube_size(&self) -> usize {
        self.tube_size
    }
}

/// Analyze one frame using a strict carbon bond cutoff in ångströms.
/// No tube axis, handedness or number of open ends is assumed.
/// Use [Analyzer] to analyze successive frames with topology reuse.
///
/// # Errors
///
/// Returns a structural status when the cutoff or periodic cell is invalid,
/// a carbon has more than four neighbors, a component winds around the cell,
/// the mesh is nonmanifold or orientation is ambiguous. An empty list of rims
/// is a successful analysis with no qualifying perimeter.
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
        let (adj, xyz) = bonds(frame, cutoff)?;
        if self.previous.as_ref().is_none_or(|t| t.bonds != adj) {
            self.previous = Some(Topology::build(adj, self.previous.as_ref())?);
        }
        let topology = self.previous.as_ref().unwrap();
        let mut rims = Vec::new();
        let mut provisional = Vec::new();
        for sides in &topology.mesh.loops {
            if let Some(traced) = trace(sides.clone(), &topology.faces, &xyz, &topology.outside)? {
                if let Some(word) = traced.provisional {
                    provisional.push((rims.len(), word));
                }
                rims.push(traced.rim);
            }
        }
        Ok(Analysis {
            provisional,
            tube_size: topology.tube_size,
            hexagons: topology.faces.len(),
            rims,
            mesh_degrees: topology.mesh.mesh_degrees.clone(),
            outside: topology.outside.clone(),
        })
    }
}
