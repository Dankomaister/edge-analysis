//! Recover rim atoms and mesh degrees from an edge configuration alone.
//! See Atoms.lean, AtomTypes.lean and Motifs.lean.
use crate::{lattice::Edge, motifs::partition};
use std::fmt;

/// Label of one outer atom, determined by the size of its outer motif.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AtomType {
    /// Z, a zigzag site.
    Zigzag,
    /// A, a member of an armchair pair.
    Armchair,
    /// H, one of the three outer atoms of a protruding hexagon.
    Hexagon,
    /// One of the four outer atoms of a dangling hexagon, outside Z, A and H.
    Other,
}

impl fmt::Display for AtomType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Zigzag => "Z",
            Self::Armchair => "A",
            Self::Hexagon => "H",
            Self::Other => "other",
        })
    }
}

/// One rim position decoded from an edge configuration. [crate::RimAtom]
/// connects this position to the original input atom.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct AtomSite {
    /// Zero-based step index in [Edge::labels]. The label at this index
    /// gives the incoming lattice vector for the run.
    pub step: usize,
    /// Number of bonds belonging to at least one hexagon at this atom.
    /// Outer atoms have degree 2 and inner atoms have degree 3.
    pub mesh_degree: u8,
    /// Outer edge atom label. Inner edge atoms have no label but still have a motif.
    pub kind: Option<AtomType>,
    /// Zero-based index of this atom's motif in [Edge::motifs].
    pub motif: usize,
    /// Zero-based positions of neighbors in the same [crate::Motif],
    /// previous then next. A missing partner is `None`.
    pub partners: [Option<usize>; 2],
}

/// Classify rim atoms from lattice vector labels at the supplied cut.
/// The first position is the inner atom at the start of the first run.
/// See [Edge::atom_sites] for the conditions on the edge configuration.
pub fn classify_atoms(labels: &[u8]) -> Option<Vec<AtomSite>> {
    Edge::in_given_order(labels)?.atom_sites()
}

impl Edge {
    /// One site per rim atom in order, starting at the first change of face.
    /// For an accepted rim these positions index the associated `atoms` list.
    /// Returns `None` unless the chiral vector is nonzero, every run has
    /// one to five exposed sides and the net turn is zero. A run of five
    /// sides yields four [AtomType::Other] sites. The analyzer rejects
    /// a rim with this dangling hexagon.
    pub fn atom_sites(&self) -> Option<Vec<AtomSite>> {
        let degrees = self.rim_degrees()?;
        let motifs = partition(&degrees)?;
        let mut sites = Vec::with_capacity(degrees.len());
        for (motif_index, motif) in motifs.iter().enumerate() {
            let kind = motif.kind.atom_type();
            let positions = &motif.positions;
            for (i, &p) in positions.iter().enumerate() {
                sites.push(AtomSite {
                    step: degrees[p].0,
                    mesh_degree: motif.mesh_degree,
                    kind,
                    motif: motif_index,
                    partners: [
                        i.checked_sub(1).map(|j| positions[j]),
                        positions.get(i + 1).copied(),
                    ],
                });
            }
        }
        // Motifs start at a change of mesh degree. Restore the supplied
        // atom order when a motif spans the cut.
        sites.rotate_right(motifs[0].positions[0]);
        Some(sites)
    }

    /// Common input to the separate atom and motif classifications.
    /// Each pair gives the incoming step index and the mesh degree.
    pub(crate) fn rim_degrees(&self) -> Option<Vec<(usize, u8)>> {
        if self.chirality() == (0, 0) {
            return None;
        }
        let expected = 2 * self.labels().len();
        let mut degrees = Vec::with_capacity(expected);
        for (step, k) in self.decoded_runs().enumerate() {
            if k == 0 || degrees.len() + k > expected {
                return None;
            }
            // At a face change the faces share a third bond into the wall.
            // Between changes both exposed bonds have the same owner.
            degrees.push((step, 3));
            degrees.extend((1..k).map(|_| (step, 2)));
        }
        (degrees.len() == expected).then_some(degrees)
    }
}
