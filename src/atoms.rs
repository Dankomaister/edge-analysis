//! Decode the oriented vector word into the atoms on the hexagon perimeter.
//! See Atoms.lean, AtomTypes.lean and Motifs.lean. Coordinates and non-mesh
//! bonds play no role.
use crate::{lattice::Edge, motifs::partition};
use std::fmt;

/// Assignment of one twofold perimeter atom, based on the length of its motif.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AtomType {
    /// Z, a zigzag site.
    Zigzag,
    /// A, a member of an armchair pair.
    Armchair,
    /// H, one of the three exposed atoms of a protruding hexagon.
    Hexagon,
    /// A member of a longer twofold run, with no Z/A/H assignment.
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

/// One perimeter position decoded from a lattice word, before mapping it to input rows.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct AtomSite {
    /// Zero-based index of the incoming lattice vector for this run.
    pub step: usize,
    /// Number of incident bonds in the hexagon mesh, ignoring attached chains.
    pub mesh_degree: u8,
    /// Outer edge atom label. Inner edge atoms have no label but still have a motif.
    pub kind: Option<AtomType>,
    /// Zero-based index of this atom's sole group in [Edge::motifs].
    pub motif: usize,
    /// Zero-based positions of same-degree neighbors, previous then next.
    /// An atom can have two such bonds within a single [crate::Motif].
    pub partners: [Option<usize>; 2],
}

/// Classify a sequence at its supplied cut, without canonicalizing it.
/// The first position is the start of the first vector's exposed run.
/// See [Edge::atom_sites] for the assumptions on the sequence.
pub fn classify_atoms(labels: &[u8]) -> Option<Vec<AtomSite>> {
    Edge::in_given_order(labels)?.atom_sites()
}

impl Edge {
    /// One site per boundary atom in order, starting at the first owner change.
    /// For an analyzed rim these positions index the associated `atoms` list.
    /// A general lattice word need not describe an exposed perimeter. Require
    /// a nonzero translation, 1..=5 exposed sides per run and zero net turn.
    pub fn atom_sites(&self) -> Option<Vec<AtomSite>> {
        let degrees = self.perimeter_degrees()?;
        let groups = partition(&degrees)?;
        let mut sites = Vec::with_capacity(degrees.len());
        for (motif, group) in groups.iter().enumerate() {
            let kind = group.kind.atom_type();
            let positions = &group.positions;
            for (i, &p) in positions.iter().enumerate() {
                sites.push(AtomSite {
                    step: degrees[p].0,
                    mesh_degree: group.mesh_degree,
                    kind,
                    motif,
                    partners: [
                        i.checked_sub(1).map(|j| positions[j]),
                        positions.get(i + 1).copied(),
                    ],
                });
            }
        }
        // Groups start at a degree change. Restore the supplied atom order
        // when position zero was in the middle or at the end of a group.
        sites.rotate_right(groups[0].positions[0]);
        Some(sites)
    }

    /// Common input to the separate atom and motif classifications.
    /// Each pair gives the incoming step index and the mesh degree.
    pub(crate) fn perimeter_degrees(&self) -> Option<Vec<(usize, u8)>> {
        if self.chirality() == (0, 0) {
            return None;
        }
        let labels = self.labels();
        let mut degrees = Vec::with_capacity(2 * labels.len());
        for (step, &direction) in labels.iter().enumerate() {
            // Invert next = (direction + k - 2) mod 6, including the seam.
            let next = labels[(step + 1) % labels.len()];
            let k = (next + 8 - direction) % 6;
            if k == 0 {
                return None;
            }
            // At a face change the faces share a third bond into the wall.
            // Between changes both exposed bonds have the same owner.
            degrees.push((step, 3));
            degrees.extend((1..k).map(|_| (step, 2)));
        }
        (degrees.len() == 2 * labels.len()).then_some(degrees)
    }
}
