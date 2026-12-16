//! Inner and outer motifs of a rim in one frame. See Motifs.lean for the partition.
use crate::{AtomType, lattice::Edge};
use std::fmt;

/// Shape of a motif. Only outer motifs give their members an [AtomType].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MotifType {
    /// One outer atom between two inner atoms.
    ZigzagSite,
    /// Two consecutive outer atoms between inner atoms.
    ArmchairPair,
    /// Three outer atoms on one hexagon with four exposed sides.
    ProtrudingHexagon,
    /// Four or more consecutive outer atoms. A dangling hexagon has four.
    TwofoldRun,
    /// One inner atom between two outer atoms.
    AntiZigzagSite,
    /// Two consecutive inner atoms between outer atoms.
    AntiArmchairPair,
    /// Three consecutive inner atoms between outer atoms.
    RecessedHexagon,
    /// Four or more consecutive inner atoms.
    ThreefoldRun,
}

impl MotifType {
    pub(crate) fn for_group(mesh_degree: u8, size: usize) -> Self {
        match (mesh_degree, size) {
            (2, 1) => Self::ZigzagSite,
            (2, 2) => Self::ArmchairPair,
            (2, 3) => Self::ProtrudingHexagon,
            (2, 4..) => Self::TwofoldRun,
            (3, 1) => Self::AntiZigzagSite,
            (3, 2) => Self::AntiArmchairPair,
            (3, 3) => Self::RecessedHexagon,
            (3, 4..) => Self::ThreefoldRun,
            _ => unreachable!("a motif has at least one atom and mesh degree 2 or 3"),
        }
    }

    /// Label of each atom in this motif. Inner motifs return `None`.
    pub fn atom_type(self) -> Option<AtomType> {
        match self {
            Self::ZigzagSite => Some(AtomType::Zigzag),
            Self::ArmchairPair => Some(AtomType::Armchair),
            Self::ProtrudingHexagon => Some(AtomType::Hexagon),
            Self::TwofoldRun => Some(AtomType::Other),
            Self::AntiZigzagSite
            | Self::AntiArmchairPair
            | Self::RecessedHexagon
            | Self::ThreefoldRun => None,
        }
    }
}

impl fmt::Display for MotifType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::ZigzagSite => "zigzag_site",
            Self::ArmchairPair => "armchair_pair",
            Self::ProtrudingHexagon => "protruding_hexagon",
            Self::TwofoldRun => "twofold_run",
            Self::AntiZigzagSite => "anti_zigzag_site",
            Self::AntiArmchairPair => "anti_armchair_pair",
            Self::RecessedHexagon => "recessed_hexagon",
            Self::ThreefoldRun => "threefold_run",
        })
    }
}

/// A maximal cyclic group of consecutive atoms of equal mesh degree.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Motif {
    /// Shape of the whole group.
    pub kind: MotifType,
    /// Two for outer atoms and three for inner atoms.
    pub mesh_degree: u8,
    /// Zero-based positions in the rim, in cyclic order. Each position
    /// contributes to exactly one motif. A motif can span the cut.
    pub positions: Vec<usize>,
}

/// Group rim atoms into motifs from the supplied lattice vector labels,
/// preserving the cut as in [crate::classify_atoms].
/// A protruding hexagon contains three H atoms in one motif.
///
/// ```
/// use edge_analysis::{classify_atoms, classify_motifs, AtomType, MotifType};
///
/// let labels = [0, 0, 0, 0, 0, 0, 0, 0, 5, 1];
/// let atoms = classify_atoms(&labels).unwrap();
/// let motifs = classify_motifs(&labels).unwrap();
/// let tip = motifs.iter().find(|m| m.kind == MotifType::ProtrudingHexagon).unwrap();
/// assert_eq!(tip.positions, [16, 17, 18]);
/// assert!(tip.positions.iter().all(|&p| atoms[p].kind == Some(AtomType::Hexagon)));
/// assert!(atoms.iter().filter(|s| s.mesh_degree == 3).all(|s| s.kind.is_none()));
/// assert_eq!(&motifs[atoms[17].motif], tip);
/// assert!(motifs.iter().all(|m| m.kind != MotifType::ArmchairPair));
/// ```
pub fn classify_motifs(labels: &[u8]) -> Option<Vec<Motif>> {
    Edge::in_given_order(labels)?.motifs()
}

impl Edge {
    /// Group the rim atoms from [Edge::atom_sites] into maximal motifs of
    /// equal mesh degree, ordered by the first position of each motif.
    /// Outer motifs have degree 2 and inner motifs have degree 3.
    pub fn motifs(&self) -> Option<Vec<Motif>> {
        partition(&self.rim_degrees()?)
    }
}

/// Share motif membership and indices between the atom and motif tables.
pub(crate) fn partition(degrees: &[(usize, u8)]) -> Option<Vec<Motif>> {
    let n = degrees.len();
    let degree = |p: usize| degrees[p % n].1;
    // Start after an actual change so a motif crossing position zero
    // is emitted whole. A nonempty balanced loop has both degrees.
    let first = (0..n).find(|&p| degree(p + n - 1) != degree(p))?;
    let mut motifs = Vec::new();
    let mut start = first;
    for stop in first + 1..=first + n {
        let mesh_degree = degree(start);
        if degree(stop) != mesh_degree {
            motifs.push(Motif {
                kind: MotifType::for_group(mesh_degree, stop - start),
                mesh_degree,
                positions: (start..stop).map(|p| p % n).collect(),
            });
            start = stop;
        }
    }
    Some(motifs)
}
