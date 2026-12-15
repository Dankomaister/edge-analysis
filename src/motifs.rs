//! Disjoint groups of rim positions. See Motifs.lean for the partition.
//! A motif names the shape in a single frame, without assigning a growth history.
use crate::{AtomType, lattice::Edge};
use std::fmt;

/// The shape of a whole group. Only twofold groups give members an [AtomType].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MotifType {
    /// One exposed twofold atom between two threefold atoms.
    ZigzagSite,
    /// Exactly two consecutive twofold atoms between threefold atoms.
    ArmchairPair,
    /// Three twofold carbons on one hexagon with four exposed sides.
    ProtrudingHexagon,
    /// A longer twofold block, kept intact.
    TwofoldRun,
    /// One isolated threefold atom between two twofold atoms.
    AntiZigzagSite,
    /// Exactly two consecutive threefold atoms between twofold atoms.
    AntiArmchairPair,
    /// Three consecutive threefold atoms between twofold atoms.
    RecessedHexagon,
    /// A longer threefold block, kept intact.
    ThreefoldRun,
}

impl MotifType {
    pub(crate) fn for_block(degree: u8, size: usize) -> Self {
        match (degree, size) {
            (2, 1) => Self::ZigzagSite,
            (2, 2) => Self::ArmchairPair,
            (2, 3) => Self::ProtrudingHexagon,
            (2, 4..) => Self::TwofoldRun,
            (3, 1) => Self::AntiZigzagSite,
            (3, 2) => Self::AntiArmchairPair,
            (3, 3) => Self::RecessedHexagon,
            (3, 4..) => Self::ThreefoldRun,
            _ => unreachable!("a motif is a nonempty block of twos or threes"),
        }
    }

    /// The optional label of a member. Every threefold motif is unlabeled.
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
    /// Zero-based indices into the boundary, in cyclic order. Each position
    /// contributes to exactly one motif. A block can span the last/first cut.
    pub positions: Vec<usize>,
}

/// Group a vector word without changing its cut, as in [crate::classify_atoms].
/// A protrusion contains three H atoms in one motif.
///
/// ```
/// use edge_analysis::{classify_atoms, classify_motifs, AtomType, MotifType};
///
/// let word = [0, 0, 0, 0, 0, 0, 0, 0, 5, 1];
/// let atoms = classify_atoms(&word).unwrap();
/// let motifs = classify_motifs(&word).unwrap();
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
    /// Partition the same perimeter as [Edge::atom_sites] into maximal blocks
    /// of equal mesh degree, ordered by the first position of each block.
    /// Degree 2 motifs cover outer edge atoms. Degree 3 motifs cover inner edge atoms.
    pub fn motifs(&self) -> Option<Vec<Motif>> {
        partition(&self.perimeter_degrees()?)
    }
}

/// Shared by the atom and motif tables so both use identical membership and IDs.
pub(crate) fn partition(degrees: &[(usize, u8)]) -> Option<Vec<Motif>> {
    let n = degrees.len();
    let degree = |p: usize| degrees[p % n].1;
    // Start after an actual change so a motif crossing position zero
    // is emitted whole. A nonempty balanced perimeter has both degrees.
    let first = (0..n).find(|&p| degree(p + n - 1) != degree(p))?;
    let mut motifs = Vec::new();
    let mut start = first;
    for stop in first + 1..=first + n {
        let mesh_degree = degree(start);
        if degree(stop) != mesh_degree {
            motifs.push(Motif {
                kind: MotifType::for_block(mesh_degree, stop - start),
                mesh_degree,
                positions: (start..stop).map(|p| p % n).collect(),
            });
            start = stop;
        }
    }
    Some(motifs)
}
