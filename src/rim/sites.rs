//! Match rim atoms to their input positions and bonds outside the hexagon mesh.
use super::{Analysis, Rim};
use crate::{AtomSite, AtomType, MotifType};
use std::fmt;

/// A Klein site is an outer atom with a carbon bond outside the hexagon
/// mesh. The atom keeps its original Z, A or H label.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum KleinType {
    /// An isolated zigzag site with an attachment.
    Zigzag,
    /// A member of an armchair pair with an attachment.
    Armchair,
    /// A member of a protruding hexagon with an attachment.
    ProtrudingHexagon,
}

impl KleinType {
    /// Human-readable name. The `Display` implementation uses snake case.
    pub fn name(self) -> &'static str {
        match self {
            Self::Zigzag => "Klein zigzag",
            Self::Armchair => "Klein armchair",
            Self::ProtrudingHexagon => "Klein protruding hexagon",
        }
    }
}

impl fmt::Display for KleinType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Zigzag => "klein_zigzag",
            Self::Armchair => "klein_armchair",
            Self::ProtrudingHexagon => "klein_protruding_hexagon",
        })
    }
}

/// One atom on an accepted rim, combining the edge configuration and carbon bonds.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RimAtom {
    /// One-based input position in this frame, counting all species.
    /// This position can differ from an explicit atom ID in [crate::Frame::atom_ids].
    pub atom_row: usize,
    /// Label, partners and motif membership from the edge configuration.
    pub site: AtomSite,
    /// Named Klein type, if this outer atom has both a Z/A/H label and an attachment.
    pub klein: Option<KleinType>,
    /// One-based input positions of directly attached carbon neighbors.
    /// Only outer atoms report attachments.
    pub attached_rows: Vec<usize>,
}

/// Two measurements of edge length on an accepted rim. The hexagon mesh
/// gives a direct count and the edge configuration gives a weighted motif count.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct OuterEdgeCheck {
    /// Rim atoms with mesh degree 2.
    pub outer_edge_atoms: usize,
    /// Number of Z motifs.
    pub zigzag_sites: usize,
    /// Number of A motifs, each containing two outer atoms.
    pub armchair_pairs: usize,
    /// Number of H motifs, each containing three outer atoms.
    pub protruding_hexagons: usize,
    /// Kept for report compatibility. Zero on every accepted rim.
    pub other_outer_atoms: usize,
}

impl OuterEdgeCheck {
    /// Weighted contribution of all outer motifs. See Motifs.weighted_outer_rim.
    pub fn motif_sum(&self) -> usize {
        self.zigzag_sites
            + 2 * self.armchair_pairs
            + 3 * self.protruding_hexagons
            + self.other_outer_atoms
    }

    /// A positive value means the motifs account for too few outer edge atoms.
    pub fn difference(&self) -> i128 {
        self.outer_edge_atoms as i128 - self.motif_sum() as i128
    }
}

impl Analysis {
    /// All atoms of an accepted rim in boundary order, using a zero-based rim index.
    /// Returns `None` for a missing, rejected or inconsistent rim.
    /// Only direct attachments determine Klein sites (see `Klein.lean`).
    pub fn rim_atoms(&self, rim_index: usize) -> Option<Vec<RimAtom>> {
        let Rim::Valid { edge, runs, atoms } = self.rims.get(rim_index)? else {
            return None;
        };
        if !edge.matches_trace(runs, atoms.len()) {
            return None;
        }
        let sites = edge.atom_sites()?;
        let mut result = Vec::with_capacity(atoms.len());
        for (&atom_row, site) in atoms.iter().zip(sites) {
            let index = atom_row.checked_sub(1)?;
            if *self.mesh_degrees.get(index)? != site.mesh_degree {
                return None;
            }
            let mut attached_rows = Vec::new();
            if site.mesh_degree == 2 {
                attached_rows.extend(self.outside.get(index)?.iter().map(|&v| v + 1));
            }
            let klein = match site.kind {
                _ if attached_rows.is_empty() => None,
                Some(AtomType::Zigzag) => Some(KleinType::Zigzag),
                Some(AtomType::Armchair) => Some(KleinType::Armchair),
                Some(AtomType::Hexagon) => Some(KleinType::ProtrudingHexagon),
                Some(AtomType::Other) | None => None,
            };
            result.push(RimAtom {
                atom_row,
                site,
                klein,
                attached_rows,
            });
        }
        Some(result)
    }

    /// Check the edge length at the zero-based rim index in [Analysis::rims].
    /// Returns `None` for a missing, rejected or undecodable rim.
    pub fn outer_edge_check(&self, rim_index: usize) -> Option<OuterEdgeCheck> {
        let Rim::Valid { edge, runs, atoms } = self.rims.get(rim_index)? else {
            return None;
        };
        if !edge.matches_trace(runs, atoms.len()) {
            return None;
        }
        let mut counts = OuterEdgeCheck {
            outer_edge_atoms: 0,
            zigzag_sites: 0,
            armchair_pairs: 0,
            protruding_hexagons: 0,
            other_outer_atoms: 0,
        };
        // Count outer atoms on the mesh independently of the lattice
        // vector labels, motif membership and step count.
        for &position in atoms {
            let degree = self.mesh_degrees.get(position.checked_sub(1)?)?;
            counts.outer_edge_atoms += usize::from(*degree == 2);
        }
        for motif in edge.motifs()? {
            match motif.kind {
                MotifType::ZigzagSite => counts.zigzag_sites += 1,
                MotifType::ArmchairPair => counts.armchair_pairs += 1,
                MotifType::ProtrudingHexagon => counts.protruding_hexagons += 1,
                MotifType::TwofoldRun => return None,
                MotifType::AntiZigzagSite
                | MotifType::AntiArmchairPair
                | MotifType::RecessedHexagon
                | MotifType::ThreefoldRun => {}
            }
        }
        Some(counts)
    }
}
