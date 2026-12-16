//! Edge reports for accepted and rejected rims. A rejected rim can still
//! supply a provisional edge configuration from the hexagon mesh.
use super::{Analysis, Rim};
use crate::{MotifType, lattice::Edge};

/// Counts of individual outer atoms by motif type.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AtomCounts {
    /// Individual members of armchair pairs.
    pub armchair: usize,
    /// Isolated zigzag sites.
    pub zigzag: usize,
    /// Individual members of protruding hexagons.
    pub hexagon: usize,
}

/// One rim in one frame. An edge configuration without an outer motif
/// string is provisional.
#[derive(Debug, Default)]
pub struct EdgeReport<'a> {
    /// Edge configuration when available. It is provisional unless [Self::valid] returns true.
    pub configuration: Option<&'a Edge>,
    /// One Z, A or H per outer motif on an accepted rim, starting at the canonical cut.
    pub string: Option<String>,
    /// Total nanotube size, including all attached chains and branches.
    pub tube_size: usize,
    /// Clean nanotube size, the backbone carbon count. Both sizes apply to the whole frame.
    pub tube_size_clean: usize,
    /// Counts of outer atoms including those with attachments.
    pub atoms: AtomCounts,
    /// Klein sites, the subset of outer atoms with at least one directly attached carbon.
    pub klein: AtomCounts,
}

impl EdgeReport<'_> {
    /// Edge length counts the outer edge atoms of an accepted rim.
    /// A rejected rim reports zero even with a provisional edge configuration.
    pub fn length(&self) -> usize {
        if self.valid() {
            self.atoms.armchair + self.atoms.zigzag + self.atoms.hexagon
        } else {
            0
        }
    }

    /// True for an accepted rim with an outer motif string.
    pub fn valid(&self) -> bool {
        self.string.is_some()
    }
}

impl Analysis {
    /// Report the edge configuration and one letter per outer motif in
    /// rim order. Rejected rims retain the nanotube sizes and any provisional
    /// configuration, with zero atom counts and no motif string.
    /// Returns `None` for a missing rim or an inconsistent trace.
    pub fn edge_report(&self, rim_index: usize) -> Option<EdgeReport<'_>> {
        let mut report = EdgeReport {
            tube_size: self.tube_size(),
            tube_size_clean: self.tube_size_clean(),
            ..EdgeReport::default()
        };
        let Rim::Valid { edge, runs, atoms } = self.rims.get(rim_index)? else {
            report.configuration = self
                .provisional
                .iter()
                .find(|(i, _)| *i == rim_index)
                .map(|(_, configuration)| configuration);
            return Some(report);
        };
        // Each run starts with one inner atom. The k-1 remaining atoms
        // form one maximal outer motif for k > 1, even at the cyclic cut.
        // This counts outer motifs directly without building Edge::motifs.
        if !edge.matches_trace(runs, atoms.len()) {
            return None;
        }
        let mut motif_string = String::with_capacity(runs.len());
        let mut remaining = atoms.as_slice();
        for &k in runs {
            let (run, rest) = remaining.split_at_checked(k)?;
            remaining = rest;
            let (inner, outer) = run.split_first()?;
            if self.mesh_degrees.get(inner.checked_sub(1)?)? != &3 {
                return None;
            }
            if outer.is_empty() {
                continue;
            }
            let mut klein_sites = 0;
            for position in outer {
                let idx = position.checked_sub(1)?;
                if *self.mesh_degrees.get(idx)? != 2 {
                    return None;
                }
                // A Klein site counts once regardless of the number of
                // neighbors or the length of the chain behind each bond.
                klein_sites += usize::from(!self.outside.get(idx)?.is_empty());
            }
            let (letter, atoms, klein) = match MotifType::for_group(2, outer.len()) {
                MotifType::ZigzagSite => ('Z', &mut report.atoms.zigzag, &mut report.klein.zigzag),
                MotifType::ArmchairPair => {
                    ('A', &mut report.atoms.armchair, &mut report.klein.armchair)
                }
                MotifType::ProtrudingHexagon => {
                    ('H', &mut report.atoms.hexagon, &mut report.klein.hexagon)
                }
                _ => unreachable!("a checked trace has only Z, A and H outer motifs"),
            };
            motif_string.push(letter);
            *atoms += outer.len();
            *klein += klein_sites;
        }
        debug_assert!(remaining.is_empty());
        report.configuration = Some(edge);
        report.string = Some(motif_string);
        Some(report)
    }
}
