//! Compact trajectory records. The defect flag is independent of whether
//! the remaining hexagonal mesh supplies a provisional lattice word.
use super::{Analysis, Rim};
use crate::{MotifType, lattice::Edge};

/// Numbers of individual outer atoms, including any decorated members.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AtomCounts {
    /// Individual members of armchair pairs.
    pub armchair: usize,
    /// Isolated zigzag sites.
    pub zigzag: usize,
    /// Individual members of protruding hexagons.
    pub hexagon: usize,
}

/// One rim at one timestep. A word with no motif string is provisional.
#[derive(Debug, Default)]
pub struct EdgeReport<'a> {
    /// Oriented word when available. It is provisional unless [Self::valid] returns true.
    pub configuration: Option<&'a Edge>,
    /// One Z, A or H per outer motif on an accepted rim, starting at the word cut.
    pub string: Option<String>,
    /// All carbons connected to the tube, including attached chains and branches.
    pub tube_size: usize,
    /// Backbone carbon count excluding attachments. Both sizes are frame-wide.
    pub tube_size_clean: usize,
    /// Counts of outer atoms including those with attachments.
    pub atoms: AtomCounts,
    /// Subset of the outer atoms with one or more directly attached carbons.
    pub klein: AtomCounts,
}

impl EdgeReport<'_> {
    /// Number of assigned outer edge atoms. Invalid rims report zero
    /// even when the hexagonal mesh supplies a provisional word.
    pub fn length(&self) -> usize {
        if self.valid() {
            self.atoms.armchair + self.atoms.zigzag + self.atoms.hexagon
        } else {
            0
        }
    }

    /// False for provisional words, missing rims and unsuccessful analyses.
    pub fn valid(&self) -> bool {
        self.string.is_some()
    }
}

impl Analysis {
    /// One letter per physical outer motif in the order of the canonical
    /// lattice word. Invalid rims retain only diagnostic mesh information.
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
                .map(|(_, word)| word);
            return Some(report);
        };
        // Each run starts with one inner atom. The k-1 remaining atoms
        // form one maximal outer motif for k > 1, even at the cyclic cut.
        // This is the outer half of Edge::motifs without per-motif arrays.
        if runs.len() != edge.labels().len() || atoms.len() != 2 * runs.len() {
            return None;
        }
        let mut string = String::with_capacity(runs.len());
        let mut rows = atoms.as_slice();
        for &k in runs {
            let (run, rest) = rows.split_at_checked(k)?;
            rows = rest;
            let (inner, outer) = run.split_first()?;
            if self.mesh_degrees.get(inner.checked_sub(1)?)? != &3 {
                return None;
            }
            if outer.is_empty() {
                continue;
            }
            let mut decorated = 0;
            for row in outer {
                let idx = row.checked_sub(1)?;
                if *self.mesh_degrees.get(idx)? != 2 {
                    return None;
                }
                // A Klein site counts once regardless of the number of
                // neighbors or the length of the chain behind each bond.
                decorated += usize::from(!self.outside.get(idx)?.is_empty());
            }
            let (letter, atoms, klein) = match MotifType::for_block(2, outer.len()) {
                MotifType::ZigzagSite => ('Z', &mut report.atoms.zigzag, &mut report.klein.zigzag),
                MotifType::ArmchairPair => {
                    ('A', &mut report.atoms.armchair, &mut report.klein.armchair)
                }
                MotifType::ProtrudingHexagon => {
                    ('H', &mut report.atoms.hexagon, &mut report.klein.hexagon)
                }
                // The tracer rejects these before it constructs Rim::Valid.
                MotifType::TwofoldRun => return None,
                _ => unreachable!("outer atoms have degree two"),
            };
            string.push(letter);
            *atoms += outer.len();
            *klein += decorated;
        }
        if !rows.is_empty() {
            return None;
        }
        report.configuration = Some(edge);
        report.string = Some(string);
        Some(report)
    }
}
