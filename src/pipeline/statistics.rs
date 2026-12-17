//! Combine per-batch observations, then use the filtered ring histories for timing.
use edge_analysis::{Rim, RingLifetime};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[derive(Default)]
struct Chirality {
    rims: usize,
    configurations: HashSet<Vec<u8>>,
}

#[derive(Default)]
pub(super) struct Stats {
    processed: usize,
    valid: usize,
    defective: usize,
    dangling: usize,
    unresolved: usize,
    chiralities: BTreeMap<(i64, i64), Chirality>,
    defect_frames: BTreeMap<usize, usize>,
}

pub(crate) struct Results {
    pub processed: usize,
    pub duplicates: usize,
    pub unresolved: usize,
    pub valid: usize,
    pub defective: usize,
    pub dangling: usize,
    pub chiralities: Vec<ChiralityCounts>,
    pub defects: BTreeMap<usize, DefectCounts>,
    pub retained: usize,
    pub periods: usize,
}

pub(crate) struct ChiralityCounts {
    pub indices: (i64, i64),
    pub rims: usize,
    pub configurations: usize,
}

#[derive(Default)]
pub(crate) struct DefectCounts {
    pub frames: usize,
    pub rings: usize,
    pub open: u128,
    pub closed: u128,
}

impl Stats {
    pub(super) fn observe(&mut self, rims: &[Rim]) {
        self.processed += 1;
        self.unresolved += usize::from(rims.is_empty());
        let mut sizes = BTreeSet::new();
        for rim in rims {
            match rim {
                Rim::Valid { edge, .. } => {
                    self.valid += 1;
                    let group = self.chiralities.entry(edge.chirality()).or_default();
                    group.rims += 1;
                    if !group.configurations.contains(edge.labels()) {
                        group.configurations.insert(edge.labels().to_vec());
                    }
                }
                Rim::InterfaceDefect { rings } => {
                    self.defective += 1;
                    sizes.extend(rings.iter().map(Vec::len).filter(|&size| size != 6));
                }
                Rim::FourOuter { .. } => self.dangling += 1,
            }
        }
        // A size counts once even if both ends contain several such rings.
        for size in sizes {
            *self.defect_frames.entry(size).or_default() += 1;
        }
    }

    pub(super) fn merge(&mut self, batch: Self) {
        self.processed += batch.processed;
        self.valid += batch.valid;
        self.defective += batch.defective;
        self.dangling += batch.dangling;
        self.unresolved += batch.unresolved;
        for (indices, other) in batch.chiralities {
            let group = self.chiralities.entry(indices).or_default();
            group.rims += other.rims;
            group.configurations.extend(other.configurations);
        }
        for (size, count) in batch.defect_frames {
            *self.defect_frames.entry(size).or_default() += count;
        }
    }

    pub(super) fn is_empty(&self) -> bool {
        self.processed == 0
    }

    pub(super) fn finish(self, duplicates: usize, periods: &[RingLifetime]) -> Results {
        let mut chiralities: Vec<_> = self
            .chiralities
            .into_iter()
            .map(|(indices, group)| ChiralityCounts {
                indices,
                rims: group.rims,
                configurations: group.configurations.len(),
            })
            .collect();
        chiralities.sort_unstable_by_key(|row| (Reverse(row.rims), row.indices));

        let mut defects = BTreeMap::new();
        for (size, frames) in self.defect_frames {
            defects.insert(
                size,
                DefectCounts {
                    frames,
                    ..DefectCounts::default()
                },
            );
        }
        // RingTracker emits each ID's periods in time order, interleaved with
        // other IDs. Only gaps between two periods of the same ID count as open.
        let mut last_end = HashMap::new();
        for period in periods {
            let start = period.start.timestep;
            let end = period.end().timestep;
            let previous = last_end.insert(period.id, end);
            if period.size() == 6 {
                continue;
            }
            let row = defects.entry(period.size()).or_default();
            row.closed += end.abs_diff(start);
            if let Some(previous) = previous {
                row.open += start.abs_diff(previous);
            } else {
                row.rings += 1;
            }
        }
        Results {
            processed: self.processed,
            duplicates,
            unresolved: self.unresolved,
            valid: self.valid,
            defective: self.defective,
            dangling: self.dangling,
            chiralities,
            defects,
            retained: last_end.len(),
            periods: periods.len(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Rim, Stats};

    #[test]
    fn a_defect_size_counts_once_per_frame_across_rims_and_batches() {
        let rims = [
            Rim::InterfaceDefect {
                rings: vec![vec![1; 5], vec![2; 5], vec![3; 7]],
            },
            Rim::InterfaceDefect {
                rings: vec![vec![4; 5]],
            },
            Rim::FourOuter {
                groups: vec![[1, 2, 3, 4]],
            },
        ];
        let mut stats = Stats::default();
        stats.observe(&rims);
        let mut batch = Stats::default();
        batch.observe(&rims[1..]);
        stats.merge(batch);
        let results = stats.finish(0, &[]);
        assert_eq!(results.defective, 3);
        assert_eq!(results.dangling, 2);
        assert_eq!(results.defects.len(), 2);
        assert_eq!(results.defects[&5].frames, 2);
        assert_eq!(results.defects[&7].frames, 1);
    }
}
