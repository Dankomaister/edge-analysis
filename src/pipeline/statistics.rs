//! Per-batch counts. Merging in file order preserves the first occurrence of each word.
use crate::cli::Output;
use edge_analysis::Rim;
use std::{cmp::Reverse, collections::BTreeMap, error::Error};

pub(crate) struct Frequency {
    pub chirality: (i64, i64),
    pub occurrences: usize,
    pub first_frame: usize,
    pub first_rim: usize,
}

#[derive(Default)]
pub(super) struct Stats {
    processed: usize,
    valid: usize,
    defective: usize,
    four_outer: usize,
    unresolved_frames: usize,
    pub(super) mismatches: usize,
    counts: BTreeMap<String, Frequency>,
}

impl Stats {
    pub(super) fn observe(&mut self, index: usize, rims: &[Rim], mode: Output) {
        self.processed += 1;
        self.unresolved_frames += usize::from(rims.is_empty());
        for (i, rim) in rims.iter().enumerate() {
            match rim {
                Rim::Valid { edge, .. } => {
                    self.valid += 1;
                    if mode == Output::Summary {
                        let entry =
                            self.counts
                                .entry(edge.to_string())
                                .or_insert_with(|| Frequency {
                                    chirality: edge.chirality(),
                                    occurrences: 0,
                                    first_frame: index,
                                    first_rim: i + 1,
                                });
                        entry.occurrences += 1;
                    }
                }
                Rim::InterfaceDefect { .. } => self.defective += 1,
                Rim::FourOuter { .. } => self.four_outer += 1,
            }
        }
    }

    pub(super) fn merge(&mut self, batch: Self) {
        self.processed += batch.processed;
        self.valid += batch.valid;
        self.defective += batch.defective;
        self.four_outer += batch.four_outer;
        self.unresolved_frames += batch.unresolved_frames;
        self.mismatches += batch.mismatches;
        for (word, entry) in batch.counts {
            self.counts
                .entry(word)
                .and_modify(|total| total.occurrences += entry.occurrences)
                .or_insert(entry);
        }
    }

    pub(super) fn summary(&self) -> Vec<(&String, &Frequency)> {
        let mut rows: Vec<_> = self.counts.iter().collect();
        // Stable sort keeps lexical order from the map for tied counts.
        rows.sort_by_key(|(_, entry)| Reverse(entry.occurrences));
        rows
    }

    pub(super) fn finish(self, duplicates: usize, mode: Output) -> Result<(), Box<dyn Error>> {
        let Self {
            processed,
            valid,
            defective,
            four_outer,
            unresolved_frames,
            mismatches,
            ..
        } = self;
        if processed == 0 {
            return Err("input is empty or requested frame is beyond end of file".into());
        }
        eprintln!(
            "{processed} frame(s), {valid} valid rim(s), {defective} rim(s) with interface defects"
        );
        if duplicates > 0 {
            eprintln!("{duplicates} duplicate restart frame(s) removed");
        }
        if four_outer > 0 {
            eprintln!("{four_outer} rim(s) with four consecutive outer atoms");
        }
        if unresolved_frames > 0 {
            eprintln!("{unresolved_frames} frame(s) without a resolved rim");
        }
        if mode == Output::CheckOuter {
            if mismatches != 0 {
                return Err(format!(
                    "{mismatches} of {valid} outer edge counts disagree with the motif sum"
                )
                .into());
            }
            eprintln!("{valid} outer edge count(s) checked, 0 mismatches");
        }
        Ok(())
    }
}
