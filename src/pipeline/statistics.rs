//! Aggregate frame and rim counts for the terminal diagnostics.
use edge_analysis::Rim;
use std::error::Error;

#[derive(Default)]
pub(super) struct Stats {
    processed: usize,
    valid: usize,
    defective: usize,
    four_outer: usize,
    unresolved_frames: usize,
}

impl Stats {
    pub(super) fn observe(&mut self, rims: &[Rim]) {
        self.processed += 1;
        self.unresolved_frames += usize::from(rims.is_empty());
        for rim in rims {
            match rim {
                Rim::Valid { .. } => self.valid += 1,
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
    }

    pub(super) fn finish(self, duplicates: usize) -> Result<(), Box<dyn Error>> {
        let Self {
            processed,
            valid,
            defective,
            four_outer,
            unresolved_frames,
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
        Ok(())
    }
}
