//! Aggregate frame and rim counts for the terminal diagnostics.
use edge_analysis::Rim;
use std::error::Error;

#[derive(Default)]
pub(super) struct Stats {
    processed: usize,
    valid: usize,
    defective: usize,
    rims_with_dangling_hexagons: usize,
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
                Rim::FourOuter { .. } => self.rims_with_dangling_hexagons += 1,
            }
        }
    }

    pub(super) fn merge(&mut self, batch: Self) {
        self.processed += batch.processed;
        self.valid += batch.valid;
        self.defective += batch.defective;
        self.rims_with_dangling_hexagons += batch.rims_with_dangling_hexagons;
        self.unresolved_frames += batch.unresolved_frames;
    }

    pub(super) fn finish(self, duplicates: usize) -> Result<(), Box<dyn Error>> {
        let Self {
            processed,
            valid,
            defective,
            rims_with_dangling_hexagons,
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
        if rims_with_dangling_hexagons > 0 {
            eprintln!(
                "{rims_with_dangling_hexagons} rim(s) with dangling hexagons (four consecutive outer atoms)"
            );
        }
        if unresolved_frames > 0 {
            eprintln!("{unresolved_frames} frame(s) without a resolved rim");
        }
        Ok(())
    }
}
