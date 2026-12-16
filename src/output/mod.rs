//! Output for a trajectory snapshot or a single lattice word.
mod sequence;
mod table;
mod xyz;

use edge_analysis::{Analysis, Frame, Rim};
use std::path::Path;

pub(crate) use sequence::write_sequence;
pub(crate) use table::TABLE_HEADER;

pub(crate) struct Snapshot<'a> {
    pub source: &'a Path,
    pub local_frame: usize,
    pub index: usize,
    pub timestep: i128,
    pub frame: &'a Frame,
    pub analysis: Result<Analysis, &'static str>,
}

impl Snapshot<'_> {
    pub fn rims(&self) -> &[Rim] {
        self.analysis.as_ref().map_or(&[], |data| &data.rims)
    }
}
