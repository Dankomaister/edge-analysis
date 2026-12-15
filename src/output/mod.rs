//! Format one analyzed snapshot at a time. Both serial and parallel paths
//! use the same writers, including the distinction between raw and continuous time.
mod csv;
mod table;
mod xyz;

use crate::cli::Output;
use edge_analysis::{Analysis, Frame, Rim};
use std::io::{self, Write};
use std::path::Path;

pub(crate) use csv::{write_frequency, write_sequence};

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

    fn resolved(&self) -> Option<&Analysis> {
        self.analysis
            .as_ref()
            .ok()
            .filter(|data| !data.rims.is_empty())
    }

    fn inconsistent(&self, id: usize) -> String {
        format!("inconsistent perimeter in frame {}, rim {id}", self.index)
    }
}

pub(crate) fn write_header(out: &mut impl Write, mode: Output) -> io::Result<()> {
    match mode {
        Output::FourOuterXyz => Ok(()),
        Output::Table => writeln!(out, "{}", table::HEADER),
        _ => csv::write_header(out, mode),
    }
}

fn list(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}
