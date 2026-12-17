//! Streaming XYZ, extended XYZ and native LAMMPS text trajectories.
mod decimal;
mod lammps;
mod timeline;
mod xyz;

use std::collections::HashSet;
use std::io::{self, BufRead};
pub use timeline::Timeline;

/// A species and its Cartesian coordinates in ångströms.
#[derive(Debug, Default, PartialEq)]
pub struct Atom {
    /// Element symbol as written in the trajectory. Only "C" enters the carbon graph.
    pub species: String,
    /// Cartesian (x, y, z) coordinates in ångströms, before unwrapping.
    pub pos: [f64; 3],
}

// Keep species allocations when remembering a streaming snapshot.
impl Clone for Atom {
    fn clone(&self) -> Self {
        Self {
            species: self.species.clone(),
            pos: self.pos,
        }
    }

    fn clone_from(&mut self, other: &Self) {
        self.set_species(&other.species);
        self.pos = other.pos;
    }
}

impl Atom {
    #[inline]
    fn set_species(&mut self, species: &str) {
        if self.species != species {
            self.species.clear();
            self.species.push_str(species);
        }
    }
}

/// One snapshot in input order.
#[derive(Debug, Clone, Default)]
pub struct Frame {
    /// Raw step from the input file, or `None` for an untimed XYZ snapshot.
    pub timestep: Option<i64>,
    /// All atoms in file order. Input positions count from one across all species.
    pub atoms: Vec<Atom>,
    /// Explicit atom IDs in the same order as [Self::atoms], if declared.
    /// [Frames] validates these. When constructing a frame directly, supply
    /// one distinct ID per atom or use `None` to identify atoms by input position.
    pub atom_ids: Option<Vec<u64>>,
    /// Periodic box length per axis. None means a nonperiodic axis.
    pub cell: [Option<f64>; 3],
}

impl Frame {
    /// Look up the atom ID at a one-based input position, counting all species.
    /// Explicit IDs can follow atoms through changes in input order. Without
    /// them the position itself serves as the ID, so tracking requires stable
    /// atom order across frames.
    ///
    /// # Panics
    ///
    /// Panics if the input position is outside the frame.
    pub fn atom_id(&self, input_position: usize) -> u64 {
        assert!((1..=self.atoms.len()).contains(&input_position));
        self.atom_ids
            .as_ref()
            .map_or(input_position as u64, |ids| ids[input_position - 1])
    }
}

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.to_owned())
}

fn number(text: &str) -> io::Result<f64> {
    text.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or_else(|| invalid("expected a finite number"))
}

/// Input syntax, selected separately for each file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// Plain or extended XYZ with species and Cartesian coordinates.
    Xyz,
    /// Native LAMMPS text dump with orthogonal box bounds.
    Lammps,
}

impl Format {
    /// Detect the format from the first nonempty header line.
    pub fn detect(header: &str) -> Self {
        if header.trim_start().starts_with("ITEM:") {
            Self::Lammps
        } else {
            Self::Xyz
        }
    }
}

/// Read retained frames in order, omitting matching adjacent snapshots
/// at repeated/decreasing timestamps or untimed file joins. The first
/// nonempty line selects the format for this input. Stops on error.
pub struct Frames<R: BufRead> {
    reader: R,
    buf: String,
    line: usize,
    consumed: u64,
    format: Option<Format>,
    timeline: Timeline,
    schedule: Option<Vec<usize>>,
    file_start: bool,
    done: bool,
}

impl<R: BufRead> Frames<R> {
    /// Start a new trajectory. Use [Self::with_timeline] to join files.
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            buf: String::new(),
            line: 0,
            consumed: 0,
            format: None,
            timeline: Timeline::default(),
            schedule: None,
            file_start: true,
            done: false,
        }
    }

    /// Read a chunk beginning at a frame boundary after `offset` text lines.
    /// Keep the supplied file format (or detect it for `None`) and report absolute line numbers.
    pub fn with_line_offset(reader: R, offset: usize, format: Option<Format>) -> Self {
        Self {
            line: offset,
            file_start: offset == 0,
            format,
            ..Self::new(reader)
        }
    }

    /// Resume after an earlier file, carrying its last snapshot for comparison.
    pub fn with_timeline(mut self, timeline: Timeline) -> Self {
        self.timeline = timeline;
        self
    }

    /// Use the ordered scanner's precomputed source indices in a batch.
    #[doc(hidden)]
    pub fn with_duplicate_schedule(mut self, mut indices: Vec<usize>) -> Self {
        indices.reverse();
        self.schedule = Some(indices);
        self
    }

    /// State of the continuous clock. The raw step in [Frame::timestep] is unchanged.
    pub fn timeline(&self) -> Timeline {
        self.timeline.clone()
    }

    /// Bytes consumed from this reader, excluding buffered read-ahead.
    pub fn bytes_consumed(&self) -> u64 {
        self.consumed
    }

    fn read_line(&mut self) -> io::Result<bool> {
        self.line += 1;
        self.buf.clear();
        let n = self.reader.read_line(&mut self.buf)?;
        self.consumed += n as u64;
        Ok(n != 0)
    }

    fn read_frame(&mut self, frame: &mut Frame, mut skip: usize) -> io::Result<bool> {
        loop {
            if !self.read_line()? {
                return Ok(false);
            }
            if self.buf.trim().is_empty() {
                continue;
            }
            let format = *self.format.get_or_insert_with(|| Format::detect(&self.buf));
            match format {
                Format::Xyz => self.read_xyz(frame)?,
                Format::Lammps => self.read_lammps(frame)?,
            }
            let first = std::mem::take(&mut self.file_start);
            if self
                .timeline
                .observe(frame, first, self.schedule.as_mut())?
            {
                continue;
            }
            if skip == 0 {
                return Ok(true);
            }
            skip -= 1;
        }
    }

    fn read_atoms(
        &mut self,
        frame: &mut Frame,
        count: usize,
        missing: &str,
        id_column: Option<usize>,
        parse: impl Fn(&mut Atom, &str) -> io::Result<()>,
    ) -> io::Result<()> {
        frame.atoms.truncate(count);
        // Bound the initial reservation in case of a corrupted count.
        if count > frame.atoms.len() {
            frame.atoms.reserve((count - frame.atoms.len()).min(8192));
        }
        let mut ids = if let Some(column) = id_column {
            let ids = frame.atom_ids.get_or_insert_with(Vec::new);
            ids.clear();
            Some((column, ids, HashSet::with_capacity(count.min(8192))))
        } else {
            frame.atom_ids = None;
            None
        };
        let mut store = |i: usize, line: &str| {
            if i == frame.atoms.len() {
                frame.atoms.push(Atom::default());
            }
            parse(&mut frame.atoms[i], line)?;
            if let Some((column, ids, seen)) = &mut ids {
                let id = line
                    .split_whitespace()
                    .nth(*column)
                    .ok_or_else(|| invalid("missing atom ID"))?
                    .parse::<u64>()
                    .map_err(|_| invalid("invalid atom ID"))?;
                if !seen.insert(id) {
                    return Err(invalid(&format!("duplicate atom ID {id}")));
                }
                ids.push(id);
            }
            Ok(())
        };
        // Validate UTF-8 once per block and parse complete lines directly
        // from the reader. Limit lookahead when the input is a large slice.
        let mut i = 0;
        while i < count {
            let buf = match self.reader.fill_buf() {
                Ok(buf) => buf,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    self.line += 1;
                    return Err(e);
                }
            };
            let limit = buf.len().min((count - i).min(4096) * 96);
            let block = std::str::from_utf8(&buf[..limit]).unwrap_or_else(|e| {
                // Leave incomplete or invalid codepoints for read_line,
                // which can refill the buffer or report the exact line.
                std::str::from_utf8(&buf[..e.valid_up_to()]).unwrap()
            });
            let mut used = 0;
            for line in block.split_inclusive('\n').take(count - i) {
                if !line.ends_with('\n') {
                    break;
                }
                self.line += 1;
                store(i, line)?;
                i += 1;
                used += line.len();
            }
            if used > 0 {
                self.reader.consume(used);
                self.consumed += used as u64;
            } else {
                if !self.read_line()? {
                    return Err(invalid(missing));
                }
                store(i, &self.buf)?;
                i += 1;
            }
        }
        Ok(())
    }

    /// Skip `skip` retained snapshots and return the following one.
    /// Restart copies consume neither an index nor a sampling interval.
    pub fn next_after(&mut self, skip: usize) -> io::Result<Option<Frame>> {
        let mut frame = Frame::default();
        self.read_after_into(&mut frame, skip)
            .map(|read| read.then_some(frame))
    }

    /// Read a frame, reusing the atom array and species strings. Returns
    /// false at EOF. After a parse error, discard any partially written frame.
    pub fn read_into(&mut self, frame: &mut Frame) -> io::Result<bool> {
        self.read_after_into(frame, 0)
    }

    /// Reuse storage as in [Self::read_into] with the skip policy of [Self::next_after].
    pub fn read_after_into(&mut self, frame: &mut Frame, skip: usize) -> io::Result<bool> {
        if self.done {
            return Ok(false);
        }
        let result = self.read_frame(frame, skip);
        self.done = !matches!(result, Ok(true));
        result.map_err(|e| {
            let format = match self.format {
                Some(Format::Xyz) => "XYZ",
                Some(Format::Lammps) => "LAMMPS",
                None => "input",
            };
            io::Error::new(e.kind(), format!("{format} line {}: {e}", self.line))
        })
    }
}

impl<R: BufRead> Iterator for Frames<R> {
    type Item = io::Result<Frame>;
    fn next(&mut self) -> Option<Self::Item> {
        self.next_after(0).transpose()
    }
}

#[cfg(test)]
mod tests;
