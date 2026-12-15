//! Streaming XYZ, extended XYZ and native LAMMPS text trajectories.
mod decimal;
mod lammps;
use std::io::{self, BufRead};

#[derive(Debug, Default, PartialEq)]
pub struct Atom {
    pub species: String,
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

    fn xyz(&mut self, line: &str) -> io::Result<()> {
        if decimal::common(self, line, None).is_some() {
            return Ok(());
        }
        let mut fields = line.split_whitespace();
        let species = fields.next().ok_or_else(|| invalid("missing species"))?;
        let mut pos = [0.; 3];
        for coord in &mut pos {
            *coord = number(fields.next().ok_or_else(|| invalid("missing coordinate"))?)?;
        }
        self.set_species(species);
        self.pos = pos;
        Ok(())
    }
}

#[derive(Debug, Clone, Default)]
pub struct Frame {
    pub timestep: Option<i64>,
    pub atoms: Vec<Atom>,
    /// Periodic box length per axis. None means a nonperiodic axis.
    pub cell: [Option<f64>; 3],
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

fn header(mut text: &str) -> io::Result<Frame> {
    let mut timestep = None;
    let mut lengths = None;
    let mut periodic = None;
    // Skip ordinary comment words and unneeded key/value pairs.
    while !text.is_empty() {
        let end = text.find(['=', ' ', '\t']).unwrap_or(text.len());
        let key = &text[..end];
        text = text[end..].trim_start();
        let Some(rest) = text.strip_prefix('=') else {
            continue;
        };
        text = rest.trim_start();
        let value;
        if let Some(quote @ ('"' | '\'')) = text.chars().next() {
            (value, text) = text[1..]
                .split_once(quote)
                .ok_or_else(|| invalid("unterminated quoted header field"))?;
        } else {
            (value, text) = text.split_once(char::is_whitespace).unwrap_or((text, ""));
        }
        text = text.trim_start();
        match key {
            "timestep" => {
                timestep = Some(value.parse().map_err(|_| invalid("invalid timestep"))?);
            }
            "Properties"
                if value != "species:S:1:pos:R:3" && !value.starts_with("species:S:1:pos:R:3:") =>
            {
                return Err(invalid("expected Properties=species:S:1:pos:R:3 first"));
            }
            "Lattice" => {
                let values = value
                    .split_whitespace()
                    .map(number)
                    .collect::<io::Result<Vec<_>>>()?;
                let [x, 0.0, 0.0, 0.0, y, 0.0, 0.0, 0.0, z] = values[..] else {
                    return Err(invalid("expected nine values in a diagonal Lattice"));
                };
                lengths = Some([x, y, z]);
            }
            "pbc" => {
                let flags = value
                    .split_whitespace()
                    .map(|s| match s {
                        "T" | "1" | "true" => Ok(true),
                        "F" | "0" | "false" => Ok(false),
                        _ => Err(invalid("invalid pbc flag")),
                    })
                    .collect::<io::Result<Vec<_>>>()?;
                periodic = Some(match flags[..] {
                    [all] => [all; 3],
                    [x, y, z] => [x, y, z],
                    _ => return Err(invalid("expected one or three pbc flags")),
                });
            }
            _ => {}
        }
    }

    let mut cell = [None; 3];
    for (i, active) in periodic
        .unwrap_or([lengths.is_some(); 3])
        .into_iter()
        .enumerate()
    {
        if active {
            let size = lengths.ok_or_else(|| invalid("pbc requires Lattice"))?[i];
            if size <= 0.0 {
                return Err(invalid("periodic box length must be positive"));
            }
            cell[i] = Some(size);
        }
    }
    Ok(Frame {
        timestep,
        atoms: Vec::new(),
        cell,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Xyz,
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

mod timeline;
pub use timeline::Timeline;

/// Read retained frames in order, omitting matching adjacent snapshots
/// at repeated/decreasing timestamps or untimed file joins. The first
/// nonempty line selects the format for this input. Stops on error.
pub struct Frames<R: BufRead> {
    reader: R,
    buf: String,
    line: usize,
    format: Option<Format>,
    timeline: Timeline,
    schedule: Option<Vec<usize>>,
    file_start: bool,
    done: bool,
}

impl<R: BufRead> Frames<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            buf: String::new(),
            line: 0,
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

    /// Continuous time state, independent of the raw [Frame::timestep].
    pub fn timeline(&self) -> Timeline {
        self.timeline.clone()
    }

    fn read_line(&mut self) -> io::Result<bool> {
        self.line += 1;
        self.buf.clear();
        Ok(self.reader.read_line(&mut self.buf)? != 0)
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
                Format::Lammps => self.read_lammps(frame, skip > 0 && self.schedule.is_some())?,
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

    fn read_xyz(&mut self, frame: &mut Frame) -> io::Result<()> {
        let count: usize = self
            .buf
            .trim()
            .parse()
            .map_err(|_| invalid("invalid atom count"))?;
        if !self.read_line()? {
            return Err(invalid("missing XYZ comment line"));
        }
        let metadata = header(self.buf.trim())?;
        frame.timestep = metadata.timestep;
        frame.cell = metadata.cell;
        self.read_atoms(frame, count, "unexpected end of XYZ atom list", Atom::xyz)
    }

    fn read_atoms(
        &mut self,
        frame: &mut Frame,
        count: usize,
        missing: &str,
        parse: impl Fn(&mut Atom, &str) -> io::Result<()>,
    ) -> io::Result<()> {
        frame.atoms.truncate(count);
        // Bound the initial reservation in case of a corrupted count.
        if count > frame.atoms.len() {
            frame.atoms.reserve((count - frame.atoms.len()).min(8192));
        }
        let mut store = |i: usize, line: &str| {
            if i == frame.atoms.len() {
                frame.atoms.push(Atom::default());
            }
            parse(&mut frame.atoms[i], line)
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
mod tests {
    use super::*;
    use std::io::BufReader;

    const NATIVE: &str = concat!(
        "ITEM: TIMESTEP\n42\nITEM: NUMBER OF ATOMS\n2\n",
        "ITEM: BOX BOUNDS pp pp ff\n0 10\n0 20\n0 30\n",
        "ITEM: ATOMS element x y z energy coord\n",
        "Fe 12.3456 17.1000 29.99999999 -4.7 0\n",
        "C 01.2 02.03 03.004 -8 3\n",
    );

    #[test]
    fn read_into_reuses_storage_and_resets_metadata() {
        let input =
            b"2\ntimestep=9 Lattice=\"10 0 0 0 10 0 0 0 10\"\nC 00.0 01.0 02.0 0\nFe 1 2 3\n\
                      2\n\nC 11.0 22.00 33.000 extra\nN -0.0 1.0e-12 12.3456789012\n1\n\nO 2 3 4";
        let mut frames = Frames::new(&input[..]);
        let mut frame = Frame::default();
        assert!(frames.read_into(&mut frame).unwrap());
        let atoms = frame.atoms.as_ptr();
        let species = frame.atoms[0].species.as_ptr();
        assert!(frames.read_into(&mut frame).unwrap());
        assert_eq!(frame.atoms.as_ptr(), atoms);
        assert_eq!(frame.atoms[0].species.as_ptr(), species);
        assert_eq!(frame.cell, [None; 3]);
        assert_eq!(frame.timestep, None);
        assert_eq!(frame.atoms[0].pos, [11., 22., 33.]);
        assert_eq!(frame.atoms[1].species, "N");
        assert_eq!(
            frame.atoms[1].pos.map(f64::to_bits),
            [-0.0, 1.0e-12, 12.3456789012].map(f64::to_bits)
        );
        assert!(frames.read_into(&mut frame).unwrap());
        assert_eq!(frame.atoms.len(), 1);
        assert_eq!(frame.atoms[0].species, "O");
        assert!(!frames.read_into(&mut frame).unwrap());
    }

    #[test]
    fn chunk_boundaries_preserve_rows_and_absolute_errors() {
        let truncated = NATIVE.replace("03.004 -8 3", "03.004 -8");
        let input = format!("{NATIVE}{truncated}");
        for size in [1, 13, 61, 127, 198, 1024] {
            let reader = BufReader::with_capacity(size, input.as_bytes());
            let mut frames = Frames::with_line_offset(reader, 100, Some(Format::Lammps));
            let mut frame = Frame::default();
            assert!(frames.read_into(&mut frame).unwrap());
            assert_eq!(frame.atoms[0].pos, [12.3456, 17.1, 29.99999999]);
            assert_eq!(frame.atoms[1].pos, [1.2, 2.03, 3.004]);
            let err = frames.read_into(&mut frame).unwrap_err();
            assert_eq!(
                err.to_string(),
                "LAMMPS line 122: expected 6 atom fields, got 5"
            );
            assert!(frames.next().is_none());
        }
    }

    #[test]
    fn chunk_format_is_fixed_and_bad_utf8_is_reported_at_its_line() {
        let mut fixed = Frames::with_line_offset(NATIVE.as_bytes(), 12, Some(Format::Xyz));
        let err = fixed.next().unwrap().unwrap_err();
        assert_eq!(err.to_string(), "XYZ line 13: invalid atom count");
        let data = b"2\n\nC 11.0 12.0 13.0 0\nFe 11.0 12.0 13.0 \xff\n";
        let mut invalid = Frames::with_line_offset(&data[..], 900, Some(Format::Xyz));
        let err = invalid.next().unwrap().unwrap_err();
        assert!(err.to_string().contains("XYZ line 904"));
    }

    #[test]
    fn mixed_frames_preserve_atom_order_and_reset_metadata() {
        let input = b"2\nLattice=\"10 0 0 0 12 0 0 0 15\" Properties=species:S:1:pos:R:3:e:R:1 timestep=50000 pbc=\"T F T\"\nFe 1 2 3 -8\nC 4 5 6 -4\n\n1\nplain XYZ\nC -1.5e1 0 0";
        let mut frames = Frames::new(&input[..]);
        let first = frames.next().unwrap().unwrap();
        assert_eq!(first.timestep, Some(50000));
        assert_eq!(first.cell, [Some(10.), None, Some(15.)]);
        assert_eq!(first.atoms[0].species, "Fe");
        assert_eq!(first.atoms[1].pos, [4., 5., 6.]);
        let second = frames.next().unwrap().unwrap();
        assert_eq!(second.timestep, None);
        assert_eq!(second.cell, [None; 3]);
        assert_eq!(second.atoms[0].pos, [-15., 0., 0.]);
        assert!(frames.next().is_none());
    }

    #[test]
    fn rejects_bad_columns_and_unsupported_cells() {
        for comment in [
            "Properties=id:I:1:species:S:1:pos:R:3",
            "pbc=\"T T T\"",
            "Lattice=\"1 2 0 0 1 0 0 0 1\"",
            "Lattice=\"0 0 0 0 1 0 0 0 1\"",
        ] {
            assert!(header(comment).is_err(), "{comment}");
        }
    }

    #[test]
    fn malformed_frames_report_line_and_stop() {
        for input in ["1\n\n", "1\n\nC 1 2", "1\n\nC 0 0 NaN\n1\n\nC 0 1 2"] {
            let mut frames = Frames::new(input.as_bytes());
            assert!(
                frames
                    .next()
                    .unwrap()
                    .unwrap_err()
                    .to_string()
                    .contains("line 3")
            );
            assert!(frames.next().is_none());
        }
    }
}
