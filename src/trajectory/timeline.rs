//! Count retained frames separately from source records. Restart detection
//! precedes range selection, including in the parallel block scanner.
use super::{Format, Frame, Frames, invalid, xyz::header};
use std::io;
use std::sync::Arc;

impl Frame {
    /// Compare the full geometry and declared atom IDs, disregarding atom
    /// order and auxiliary columns. Input coordinates are finite.
    fn same_geometry(&self, other: &Frame) -> bool {
        // Even a zero-atom frame can add or remove the ID declaration.
        if self.cell != other.cell
            || self.atoms.len() != other.atoms.len()
            || self.atom_ids.is_some() != other.atom_ids.is_some()
        {
            return false;
        }
        if self.atoms == other.atoms && self.atom_ids == other.atom_ids {
            return true;
        }
        // A restart may reorder atoms. Compare the same multiset even when
        // IDs are absent, preserving the original input order in both frames.
        fn sorted(frame: &Frame) -> Vec<(Option<u64>, &str, [f64; 3])> {
            let mut atoms: Vec<_> = frame
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| {
                    (
                        frame.atom_ids.as_ref().map(|ids| ids[i]),
                        a.species.as_str(),
                        a.pos,
                    )
                })
                .collect();
            atoms.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
            atoms
        }
        sorted(self) == sorted(other)
    }
}

// Streaming readers reuse the previous geometry. The parallel scanner
// copies only the last record per block and decodes it only at a restart.
#[derive(Clone, Debug)]
enum Previous {
    Parsed(Frame),
    Encoded(Vec<u8>),
}

fn decode(bytes: &[u8]) -> io::Result<Frame> {
    Frames::new(bytes)
        .with_duplicate_schedule(Vec::new())
        .next_after(0)?
        .ok_or_else(|| invalid("missing restart snapshot"))
}

impl Previous {
    fn matches(&self, frame: &Frame) -> io::Result<bool> {
        Ok(match self {
            Self::Parsed(previous) => previous.same_geometry(frame),
            Self::Encoded(bytes) => decode(bytes)?.same_geometry(frame),
        })
    }
}

/// Continuous clock immediately before a frame. Raw steps stay unchanged.
/// Using i128 keeps restart offsets and differences of i64 steps exact.
#[derive(Clone, Debug, Default)]
pub struct Timeline {
    frames: usize,
    duplicates: usize,
    raw: Option<i64>,
    last: Option<i128>,
    offset: i128,
    cadence: i128,
    previous: Option<Arc<Previous>>,
}

impl Timeline {
    /// Next global index after removal of restart copies, including skips.
    pub fn next_index(&self) -> usize {
        self.frames
    }

    /// Number of source frames consumed, including repeated snapshots.
    pub fn source_count(&self) -> usize {
        self.frames + self.duplicates
    }

    /// Number of exact restart copies skipped so far.
    pub fn duplicates(&self) -> usize {
        self.duplicates
    }

    /// Latest report step on the continuous clock, including frames skipped by the selection.
    pub fn last(&self) -> Option<i128> {
        self.last
    }

    fn restart(&self, raw: Option<i64>, file_start: bool) -> bool {
        self.last.is_some()
            && match (self.raw, raw) {
                (Some(before), Some(after)) => after <= before,
                _ => file_start,
            }
    }

    // Rebase a repeated snapshot onto the last retained instant. The next
    // raw interval may differ from the cadence before the restart.
    fn advance(&mut self, raw: Option<i64>, duplicate: bool) {
        self.raw = raw;
        if duplicate {
            if let (Some(last), Some(t)) = (self.last, raw) {
                self.offset = last - i128::from(t);
            }
            self.duplicates += 1;
            return;
        }
        let next = self.last.map_or(0, |t| t + self.cadence.max(1));
        let current = if let Some(raw) = raw {
            let raw = i128::from(raw);
            let shifted = raw + self.offset;
            if self.last.is_some_and(|last| shifted <= last) {
                self.offset = next - raw;
                next
            } else {
                shifted
            }
        } else {
            next
        };
        if let Some(last) = self.last {
            self.cadence = current - last;
        }
        self.last = Some(current);
        self.frames += 1;
    }

    fn matches_previous(&self, frame: &Frame) -> io::Result<bool> {
        match &self.previous {
            Some(previous) => previous.matches(frame),
            None => Ok(false),
        }
    }

    pub(super) fn observe(
        &mut self,
        frame: &Frame,
        file_start: bool,
        schedule: Option<&mut Vec<usize>>,
    ) -> io::Result<bool> {
        let duplicate = if let Some(indices) = schedule {
            if indices.last() == Some(&self.source_count()) {
                indices.pop();
                true
            } else {
                false
            }
        } else {
            let duplicate =
                self.restart(frame.timestep, file_start) && self.matches_previous(frame)?;
            if !duplicate {
                let previous = self
                    .previous
                    .get_or_insert_with(|| Arc::new(Previous::Parsed(Frame::default())));
                match Arc::make_mut(previous) {
                    Previous::Parsed(last) => {
                        last.cell = frame.cell;
                        last.atoms.clone_from(&frame.atoms);
                        last.atom_ids.clone_from(&frame.atom_ids);
                    }
                    slot => *slot = Previous::Parsed(frame.clone()),
                }
            }
            duplicate
        };
        self.advance(frame.timestep, duplicate);
        Ok(duplicate)
    }

    fn timestamp(format: Format, line: &str) -> io::Result<Option<i64>> {
        match format {
            Format::Lammps => line
                .trim()
                .parse()
                .map(Some)
                .map_err(|_| invalid("invalid timestep")),
            Format::Xyz => Ok(header(line.trim())?.timestep),
        }
    }

    /// Advance one retained snapshot using the XYZ comment line or the
    /// LAMMPS value line after `ITEM: TIMESTEP`. Without atom data this
    /// operation cannot test either adjacent pair for duplication.
    pub fn advance_header(&mut self, format: Format, line: &str) -> io::Result<()> {
        self.advance(Self::timestamp(format, line)?, false);
        self.previous = None;
        Ok(())
    }

    /// Advance the parallel scanner and return whether this record is a
    /// restart copy. Supply the timestamp line as in [Self::advance_header],
    /// and complete frame bytes for `record` and its immediate predecessor.
    /// At a batch boundary, pass `None` for `previous` to compare against
    /// the snapshot saved by [Self::remember_record] or [Frames].
    pub fn scan_record(
        &mut self,
        format: Format,
        line: &str,
        file_start: bool,
        previous: Option<&[u8]>,
        record: &[u8],
    ) -> io::Result<bool> {
        let raw = Self::timestamp(format, line)?;
        let duplicate = if self.restart(raw, file_start) {
            let current = decode(record)?;
            match previous {
                Some(bytes) => decode(bytes)?.same_geometry(&current),
                None => self.matches_previous(&current)?,
            }
        } else {
            false
        };
        self.advance(raw, duplicate);
        Ok(duplicate)
    }

    /// Save the final record scanned by [Self::scan_record] for comparisons
    /// across the next block or file boundary. This does not advance time.
    pub fn remember_record(&mut self, bytes: &[u8]) {
        let previous = self
            .previous
            .get_or_insert_with(|| Arc::new(Previous::Encoded(Vec::new())));
        match Arc::make_mut(previous) {
            Previous::Encoded(buf) => {
                buf.clear();
                buf.extend_from_slice(bytes);
            }
            slot => *slot = Previous::Encoded(bytes.to_owned()),
        }
    }

    /// Copy the clock without its last snapshot for a worker that already
    /// knows which source frame indices to skip.
    pub fn clock(&self) -> Self {
        Self {
            previous: None,
            ..self.clone()
        }
    }
}
