//! Write one nonperiodic extended XYZ snapshot per selected input frame.
use edge_analysis::{Aligner, Alignment, Frame, RingTime};
use std::io::{self, BufWriter, Write};

pub(super) struct Trajectory<'a> {
    out: BufWriter<&'a mut dyn Write>,
    precision: usize,
    aligner: Aligner,
    unaligned: usize,
    axis_only: usize,
}

impl<'a> Trajectory<'a> {
    pub(super) fn new(out: &'a mut dyn Write, precision: usize) -> Self {
        Self {
            out: BufWriter::with_capacity(256 * 1024, out),
            precision,
            aligner: Aligner::default(),
            unaligned: 0,
            axis_only: 0,
        }
    }

    pub(super) fn write(
        &mut self,
        time: RingTime,
        frame: Frame,
        wall: Option<Alignment>,
    ) -> io::Result<()> {
        let (coordinates, status) = match wall {
            Some(wall) => {
                let (xyz, locked) = self.aligner.align(wall);
                self.axis_only += usize::from(!locked);
                (Some(xyz), if locked { "aligned" } else { "axis_only" })
            }
            None => {
                self.unaligned += 1;
                (None, "unaligned")
            }
        };
        let id = if frame.atom_ids.is_some() {
            ":id:I:1"
        } else {
            ""
        };
        writeln!(self.out, "{}", frame.atoms.len())?;
        writeln!(
            self.out,
            "Properties=species:S:1:pos:R:3{id} timestep={} frame={} pbc=\"F F F\" alignment={status}",
            time.timestep, time.frame
        )?;
        let precision = self.precision;
        for (i, atom) in frame.atoms.iter().enumerate() {
            let [x, y, z] = coordinates.as_ref().map_or(atom.pos, |xyz| xyz[i]);
            write!(
                self.out,
                "{} {x:.precision$} {y:.precision$} {z:.precision$}",
                atom.species
            )?;
            if let Some(ids) = &frame.atom_ids {
                write!(self.out, " {}", ids[i])?;
            }
            writeln!(self.out)?;
        }
        Ok(())
    }

    pub(super) fn finish(mut self) -> io::Result<()> {
        self.out.flush()?;
        if self.unaligned > 0 {
            eprintln!(
                "{} frame(s) written unaligned because the CNT axis was uncertain",
                self.unaligned
            );
        }
        if self.axis_only > 0 {
            eprintln!(
                "{} frame(s) aligned to z without a reliable spin match",
                self.axis_only
            );
        }
        Ok(())
    }
}
