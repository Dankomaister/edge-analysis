//! Stream selected frames through one analyzer per worker, in input order.
mod aligned;
mod markers;
mod parallel;
mod statistics;

use crate::{cli::Options, output};
use aligned::{Snapshot, Trajectory};
use edge_analysis::{Analyzer, Frame, Frames, InterfaceRings, RingTime, RingTracker, Timeline};
use statistics::Stats;
use std::error::Error;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::Path;

struct Observation {
    time: RingTime,
    rings: InterfaceRings,
    snapshot: Option<Box<Snapshot>>,
}

// Both ring histories and the spin reference span workers and input files.
struct Series<'a, 'b> {
    tracker: RingTracker,
    trajectory: Option<Trajectory<'a, 'b>>,
}

impl Series<'_, '_> {
    fn observe(&mut self, item: Observation) -> io::Result<()> {
        self.tracker.observe(item.time, item.rings);
        if let (Some(writer), Some(snapshot)) = (&mut self.trajectory, item.snapshot) {
            writer.write(item.time, *snapshot)?;
        }
        Ok(())
    }
}

#[derive(Default)]
struct Worker {
    analyzer: Analyzer,
    frame: Frame,
}

impl Worker {
    fn consume(
        &mut self,
        mut frames: Frames<impl io::BufRead>,
        opts: &Options,
        out: &mut impl Write,
        stats: &mut Stats,
        mut observe: impl FnMut(Observation) -> io::Result<()>,
    ) -> Result<Timeline, Box<dyn Error>> {
        let first = frames.timeline().next_index();
        let Some(mut index) = opts.range.first(first) else {
            return Ok(frames.timeline());
        };
        let mut skip = index - first;
        while frames.read_after_into(&mut self.frame, skip)? {
            let report_step = frames
                .timeline()
                .last()
                .expect("a retained frame has a report step");
            let (analysis, rings, geometry) = self
                .analyzer
                .analyze_snapshot(&self.frame, opts.cutoff)
                .map(|(data, rings, geometry)| (Some(data), rings, Some(geometry)))
                .unwrap_or_default();
            stats.observe(analysis.as_ref().map_or(&[], |data| &data.rims));
            output::write_frame(out, index, report_step, analysis.as_ref())?;
            // Only after classification, ring extraction and report generation
            // can the optional export consume the frame and its unwrapped mesh.
            let snapshot = if opts.aligned_output.is_some() || opts.unwrapped_output.is_some() {
                let motifs = aligned::motif_codes(analysis.as_ref(), self.frame.atoms.len());
                let mut tube = Vec::new();
                let mut rims = Vec::new();
                if opts.unwrapped_output.is_some()
                    && let (Some(g), Some(data)) = (&geometry, analysis)
                {
                    tube = g.tube_atoms();
                    if tube.len() != data.tube_size() {
                        return Err(
                            format!("inconsistent total nanotube size in frame {index}").into()
                        );
                    }
                    rims = data.rims;
                }
                let wall = geometry.and_then(|g| g.prepare_alignment());
                Some(Box::new(Snapshot {
                    frame: std::mem::take(&mut self.frame),
                    motifs,
                    wall,
                    tube,
                    rims,
                }))
            } else {
                None
            };
            observe(Observation {
                time: RingTime {
                    frame: index,
                    timestep: report_step,
                },
                rings,
                snapshot,
            })?;
            let Some(next) = index.checked_add(opts.range.step) else {
                break;
            };
            if next > opts.range.stop {
                break;
            }
            skip = opts.range.step - 1;
            index = next;
        }
        // A skip may reach EOF before its target. Carry all observed frames
        // and their timing into the next input, even when none were selected.
        Ok(frames.timeline())
    }
}

fn analyze_file(
    path: &Path,
    timeline: Timeline,
    opts: &Options,
    out: &mut impl Write,
    stats: &mut Stats,
    series: &mut Series,
) -> Result<Timeline, Box<dyn Error>> {
    let file = File::open(path)?;
    let metadata = file.metadata()?;
    if opts.threads > 1 && metadata.is_file() && metadata.len() > parallel::BLOCK as u64 {
        parallel::run(file, metadata.len(), timeline, opts, out, stats, series)
    } else {
        let frames =
            Frames::new(BufReader::with_capacity(256 * 1024, file)).with_timeline(timeline);
        Worker::default().consume(frames, opts, out, stats, |item| series.observe(item))
    }
}

pub(crate) fn run(
    opts: &Options,
    writer: &mut dyn Write,
    rings: &mut dyn Write,
    aligned: Option<&mut dyn Write>,
    unwrapped: Option<[&mut dyn Write; 2]>,
) -> Result<(), Box<dyn Error>> {
    let mut out = BufWriter::new(writer);
    writeln!(out, "{}", output::TABLE_HEADER)?;
    let mut stats = Stats::default();
    let mut series = Series {
        tracker: RingTracker::default(),
        trajectory: Trajectory::new(aligned, unwrapped, opts.precision),
    };
    let mut timeline = Timeline::default();
    for path in &opts.inputs {
        if opts.range.first(timeline.next_index()).is_none() {
            break;
        }
        timeline = analyze_file(path, timeline, opts, &mut out, &mut stats, &mut series)
            .map_err(|e| format!("{}: {e}", path.display()))?;
    }
    out.flush()?;
    stats.finish(timeline.duplicates())?;
    let mut rings = BufWriter::new(rings);
    output::write_rings(&mut rings, &series.tracker.finish(opts.min_ring_samples))?;
    rings.flush()?;
    if let Some(trajectory) = series.trajectory {
        trajectory.finish()?;
    }
    Ok(())
}
