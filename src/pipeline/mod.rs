//! Stream selected frames through one analyzer per worker, in input order.
mod parallel;
mod statistics;

use crate::{broken_pipe, cli::Options, output};
use edge_analysis::{Analyzer, Frame, Frames, InterfaceRings, RingTime, RingTracker, Timeline};
use statistics::Stats;
use std::error::Error;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::Path;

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
        mut observe: impl FnMut(RingTime, InterfaceRings),
    ) -> Result<Timeline, Box<dyn Error>> {
        let first = frames.timeline().next_index();
        let Some(mut index) = opts.range.first(first) else {
            return Ok(frames.timeline());
        };
        let mut skip = index - first;
        while frames.read_after_into(&mut self.frame, skip)? {
            let timestep = frames
                .timeline()
                .last()
                .expect("a parsed frame has a continuous time");
            let analysis = if opts.rings.is_some() {
                let result = self
                    .analyzer
                    .analyze_with_rings(&self.frame, opts.cutoff)
                    .ok();
                // An unresolved selected frame interrupts consecutive evidence.
                let (analysis, rings) = result.unzip();
                observe(
                    RingTime {
                        frame: index,
                        timestep,
                    },
                    rings.unwrap_or_default(),
                );
                analysis
            } else {
                self.analyzer.analyze(&self.frame, opts.cutoff).ok()
            };
            stats.observe(analysis.as_ref().map_or(&[], |data| &data.rims));
            output::write_frame(out, index, timestep, analysis.as_ref())?;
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
    tracker: &mut RingTracker,
) -> Result<Timeline, Box<dyn Error>> {
    let file = File::open(path)?;
    let metadata = file.metadata()?;
    if opts.threads > 1 && metadata.is_file() && metadata.len() > parallel::BLOCK as u64 {
        parallel::run(file, metadata.len(), timeline, opts, out, stats, tracker)
    } else {
        let frames =
            Frames::new(BufReader::with_capacity(256 * 1024, file)).with_timeline(timeline);
        Worker::default().consume(frames, opts, out, stats, |t, rings| {
            tracker.observe(t, rings)
        })
    }
}

pub(crate) fn run(
    opts: &Options,
    writer: &mut dyn Write,
    rings: Option<&mut dyn Write>,
) -> Result<(), Box<dyn Error>> {
    let mut out = BufWriter::new(writer);
    writeln!(out, "{}", output::TABLE_HEADER)?;
    let mut stats = Stats::default();
    let mut tracker = RingTracker::default();
    let mut timeline = Timeline::default();
    for path in &opts.inputs {
        if opts.range.first(timeline.next_index()).is_none() {
            break;
        }
        timeline = analyze_file(path, timeline, opts, &mut out, &mut stats, &mut tracker).map_err(
            |e| {
                if broken_pipe(e.as_ref()) {
                    e
                } else {
                    format!("{}: {e}", path.display()).into()
                }
            },
        )?;
    }
    out.flush()?;
    stats.finish(timeline.duplicates())?;
    if let Some(writer) = rings {
        let mut out = BufWriter::new(writer);
        output::write_rings(&mut out, &tracker.finish(opts.min_ring_samples))?;
        out.flush()?;
    }
    Ok(())
}
