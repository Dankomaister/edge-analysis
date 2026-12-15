//! Stream selected frames through one analyzer per worker, in input order.
mod parallel;
mod statistics;

use crate::{
    broken_pipe,
    cli::{Options, Output},
    output::{self, Snapshot},
};
use edge_analysis::{Analyzer, Frame, Frames, Timeline};
pub(crate) use statistics::Frequency;
use statistics::Stats;
use std::error::Error;
use std::fs::File;
use std::io::{self, BufReader, Write};
use std::path::Path;

struct Worker<'a> {
    analyzer: Analyzer,
    frame: Frame,
    source: &'a Path,
    file_start: usize,
}

impl<'a> Worker<'a> {
    fn new(source: &'a Path, file_start: usize) -> Self {
        Self {
            analyzer: Analyzer::default(),
            frame: Frame::default(),
            source,
            file_start,
        }
    }

    fn consume(
        &mut self,
        mut frames: Frames<impl io::BufRead>,
        opts: &Options,
        out: &mut impl Write,
        stats: &mut Stats,
    ) -> Result<Timeline, Box<dyn Error>> {
        let first = frames.timeline().next_index();
        let Some(mut index) = opts.range.first(first) else {
            return Ok(frames.timeline());
        };
        let mut skip = index - first;
        while frames.read_after_into(&mut self.frame, skip)? {
            let timeline = frames.timeline();
            let timestep = timeline
                .last()
                .expect("a parsed frame has a continuous time");
            let snapshot = Snapshot {
                source: self.source,
                local_frame: timeline.source_count() - 1 - self.file_start,
                index,
                timestep,
                frame: &self.frame,
                analysis: self.analyzer.analyze(&self.frame, opts.cutoff),
            };
            stats.observe(index, snapshot.rims(), opts.output);
            match opts.output {
                Output::Table => snapshot.write_table(out)?,
                Output::FourOuterXyz => snapshot.write_four_outer_xyz(out)?,
                Output::CheckOuter => stats.mismatches += snapshot.write_checks(out)?,
                Output::Summary => {} // Emit once after combining all batches.
                Output::Csv | Output::Atoms | Output::Klein | Output::Motifs | Output::Defects => {
                    snapshot.write_csv(out, opts.output, opts.bond_length)?;
                }
            }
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
) -> Result<Timeline, Box<dyn Error>> {
    let file = File::open(path)?;
    let metadata = file.metadata()?;
    if opts.threads > 1 && metadata.is_file() && metadata.len() > parallel::BLOCK as u64 {
        parallel::run(file, path, metadata.len(), timeline, opts, out, stats)
    } else {
        let file_start = timeline.source_count();
        let frames =
            Frames::new(BufReader::with_capacity(256 * 1024, file)).with_timeline(timeline);
        Worker::new(path, file_start).consume(frames, opts, out, stats)
    }
}

pub(crate) fn run(opts: &Options, out: &mut impl Write) -> Result<(), Box<dyn Error>> {
    output::write_header(out, opts.output)?;
    let mut stats = Stats::default();
    let mut timeline = Timeline::default();
    for path in &opts.inputs {
        if opts.range.first(timeline.next_index()).is_none() {
            break;
        }
        timeline = analyze_file(path, timeline, opts, out, &mut stats).map_err(|e| {
            if broken_pipe(e.as_ref()) {
                e
            } else {
                format!("{}: {e}", path.display()).into()
            }
        })?;
    }
    if opts.output == Output::Summary {
        for (word, entry) in stats.summary() {
            output::write_frequency(out, word, entry)?;
        }
    }
    out.flush()?;
    stats.finish(timeline.duplicates(), opts.output)
}
