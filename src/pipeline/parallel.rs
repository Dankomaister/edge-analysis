//! Prefetch file blocks, analyze complete frames and emit reports in file order.
//! At most two batches per worker are in flight, even if an early batch stalls.
use super::aligned::AlignmentState;
use super::{Observation, Series, Stats, Worker};
use crate::cli::Options;
use edge_analysis::Frames;
use edge_analysis::trajectory::{Format, Timeline};
use std::collections::VecDeque;
use std::error::Error;
use std::fs::File;
use std::io::{self, BufReader, Seek, Write};
#[cfg(unix)]
use std::os::unix::fs::FileExt;

use std::sync::{Mutex, mpsc};
use std::thread;

pub(super) const BLOCK: usize = 1024 * 1024;
// Reserve space for the incomplete frame from the previous block.
const PREFIX: usize = 64 * 1024;
// At 32 places the fractional digits alone cost 96 bytes per exported
// atom. Stream higher precisions to avoid buffering gigabytes per block.
const MAX_BUFFERED_PRECISION: usize = 32;

#[derive(Default)]
struct Batch {
    input: Vec<u8>,
    offset: u64,
    start: usize,
    line: usize,
    format: Option<Format>,
    timeline: Timeline,
    duplicates: Vec<usize>,
    output: Vec<u8>,
    aligned: Vec<u8>,
    unwrapped: [Vec<u8>; 2],
    observations: Vec<Observation>,
    stats: Stats,
    error: Option<String>,
}

impl Batch {
    fn process(
        &mut self,
        opts: &Options,
        worker: &mut Worker,
        spin: Option<Handoff>,
    ) -> Result<(), Box<dyn Error>> {
        let frames = Frames::with_line_offset(&self.input[self.start..], self.line, self.format)
            .with_timeline(std::mem::take(&mut self.timeline))
            .with_duplicate_schedule(std::mem::take(&mut self.duplicates));
        self.output.clear();
        worker.consume(frames, opts, &mut self.output, &mut self.stats, |item| {
            self.observations.push(item);
            Ok(())
        })?;
        if let Some(Handoff { previous, next }) = spin {
            // Only the spin fit depends on earlier batches. Release the
            // next worker before projecting the sheet or formatting atoms.
            let mut state = previous.recv()?;
            let mut fitted = Vec::with_capacity(self.observations.len());
            for item in &mut self.observations {
                if let Some(snapshot) = item.snapshot.take() {
                    fitted.push(state.fit(item.time, snapshot));
                }
            }
            let _ = next.send(state);

            self.aligned.clear();
            for buf in &mut self.unwrapped {
                buf.clear();
            }
            for frame in fitted {
                frame.write(
                    opts.aligned_output.as_ref().map(|_| &mut self.aligned),
                    opts.unwrapped_output.as_ref().map(|_| &mut self.unwrapped),
                    opts.precision,
                )?;
            }
        }
        Ok(())
    }
}

#[derive(Default)]
struct Splitter {
    tail: Vec<u8>,
    line: usize,
    stop: usize,
    file_start: usize,
    format: Option<Format>,
    timeline: Timeline,
    offset: u64,
    oversized: bool,
    done: bool,
}

// Count complete groups of bytes with a small reduction the compiler can
// vectorize. Only the group containing the last line needs a bytewise scan.
fn skip_lines(bytes: &[u8], mut remaining: usize) -> Option<usize> {
    if remaining == 0 {
        return Some(0);
    }
    let mut offset = 0;
    for block in bytes.as_chunks::<128>().0 {
        let count = block.iter().map(|&x| u8::from(x == b'\n')).sum::<u8>() as usize;
        if count >= remaining {
            break;
        }
        remaining -= count;
        offset += block.len();
    }
    for (i, &x) in bytes[offset..].iter().enumerate() {
        if x == b'\n' {
            remaining -= 1;
            if remaining == 0 {
                return Some(offset + i + 1);
            }
        }
    }
    None
}

fn line(bytes: &[u8]) -> Option<(&[u8], &[u8])> {
    let end = bytes.iter().position(|&b| b == b'\n')?;
    Some((&bytes[..end], &bytes[end + 1..]))
}

impl Splitter {
    // Locate boundaries using the declared atom count. The worker's regular
    // Frames parser validates headers and atom records, including skipped frames.
    fn split(&mut self, bytes: &[u8], duplicates: &mut Vec<usize>) -> usize {
        let mut rest = bytes;
        let mut previous = None;
        while let Some((header, after)) = line(rest) {
            let Ok(text) = std::str::from_utf8(header) else {
                self.done = true;
                return bytes.len();
            };
            if text.trim().is_empty() {
                self.line += 1;
                rest = after;
                continue;
            }
            let format = *self.format.get_or_insert_with(|| Format::detect(text));
            let lammps = format == Format::Lammps;
            let Some((timestamp, after_time)) = line(after) else {
                break;
            };
            let (count, body, extra) = if lammps {
                let Some((count, body)) = line(after_time).and_then(|(_, rest)| line(rest)) else {
                    break;
                };
                (count, body, 5)
            } else {
                (header, after_time, 0)
            };
            let Some(n) = std::str::from_utf8(count)
                .ok()
                .and_then(|s| s.trim().parse::<usize>().ok())
            else {
                // Pass the bad count to the parser for its normal diagnostic.
                self.done = true;
                return bytes.len();
            };
            let Some(len) = skip_lines(body, n.saturating_add(extra)) else {
                break;
            };
            let record = &rest[..rest.len() - body.len() + len];
            let source_index = self.timeline.source_count();
            let scanned = std::str::from_utf8(timestamp).ok().and_then(|s| {
                self.timeline
                    .scan_record(format, s, source_index == self.file_start, previous, record)
                    .ok()
            });
            match scanned {
                Some(true) => duplicates.push(source_index),
                Some(false) => {}
                None => {
                    // The worker reports malformed input with absolute line numbers.
                    self.done = true;
                    return bytes.len();
                }
            }
            previous = Some(record);
            rest = &body[len..];
            self.line += n + if lammps { 9 } else { 2 };
            if self.timeline.next_index() > self.stop {
                self.done = true;
                break;
            }
        }
        if let Some(record) = previous {
            self.timeline.remember_record(record);
        }
        bytes.len() - rest.len()
    }

    fn read(
        &mut self,
        blocks: &mut impl FnMut() -> io::Result<Vec<u8>>,
        batch: &mut Batch,
    ) -> io::Result<bool> {
        if self.done {
            return Ok(false);
        }
        batch.timeline = self.timeline.clock();
        batch.offset = self.offset;
        batch.line = self.line;
        loop {
            let mut input = blocks()?;
            let eof = input.len() == PREFIX;
            let start = PREFIX.saturating_sub(self.tail.len());
            if self.tail.len() <= PREFIX {
                input[start..PREFIX].copy_from_slice(&self.tail);
                self.tail.clear();
            } else {
                // Very large frames can span multiple blocks.
                self.tail.extend_from_slice(&input[PREFIX..]);
                input = std::mem::take(&mut self.tail);
            }
            if eof && input.len() > start && !input.ends_with(b"\n") {
                // Include an unterminated last line in the same restart scan.
                input.push(b'\n');
            }
            let end = start + self.split(&input[start..], &mut batch.duplicates);
            if eof {
                // Leave incomplete frames for the regular parser to diagnose.
                self.done = true;
            } else {
                self.tail.extend_from_slice(&input[end..]);
                if end == start {
                    // A very large frame or corrupt atom count must not turn
                    // the entire remaining file into a single buffered batch.
                    if self.tail.len() >= BLOCK {
                        self.done = true;
                        self.oversized = true;
                        return Ok(false);
                    }
                    continue;
                }
                input.truncate(end);
            }
            self.offset += (input.len() - start) as u64;
            batch.format = self.format;
            batch.start = start;
            batch.input = input;
            return Ok(batch.input.len() > start);
        }
    }
}

// Read fixed-size blocks concurrently with finding frame boundaries. Reuse
// the previous workers' buffers, so only a bounded queue can accumulate.
fn prefetch(
    file: &File,
    mut offset: u64,
    readers: usize,
    size: u64,
    buffers: &Mutex<mpsc::Receiver<Vec<u8>>>,
    blocks: mpsc::SyncSender<io::Result<Vec<u8>>>,
) {
    loop {
        let mut buf = buffers.lock().unwrap().try_recv().unwrap_or_default();
        let n = size.saturating_sub(offset).min(BLOCK as u64) as usize;
        buf.resize(PREFIX + n, 0);
        #[cfg(unix)]
        let result = file.read_exact_at(&mut buf[PREFIX..], offset);
        #[cfg(not(unix))]
        let result = std::io::Read::read_exact(&mut &*file, &mut buf[PREFIX..]);
        let packet = result.map(|_| buf);
        if blocks.send(packet).is_err() || n == 0 {
            break;
        }
        offset += (readers * BLOCK) as u64;
    }
}

// Jobs start in FIFO order, so a worker waiting for the spin always has
// a predecessor already running. A failed job disconnects its successor.
struct Handoff {
    previous: mpsc::Receiver<AlignmentState>,
    next: mpsc::Sender<AlignmentState>,
}

type Job = (Batch, Option<Handoff>, mpsc::Sender<Batch>);

pub(super) fn run(
    mut file: File,
    metadata: &std::fs::Metadata,
    timeline: Timeline,
    opts: &Options,
    out: &mut impl Write,
    stats: &mut Stats,
    series: &mut Series,
) -> Result<Timeline, Box<dyn Error>> {
    let file_start = timeline.source_count();
    let size = metadata.len();
    let workers = super::analysis_threads(opts, metadata);
    // Unix supports positional reads on a shared handle. Elsewhere a
    // single reader streams the same blocks through the same pipeline.
    let readers = if cfg!(unix) { workers.min(3) } else { 1 };
    let (send, jobs) = mpsc::channel::<Job>();
    let jobs = Mutex::new(jobs);
    let (recycle, buffers) = mpsc::channel();
    let buffers = Mutex::new(buffers);
    let mut splitter = Splitter {
        timeline,
        file_start,
        stop: opts.range.last(),
        ..Splitter::default()
    };
    thread::scope(|scope| -> Result<(), Box<dyn Error>> {
        // Close the queue on *every* return path before waiting for workers.
        let send = send;
        for _ in 0..workers {
            thread::Builder::new().spawn_scoped(scope, || {
                let mut worker = Worker::default();
                loop {
                    let job = jobs.lock().unwrap().recv();
                    let Ok((mut batch, spin, reply)) = job else {
                        break;
                    };
                    if let Err(e) = batch.process(opts, &mut worker, spin) {
                        batch.error = Some(e.to_string());
                    }
                    if reply.send(batch).is_err() {
                        break;
                    }
                }
            })?;
        }

        let mut inputs = Vec::new();
        for start in 0..readers {
            let (blocks, input) = mpsc::sync_channel(3);
            inputs.push(input);
            let (file, buffers) = (&file, &buffers);
            thread::Builder::new().spawn_scoped(scope, move || {
                prefetch(file, (start * BLOCK) as u64, readers, size, buffers, blocks)
            })?;
        }
        let mut queues = inputs.iter().cycle();
        let mut input = || {
            queues
                .next()
                .unwrap()
                .recv()
                .map_err(|_| io::Error::other("reader stopped"))?
        };
        let mut pending = VecDeque::new();
        let mut batch = Batch::default();
        // A chain of one-shot channels carries the alignment state from
        // batch to batch. Without it, Series::observe streams each frame.
        let mut spin = series
            .trajectory
            .as_mut()
            .filter(|_| opts.precision <= MAX_BUFFERED_PRECISION)
            .map(|writer| {
                let (send, receive) = mpsc::channel();
                send.send(std::mem::take(&mut writer.state)).unwrap();
                receive
            });
        loop {
            // A large stride can put the next selection past the stop even
            // when the next block still starts inside the requested range.
            while pending.len() < workers * 2
                && opts.range.first(splitter.timeline.next_index()).is_some()
                && splitter.read(&mut input, &mut batch)?
            {
                let (reply, result) = mpsc::channel();
                let handoff = spin.as_mut().map(|tail| {
                    let (next, receive) = mpsc::channel();
                    Handoff {
                        previous: std::mem::replace(tail, receive),
                        next,
                    }
                });
                send.send((std::mem::take(&mut batch), handoff, reply))
                    .map_err(|_| "worker stopped")?;
                pending.push_back(result);
            }
            let Some(first) = pending.pop_front() else {
                break;
            };
            batch = first.recv()?;
            let _ = recycle.send(std::mem::take(&mut batch.input));
            out.write_all(&batch.output)?;
            if let Some(error) = batch.error {
                return Err(error.into());
            }
            stats.merge(std::mem::take(&mut batch.stats));
            if let (Some(_), Some(writer)) = (&spin, &mut series.trajectory) {
                writer.write_batch(&batch.aligned, &batch.unwrapped)?;
            }
            // Merge only in trajectory order. A closed period can cross any
            // number of worker, block or input-file boundaries.
            for item in batch.observations.drain(..) {
                series.observe(item, batch.offset)?;
            }
        }
        if let (Some(tail), Some(writer)) = (spin, &mut series.trajectory) {
            writer.state = tail.recv()?;
        }
        Ok(())
    })?;
    if splitter.oversized {
        // Leading blank lines can occupy a batch before the first snapshot.
        // Replay them so the streaming reader recognizes an untimed file join
        // while still reporting absolute line numbers.
        let (offset, line) = if splitter.timeline.source_count() == file_start {
            (0, 0)
        } else {
            (splitter.offset, splitter.line)
        };
        file.seek(io::SeekFrom::Start(offset))?;
        let frames = Frames::with_line_offset(BufReader::new(file), line, splitter.format)
            .with_timeline(splitter.timeline);
        return Worker::default().consume(frames, opts, out, stats, |item| {
            series.observe(item, offset)
        });
    }
    Ok(splitter.timeline)
}
