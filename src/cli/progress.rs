//! Live terminal progress and a single, permanent summary on success.
use super::Options;
use super::banner::{BOLD, MUTED, RESET, RIM, VEC_0, colour_enabled, path_name, section};
use indicatif::{ProgressBar, ProgressDrawTarget, ProgressFinish, ProgressState, ProgressStyle};
use std::fmt;
use std::io::{self, Write};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Duration;

#[derive(Clone, Copy)]
enum Target {
    Frames(u64),
    Bytes(u64),
    Unknown,
}

impl Target {
    fn new(opts: &Options) -> Self {
        let range = opts.range;
        if !range.all() {
            let intervals = (range.stop - range.start) / range.step;
            return Self::Frames((intervals as u64).saturating_add(1));
        }
        // Streams have no known length. Never scan a trajectory to count frames.
        let total = opts.inputs.iter().try_fold(0_u64, |total, path| {
            let info = path.metadata().ok()?;
            info.is_file().then_some(())?;
            total.checked_add(info.len())
        });
        match total {
            Some(n) if n > 0 => Self::Bytes(n),
            _ => Self::Unknown,
        }
    }
}

pub(crate) struct Progress {
    bar: ProgressBar,
    bytes: Arc<AtomicU64>,
    file_start: u64,
    target: Target,
    colour: bool,
}

impl Progress {
    pub(super) fn new(opts: &Options) -> Self {
        let colour = colour_enabled();
        let target = Target::new(opts);
        let bytes = Arc::new(AtomicU64::new(0));
        let bar = ProgressBar::with_draw_target(None, ProgressDrawTarget::stdout_with_hz(5))
            .with_finish(ProgressFinish::AndClear);
        if !bar.is_hidden() {
            let completed = Arc::clone(&bytes);
            let template = format!("{}\n\n{{msg}}\n{{details}}", section("Progress", colour));
            let style = ProgressStyle::with_template(&template).unwrap().with_key(
                "details",
                move |state: &ProgressState, out: &mut dyn fmt::Write| {
                    let text = details(
                        target,
                        state.pos(),
                        completed.load(Ordering::Relaxed),
                        state.elapsed(),
                        colour,
                        false,
                    );
                    out.write_str(&text).unwrap();
                },
            );
            bar.set_style(style);
        }
        Self {
            bar,
            bytes,
            file_start: 0,
            target,
            colour,
        }
    }

    pub(crate) fn start_file(&self, opts: &Options, index: usize) {
        let name = path_name(&opts.inputs[index]);
        self.bar.set_message(format!(
            "  {:<20}{} / {}  {name}",
            "File",
            index + 1,
            opts.inputs.len()
        ));
        if index == 0 && !self.bar.is_hidden() {
            self.bar.enable_steady_tick(Duration::from_millis(200));
        }
    }

    // Only the ordered output stage publishes progress. Workers and prefetch
    // threads can be many batches ahead of the last completed observation.
    pub(crate) fn frame(&self, end: u64) {
        if matches!(self.target, Target::Bytes(_)) {
            self.bytes
                .store(self.file_start.saturating_add(end), Ordering::Relaxed);
        }
        self.bar.inc(1);
    }

    pub(crate) fn end_file(&mut self, size: u64) {
        self.file_start = self.file_start.saturating_add(size);
        self.bytes.store(self.file_start, Ordering::Relaxed);
    }

    pub(super) fn finish(self) -> io::Result<()> {
        self.bar.disable_steady_tick();
        self.bar.finish_and_clear();
        let text = details(
            self.target,
            self.bar.position(),
            0,
            self.bar.elapsed(),
            self.colour,
            true,
        );
        let mut out = io::stdout().lock();
        writeln!(
            out,
            "{}\n\n{}\n{text}\n",
            section("Progress", self.colour),
            self.bar.message()
        )?;
        out.flush()
    }
}

pub(super) fn clock(seconds: u64) -> String {
    format!(
        "{:02}:{:02}:{:02}",
        seconds / 3600,
        seconds / 60 % 60,
        seconds % 60
    )
}

fn details(
    target: Target,
    frames: u64,
    bytes: u64,
    elapsed: Duration,
    colour: bool,
    done: bool,
) -> String {
    let count = match target {
        Target::Frames(n) => format!("{frames} / {}", if done { frames } else { n }),
        _ => frames.to_string(),
    };
    let seconds = elapsed.as_secs_f64();
    let speed = frames as f64 / seconds.max(1e-9);
    let fraction = if done {
        Some(1.0)
    } else {
        match target {
            Target::Frames(n) => Some(frames as f64 / n as f64),
            Target::Bytes(n) => Some(bytes as f64 / n as f64),
            Target::Unknown => None,
        }
    };
    let remaining = match fraction {
        Some(f) if f > 0.0 => clock((seconds * (1.0 - f) / f).round() as u64),
        _ => "--:--:--".into(),
    };
    // Reserve 100% for successful completion, including final report writes.
    let fraction = fraction.map(|f| f.min(if done { 1.0 } else { 0.999 }));
    let percentage = fraction.map_or_else(|| "--.-%".into(), |f| format!("{:.1}%", f * 100.0));
    let filled = (fraction.unwrap_or(0.0) * 60.0) as usize;
    let full = "█".repeat(filled);
    let empty = "░".repeat(60 - filled);
    let (teal, grey, bold, orange, reset) = if colour {
        (VEC_0, MUTED, BOLD, RIM, RESET)
    } else {
        ("", "", "", "", "")
    };
    let elapsed = clock(elapsed.as_secs());
    format!(
        "  Frames analysed     {count}
  Processing speed    {speed:.1} frames/s
  Elapsed time        {elapsed}
  Remaining time      {remaining}

  {teal}{full}{grey}{empty}{reset}   {bold}{orange}{percentage:>6}{reset}"
    )
}

#[cfg(test)]
mod tests {
    use super::{Target, details};
    use std::time::Duration;

    #[test]
    fn frame_and_byte_estimates_use_their_own_units() {
        let elapsed = Duration::from_secs(24);
        let selected = details(Target::Frames(1000), 600, 4500, elapsed, false, false);
        assert!(selected.contains("600 / 1000"));
        assert!(selected.contains("25.0 frames/s"));
        assert!(selected.contains("Remaining time      00:00:16"));
        assert!(selected.ends_with("60.0%"));
        assert_eq!(selected.matches('█').count(), 36);

        let all = details(Target::Bytes(6000), 600, 4500, elapsed, false, false);
        assert!(all.contains("25.0 frames/s"));
        assert!(all.contains("Remaining time      00:00:08"));
        assert!(all.ends_with("75.0%"));
    }

    #[test]
    fn unknown_length_and_pending_report_writes_do_not_claim_completion() {
        let stream = details(Target::Unknown, 2, 0, Duration::from_secs(1), false, false);
        assert!(stream.contains("Remaining time      --:--:--"));
        assert!(stream.ends_with("--.-%"));
        let pending = details(
            Target::Bytes(1024),
            2,
            1024,
            Duration::from_secs(1),
            false,
            false,
        );
        assert!(pending.ends_with("99.9%"));
    }
}
