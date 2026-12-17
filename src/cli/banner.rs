//! Startup banner inspired by the edge configuration in frame 5891.
use super::{Options, hardware};
use crate::pipeline;
use edge_analysis::trajectory::Format;
use std::fs::File;
use std::io::{self, BufRead, BufReader, IsTerminal, Read, Write};
use std::path::Path;

pub(super) const RESET: &str = "\x1b[0m";
pub(super) const BOLD: &str = "\x1b[1m";
pub(super) const RIM: &str = "\x1b[38;2;182;77;34m";
pub(super) const MESH: &str = "\x1b[38;2;184;204;208m";
pub(super) const MUTED: &str = "\x1b[38;2;135;149;153m";
pub(super) const VEC_0: &str = "\x1b[38;2;0;109;104m";
const VEC_1: &str = "\x1b[38;2;53;84;160m";
const VEC_2: &str = RIM;
pub(super) const VEC_5: &str = "\x1b[38;2;157;48;84m";

const TITLE: &str = "E D G E   A N A L Y S I S";
const METADATA: &str = concat!("Daniel Hedman | LTU | 2026 | v", env!("CARGO_PKG_VERSION"));

// Encode rim bonds as =, < and > to distinguish them from mesh bonds.
const EDGE: &str = r"
                      *=*
                     <   >
                  *=*  0  *=*
                 <   \   /   >
              *=*  0  o-o  1  *                               *=*
             <   \   /   \   <                               <   >
          *=*  0  o-o     o-*                             *=*  0  *
         <   \   /       /   >                           <   \   <
      *=*  0  o-o       o  2  *=*     *=*     *=*       *  5  o-*
     <   \   /           \   /   >   <   >   <   >       >   /   >
  o-*  0  o-o             o-o  1  *=*  0  *=*  0  *=*     *-o  2  *=*
 /   \   /                   \   /   \   /   \   /   >   <   \   /   \
o  .  o-o                     o-o  1  o-o  1  o-o  1  *=*  0  o-o  1  o
 \   /                           \   /   \   /   \   /   \   /   \   /
  o-o                             o-o     o-o     o-o  1  o-o     o-o
                                                     \   /
                                                      o-o
";

fn thread_summary(opts: &Options) -> (String, String) {
    // A bounded run may never reach later inputs. Leave open errors to the reader.
    let mut counts = opts.inputs.iter().filter_map(|path| {
        let metadata = path.metadata().ok()?;
        Some(pipeline::analysis_threads(opts, &metadata))
    });
    let first = counts.next().unwrap_or(opts.thread_limit());
    let (min, max) = counts.fold((first, first), |(min, max), n| (min.min(n), max.max(n)));
    let workers = if min == max {
        min.to_string()
    } else {
        format!("{min}–{max}")
    };
    let mode = match opts.requested_threads {
        None => "automatic".into(),
        Some(n) if n.get() > max => format!("user specified, {n} requested"),
        Some(_) => "user specified".into(),
    };
    (workers, mode)
}

fn preview_format(path: &Path) -> Option<Format> {
    // Never consume a stream for the preview. Limit lookahead on regular
    // files and leave validation and any errors to the trajectory reader.
    if !path.is_file() {
        return None;
    }
    let prefix = File::open(path).ok()?.take(64 * 1024);
    for line in BufReader::new(prefix).lines() {
        let line = line.ok()?;
        if !line.trim().is_empty() {
            return Some(Format::detect(&line));
        }
    }
    None
}

fn input_format(opts: &Options) -> &'static str {
    let mut formats = opts.inputs.iter().map(|path| preview_format(path));
    let Some(first) = formats.next().flatten() else {
        return "Detected when read";
    };
    for format in formats {
        match format {
            None => return "Detected when read",
            Some(other) if other != first => return "Mixed (XYZ and LAMMPS dump)",
            _ => {}
        }
    }
    match first {
        Format::Xyz => "XYZ",
        Format::Lammps => "LAMMPS dump",
    }
}

pub(super) fn path_name(path: &Path) -> String {
    // Keep each path on one line and escape terminal control characters.
    match path.to_str() {
        Some(name) if !name.contains(char::is_control) => name.to_owned(),
        _ => format!("{path:?}"),
    }
}

pub(super) fn field(
    out: &mut impl Write,
    label: &str,
    value: impl std::fmt::Display,
) -> io::Result<()> {
    writeln!(out, "  {label:<20}{value}")
}

fn write_analysis(out: &mut impl Write, opts: &Options, colour: bool) -> io::Result<()> {
    if let [path] = opts.inputs.as_slice() {
        field(out, "Input file", path_name(path))?;
    } else {
        field(out, "Input files", opts.inputs.len())?;
        for (i, path) in opts.inputs.iter().enumerate() {
            field(out, "", format_args!("{}. {}", i + 1, path_name(path)))?;
        }
    }
    field(out, "Input format", input_format(opts))?;
    let range = opts.range;
    if range.all() {
        field(out, "Frame range", "All frames")?;
    } else {
        field(
            out,
            "Frame range",
            format_args!("{} – {}", range.start, range.stop),
        )?;
    }
    field(out, "Frame stride", range.step)?;
    field(out, "Bond cutoff", format_args!("{} Å", opts.cutoff))?;
    field(out, "Min. ring samples", opts.min_ring_samples)?;
    writeln!(out)?;

    let aligned = opts.aligned_output.is_some();
    let unwrapped = opts.unwrapped_output.is_some();
    let alignment_note = if unwrapped && !aligned {
        " (for unwrapping)"
    } else {
        ""
    };
    for (label, active, note) in [
        ("Edge analysis", true, ""),
        ("Ring tracking", true, ""),
        ("Tube alignment", aligned || unwrapped, alignment_note),
        ("Tube unwrapping", unwrapped, ""),
    ] {
        let (status, style) = if active {
            ("Enabled", VEC_0)
        } else {
            ("Disabled", MUTED)
        };
        if colour {
            field(out, label, format_args!("{style}{status}{RESET}{note}"))?;
        } else {
            field(out, label, format_args!("{status}{note}"))?;
        }
    }
    if aligned || unwrapped {
        let precision = opts.precision;
        let unit = if precision == 1 { "place" } else { "places" };
        field(
            out,
            "XYZ precision",
            format_args!("{precision} decimal {unit}"),
        )?;
    }
    writeln!(out)
}

pub(super) fn colour_enabled() -> bool {
    io::stdout().is_terminal() && std::env::var_os("NO_COLOR").is_none()
}

pub(super) fn width() -> usize {
    EDGE.lines().map(str::len).max().unwrap_or(0)
}

pub(super) fn section(title: &str, colour: bool) -> String {
    let rule = "─".repeat(width().saturating_sub(title.len() + 1));
    if colour {
        format!("{BOLD}{VEC_0}{title}{RESET} {MESH}{rule}{RESET}")
    } else {
        format!("{title} {rule}")
    }
}

pub(super) fn print_banner(opts: &Options) -> io::Result<()> {
    let stdout = io::stdout();
    let colour = colour_enabled();
    let mut out = stdout.lock();

    let edge = EDGE.trim_matches('\n');
    let width = width();
    let padding = |text: &str| " ".repeat(width.saturating_sub(text.len()) / 2);
    let (bold, teal, orange, reset) = if colour {
        (BOLD, VEC_0, RIM, RESET)
    } else {
        ("", "", "", "")
    };

    writeln!(out)?;
    writeln!(out, "{}{bold}{teal}{TITLE}{reset}", padding(TITLE))?;
    writeln!(out, "{}{METADATA}", padding(METADATA))?;
    writeln!(out)?;

    for line in edge.lines() {
        for ch in line.chars() {
            let (glyph, style) = match ch {
                '*' => ('*', RIM),
                '=' => ('-', RIM),
                '<' => ('/', RIM),
                '>' => ('\\', RIM),
                'o' | '-' | '/' | '\\' => (ch, MESH),
                '0' => (ch, VEC_0),
                '1' => (ch, VEC_1),
                '2' => (ch, VEC_2),
                '5' => (ch, VEC_5),
                _ => (ch, ""),
            };
            if colour && !style.is_empty() {
                write!(out, "{style}{glyph}{RESET}")?;
            } else {
                write!(out, "{glyph}")?;
            }
        }
        writeln!(out)?;
    }
    writeln!(out)?;

    writeln!(out, "{}\n", section("Hardware", colour))?;
    for (label, value) in hardware::details() {
        field(&mut out, label, value)?;
    }
    writeln!(out)?;
    let (workers, mode) = thread_summary(opts);
    writeln!(
        out,
        "  {:<20}{bold}{orange}{workers}{reset} / {} ({mode})",
        "Analysis threads", opts.available_threads
    )?;
    writeln!(out)?;
    writeln!(out, "{}\n", section("Analysis", colour))?;
    write_analysis(&mut out, opts, colour)?;
    out.flush()
}
