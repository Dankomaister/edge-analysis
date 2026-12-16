//! Command-line options and selection on the concatenated trajectory.
use clap::{Arg, Command, arg, error::ErrorKind, value_parser};
use std::num::NonZeroUsize;
use std::path::PathBuf;

pub(crate) struct Options {
    pub inputs: Vec<PathBuf>,
    pub destination: Option<PathBuf>,
    pub range: FrameRange,
    pub threads: usize,
    pub four_outer_xyz: bool,
    pub cutoff: f64,
    pub sequence: Option<String>,
}

#[derive(Clone, Copy)]
pub(crate) struct FrameRange {
    pub start: usize,
    pub stop: usize,
    pub step: usize,
}

impl FrameRange {
    /// First selected index at or beyond this file or batch boundary.
    /// See Batches.lean for alignment, inclusive bounds and overflow.
    pub fn first(self, index: usize) -> Option<usize> {
        let next = if index <= self.start {
            self.start
        } else {
            let remainder = (index - self.start) % self.step;
            index.checked_add((self.step - remainder) % self.step)?
        };
        (next <= self.stop).then_some(next)
    }
}

fn positive_length(text: &str) -> Result<f64, &'static str> {
    text.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite() && *v > 0.0)
        .ok_or("expected a finite positive length in angstroms")
}

const EXAMPLES: &str = "\
Examples:
  edge-analysis -i growth.dump -o edges.txt
  edge-analysis -i growth.dump --four-outer-xyz -o four-outer.xyz
  edge-analysis -i part1.xyz part2.dump -r 0 10 2 -t 4 -c 1.85
  edge-analysis -i growth.dump -r 25 25 1
  edge-analysis --sequence 00101

Files form one trajectory in the order listed. Frame numbers start at zero
after removal of duplicate restart snapshots.
Both -r 0 10 2 and -r 0,10,2 select frames 0, 2, 4, 6, 8 and 10.";

const DETAILS: &str = "\
On repeated or decreasing timesteps, the reader skips a snapshot only if its
species, coordinates and periodic cell match the preceding frame. If either
timestamp is missing, it checks for a match only at a file join.
The default space-separated table uses continuous timesteps across restarts.
The XYZ export includes the original timestep when available. Atom rows are
one-based in file order.
LAMMPS dumps require orthogonal bounds, element and a complete coordinate set
(x y z, xu yu zu, xs ys zs or xsu ysu zsu).

The canonical word and physical outer motifs share a starting point. Z, A and H
denote zigzag, armchair and protruding hexagon motifs. A run of four outer
atoms invalidates that rim. Use --four-outer-xyz to save these snapshots.
N_kA, N_kZ and N_kH count decorated atoms once each. Inner atoms are unlabeled.
Defective rims have valid=0, string=None and zero counts. Any word on such a row
describes the remaining hexagonal mesh.";

fn command() -> Command {
    Command::new("edge-analysis")
        .version(env!("CARGO_PKG_VERSION"))
        .about("Analyze SWCNT rims in XYZ and LAMMPS trajectories")
        .arg(arg!([FILE] "Single input file (default dump.xyz)").value_parser(value_parser!(PathBuf)))
        .arg(arg!(-i --input <FILE> ... "One or more trajectories in order. May be repeated")
            .num_args(1..).value_parser(value_parser!(PathBuf)).conflicts_with("FILE"))
        .arg(arg!(-o --output <FILE> "Write one report to FILE (default stdout)")
            .value_parser(value_parser!(PathBuf)))
        .arg(Arg::new("range").short('r').long("range")
            .value_names(["START", "STOP", "STEP"]).num_args(3)
            .value_parser(|s: &str| s.strip_suffix(',').unwrap_or(s).trim().parse::<usize>())
            .help("Zero-based global frame range, inclusive stop and positive step"))
        .arg(arg!(-t --threads <N> "Analysis workers (default all available CPUs)")
            .value_parser(value_parser!(NonZeroUsize)).allow_negative_numbers(true))
        .arg(arg!(-c --cutoff <DISTANCE> "Strict carbon-carbon bond cutoff in Å")
            .value_parser(positive_length).default_value("1.85"))
        .arg(arg!(--sequence <WORD> "Classify each boundary position for a word of digits 0..5")
            .conflicts_with_all(["input", "FILE", "range", "threads", "cutoff", "four-outer-xyz"]))
        .arg(arg!(--"four-outer-xyz" "Write full XYZ snapshots rejected for four consecutive outer atoms"))
        .after_help(EXAMPLES)
        .after_long_help(format!("{EXAMPLES}\n\n{DETAILS}"))
}

impl Options {
    pub fn parse() -> Self {
        let mut cmd = command();
        // clap counts command-line tokens before splitting on commas. Keep
        // the three required values in help, and accept a single packed
        // triple even when the next token is a positional input path.
        let mut args = match cmd.try_get_matches_from_mut(std::env::args_os()) {
            Ok(args) => args,
            Err(e) if e.kind() == ErrorKind::WrongNumberOfValues => command()
                .mut_arg("range", |arg| {
                    arg.num_args(1)
                        .value_name("START,STOP,STEP")
                        .value_delimiter(',')
                })
                .get_matches(),
            Err(e) => e.exit(),
        };
        let range = if let Some(fields) = args.remove_many::<usize>("range") {
            let values = fields.collect::<Vec<_>>();
            let &[start, stop, step] = values.as_slice() else {
                cmd.error(
                    ErrorKind::WrongNumberOfValues,
                    "--range requires START STOP STEP",
                )
                .exit()
            };
            if start > stop || step == 0 {
                cmd.error(
                    ErrorKind::ValueValidation,
                    "--range requires START <= STOP and STEP > 0",
                )
                .exit()
            }
            FrameRange { start, stop, step }
        } else {
            FrameRange {
                start: 0,
                stop: usize::MAX,
                step: 1,
            }
        };
        let sequence = args.remove_one::<String>("sequence");
        let inputs = if let Some(paths) = args.remove_many::<PathBuf>("input") {
            paths.collect()
        } else if sequence.is_some() {
            Vec::new()
        } else {
            vec![
                args.remove_one("FILE")
                    .unwrap_or_else(|| PathBuf::from("dump.xyz")),
            ]
        };
        Self {
            inputs,
            destination: args.remove_one("output"),
            range,
            threads: args
                .remove_one::<NonZeroUsize>("threads")
                .or_else(|| std::thread::available_parallelism().ok())
                .map_or(1, NonZeroUsize::get),
            four_outer_xyz: args.get_flag("four-outer-xyz"),
            cutoff: *args.get_one("cutoff").unwrap(),
            sequence,
        }
    }
}
