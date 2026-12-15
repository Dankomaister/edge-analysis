//! Command-line options and selection on the concatenated trajectory.
use clap::{Arg, ArgGroup, Command, arg, error::ErrorKind, value_parser};
use std::num::NonZeroUsize;
use std::path::PathBuf;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Output {
    Table,
    Csv,
    Summary,
    Defects,
    Atoms,
    Klein,
    Motifs,
    CheckOuter,
    FourOuterXyz,
}

pub(crate) struct Options {
    pub inputs: Vec<PathBuf>,
    pub destination: Option<PathBuf>,
    pub range: FrameRange,
    pub threads: usize,
    pub output: Output,
    pub cutoff: f64,
    pub bond_length: f64,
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
  edge-analysis --sequence 00101 --motifs

Files form one trajectory in the order listed. Frame numbers start at zero
after removal of duplicate restart snapshots.
Both -r 0 10 2 and -r 0,10,2 select frames 0, 2, 4, 6, 8 and 10.";

const DETAILS: &str = "\
On repeated or decreasing timesteps, the reader skips a snapshot only if its
species, coordinates and periodic cell match the preceding frame. If either
timestamp is missing, it checks for a match only at a file join.
The default space-separated table uses continuous timesteps across restarts.
Detailed CSV modes keep file timesteps. Atom rows are one-based in file order.
LAMMPS dumps require orthogonal bounds, element and a complete coordinate set
(x y z, xu yu zu, xs ys zs or xsu ysu zsu).

The canonical word and physical outer motifs share a starting point. Z, A and H
denote zigzag, armchair and protruding hexagon motifs. A run of four outer
atoms invalidates that rim. Use --four-outer-xyz to save these snapshots.
N_kA, N_kZ and N_kH count decorated atoms once each. Inner atoms are unlabeled.
Defective rims have valid=0, string=None and zero counts. Any word on such a row
describes the remaining hexagonal mesh. Use --defects for individual rings.";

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
        .arg(arg!(--frame <N> "Analyze a single zero-based frame")
            .value_parser(value_parser!(usize)))
        .arg(arg!(--stride <N> "Select every Nth frame starting at 0")
            .value_parser(value_parser!(NonZeroUsize)))
        .group(ArgGroup::new("selection").args(["range", "frame", "stride"]))
        .arg(arg!(--"bond-length" <DISTANCE> "Ideal C-C length for --csv geometry in Å")
            .value_parser(positive_length).default_value("1.42"))
        .arg(arg!(--sequence <WORD> "Classify digits 0..5 in input order with --atoms (default) or --motifs")
            .conflicts_with_all(["input", "FILE", "selection", "threads", "cutoff", "bond-length",
                "csv", "summary", "defects", "klein", "check-outer", "four-outer-xyz"]))
        .arg(arg!(--"four-outer-xyz" "Write full XYZ snapshots rejected for four consecutive outer atoms")
            .conflicts_with("csv"))
        .next_help_heading("Detailed CSV reports")
        .arg(arg!(--csv "Detailed edge geometry and original timesteps"))
        .arg(arg!(--summary "Valid sequence frequencies, most frequent first"))
        .arg(arg!(--defects "One row per interface defect ring"))
        .arg(arg!(--atoms "Atoms on each valid rim in boundary order"))
        .arg(arg!(--klein "Outer Z, A and H atoms with attached carbon"))
        .arg(arg!(--motifs "Disjoint groups of atoms of the same mesh degree"))
        .arg(arg!(--"check-outer" "Compare outer atom counts with motif sums per rim"))
        .group(ArgGroup::new("report").args([
            "summary", "defects", "atoms", "klein", "motifs", "check-outer", "four-outer-xyz",
        ]))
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
        let output = match args.get_one::<clap::Id>("report").map(|id| id.as_str()) {
            Some("summary") => Output::Summary,
            Some("defects") => Output::Defects,
            Some("atoms") => Output::Atoms,
            Some("klein") => Output::Klein,
            Some("motifs") => Output::Motifs,
            Some("check-outer") => Output::CheckOuter,
            Some("four-outer-xyz") => Output::FourOuterXyz,
            None if args.get_flag("csv") => Output::Csv,
            None if args.contains_id("sequence") => Output::Atoms,
            None => Output::Table,
            _ => unreachable!("unknown report mode"),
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
        } else if let Some(&index) = args.get_one::<usize>("frame") {
            FrameRange {
                start: index,
                stop: index,
                step: 1,
            }
        } else {
            FrameRange {
                start: 0,
                stop: usize::MAX,
                step: args
                    .get_one::<NonZeroUsize>("stride")
                    .map_or(1, |s| s.get()),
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
            output,
            cutoff: *args.get_one("cutoff").unwrap(),
            bond_length: *args.get_one("bond-length").unwrap(),
            sequence,
        }
    }
}
