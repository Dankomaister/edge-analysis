//! Command-line options and selection on the concatenated trajectory.
use clap::{Arg, Command, arg, error::ErrorKind, value_parser};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

const EDGE_OUTPUT: &str = "edge_info.txt";
const RING_OUTPUT: &str = "edge_rings.txt";
const ALIGNED_OUTPUT: &str = "aligned.xyz";
const UNWRAPPED_OUTPUTS: [&str; 2] = ["unwrapped.xyz", "unwrapped-bonds.dump"];

pub(crate) struct Options {
    pub inputs: Vec<PathBuf>,
    pub(super) edge_output: PathBuf,
    pub(super) ring_output: PathBuf,
    pub aligned_output: Option<PathBuf>,
    pub unwrapped_output: Option<[PathBuf; 2]>,
    pub precision: usize,
    pub min_ring_samples: NonZeroUsize,
    pub range: FrameRange,
    pub threads: usize,
    pub cutoff: f64,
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

    /// Last retained index on the stride, assuming enough input frames.
    /// See Batches.last_selected for the scanner's early stop.
    pub fn last(self) -> usize {
        self.stop - (self.stop - self.start) % self.step
    }
}

fn bond_cutoff(text: &str) -> Result<f64, &'static str> {
    text.parse::<f64>()
        .ok()
        .filter(|&v| v > 0.0 && (v * v).is_normal())
        .ok_or("expected a positive length in angstroms whose square is a normal finite number")
}

fn report_path(prefix: Option<&Path>, name: &str) -> PathBuf {
    let Some(prefix) = prefix else {
        return PathBuf::from(name);
    };
    // Append to the prefix itself, preserving directories and non-UTF-8 names.
    let mut path = prefix.as_os_str().to_owned();
    path.push("-");
    path.push(name);
    path.into()
}

const EXAMPLES: &str = "\
Examples:
  edge-analysis -i growth.dump
  edge-analysis -i growth.dump -o run1 --min-ring-samples 3
  edge-analysis -i growth.dump -o run1 --align --precision 8
  edge-analysis -i growth.dump -o run1 --unwrap
  edge-analysis -i part1.xyz part2.dump -r 0 10 2 -t 4 -c 1.85
  edge-analysis -i growth.dump -r 25 25 1

With -o run1 the reports are run1-edge_info.txt and run1-edge_rings.txt.
Use --align for run1-aligned.xyz and --unwrap for run1-unwrapped.xyz
and run1-unwrapped-bonds.dump. Either flag also works alone.
Files form one trajectory in the order listed. Frame numbers start at zero
after removal of duplicate restart snapshots.
Both -r 0 10 2 and -r 0,10,2 select frames 0, 2, 4, 6, 8 and 10.";

const DETAILS: &str = "\
On repeated or decreasing timesteps, the reader skips a snapshot only if its
atom IDs, species, coordinates and cell match the preceding frame. If either
timestamp is missing, it checks for a match only at a file join.
The space-separated table uses continuous timesteps across restarts.
LAMMPS dumps require orthogonal bounds, element and a complete coordinate set
(x y z, xu yu zu, xs ys zs or xsu ysu zsu).

--align exports a nonperiodic extended XYZ copy after analyzing each frame.
The first usable tube sets the spin reference. Persistent atom IDs improve
the fit. Check alignment=axis_only or alignment=unaligned in the headers
for frames without a reliable spin match or axis, respectively.

--unwrap aligns the CNT internally and unrolls its tube_size carbons onto
a sheet. The x direction is periodic around the circumference, y measures
inward radial displacement and z is the height along the tube. X markers
at y = -2 Å follow the carbons and show the reconstructed inner and outer
rim atoms in boundary order. The cell includes the markers and adds 20 Å
of vacuum on each side along y and z. The header lists the words in
edge_words. In OVITO, open the XYZ and add the bond dump with Load
trajectory to display the original C-C connectivity.

Both XYZ exports end each atom row with an integer motif code. Values are
0 for unassigned atoms, 1 for zigzag, 2 for armchair and 3 for a protruding
hexagon. Labels come from all valid rims in the original frame.

tube_size counts all carbons connected to the tube through C-C bonds.
tube_size_clean counts the backbone alone, including fused rings. Subtract
it from tube_size to count attached carbons, including entire chains.

The canonical word and physical outer motifs share a starting point. Z, A and H
denote zigzag, armchair and protruding hexagon motifs. A run of four outer
atoms invalidates that rim.
N_kA, N_kZ and N_kH count decorated atoms once each. Inner atoms are unlabeled.
On valid rims, > marks the configuration and length counts outer edge atoms.
Invalid rims have valid=0, string=None, length=0 and zero atom counts. A
provisional mesh word and its chirality are marked *word and (n,m)*.

The tracker matches exposed hexagons and nonhexagonal interface rings by
their atom IDs. Without IDs, keep atom rows in the same order across frames.
By default two consecutive detections confirm closure and two consecutive
misses confirm opening. Each change dates to the first of those frames.
Use --min-ring-samples 1 for immediate confirmation. If the filtered state
is closed at the first or last selected frame, the report excludes every
period of that ring ID. Each retained row describes one closed period.";

fn command() -> Command {
    Command::new("edge-analysis")
        .version(env!("CARGO_PKG_VERSION"))
        .about(format!(
            "Analyze SWCNT rims in XYZ and LAMMPS trajectories.\n\
             By default the reports are {EDGE_OUTPUT} and {RING_OUTPUT} in the working directory."
        ))
        .arg(
            arg!([FILE] "Single input file (default dump.xyz)")
                .value_parser(value_parser!(PathBuf)),
        )
        .arg(
            arg!(-i --input <FILE> ... "One or more trajectories in order. May be repeated")
                .num_args(1..)
                .value_parser(value_parser!(PathBuf))
                .conflicts_with("FILE"),
        )
        .arg(
            arg!(-o --output <PREFIX> "Prepend PREFIX- to all output filenames")
                .value_parser(value_parser!(PathBuf)),
        )
        .arg(arg!(--align "After analysis, write selected frames with the CNT along +z to aligned.xyz"))
        .arg(arg!(--unwrap "Write the unrolled CNT to unwrapped.xyz and its bonds to unwrapped-bonds.dump"))
        .arg(
            arg!(-p --precision <N> "Decimal places for XYZ output coordinates")
                .value_parser(value_parser!(u16))
                .default_value("5"),
        )
        .arg(
            arg!(--"min-ring-samples" <N> "Require N consecutive selected frames to confirm ring closure or opening")
                .value_parser(value_parser!(NonZeroUsize))
                .default_value("2"),
        )
        .arg(
            Arg::new("range")
                .short('r')
                .long("range")
                .value_names(["START", "STOP", "STEP"])
                .num_args(3)
                .value_parser(|s: &str| s.strip_suffix(',').unwrap_or(s).trim().parse::<usize>())
                .help("Zero-based global frame range, inclusive stop and positive step"),
        )
        .arg(
            arg!(-t --threads <N> "Analysis workers (default all available CPUs)")
                .value_parser(value_parser!(NonZeroUsize))
                .allow_negative_numbers(true),
        )
        .arg(
            arg!(-c --cutoff <DISTANCE> "Strict carbon-carbon bond cutoff in Å")
                .value_parser(bond_cutoff)
                .default_value("1.85"),
        )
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
        let inputs = if let Some(paths) = args.remove_many::<PathBuf>("input") {
            paths.collect()
        } else {
            vec![
                args.remove_one("FILE")
                    .unwrap_or_else(|| PathBuf::from("dump.xyz")),
            ]
        };
        let prefix = args.remove_one::<PathBuf>("output");
        Self {
            inputs,
            edge_output: report_path(prefix.as_deref(), EDGE_OUTPUT),
            ring_output: report_path(prefix.as_deref(), RING_OUTPUT),
            aligned_output: args
                .get_flag("align")
                .then(|| report_path(prefix.as_deref(), ALIGNED_OUTPUT)),
            unwrapped_output: args
                .get_flag("unwrap")
                .then(|| UNWRAPPED_OUTPUTS.map(|name| report_path(prefix.as_deref(), name))),
            precision: usize::from(*args.get_one::<u16>("precision").unwrap()),
            min_ring_samples: *args.get_one("min-ring-samples").unwrap(),
            range,
            threads: args
                .remove_one::<NonZeroUsize>("threads")
                .or_else(|| std::thread::available_parallelism().ok())
                .map_or(1, NonZeroUsize::get),
            cutoff: *args.get_one("cutoff").unwrap(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::FrameRange;

    #[test]
    fn range_lookups_match_explicit_selection_even_at_the_index_limit() {
        for base in [0, usize::MAX - 12] {
            for start in base..=base + 12 {
                for stop in start..=base + 12 {
                    for step in (1..=13).chain([usize::MAX]) {
                        let range = FrameRange { start, stop, step };
                        let selected = (start..=stop).step_by(step);
                        assert_eq!(Some(range.last()), selected.clone().last());
                        for first in base..=base + 12 {
                            let expected = selected.clone().find(|&i| i >= first);
                            assert_eq!(range.first(first), expected);
                        }
                    }
                }
            }
        }
    }
}
