//! CLI options on small trajectories with known raw and continuous times.
use std::{
    fs,
    path::PathBuf,
    process::{self, Command},
};

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        let dir = std::env::temp_dir().join(format!(
            "edge-cli-{}-{:?}",
            process::id(),
            std::thread::current().id()
        ));
        fs::create_dir(&dir).unwrap();
        let case = Self(dir);
        let xyz = "1\ntimestep=100\nC 0 0 0\n1\ntimestep=105\nC 0 0 0\n1\ntimestep=117\nC 0 0 0";
        fs::write(case.0.join("dump.xyz"), xyz).unwrap();
        let mut dump = String::new();
        for time in [0, 3, 3, 7, 11] {
            dump.push_str(&format!(
                "ITEM: TIMESTEP\n{time}\nITEM: NUMBER OF ATOMS\n1\n\
                 ITEM: BOX BOUNDS ff ff ff\n0 10\n0 10\n0 10\nITEM: ATOMS element x y z\nC 1 1 1\n"
            ));
        }
        fs::write(case.0.join("next"), dump).unwrap();
        case
    }

    fn run(&self, args: &[&str], success: bool) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        let error = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.success(), success, "{args:?} {error}");
        assert!(success || !error.is_empty(), "{args:?}");
        String::from_utf8(out.stdout).unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn mixed_inputs_share_one_timeline_and_global_range() {
    let case = Case::new();
    let all = case.run(&["--input", "dump.xyz", "next", "--threads", "1"], true);
    let lines: Vec<_> = all.lines().collect();
    let times: Vec<_> = lines[1..]
        .iter()
        .map(|s| s.split_whitespace().next().unwrap())
        .collect();
    assert_eq!(times, ["100", "105", "117", "129", "132", "136", "140"]);

    // The second file starts with a different geometry, so step 0
    // survives. Its identical copies at step 3 occupy only one index.
    let selected = case.run(
        &[
            "-i", "dump.xyz", "-i", "next", "-r", "1", "5", "2", "-t", "4",
        ],
        true,
    );
    assert_eq!(
        selected.lines().collect::<Vec<_>>(),
        [lines[0], lines[2], lines[4], lines[6]]
    );
    let csv = case.run(
        &["--csv", "-i", "dump.xyz", "next", "--range", "1,5,2"],
        true,
    );
    let rows: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|s| s.split_once(",no_rim,").unwrap().0)
        .collect();
    assert_eq!(rows, ["1,105", "3,0", "5,7"]);
    let single = case.run(&["-i", "dump.xyz", "next", "-r", "3,3,2"], true);
    assert_eq!(single.lines().collect::<Vec<_>>(), [lines[0], lines[4]]);
}

#[test]
fn range_syntax_and_unaligned_stop() {
    let case = Case::new();
    let expected = case.run(&["--frame", "0"], true);
    for args in [
        &["-r", "0,1,2", "dump.xyz"][..],
        &["--range", "0, 1, 2"],
        &["-r", "0,", "1,", "2"],
        &["-r", "0", "1", "2"],
    ] {
        assert_eq!(case.run(args, true), expected);
    }
}

#[test]
fn global_stride_survives_parallel_batches_and_unterminated_files() {
    let case = Case::new();
    // Both files span multiple 1 MiB blocks. Part one ends without
    // a newline. Part two restarts at zero with the same geometry.
    let padding = " ".repeat(20_000);
    for (name, count) in [("first", 118), ("second", 131)] {
        let mut data = String::new();
        for i in 0..count {
            data.push_str(&format!("1\ntimestep={}\nC 1 1 1{padding}\n", i * 5));
        }
        if name == "first" {
            data.pop();
        } else {
            data.push_str("bad frame after stop\n\n");
        }
        fs::write(case.0.join(name), data).unwrap();
    }
    // 247 is the last retained index of the second file. Also start one range
    // inside that file, so the first contributes only skipped frames.
    for start in [3, 122] {
        let start_text = start.to_string();
        let args = ["-i", "first", "second", "-r", &start_text, "247", "7", "-t"];
        let run = |t| case.run(&[&args[..], &[t]].concat(), true);
        let table = run("4");
        assert_eq!(table, run("1"));
        let times: Vec<_> = table
            .lines()
            .skip(1)
            .map(|s| {
                s.split_whitespace()
                    .next()
                    .unwrap()
                    .parse::<usize>()
                    .unwrap()
            })
            .collect();
        assert_eq!(
            times,
            (start..=247).step_by(7).map(|i| i * 5).collect::<Vec<_>>()
        );
    }
}

#[test]
fn stop_before_a_malformed_frame() {
    let case = Case::new();
    let path = case.0.join("next");
    let data = fs::read_to_string(&path).unwrap();
    fs::write(path, format!("{data}ITEM: TIMESTEP\ninvalid\n")).unwrap();
    case.run(&["-i", "dump.xyz", "next"], false);
    for threads in ["1", "4"] {
        let table = case.run(
            &["-i", "dump.xyz", "next", "-r", "5,6,1", "-t", threads],
            true,
        );
        assert_eq!(table.lines().count(), 3);
    }
}

#[test]
fn output_redirects_the_entire_table_including_sequence_mode() {
    let case = Case::new();
    for (args, option) in [
        (&["-i", "dump.xyz", "next", "--csv"][..], "-o"),
        (&["--sequence", "00101", "--motifs"], "--output"),
    ] {
        let expected = case.run(args, true);
        assert!(expected.lines().count() > 1);
        let stdout = case.run(&[args, &[option, "table"]].concat(), true);
        assert!(stdout.is_empty());
        assert_eq!(fs::read_to_string(case.0.join("table")).unwrap(), expected);
    }
}

#[test]
fn output_aliases_never_truncate_an_input() {
    let case = Case::new();
    let input = case.0.join("next");
    let original = fs::read(&input).unwrap();
    fs::hard_link(&input, case.0.join("alias")).unwrap();
    for path in ["next", "./next", "alias"] {
        case.run(&["-i", "dump.xyz", "next", "-o", path], false);
        assert_eq!(fs::read(&input).unwrap(), original);
    }
}

#[test]
fn errors_in_later_files_preserve_existing_output() {
    let case = Case::new();
    fs::write(case.0.join("bad"), "2\n\nC 0 0 0\n").unwrap();
    fs::write(case.0.join("report"), "previous report").unwrap();
    case.run(&["-i", "dump.xyz", "bad", "-o", "report"], false);
    assert_eq!(
        fs::read_to_string(case.0.join("report")).unwrap(),
        "previous report"
    );
}

#[test]
fn default_cutoff_excludes_a_bond_exactly_at_1_85() {
    let case = Case::new();
    // Only the first bond of this isolated hexagon reaches the cutoff.
    let ring =
        "6\ntimestep=10\nC 0 0 0\nC 1.85 0 0\nC 2.7 1.5 0\nC 1.75 3 0\nC 0 3 0\nC -0.9 1.5 0\n";
    fs::write(case.0.join("ring"), ring).unwrap();
    let default = case.run(&["ring", "--csv"], true);
    assert_eq!(
        default,
        case.run(&["-i", "ring", "--csv", "--cutoff", "1.85"], true)
    );
    assert!(default.contains("0,10,no_rim,0,"));
    let larger = case.run(&["-c", "1.86", "--csv", "-i", "ring"], true);
    assert!(larger.contains("0,10,no_rim,1,"));
}

#[test]
fn reject_missing_conflicting_and_invalid_arguments() {
    let case = Case::new();
    for args in [
        &["-i"][..],
        &["-o"],
        &["-o", "one", "--output", "two"],
        &["-r", "1", "3"],
        &["--range", "0,3,1,2"],
        &["-r", "0", "3", "0"],
        &["--range", "0,3,-1"],
        &["-r", "2,1,1"],
        &["-r", "1,3,1", "--frame", "2"],
        &["-r", "1,3,1", "--stride", "2"],
        &["--sequence", "00101", "-i", "dump.xyz"],
        &["--sequence", "00101", "-r", "0,1,1"],
        &["--sequence", "00101", "--four-outer-xyz"],
        &["--csv", "--four-outer-xyz"],
        &["--motifs", "--four-outer-xyz"],
        &["--motifs", "--atoms"],
        &["--summary", "--motifs"],
        &["--summary", "--defects"],
        &["--summary", "--atoms"],
        &["--motifs", "--defects"],
        &["--atoms", "--defects"],
        &["--klein", "--atoms"],
        &["--sequence", "00101", "--klein"],
        &["--check-outer", "--sequence", "00101"],
        &["--summary", "--check-outer"],
        &["--check-outer", "--atoms"],
        &["--motifs", "--check-outer"],
        &["--check-outer", "--defects"],
        &["--frame", "-1"],
        &["--bond-length", "NaN"],
        &["--unknown"],
        &["-t", "0"],
        &["-t", "1.5"],
        &["-c", "0"],
        &["--cutoff", "-1"],
        &["-c", "NaN"],
        &["--cutoff", "inf"],
    ] {
        case.run(args, false);
    }
}

#[test]
fn restart_across_block_boundary_precedes_selection() {
    let case = Case::new();
    // Exactly fill the first 1 MiB block. The repeated copies are at the
    // beginning and unterminated end of the next batch.
    let mut first =
        "2\ntimestep=10\nFe 1 2 3\nC 4 5 6\n2\ntimestep=20\nFe 1 2 4\nC 4 5 6".to_owned();
    first.push_str(&" ".repeat(1024 * 1024 - first.len() - 1));
    first.push('\n');
    let after = "2\ntimestep=0\nC 4 5 6\nFe 1 2 4\n2\ntimestep=7\nC 4 5 6\nFe 1 2 5\n2\ntimestep=0\nFe 1 2 5\nC 4 5 6";
    fs::write(case.0.join("blocks"), first + after).unwrap();
    fs::write(case.0.join("tail"), "2\ntimestep=8\nFe 1 2 5\nC 4 5 6\n").unwrap();
    for t in ["1", "4"] {
        let run =
            |args: &[&str]| case.run(&[&["-i", "blocks", "tail", "-t", t], args].concat(), true);
        let full = run(&[]);
        let times: Vec<_> = full
            .lines()
            .skip(1)
            .map(|s| s.split_whitespace().next().unwrap())
            .collect();
        assert_eq!(times, ["10", "20", "27", "35"]);
        let selected = run(&["--csv", "-r", "0", "3", "2"]);
        let selected_rows = selected.lines().skip(1).collect::<Vec<_>>();
        assert_eq!(selected_rows.len(), 2);
        assert!(selected_rows[1].starts_with("2,7,no_rim,"));
        let single = run(&["--frame", "3"]);
        assert_eq!(single.lines().nth(1), full.lines().nth(4));
    }
}

#[test]
fn untimed_file_join_survives_leading_blanks_and_an_oversized_first_frame() {
    let case = Case::new();
    // The block scanner consumes the blank lines, then falls back to
    // streaming when the first snapshot spans more than two blocks.
    let large = format!("1\n{}\nC 0 0 0\n", "x".repeat(2_100_000));
    fs::write(
        case.0.join("untimed"),
        format!("\n\n{large}1\ntimestep=150\nC 0 0 0\n"),
    )
    .unwrap();
    for threads in ["1", "4"] {
        let run = |args: &[&str]| {
            case.run(
                &[&["-i", "dump.xyz", "untimed", "-t", threads], args].concat(),
                true,
            )
        };
        let full = run(&[]);
        let times: Vec<_> = full
            .lines()
            .skip(1)
            .map(|s| s.split_whitespace().next().unwrap())
            .collect();
        assert_eq!(times, ["100", "105", "117", "150"]);
        assert!(run(&["--frame", "3", "--csv"]).contains("\n3,150,no_rim,"));
    }

    // The same untimed geometry within one file must remain a separate frame.
    fs::write(case.0.join("one"), format!("1\n\nC 0 0 0\n\n{large}")).unwrap();
    let serial = case.run(&["one", "-t", "1"], true);
    assert_eq!(serial.lines().count(), 3);
    assert_eq!(case.run(&["one", "-t", "4"], true), serial);
}

#[test]
fn restart_across_formats_keeps_first_copy_and_new_sampling_interval() {
    let case = Case::new();
    fs::write(
        case.0.join("xyz"),
        "1\ntimestep=200\nC 0 0 0\n1\ntimestep=220\nC 1 1 1\n",
    )
    .unwrap();
    // The LAMMPS fixture starts at 0 with C 1 1 1. It also repeats step 3.
    let table = case.run(&["-i", "xyz", "next"], true);
    let times: Vec<_> = table
        .lines()
        .skip(1)
        .map(|s| s.split_whitespace().next().unwrap())
        .collect();
    assert_eq!(times, ["200", "220", "223", "227", "231"]);
    let csv = case.run(&["-i", "xyz", "next", "--csv", "--frame", "2"], true);
    assert!(csv.lines().nth(1).unwrap().starts_with("2,3,no_rim,"));
}
