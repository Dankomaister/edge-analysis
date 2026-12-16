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
    let packed = case.run(&["-i", "dump.xyz", "next", "--range", "1,5,2"], true);
    assert_eq!(packed, selected);
    let single = case.run(&["-i", "dump.xyz", "next", "-r", "3,3,2"], true);
    assert_eq!(single.lines().collect::<Vec<_>>(), [lines[0], lines[4]]);
}

#[test]
fn range_syntax_and_unaligned_stop() {
    let case = Case::new();
    let expected = case.run(&["-r", "0", "0", "1"], true);
    assert_eq!(expected.lines().count(), 2);
    assert!(
        expected
            .lines()
            .nth(1)
            .unwrap()
            .trim_start()
            .starts_with("100 ")
    );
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
fn global_range_step_survives_parallel_batches_and_unterminated_files() {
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
fn output_redirects_the_entire_table() {
    let case = Case::new();
    let args = ["-i", "dump.xyz", "next"];
    let expected = case.run(&args, true);
    assert!(expected.lines().count() > 1);
    for option in ["-o", "--output"] {
        let stdout = case.run(&[&args[..], &[option, "table"]].concat(), true);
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
    for option in ["-o", "--rings"] {
        for path in ["next", "./next", "alias"] {
            case.run(&["-i", "dump.xyz", "next", option, path], false);
            assert_eq!(fs::read(&input).unwrap(), original);
        }
    }
}

#[test]
fn ring_report_requires_a_separate_destination() {
    let case = Case::new();
    fs::create_dir(case.0.join("sub")).unwrap();
    for path in ["out", "./out", "sub/../out"] {
        case.run(&["-o", "out", "--rings", path], false);
        assert!(!case.0.join("out").exists());
    }

    fs::write(case.0.join("out"), "existing").unwrap();
    fs::hard_link(case.0.join("out"), case.0.join("alias")).unwrap();
    case.run(&["-o", "out", "--rings", "alias"], false);
    for path in ["out", "alias"] {
        assert_eq!(fs::read_to_string(case.0.join(path)).unwrap(), "existing");
    }
}

#[test]
fn ring_report_preserves_the_edge_table_on_stdout_or_in_a_file() {
    let case = Case::new();
    let expected = case.run(&[], true);
    assert_eq!(case.run(&["--rings", "rings"], true), expected);
    let args = [
        "--rings",
        "rings",
        "-o",
        "report",
        "--min-ring-samples",
        "1",
    ];
    let stdout = case.run(&args, true);
    assert!(stdout.is_empty());
    assert_eq!(fs::read_to_string(case.0.join("report")).unwrap(), expected);
    // This trajectory has no qualifying rims. The ring file has only a header.
    let rings = fs::read_to_string(case.0.join("rings")).unwrap();
    assert!(rings.starts_with('#'));
    assert_eq!(rings.lines().count(), 1);
}

#[test]
fn ring_report_counts_only_selected_frames_when_confirming_transitions() {
    let case = Case::new();
    let pentagon = edge_analysis::Frames::new(include_bytes!("fixtures/rims.xyz").as_slice())
        .next_after(1)
        .unwrap()
        .unwrap();
    let rows = pentagon
        .atoms
        .iter()
        .map(|atom| {
            let [x, y, z] = atom.pos;
            format!("{} {x} {y} {z}", atom.species)
        })
        .collect::<Vec<_>>()
        .join("\n");
    let frame = |step| format!("{}\ntimestep={step}\n{rows}\n", pentagon.atoms.len());
    // A box too small for the cutoff makes each gap unresolved.
    let gap = |step| format!("0\ntimestep={step} Lattice=\"1 0 0 0 1 0 0 0 1\"\n");
    let input = [
        gap(0),
        gap(1),
        frame(3),
        frame(9),
        gap(22),
        frame(100),
        gap(110),
        gap(120),
        frame(130),
        frame(140),
        gap(160),
        gap(170),
        gap(180),
        gap(190),
    ]
    .concat();
    fs::write(case.0.join("dump.xyz"), input).unwrap();
    let table = |args: &[&str]| {
        case.run(&[&["--rings", "rings"][..], args].concat(), true);
        fs::read_to_string(case.0.join("rings")).unwrap()
    };
    let filtered = table(&[]);
    let first = filtered.lines().nth(1).unwrap();
    let id = first.split_whitespace().next().unwrap();
    let check = |report: &str, intervals: &[(i32, i32)]| {
        assert_eq!(report.lines().count(), 1 + 15 * intervals.len());
        let mut lines = report.lines().skip(1);
        for (start, end) in intervals {
            assert_eq!(lines.next().unwrap(), format!("{id} 5 {start} {end}"));
        }
    };
    check(&filtered, &[(3, 110), (130, 160)]);
    // Beginning during confirmed closure or ending after only one miss
    // excludes all periods. A singleton at either edge has no such effect.
    check(&table(&["-r", "2,13,1"]), &[]);
    check(&table(&["-r", "0,10,1"]), &[]);
    check(&table(&["-r", "3,13,1"]), &[(130, 160)]);
    check(&table(&["-r", "0,8,1"]), &[(3, 110)]);
    check(
        &table(&["--min-ring-samples", "1"]),
        &[(3, 22), (100, 110), (130, 160)],
    );
    check(
        &table(&["--min-ring-samples", "1", "-r", "0,7,1"]),
        &[(3, 22), (100, 110)],
    );
    check(
        &table(&["--min-ring-samples", "1", "-r", "4,13,1"]),
        &[(100, 110), (130, 160)],
    );
    for range in ["0,9,1", "2,13,1", "2,9,1"] {
        check(&table(&["--min-ring-samples", "1", "-r", range]), &[]);
    }
    // Only the first odd frame establishes absence before timestep 9.
    // On even frames no two successive selections contain the pentagon.
    check(&table(&["-r", "1,13,2"]), &[(9, 170)]);
    check(&table(&["-r", "3,13,2"]), &[]);
    check(&table(&["-r", "0,12,2"]), &[]);
}

#[test]
fn errors_in_later_files_preserve_existing_output() {
    let case = Case::new();
    fs::write(case.0.join("bad"), "2\n\nC 0 0 0\n").unwrap();
    fs::write(case.0.join("report"), "previous report").unwrap();
    fs::write(case.0.join("rings"), "previous rings").unwrap();
    let before = fs::read_dir(&case.0).unwrap().count();
    let args = ["-i", "dump.xyz", "bad", "-o", "report", "--rings", "rings"];
    for options in [&args[..5], &args[..]] {
        case.run(options, false);
        for path in ["report", "rings"] {
            assert_eq!(
                fs::read_to_string(case.0.join(path)).unwrap(),
                format!("previous {path}")
            );
        }
        assert_eq!(fs::read_dir(&case.0).unwrap().count(), before);
    }
}

#[cfg(unix)]
#[test]
fn closed_stdout_does_not_report_success_for_an_unwritten_ring_file() {
    let case = Case::new();
    fs::write(case.0.join("dump.xyz"), "0\n\n".repeat(20_000)).unwrap();
    fs::write(case.0.join("rings"), "previous").unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
        .current_dir(&case.0)
        .args(["--rings", "rings"])
        .stdout(process::Stdio::piped())
        .stderr(process::Stdio::piped())
        .spawn()
        .unwrap();
    drop(child.stdout.take());
    assert!(!child.wait().unwrap().success());
    assert_eq!(
        fs::read_to_string(case.0.join("rings")).unwrap(),
        "previous"
    );
}

#[test]
fn default_cutoff_excludes_a_bond_exactly_at_1_85() {
    let case = Case::new();
    // Only the first bond of this isolated hexagon reaches the cutoff.
    let ring =
        "6\ntimestep=10\nC 0 0 0\nC 1.85 0 0\nC 2.7 1.5 0\nC 1.75 3 0\nC 0 3 0\nC -0.9 1.5 0\n";
    fs::write(case.0.join("ring"), ring).unwrap();
    let default = case.run(&["ring"], true);
    assert_eq!(default, case.run(&["-i", "ring", "--cutoff", "1.85"], true));
    // A single closed hexagon contributes six atoms to tube_size.
    let tube_size = |table: &str| {
        table
            .lines()
            .nth(1)
            .unwrap()
            .split_whitespace()
            .nth(4)
            .unwrap()
            .parse::<usize>()
            .unwrap()
    };
    assert_eq!(tube_size(&default), 0);
    let larger = case.run(&["-c", "1.86", "-i", "ring"], true);
    assert_eq!(tube_size(&larger), 6);
}

#[test]
fn removed_options_are_unknown_and_absent_from_help() {
    let case = Case::new();
    let short = case.run(&["-h"], true);
    let long = case.run(&["--help"], true);
    for help in [&short, &long] {
        assert!(!help.contains("Detailed CSV reports"));
        for flag in [
            "--input",
            "--output",
            "--rings",
            "--min-ring-samples",
            "--range",
            "--threads",
            "--cutoff",
        ] {
            assert!(help.contains(flag), "missing {flag}");
        }
    }
    for args in [
        &["--frame", "0"][..],
        &["--stride", "2"],
        &["--bond-length", "1.42"],
        &["--csv"],
        &["--summary"],
        &["--defects"],
        &["--atoms"],
        &["--klein"],
        &["--motifs"],
        &["--check-outer"],
        &["--sequence", "00101"],
        &["--four-outer-xyz"],
    ] {
        let flag = args[0];
        assert!(!short.contains(flag) && !long.contains(flag));
        let out = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
            .current_dir(&case.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2), "{flag}");
        assert!(out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(&format!("unexpected argument '{flag}'"))
        );
    }
}

#[test]
fn reject_missing_conflicting_and_invalid_arguments() {
    let case = Case::new();
    for args in [
        &["-i"][..],
        &["-o"],
        &["-o", "one", "--output", "two"],
        &["--rings"],
        &["--rings", "one", "--rings", "two"],
        &["--min-ring-samples", "3"],
        &["--rings", "one", "--min-ring-samples", "0"],
        &["--rings", "one", "--min-ring-samples", "-1"],
        &["--rings", "one", "--min-ring-samples", "1.5"],
        &["-r", "1", "3"],
        &["--range", "0,3,1,2"],
        &["-r", "0", "3", "0"],
        &["--range", "0,3,-1"],
        &["-r", "2,1,1"],
        &["-r", "3,3,1"],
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
        let selected = run(&["-r", "0", "3", "2"]);
        let selected_rows = selected.lines().skip(1).collect::<Vec<_>>();
        assert_eq!(selected_rows.len(), 2);
        assert_eq!(
            selected_rows,
            [full.lines().nth(1).unwrap(), full.lines().nth(3).unwrap()]
        );
        let single = run(&["-r", "3,3,1"]);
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
        assert_eq!(run(&["-r", "3,3,1"]).lines().nth(1), full.lines().nth(4));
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
    let single = case.run(&["-i", "xyz", "next", "-r", "2,2,1"], true);
    assert_eq!(single.lines().nth(1), table.lines().nth(3));
}

#[test]
fn consecutive_restart_copies_do_not_consume_range_indices() {
    let case = Case::new();
    let at = |step| format!("1\ntimestep={step}\nC 1 1 1\n");
    fs::write(case.0.join("first"), at(120)).unwrap();
    // Two copies at zero duplicate the last frame of the first file.
    fs::write(case.0.join("second"), at(0) + &at(0) + &at(5)).unwrap();
    let selected = case.run(&["-i", "first", "second", "--range", "1,1,1"], true);
    let times: Vec<_> = selected
        .lines()
        .skip(1)
        .map(|s| s.split_whitespace().next().unwrap())
        .collect();
    assert_eq!(times, ["125"]);
}
