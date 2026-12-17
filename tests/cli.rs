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

    fn command(&self, args: &[&str]) -> process::Output {
        Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }

    fn run(&self, args: &[&str], success: bool) {
        let out = self.command(args);
        let error = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.success(), success, "{args:?} {error}");
        assert!(success || !error.is_empty(), "{args:?}");
        if out.status.code() == Some(2) {
            assert!(out.stdout.is_empty(), "{args:?}");
        }
    }

    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap()
    }

    fn edges(&self, args: &[&str]) -> String {
        self.run(args, true);
        assert!(self.0.join("edge_rings.txt").is_file());
        self.read("edge_info.txt")
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn redirected_stdout_contains_the_plain_banner_hardware_and_analysis() {
    let case = Case::new();
    let output = case.command(&[]);
    assert!(output.status.success());
    let banner = String::from_utf8(output.stdout).unwrap();
    assert!(!banner.contains('\x1b'));
    let (heading, body) = banner.split_once("\n\n").unwrap();
    let (edge, hardware) = body.split_once("Hardware ").unwrap();
    let version = env!("CARGO_PKG_VERSION");
    let metadata = format!("Daniel Hedman | LTU | 2026 | v{version}");
    let width = edge.lines().map(str::len).max().unwrap();
    let title = format!("{:^width$}", "E D G E   A N A L Y S I S");
    let author = format!("{metadata:^width$}");
    assert_eq!(
        heading,
        format!("\n{}\n{}", title.trim_end(), author.trim_end())
    );
    assert_eq!(edge.lines().count(), 18);
    assert!(edge.starts_with("                      *-*\n"));
    assert!(edge.ends_with("o-o\n\n"));
    assert!(!edge.contains(['=', '<', '>']));

    let (rule, rows) = hardware.split_once("\n\n").unwrap();
    assert_eq!(rule, "─".repeat(width - "Hardware ".len()));
    let (details, rest) = rows.split_once("\n\n").unwrap();
    let (threads, analysis) = rest.split_once("\n\nAnalysis ").unwrap();
    let mut lines = details.lines();
    for label in [
        "CPU",
        "Architecture",
        "Physical cores",
        "Logical cores",
        "Memory",
    ] {
        let line = lines.next().unwrap();
        let value = line.strip_prefix(&format!("  {label:<20}")).unwrap();
        assert!(!value.is_empty());
    }
    assert!(lines.next().is_none());
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    assert_eq!(
        threads,
        format!("  Analysis threads    1 / {available} (automatic)")
    );
    let (analysis, progress) = analysis.split_once("Progress ").unwrap();
    let (rule, rows) = analysis.split_once("\n\n").unwrap();
    assert_eq!(rule, "─".repeat(width - "Analysis ".len()));
    assert_eq!(
        rows,
        "  Input file          dump.xyz
  Input format        XYZ
  Frame range         All frames
  Frame stride        1
  Bond cutoff         1.85 Å
  Min. ring samples   2

  Edge analysis       Enabled
  Ring tracking       Enabled
  Tube alignment      Disabled
  Tube unwrapping     Disabled

"
    );
    let (progress, results) = progress.split_once("Results ").unwrap();
    let (rule, summary) = progress.split_once("\n\n").unwrap();
    assert_eq!(rule, "─".repeat(width - "Progress ".len()));
    assert!(
        summary.starts_with("  File                1 / 1  dump.xyz\n  Frames analysed     3\n")
    );
    assert!(summary.contains("  Processing speed    "));
    assert!(summary.contains(" frames/s\n  Elapsed time        "));
    assert!(summary.ends_with(&format!(
        "  Remaining time      00:00:00\n\n  {}   100.0%\n\n",
        "█".repeat(60)
    )));
    assert_eq!(banner.matches("Progress ").count(), 1);
    let (results, output) = results.split_once("Output ").unwrap();
    assert!(results.contains("  Unresolved frames   3\n"));
    assert!(results.contains("  Rims detected       0\n"));
    assert!(!results.contains("NaN"));
    assert!(!results.contains("Fraction"));
    assert!(
        output.contains(
            "  Edge report         edge_info.txt\n  Ring report         edge_rings.txt\n\n"
        )
    );
    assert!(!output.contains("xyz"));
    let (_, runtime) = output
        .split_once("Analysis completed successfully.\n\n  Total runtime       ")
        .unwrap();
    let time = runtime.trim().split([':', '.']).collect::<Vec<_>>();
    assert_eq!(
        time.iter().map(|n| n.len()).collect::<Vec<_>>(),
        [2, 2, 2, 3]
    );
    assert!(time.iter().all(|n| n.parse::<u64>().is_ok()));
}

#[test]
fn progress_counts_selected_frames_and_stops_at_the_last_file_read() {
    let case = Case::new();
    for (range, file, count) in [
        ("0,2,1", "1 / 2  dump.xyz", 3),
        ("1,6,2", "2 / 2  next", 3),
        ("0,10000,1", "2 / 2  next", 7),
    ] {
        let output = case.command(&["-i", "dump.xyz", "next", "-r", range]);
        assert!(output.status.success());
        let text = String::from_utf8(output.stdout).unwrap();
        assert!(
            text.contains(&format!(
                "  File                {file}\n  Frames analysed     {count} / {count}\n"
            )),
            "{text}"
        );
    }

    let failed = case.command(&["-i", "dump.xyz", "missing"]);
    assert!(!failed.status.success());
    let stdout = String::from_utf8(failed.stdout).unwrap();
    for text in ["100.0%", "Results ", "Output ", "completed successfully"] {
        assert!(!stdout.contains(text));
    }
}

#[test]
fn analysis_summary_uses_input_headers_and_selected_options() {
    let case = Case::new();
    let dump = format!("\n  \n{}", case.read("next"));
    fs::write(case.0.join("part.xyz"), dump).unwrap();
    let summary = |args: &[&str]| {
        let output = case.command(args);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    };
    let selected = summary(&[
        "-i",
        "next",
        "part.xyz",
        "-r",
        "1,8,2",
        "-c",
        "1.9",
        "--min-ring-samples",
        "3",
        "--align",
        "--unwrap",
        "-p",
        "8",
    ]);
    assert!(selected.contains(
        "  Input files         2
                      1. next
                      2. part.xyz
  Input format        LAMMPS dump
  Frame range         1 – 8
  Frame stride        2
  Bond cutoff         1.9 Å
  Min. ring samples   3

  Edge analysis       Enabled
  Ring tracking       Enabled
  Tube alignment      Enabled
  Tube unwrapping     Enabled
  XYZ precision       8 decimal places

"
    ));
    let mixed = summary(&["-i", "dump.xyz", "next", "--unwrap", "-p", "1"]);
    assert!(mixed.contains("  Input format        Mixed (XYZ and LAMMPS dump)\n"));
    assert!(mixed.contains("  Tube alignment      Enabled (for unwrapping)\n"));
    assert!(mixed.contains("  XYZ precision       1 decimal place\n"));
    let aligned = summary(&["--align"]);
    assert!(aligned.contains("  Tube unwrapping     Disabled\n"));
    assert!(aligned.contains("  XYZ precision       5 decimal places\n"));
}

#[test]
fn worker_counts_follow_input_sizes_and_the_requested_limit() {
    let case = Case::new();
    let mut data = "1\ntimestep=10\nC 0 0 0\n".to_string();
    data.push_str(&" ".repeat(1 << 20));
    fs::write(case.0.join("large"), data).unwrap();
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    for (args, workers, mode) in [
        (&["large", "-t", "2"][..], "2", "user specified"),
        (&["large", "-t", "1"], "1", "user specified"),
        (&["large", "-t", "4"], "2", "user specified, 4 requested"),
        (
            &["-i", "dump.xyz", "large", "-t", "2"],
            "1–2",
            "user specified",
        ),
    ] {
        let output = case.command(args);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let banner = String::from_utf8(output.stdout).unwrap();
        assert!(
            banner.contains(&format!(
                "  Analysis threads    {workers} / {available} ({mode})\n\n"
            )),
            "{banner}"
        );
    }
}

#[test]
fn mixed_inputs_share_one_timeline_and_global_range() {
    let case = Case::new();
    let all = case.edges(&["--input", "dump.xyz", "next", "--threads", "1"]);
    let lines: Vec<_> = all.lines().collect();
    let times: Vec<_> = lines[1..]
        .iter()
        .map(|s| s.split_whitespace().next().unwrap())
        .collect();
    assert_eq!(times, ["100", "105", "117", "129", "132", "136", "140"]);

    // The second file starts with a different geometry, so step 0
    // survives. Its identical copies at step 3 occupy only one index.
    let selected = case.edges(&[
        "-i", "dump.xyz", "-i", "next", "-r", "1", "5", "2", "-t", "4",
    ]);
    assert_eq!(
        selected.lines().collect::<Vec<_>>(),
        [lines[0], lines[2], lines[4], lines[6]]
    );
    let packed = case.edges(&["-i", "dump.xyz", "next", "--range", "1,5,2"]);
    assert_eq!(packed, selected);
    let single = case.edges(&["-i", "dump.xyz", "next", "-r", "3,3,2"]);
    assert_eq!(single.lines().collect::<Vec<_>>(), [lines[0], lines[4]]);
}

#[test]
fn range_syntax_and_unaligned_stop() {
    let case = Case::new();
    let expected = case.edges(&["-r", "0", "0", "1"]);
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
        assert_eq!(case.edges(args), expected);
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
        let run = |t| case.edges(&[&args[..], &[t]].concat());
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
fn bounded_selection_can_be_repeated_without_opening_later_files() {
    let case = Case::new();
    let args = [
        "-i", "dump.xyz", "missing", "-r", "0,2,1", "--align", "--unwrap",
    ];
    let expected = case.edges(&args);
    assert_eq!(case.edges(&args), expected);
    case.run(&["-i", "dump.xyz", "missing", "-r", "0,3,1"], false);
    assert_eq!(case.read("edge_info.txt"), expected);
}

#[test]
fn stop_before_a_malformed_frame() {
    let case = Case::new();
    let path = case.0.join("next");
    let data = fs::read_to_string(&path).unwrap();
    fs::write(path, format!("{data}ITEM: TIMESTEP\ninvalid\n")).unwrap();
    case.run(&["-i", "dump.xyz", "next"], false);
    assert!(!case.0.join("edge_info.txt").exists());
    assert!(!case.0.join("edge_rings.txt").exists());
    for threads in ["1", "4"] {
        let table = case.edges(&["-i", "dump.xyz", "next", "-r", "5,6,1", "-t", threads]);
        assert_eq!(table.lines().count(), 3);
    }
}

#[test]
fn results_count_valid_configurations_and_separate_defects_from_dangling_hexagons() {
    let case = Case::new();
    fs::write(case.0.join("dump.xyz"), include_bytes!("fixtures/rims.xyz")).unwrap();
    let output = case.command(&[]);
    assert!(output.status.success());
    assert!(output.stderr.is_empty());
    let text = String::from_utf8(output.stdout).unwrap();
    let (_, results) = text.split_once("Results ").unwrap();
    assert!(results.contains("  Valid rims          6  (75.00%)"));
    assert!(results.contains("  Invalid rims        2  (25.00%)"));
    assert!(results.contains("    Interface defects 1  (12.50%)"));
    assert!(results.contains("    Dangling hexagons 1  (12.50%)"));
    assert!(results.contains("  Chiralities         3\n  Edge configurations 4"));
    let rows = results.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(rows.contains("Chirality Fraction Valid rims Configurations"));
    assert!(rows.contains("(7,0) 50.00% 3 2 (6,5) 33.33% 2 1 (5,5) 16.67% 1 1"));
    assert!(rows.contains("Size Frames Rings Open Closed Lifetime"));
    assert!(rows.contains("5 1 0 — — — Rings retained 0 Closed periods 0"));
}

#[test]
fn output_lists_saved_files_with_the_requested_prefix() {
    let case = Case::new();
    fs::create_dir(case.0.join("sub")).unwrap();
    let output = case.command(&["--align", "--unwrap", "-o", "sub/run"]);
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).unwrap();
    let (_, files) = text.split_once("Output ").unwrap();
    for name in [
        "edge_info.txt",
        "edge_rings.txt",
        "aligned.xyz",
        "unwrapped.xyz",
        "unwrapped-bonds.dump",
    ] {
        let path = format!("sub/run-{name}");
        assert!(files.contains(&path));
        assert!(case.0.join(path).is_file());
    }
}

#[test]
fn output_prefix_names_both_reports_and_leaves_defaults_untouched() {
    let case = Case::new();
    fs::write(case.0.join("dump.xyz"), include_bytes!("fixtures/rims.xyz")).unwrap();
    let args = ["--min-ring-samples", "1"];
    let edges = case.edges(&args);
    let rings = case.read("edge_rings.txt");
    assert!(edges.lines().count() > 1 && rings.lines().count() > 1);
    fs::create_dir(case.0.join("sub")).unwrap();
    fs::write(case.0.join("edge_info.txt"), "previous edges").unwrap();
    fs::write(case.0.join("edge_rings.txt"), "previous rings").unwrap();
    for (option, prefix) in [
        ("-o", "sample"),
        ("--output", "sub/sample"),
        ("-o", "sub/run.01.txt"),
        ("--output", "run-"),
    ] {
        case.run(&[&args[..], &[option, prefix]].concat(), true);
        assert_eq!(case.read(&format!("{prefix}-edge_info.txt")), edges);
        assert_eq!(case.read(&format!("{prefix}-edge_rings.txt")), rings);
        assert!(!case.0.join(prefix).exists());
        assert_eq!(case.read("edge_info.txt"), "previous edges");
        assert_eq!(case.read("edge_rings.txt"), "previous rings");
    }
}

#[test]
fn unwrap_names_both_outputs_and_respects_the_prefix() {
    let case = Case::new();
    fs::write(case.0.join("dump.xyz"), include_bytes!("fixtures/rims.xyz")).unwrap();
    fs::create_dir(case.0.join("sub")).unwrap();
    let files = ["unwrapped.xyz", "unwrapped-bonds.dump"];
    case.run(&["--align"], true);
    case.run(&["--unwrap", "-o", "sub/run"], true);
    for path in files {
        assert!(!case.0.join(path).exists());
        assert!(!case.read(&format!("sub/run-{path}")).is_empty());
    }
    case.run(&["--align", "--unwrap"], true);
    for path in files {
        assert_eq!(case.read(path), case.read(&format!("sub/run-{path}")));
    }
}

// Exercise the same safeguards with and without a filename prefix.
const OUTPUTS: [(&[&str], &str, &str); 2] = [
    (&[], "edge_info.txt", "edge_rings.txt"),
    (
        &["-o", "./sample"],
        "sample-edge_info.txt",
        "sample-edge_rings.txt",
    ),
];

#[test]
fn output_aliases_never_truncate_an_input() {
    let case = Case::new();
    let input = case.0.join("next");
    let original = fs::read(&input).unwrap();
    for (args, edges, rings) in OUTPUTS {
        for name in [edges, rings] {
            let path = case.0.join(name);
            fs::hard_link(&input, &path).unwrap();
            case.run(&[args, &[name]].concat(), false);
            case.run(&[args, &["-i", "dump.xyz", "next"]].concat(), false);
            assert_eq!(fs::read(&path).unwrap(), original);
            fs::remove_file(path).unwrap();
        }
    }
}

#[test]
fn ring_report_requires_a_separate_destination() {
    for (args, edges, rings) in OUTPUTS {
        let case = Case::new();
        fs::write(case.0.join(rings), "existing").unwrap();
        fs::hard_link(case.0.join(rings), case.0.join(edges)).unwrap();
        case.run(args, false);
        assert_eq!(case.read(edges), "existing");
        assert_eq!(case.read(rings), "existing");
    }
}

#[test]
fn trajectories_cannot_alias_input_or_reports() {
    for (flag, filename) in [
        ("--align", "run-aligned.xyz"),
        ("--unwrap", "run-unwrapped.xyz"),
        ("--unwrap", "run-unwrapped-bonds.dump"),
    ] {
        let case = Case::new();
        let trajectory = case.0.join(filename);
        for name in ["dump.xyz", "run-edge_info.txt", "run-edge_rings.txt"] {
            let path = case.0.join(name);
            if name != "dump.xyz" {
                fs::write(&path, "previous").unwrap();
            }
            let original = case.read(name);
            fs::hard_link(&path, &trajectory).unwrap();
            case.run(&[flag, "-o", "run"], false);
            assert_eq!(case.read(name), original);
            assert_eq!(case.read(filename), original);
            fs::remove_file(&trajectory).unwrap();
        }
    }
}

#[test]
fn trajectories_require_separate_destinations() {
    for (a, b) in [
        ("aligned.xyz", "unwrapped.xyz"),
        ("aligned.xyz", "unwrapped-bonds.dump"),
        ("unwrapped.xyz", "unwrapped-bonds.dump"),
    ] {
        let case = Case::new();
        fs::write(case.0.join(a), "existing").unwrap();
        fs::hard_link(case.0.join(a), case.0.join(b)).unwrap();
        case.run(&["--align", "--unwrap"], false);
        assert_eq!(case.read(a), "existing");
        assert_eq!(case.read(b), "existing");
        assert!(!case.0.join("edge_info.txt").exists());
        assert!(!case.0.join("edge_rings.txt").exists());
    }
}

#[test]
fn blocked_unwrapped_trajectory_preserves_the_other_outputs() {
    for (blocked, other) in [
        ("unwrapped.xyz", "unwrapped-bonds.dump"),
        ("unwrapped-bonds.dump", "unwrapped.xyz"),
    ] {
        let case = Case::new();
        fs::create_dir(case.0.join(blocked)).unwrap();
        let paths = ["edge_info.txt", "edge_rings.txt", "aligned.xyz", other];
        for path in paths {
            fs::write(case.0.join(path), format!("previous {path}")).unwrap();
        }
        let before = fs::read_dir(&case.0).unwrap().count();
        case.run(&["--align", "--unwrap"], false);
        for path in paths {
            assert_eq!(case.read(path), format!("previous {path}"));
        }
        assert_eq!(fs::read_dir(&case.0).unwrap().count(), before);
        case.run(&["--align"], true);
    }
}

#[test]
fn default_run_writes_both_reports_even_when_no_rings_qualify() {
    let case = Case::new();
    let edges = case.edges(&[]);
    assert_eq!(edges.lines().count(), 4);
    assert_eq!(
        case.read("edge_rings.txt"),
        "# id size start_timestep end_timestep\n"
    );
    let sub = case.0.join("sub");
    fs::create_dir(&sub).unwrap();
    fs::rename(case.0.join("dump.xyz"), sub.join("dump.xyz")).unwrap();
    assert_eq!(
        case.edges(&["sub/dump.xyz", "--min-ring-samples", "1"]),
        edges
    );
    assert_eq!(fs::read_dir(sub).unwrap().count(), 1);
}

#[test]
fn ring_report_counts_only_selected_frames_when_confirming_transitions() {
    let case = Case::new();
    let pentagon = edge_analysis::Frames::new(include_bytes!("fixtures/rims.xyz").as_slice())
        .next_after(1)
        .unwrap()
        .unwrap();
    let atom_records = pentagon
        .atoms
        .iter()
        .map(|atom| {
            let [x, y, z] = atom.pos;
            format!("{} {x} {y} {z}", atom.species)
        })
        .collect::<Vec<_>>()
        .join("\n");
    let frame = |step| {
        format!(
            "{}\ntimestep={step}\n{atom_records}\n",
            pentagon.atoms.len()
        )
    };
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
        case.run(args, true);
        case.read("edge_rings.txt")
    };
    let filtered = table(&[]);
    let stdout = String::from_utf8(case.command(&[]).stdout).unwrap();
    let rows = stdout.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(rows.contains("5 5 1 20 137 157 Rings retained 15 Closed periods 30"));
    let first = filtered.lines().nth(1).unwrap();
    let id = first.split_whitespace().next().unwrap();
    let check = |report: &str, intervals: &[(i32, i32)]| {
        assert_eq!(report.lines().count(), 1 + 15 * intervals.len());
        let mut lines = report.lines().skip(1);
        for (start, end) in intervals {
            assert_eq!(
                lines.next().unwrap(),
                format!("{id:>4}    5 {start:>14} {end:>12}")
            );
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
    // Only the first odd frame establishes absence before report step 9.
    // On even frames no two successive selections contain the pentagon.
    check(&table(&["-r", "1,13,2"]), &[(9, 170)]);
    check(&table(&["-r", "3,13,2"]), &[]);
    check(&table(&["-r", "0,12,2"]), &[]);
}

#[test]
fn errors_in_later_files_preserve_existing_output() {
    for (args, edges, rings) in OUTPUTS {
        let case = Case::new();
        fs::write(case.0.join("bad"), "2\n\nC 0 0 0\n").unwrap();
        let aligned = edges.replace("edge_info.txt", "aligned.xyz");
        let unwrapped = edges.replace("edge_info.txt", "unwrapped.xyz");
        let bonds = edges.replace("edge_info.txt", "unwrapped-bonds.dump");
        let paths = [edges, rings, &aligned, &unwrapped, &bonds];
        for path in paths {
            fs::write(case.0.join(path), format!("previous {path}")).unwrap();
        }
        let before = fs::read_dir(&case.0).unwrap().count();
        for extra in [
            &[][..],
            &["--align"],
            &["--unwrap"],
            &["--align", "--unwrap"],
        ] {
            case.run(&[args, extra, &["-i", "dump.xyz", "bad"]].concat(), false);
            for path in paths {
                assert_eq!(case.read(path), format!("previous {path}"));
            }
            assert_eq!(fs::read_dir(&case.0).unwrap().count(), before);
        }
    }
}

#[test]
fn blocked_destination_preserves_the_other_report_and_cleans_up() {
    for (args, edges, rings) in OUTPUTS {
        for (blocked, other) in [(edges, rings), (rings, edges)] {
            let case = Case::new();
            fs::create_dir(case.0.join(blocked)).unwrap();
            fs::write(case.0.join(other), "previous").unwrap();
            let before = fs::read_dir(&case.0).unwrap().count();
            case.run(args, false);
            assert_eq!(case.read(other), "previous");
            assert_eq!(fs::read_dir(&case.0).unwrap().count(), before);
        }
    }
}

#[test]
fn default_cutoff_excludes_a_bond_exactly_at_1_85() {
    let case = Case::new();
    // Only the first bond of the hexagon reaches the cutoff. Two extra
    // carbons form a chain perpendicular to the plane of the ring.
    let ring = "8\ntimestep=10\nC 0 0 0\nC 1.85 0 0\nC 2.7 1.5 0\nC 1.75 3 0\n\
                C 0 3 0\nC -0.9 1.5 0\nC 0 0 1.42\nC 0 0 2.84\n";
    fs::write(case.0.join("ring"), ring).unwrap();
    let default = case.edges(&["ring"]);
    assert_eq!(default, case.edges(&["-i", "ring", "--cutoff", "1.85"]));
    // A single hexagon has no complete rim. Its placeholder retains both sizes.
    let placeholder = |table: &str| {
        table
            .lines()
            .nth(1)
            .unwrap()
            .split_whitespace()
            .take(7)
            .collect::<Vec<_>>()
            .join(" ")
    };
    assert_eq!(placeholder(&default), "10 None None None 0 0 0");
    let larger = case.edges(&["-c", "1.86", "-i", "ring"]);
    assert_eq!(placeholder(&larger), "10 None None None 8 6 0");
}

#[test]
fn removed_options_are_unknown_and_absent_from_help() {
    let case = Case::new();
    let help = |arg| {
        let out = case.command(&[arg]);
        assert!(out.status.success());
        String::from_utf8(out.stdout).unwrap()
    };
    let short = help("-h");
    let long = help("--help");
    assert_eq!(
        help("--version"),
        concat!("edge-analysis ", env!("CARGO_PKG_VERSION"), "\n")
    );
    for path in [
        "edge_info.txt",
        "edge_rings.txt",
        "aligned.xyz",
        "unwrapped.xyz",
        "unwrapped-bonds.dump",
    ] {
        assert!(long.contains(path));
        assert!(!case.0.join(path).exists());
    }
    for help in [&short, &long] {
        assert!(!help.contains("E D G E   A N A L Y S I S"));
        assert!(!help.contains("Detailed CSV reports"));
        for flag in [
            "--input",
            "--align",
            "--unwrap",
            "--precision <N>",
            "--output <PREFIX>",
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
        &["--rings", "rings.txt"],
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
        let out = case.command(args);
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
        &["--precision"],
        &["--precision", "-1"],
        &["-p", "2.5"],
        &["--precision", "65536"],
        &["--min-ring-samples"],
        &["--min-ring-samples", "0"],
        &["--min-ring-samples", "-1"],
        &["--min-ring-samples", "1.5"],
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
        &["--cutoff", "1e-160"],
        &["--cutoff", "1e200"],
    ] {
        case.run(args, false);
    }
}

#[test]
fn wide_atom_ids_are_preserved_and_warn_only_for_exported_atoms() {
    let case = Case::new();
    let input = format!(
        "1\nProperties=species:S:1:pos:R:3:id:I:1\nFe 1 2 3 {}\n",
        u64::MAX
    );
    fs::write(case.0.join("dump.xyz"), input).unwrap();
    let sheet = case.command(&["--unwrap"]);
    assert!(sheet.status.success());
    assert!(!String::from_utf8_lossy(&sheet.stderr).contains("OVITO"));
    let aligned = case.command(&["--align"]);
    assert!(aligned.status.success());
    assert!(String::from_utf8_lossy(&aligned.stderr).contains("OVITO"));
    assert!(case.read("aligned.xyz").contains(&u64::MAX.to_string()));
}

#[test]
fn wide_times_are_preserved_across_exports_with_a_readback_warning() {
    let case = Case::new();
    let input = format!("1\ntimestep={}\nFe 0 0 0\n1\n\nFe 1 0 0\n", i64::MAX);
    fs::write(case.0.join("dump.xyz"), input).unwrap();
    let output = case.command(&["--align", "--unwrap"]);
    assert!(output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("signed 64-bit XYZ input range"));
    let next = i128::from(i64::MAX) + 1;
    for file in ["aligned.xyz", "unwrapped.xyz"] {
        assert!(case.read(file).contains(&format!("timestep={next} ")));
    }
    assert!(
        case.read("unwrapped-bonds.dump")
            .contains(&format!("ITEM: TIMESTEP\n{next}\n"))
    );
    assert!(case.read("edge_info.txt").contains(&next.to_string()));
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
        let run = |args: &[&str]| case.edges(&[&["-i", "blocks", "tail", "-t", t], args].concat());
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
            case.edges(&[&["-i", "dump.xyz", "untimed", "-t", threads], args].concat())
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
    let serial = case.edges(&["one", "-t", "1"]);
    assert_eq!(serial.lines().count(), 3);
    assert_eq!(case.edges(&["one", "-t", "4"]), serial);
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
    let table = case.edges(&["-i", "xyz", "next"]);
    let times: Vec<_> = table
        .lines()
        .skip(1)
        .map(|s| s.split_whitespace().next().unwrap())
        .collect();
    assert_eq!(times, ["200", "220", "223", "227", "231"]);
    let single = case.edges(&["-i", "xyz", "next", "-r", "2,2,1"]);
    assert_eq!(single.lines().nth(1), table.lines().nth(3));
}

#[test]
fn consecutive_restart_copies_do_not_consume_range_indices() {
    let case = Case::new();
    let at = |step| format!("1\ntimestep={step}\nC 1 1 1\n");
    fs::write(case.0.join("first"), at(120)).unwrap();
    // Two copies at zero duplicate the last frame of the first file.
    fs::write(case.0.join("second"), at(0) + &at(0) + &at(5)).unwrap();
    let selected = case.edges(&["-i", "first", "second", "--range", "1,1,1"]);
    let times: Vec<_> = selected
        .lines()
        .skip(1)
        .map(|s| s.split_whitespace().next().unwrap())
        .collect();
    assert_eq!(times, ["125"]);
}
