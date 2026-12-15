//! Native LAMMPS text frames and agreement with the existing XYZ workflow.
use edge_analysis::xyz::Frames;
use std::{
    fmt::Write as _,
    fs::{self, File},
    io::Write as _,
    process::{self, Command},
};

const ONE: &str = concat!(
    "ITEM: TIMESTEP\n500\nITEM: NUMBER OF ATOMS\n1\n",
    "ITEM: BOX BOUNDS pp pp ff\n-5 5\n10 14\n-10 10\n",
    "ITEM: ATOMS id z element y x\n9 2 C 12 4\n"
);

#[test]
fn frames_refresh_columns_counts_and_periodic_axes() {
    let text = format!(
        "\n  \n{ONE}ITEM: TIMESTEP\n1000\nITEM: NUMBER OF ATOMS\n2\n\
         ITEM: BOX BOUNDS ss mm fm\n-4 4\n-6 6\n-8 8\n\
         ITEM: ATOMS element zu id xu c_pe_atom yu\nFe 8 99 -5 -4.1 2\nC 1 4 7 -8 -2"
    );
    let mut frames = Frames::new(text.as_bytes());
    let first = frames.next().unwrap().unwrap();
    assert_eq!(first.timestep, Some(500));
    assert_eq!(first.cell, [Some(10.), Some(4.), None]);
    assert_eq!(first.atoms.len(), 1);
    assert_eq!(first.atoms[0].pos, [4., 12., 2.]);
    let second = frames.next().unwrap().unwrap();
    assert_eq!(second.timestep, Some(1000));
    assert_eq!(second.cell, [None; 3]);
    assert_eq!(second.atoms.len(), 2);
    assert_eq!(second.atoms[0].species, "Fe");
    assert_eq!(second.atoms[0].pos, [-5., 2., 8.]);
    assert_eq!(second.atoms[1].species, "C");
    assert_eq!(second.atoms[1].pos, [7., -2., 1.]);
    assert!(frames.next().is_none());
}

#[test]
fn scaled_positions_use_the_lower_bounds_even_on_nonperiodic_axes() {
    for (columns, row, expected) in [
        ("ys element zs xs", "0.5 C 0.75 0.25", [-2.5, 12., 5.]),
        ("zsu xsu ysu element", "1.5 -0.5 2 C", [-10., 18., 20.]),
    ] {
        let text = ONE
            .replace("id z element y x", columns)
            .replace("9 2 C 12 4", row);
        let frame = Frames::new(text.as_bytes()).next().unwrap().unwrap();
        assert_eq!(frame.atoms[0].pos, expected);
    }
}

#[test]
fn malformed_or_unsupported_dumps_report_the_line_and_stop() {
    for (from, to, line) in [
        ("500", "invalid", 2),
        ("NUMBER OF ATOMS", "NUMBER OF BONDS", 3),
        ("ATOMS\n1", "ATOMS\n-2", 4),
        ("pp pp ff", "xy xz yz pp pp pp", 5),
        ("pp pp ff", "pf pp ff", 5),
        ("pp pp ff", "pp pf ff", 5),
        ("-5 5", "5 5", 6),
        ("10 14", "10 14 0.5", 7),
        ("element", "type", 9),
        ("id z element", "element z element", 9),
        ("id z element", "x z element", 9),
        ("element y x", "element ys x", 9),
        ("9 2 C 12 4", "9 2 C 12", 10),
        ("9 2 C 12 4", "9 2 C 12 4 5", 10),
        ("9 2 C 12 4", "9 2 C NaN 4", 10),
        ("9 2 C 12 4\n", "", 10),
    ] {
        let text = ONE.replace(from, to);
        let mut frames = Frames::new(text.as_bytes());
        let error = frames.next().unwrap().unwrap_err().to_string();
        assert!(
            error.contains(&format!("LAMMPS line {line}")),
            "{text}\n{error}"
        );
        assert!(frames.next().is_none());
    }
}

// Use a neutral extension for both formats so detection must use the content.
fn cli(input: &str, args: &[&str]) -> String {
    let path = std::env::temp_dir().join(format!(
        "edge-analysis-{}-{:?}.txt",
        process::id(),
        std::thread::current().id()
    ));
    File::create_new(&path)
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
        .args(args)
        .arg(&path)
        .output();
    fs::remove_file(path).unwrap();
    let output = output.unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn selected_frames_use_retained_indices_across_a_timestep_reset() {
    let input = format!(
        "{ONE}{ONE}{}{}{}",
        ONE.replace("500", "0"),
        ONE.replace("500", "10"),
        ONE.replace("500", "20")
    );
    let report = cli(&input, &["--csv", "--stride", "2"]);
    let rows: Vec<_> = report.lines().skip(1).collect();
    assert_eq!(rows.len(), 2);
    assert!(rows[0].starts_with("0,500,no_rim,"));
    assert!(rows[1].starts_with("2,20,no_rim,"));
    assert_eq!(
        cli(&input, &["--csv", "--frame", "2"]).lines().nth(1),
        Some(rows[1])
    );
    let bad = format!("{ONE}{}", ONE.replace("C 12", "C bad"));
    let mut frames = Frames::new(bad.as_bytes());
    let error = frames.next_after(1).unwrap_err();
    assert!(error.to_string().contains("LAMMPS line 20"));
    assert!(frames.next().is_none());
    let mut truncated = Frames::new(&ONE.as_bytes()[..ONE.find("9 2 C").unwrap()]);
    assert!(truncated.next_after(1).is_err());
}

#[test]
fn stride_requires_a_positive_integer_and_a_trajectory() {
    for args in [
        &["--stride", "0"][..],
        &["--stride", "-1"],
        &["--stride", "2", "--frame", "0"],
        &["--stride", "1", "--sequence", "00101"],
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
            .args(args)
            .output()
            .unwrap();
        assert!(!output.status.success());
        assert!(!output.stderr.is_empty());
    }
}

#[test]
fn xyz_and_native_dumps_produce_identical_reports() {
    let xyz = include_str!("fixtures/rims.xyz");
    let mut dump = String::new();
    for frame in Frames::new(xyz.as_bytes()) {
        let frame = frame.unwrap();
        let count = frame.atoms.len();
        let time = frame.timestep.unwrap();
        writeln!(
            dump,
            "ITEM: TIMESTEP\n{time}\nITEM: NUMBER OF ATOMS\n{count}"
        )
        .unwrap();
        writeln!(dump, "ITEM: BOX BOUNDS pp pp pp\n0 50\n0 50\n0 50").unwrap();
        writeln!(dump, "ITEM: ATOMS id z element extra x y").unwrap();
        for (j, atom) in frame.atoms.iter().enumerate() {
            let [x, y, z] = atom.pos;
            // Descending IDs expose any accidental sorting by atom ID.
            writeln!(dump, "{} {z} {} 0 {x} {y}", count - j, atom.species).unwrap();
        }
    }
    for args in [
        &[][..],
        &["--csv"],
        &["--frame", "1"],
        &["--summary"],
        &["--defects"],
        &["--atoms"],
        &["--klein"],
        &["--motifs"],
        &["--check-outer"],
    ] {
        let reference = cli(xyz, args);
        assert!(reference.lines().count() > 1, "{args:?}");
        assert_eq!(cli(&dump, args), reference, "{args:?}");
    }
}
