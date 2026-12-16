//! Check the optional trajectory against a known tube in several orientations.
use edge_analysis::Frames;
use std::{
    f64::consts::TAU,
    fmt::Write,
    fs,
    path::{Path, PathBuf},
    process, thread,
};

fn directory() -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "edge-alignment-{}-{:?}",
        process::id(),
        thread::current().id()
    ));
    fs::create_dir(&dir).unwrap();
    dir
}

fn run(dir: &Path, args: &[&str]) {
    let output = process::Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

// An ideal (8,0) tube, with an off-axis Fe atom just below its lower rim.
fn tube() -> Vec<(&'static str, [f64; 3])> {
    let radius = 8. * 1.42 * 3.0_f64.sqrt() / TAU;
    let mut atoms = vec![("Fe", [1., -0.5, -2.])];
    for layer in 0..8 {
        for side in 0..2 {
            let z = 2.13 * f64::from(layer) + 0.71 * f64::from(side);
            for i in 0..8 {
                let angle = TAU / 8. * (f64::from(i) + 0.5 * f64::from((layer + side) % 2));
                atoms.push(("C", [radius * angle.cos(), radius * angle.sin(), z]));
            }
        }
    }
    atoms
}

fn snapshot(time: i32, pose: usize) -> String {
    let atoms = tube();
    let mut xyz = format!(
        "{}\ntimestep={time} Lattice=\"50 0 0 0 50 0 0 0 50\" Properties=id:I:1:species:S:1:pos:R:3\n",
        atoms.len()
    );
    for row in 0..atoms.len() {
        let i = (row + pose * 23) % atoms.len();
        let (species, [x, y, z]) = atoms[i];
        // Tilt, spin by a quarter turn, then point directly down -z.
        let tilt = |u, v| [0.6 * u + 0.8 * z, v, 0.6 * z - 0.8 * u];
        let [a, b, c] =
            [tilt(x, y), tilt(-y, x), [y, x, -z]][pose].map(|v| (v + 1.).rem_euclid(50.));
        writeln!(xyz, "{} {species} {a} {b} {c}", i + 100).unwrap();
    }
    xyz
}

#[test]
fn alignment_preserves_reports_and_follows_ids_across_blocks_and_restarts() {
    let dir = directory();
    // The single-atom frames at both ends leave the ring periods uncensored.
    // Force a worker boundary between two poses, then repeat one at the join.
    let gap = "1\ntimestep=10\nFe 1 2 3\n";
    let mut first = format!("{gap}{}", snapshot(20, 0));
    first.pop();
    first.push_str(&" ".repeat(1024 * 1024 - first.len() - 1));
    first.push('\n');
    first.push_str(&snapshot(30, 1));
    fs::write(dir.join("first"), first).unwrap();
    fs::write(
        dir.join("second"),
        format!("{}{}{gap}", snapshot(0, 1), snapshot(5, 2)),
    )
    .unwrap();
    let inputs = ["-i", "first", "second", "--min-ring-samples", "1"];
    let run = |args: &[&str]| run(&dir, &[&inputs[..], args].concat());
    let read = |file: &str| fs::read_to_string(dir.join(file)).unwrap();
    run(&[]);
    assert!(!dir.join("aligned.xyz").exists());
    assert!(read("edge_rings.txt").lines().count() > 1);
    run(&["--align", "--precision", "10", "-t", "4", "-o", "run"]);
    for name in ["edge_info.txt", "edge_rings.txt"] {
        assert_eq!(read(name), read(&format!("run-{name}")));
    }
    run(&["--align", "--precision", "10", "-t", "1"]);
    let xyz = read("aligned.xyz");
    assert_eq!(xyz, read("run-aligned.xyz"));
    assert_eq!(xyz.matches("alignment=unaligned").count(), 2);
    run(&["--align", "-r", "1,4,2"]);
    let selected = read("aligned.xyz");
    fs::remove_dir_all(dir).unwrap();

    let frames = Frames::new(xyz.as_bytes())
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    let times = frames
        .iter()
        .map(|f| f.timestep.unwrap())
        .collect::<Vec<_>>();
    assert_eq!(times, [10, 20, 30, 35, 40]);
    let selected_times = Frames::new(selected.as_bytes())
        .map(|f| f.unwrap().timestep.unwrap())
        .collect::<Vec<_>>();
    assert_eq!(selected_times, [20, 35]);
    for gap in [&frames[0], &frames[4]] {
        assert_eq!(gap.atoms.len(), 1);
        assert_eq!(gap.atoms[0].pos, [1., 2., 3.]);
    }

    // The first wall atom sets the arbitrary reference angle and z origin.
    // The same proper rotation must then describe every atom in all poses.
    let atoms = tube();
    let [a, b, z0] = frames[1].atoms[1].pos;
    let radius = a.hypot(b);
    let (c, s) = (a / radius, b / radius);
    for (pose, frame) in frames[1..4].iter().enumerate() {
        assert_eq!(frame.cell, [None; 3]);
        assert_eq!(frame.atoms.len(), atoms.len());
        for (row, atom) in frame.atoms.iter().enumerate() {
            let i = (row + pose * 23) % atoms.len();
            assert_eq!(frame.atom_id(row + 1), (100 + i) as u64);
            let (species, [x, y, z]) = atoms[i];
            assert_eq!(atom.species, species);
            let expected = [c * x - s * y, s * x + c * y, z0 + z];
            for (p, q) in atom.pos.into_iter().zip(expected) {
                assert!((p - q).abs() < 1e-6, "pose {pose} row {row}: {p} vs {q}");
            }
        }
    }
}

#[test]
fn precision_formats_only_xyz_coordinates_even_on_unaligned_frames() {
    let dir = directory();
    let gap = "1\ntimestep=10 Properties=id:I:1:species:S:1:pos:R:3\n9007199254740993 Fe -1.23456789 2.75 4\n";
    fs::write(dir.join("dump.xyz"), format!("{gap}{}", snapshot(20, 0))).unwrap();
    for (args, digits, expected) in [
        (&["--align"][..], 5, "-1.23457 2.75000 4.00000"),
        (&["--align", "-p", "2"], 2, "-1.23 2.75 4.00"),
        (&["--align", "--precision", "0"], 0, "-1 3 4"),
    ] {
        run(&dir, args);
        let xyz = fs::read_to_string(dir.join("aligned.xyz")).unwrap();
        let mut lines = xyz.lines();
        assert_eq!(
            lines.nth(2).unwrap(),
            format!("Fe {expected} 9007199254740993")
        );
        assert!(lines.nth(1).unwrap().contains("alignment=aligned"));
        for (i, row) in lines.enumerate() {
            let mut fields = row.split_whitespace().skip(1);
            for value in fields.by_ref().take(3) {
                assert_eq!(value, format!("{:.digits$}", value.parse::<f64>().unwrap()));
            }
            assert_eq!(fields.next().unwrap(), (100 + i).to_string());
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn unlabeled_wall_tracks_spin_when_an_inserted_carbon_shifts_rows() {
    let mut order = (0..tube().len()).collect::<Vec<_>>();
    // Natural ordering has repeated neighbor patterns. A one-row shift
    // must not introduce a spurious 45 degree spin.
    check_inserted_carbon(&order, 0);
    // Split the wall rows so only a subset of unique patterns survives.
    order.sort_by_key(|i| (i * i * 73) % 257);
    check_inserted_carbon(&order, 30);
}

fn check_inserted_carbon(order: &[usize], insert: usize) {
    let dir = directory();
    let atoms = tube();
    let mut xyz = String::new();
    for pose in 0..2 {
        writeln!(xyz, "{}\ntimestep={pose}", atoms.len() + pose).unwrap();
        for (row, &i) in order.iter().enumerate() {
            if pose == 1 && row == insert {
                xyz.push_str("C 20 20 20\n");
            }
            let (species, [x, y, z]) = atoms[i];
            let [u, v] = if pose == 0 { [x, y] } else { [-y, x] };
            writeln!(xyz, "{species} {u} {v} {z}").unwrap();
        }
    }
    fs::write(dir.join("dump.xyz"), xyz).unwrap();
    run(&dir, &["--align", "--precision", "10"]);
    let xyz = fs::read(dir.join("aligned.xyz")).unwrap();
    fs::remove_dir_all(dir).unwrap();
    let mut frames = Frames::new(xyz.as_slice());
    let before = frames.next().unwrap().unwrap();
    let mut after = frames.next().unwrap().unwrap();
    assert!(before.atom_ids.is_none() && after.atom_ids.is_none());
    assert_eq!(before.atoms.len(), atoms.len());
    assert_eq!(after.atoms.len(), atoms.len() + 1);
    after.atoms.remove(insert);
    for (a, b) in before.atoms.iter().zip(&after.atoms) {
        assert_eq!(a.species, b.species);
        for (x, y) in a.pos.into_iter().zip(b.pos) {
            assert!((x - y).abs() < 1e-6);
        }
    }
}

#[test]
fn bare_tube_uses_wall_atoms_for_the_axis_sign_and_survives_missing_matches() {
    let dir = directory();
    let atoms = tube();
    let mut xyz = String::new();
    for pose in 0..4 {
        writeln!(
            xyz,
            "{}\nProperties=species:S:1:pos:R:3:id:I:1 timestep={pose}",
            atoms.len() - 1
        )
        .unwrap();
        for (i, &(_, [x, y, z])) in atoms.iter().enumerate().skip(1) {
            let id = if pose == 2 { i + 1000 } else { i };
            let [a, b, c] = [[x, y, z], [x, -y, -z], [z, x, y], [y, z, x]][pose];
            writeln!(xyz, "C {a} {b} {c} {id}").unwrap();
        }
    }
    fs::write(dir.join("dump.xyz"), xyz).unwrap();
    run(&dir, &["--align", "--precision", "10"]);
    let xyz = fs::read_to_string(dir.join("aligned.xyz")).unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert_eq!(xyz.matches("alignment=axis_only").count(), 1);
    assert_eq!(xyz.matches("alignment=aligned").count(), 3);
    let mid_height = (atoms[1].1[2] + atoms.last().unwrap().1[2]) / 2.;
    for (pose, frame) in Frames::new(xyz.as_bytes()).enumerate() {
        for (atom, &(_, [x, y, z])) in frame.unwrap().atoms.iter().zip(&atoms[1..]) {
            let [a, b, c] = atom.pos;
            assert!((c - (z - mid_height)).abs() < 1e-6);
            assert!((a.hypot(b) - x.hypot(y)).abs() < 1e-6);
            if pose != 2 {
                assert!((a - x).hypot(b - y) < 1e-6);
            }
        }
    }
}
