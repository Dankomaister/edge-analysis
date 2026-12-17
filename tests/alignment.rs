//! Check the optional trajectory against a known tube in several orientations.
use edge_analysis::{Frame, Frames, Rim, analyze};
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
    for input_index in 0..atoms.len() {
        let i = (input_index + pose * 23) % atoms.len();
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
    run(&["--align", "--unwrap", "-p", "10", "-t", "4", "-o", "run"]);
    for name in ["edge_info.txt", "edge_rings.txt"] {
        assert_eq!(read(name), read(&format!("run-{name}")));
    }
    run(&["--align", "--precision", "10", "-t", "1"]);
    let xyz = read("aligned.xyz");
    assert_eq!(xyz, read("run-aligned.xyz"));
    assert!(!dir.join("unwrapped.xyz").exists());
    assert!(!dir.join("unwrapped-bonds.dump").exists());
    run(&["--unwrap", "-p", "10", "-t", "1"]);
    assert_eq!(read("unwrapped.xyz"), read("run-unwrapped.xyz"));
    assert_eq!(
        read("unwrapped-bonds.dump"),
        read("run-unwrapped-bonds.dump")
    );
    assert_eq!(xyz.matches("alignment=unaligned").count(), 2);
    run(&["--align", "--unwrap", "-r", "1,4,2"]);
    for file in ["aligned.xyz", "unwrapped.xyz"] {
        let selected_times = Frames::new(read(file).as_bytes())
            .map(|f| f.unwrap().timestep.unwrap())
            .collect::<Vec<_>>();
        assert_eq!(selected_times, [20, 35]);
    }
    let dump = read("unwrapped-bonds.dump");
    let times: Vec<_> = dump
        .split("ITEM: TIMESTEP\n")
        .skip(1)
        .map(|block| block.lines().next().unwrap())
        .collect();
    assert_eq!(times, ["20", "35"]);
    fs::remove_dir_all(dir).unwrap();

    let frames = Frames::new(xyz.as_bytes())
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    let times = frames
        .iter()
        .map(|f| f.timestep.unwrap())
        .collect::<Vec<_>>();
    assert_eq!(times, [10, 20, 30, 35, 40]);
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
        for (input_index, atom) in frame.atoms.iter().enumerate() {
            let i = (input_index + pose * 23) % atoms.len();
            assert_eq!(frame.atom_id(input_index + 1), (100 + i) as u64);
            let (species, [x, y, z]) = atoms[i];
            assert_eq!(atom.species, species);
            let expected = [c * x - s * y, s * x + c * y, z0 + z];
            for (p, q) in atom.pos.into_iter().zip(expected) {
                assert!(
                    (p - q).abs() < 1e-6,
                    "pose {pose}, atom ID {} gave {p} vs {q}",
                    100 + i
                );
            }
        }
    }
}

#[test]
fn parallel_exports_keep_spin_across_gaps_and_skipped_batches() {
    let dir = directory();
    // Pad each frame to one input block. The stride leaves every other
    // batch empty, and two workers must cycle through the queue several times.
    let mut input = String::new();
    for time in 0..12 {
        let frame = match time {
            1 | 9 => format!("1\ntimestep={time}\nFe 1 2 3\n"),
            // Hide the IDs to force transport from the previous fitted axis.
            5 | 11 => snapshot(time, 2).replace("id:I:1", "tag:I:1"),
            _ => snapshot(time, time as usize % 3),
        };
        input.push_str(frame.trim_end());
        input.push_str(&" ".repeat(1024 * 1024 - frame.len()));
        input.push('\n');
    }
    fs::write(dir.join("dump.xyz"), input).unwrap();
    // Exercise both the buffered export and high-precision streaming.
    for precision in ["5", "33"] {
        for (threads, prefix) in [("1", "serial"), ("2", "parallel")] {
            run(
                &dir,
                &[
                    "--align", "--unwrap", "-r", "1,11,2", "-p", precision, "-t", threads, "-o",
                    prefix,
                ],
            );
        }
        for file in ["aligned.xyz", "unwrapped.xyz", "unwrapped-bonds.dump"] {
            let read = |prefix| fs::read_to_string(dir.join(format!("{prefix}-{file}"))).unwrap();
            let serial = read("serial");
            assert!(serial == read("parallel"), "{file} differs between runs");
            if file.ends_with(".xyz") {
                assert_eq!(serial.matches("alignment=aligned").count(), 2);
                assert_eq!(serial.matches("alignment=axis_only").count(), 2);
                assert_eq!(serial.matches("alignment=unaligned").count(), 2);
            }
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn both_exports_label_only_outer_atoms_of_valid_rims() {
    let dir = directory();
    let input = include_bytes!("fixtures/rims.xyz");
    fs::write(dir.join("dump.xyz"), input).unwrap();
    run(&dir, &["--align", "--unwrap"]);
    // One-based input positions by Z, A and H serve as atom IDs here.
    // Frames 1 and 2 have one rejected rim. In frame 0, atom 52 keeps
    // its H label even though the attached carbon, atom 54, has none.
    let sites: [[&[usize]; 3]; 4] = [
        [
            &[7, 14, 16, 21, 23, 28, 30, 35, 37, 42, 44, 49],
            &[],
            &[51, 52, 53],
        ],
        [&[7, 14, 21, 28, 35, 42, 49], &[], &[]],
        [&[], &[14, 15, 28, 29, 42, 43, 56, 57, 70, 71], &[]],
        [
            &[3, 12],
            &[
                14, 15, 24, 25, 26, 27, 36, 37, 38, 39, 48, 49, 50, 51, 60, 61, 62, 63, 72, 73,
            ],
            &[],
        ],
    ];
    // The sheet omits the leading Fe and appends two markers per lattice vector.
    let configurations = [
        ">00000051 >0000000",
        ">0000000",
        ">0101010101",
        ">00101010101 >00101010101",
    ];
    let mut originals = Frames::new(input.as_slice());
    for (name, skipped, extras) in [
        ("aligned.xyz", 0, ""),
        ("unwrapped.xyz", 1, ":source_row:I:1:neighbors:I:4"),
    ] {
        let xyz = fs::read_to_string(dir.join(name)).unwrap();
        let mut lines = xyz.lines();
        let schema = format!("Properties=species:S:1:pos:R:3{extras}:motif:I:1");
        for (frame, (size, groups)) in [54, 52, 75, 73].into_iter().zip(sites).enumerate() {
            let markers = 2 * skipped * groups.iter().map(|g| g.len()).sum::<usize>();
            assert_eq!(
                lines.next().unwrap(),
                (size - skipped + markers).to_string()
            );
            let header = lines.next().unwrap();
            assert!(header.split_whitespace().any(|s| s == schema));
            if skipped == 1 {
                assert!(header.contains(&format!("tube_size={}", size - 1)));
                assert!(header.contains(&format!("edge_words=\"{}\"", configurations[frame])));
            }
            for input_position in skipped + 1..=size {
                let fields: Vec<_> = lines.next().unwrap().split_whitespace().collect();
                assert_eq!(fields.len(), if skipped == 1 { 10 } else { 5 });
                if skipped == 1 {
                    assert_eq!(fields[4], input_position.to_string());
                }
                let group = groups.iter().position(|g| g.contains(&input_position));
                let expected = group.map_or(0, |i| i + 1).to_string();
                assert_eq!(
                    *fields.last().unwrap(),
                    expected,
                    "{name} input position {input_position}"
                );
            }
            if skipped == 1 {
                let original = originals.next().unwrap().unwrap();
                let width = box_field(header, "Lattice=\"")[0];
                let points = ideal_rim_sites(&mut lines, &original, width, 5);
                if frame == 0 {
                    // The tip of the protruding hexagon is the highest site.
                    let tip = points
                        .iter()
                        .max_by(|a, b| a.1[1].total_cmp(&b.1[1]))
                        .unwrap();
                    assert_eq!(tip.0, 52);
                }
            }
        }
        assert!(lines.next().is_none());
    }
    fs::remove_dir_all(dir).unwrap();
}

// Match the ideal rim markers to the original boundary order. Consecutive
// markers are one C–C bond apart, including across the seam.
fn ideal_rim_sites(
    lines: &mut std::str::Lines<'_>,
    input: &Frame,
    width: f64,
    digits: usize,
) -> Vec<(usize, [f64; 2])> {
    let mut sites = Vec::new();
    for rim in analyze(input, 1.85).unwrap().rims {
        let Rim::Valid { edge, atoms, .. } = rim else {
            continue;
        };
        assert_eq!(atoms.len(), 2 * edge.labels().len());
        let (n, m) = edge.chirality();
        let bond = width / ((3 * (n * n + n * m + m * m)) as f64).sqrt();
        let points: Vec<_> = atoms
            .iter()
            .map(|_| marker(lines.next().unwrap(), digits, input.atom_ids.is_some()))
            .collect();
        let wrap = |dx: f64| (dx + width / 2.).rem_euclid(width) - width / 2.;
        let rim_sites = edge.atom_sites().unwrap();
        for (i, &[x, z]) in points.iter().enumerate() {
            let [a, b] = points[(i + points.len() - 1) % points.len()];
            let [u, v] = points[(i + 1) % points.len()];
            let dx = wrap(u - x);
            assert!((dx.hypot(v - z) - bond).abs() < 2e-5);
            // Each run turns left at its inner site, then right at each outer one.
            let turn = wrap(x - a) * (v - z) - (z - b) * dx;
            assert_eq!(turn > 0., rim_sites[i].mesh_degree == 3);
        }
        sites.extend(atoms.into_iter().zip(points));
    }
    sites
}

fn marker(line: &str, digits: usize, with_id: bool) -> [f64; 2] {
    let fields: Vec<_> = line.split_whitespace().collect();
    assert_eq!(fields[0], "X");
    for coordinate in &fields[1..4] {
        assert_eq!(coordinate.split_once('.').unwrap().1.len(), digits);
    }
    assert_eq!(fields[2].parse::<f64>().unwrap(), -2.);
    assert_eq!(fields[4 + usize::from(with_id)..], ["0"; 6]);
    [fields[1].parse().unwrap(), fields[3].parse().unwrap()]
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
            format!("Fe {expected} 9007199254740993 0")
        );
        let header = lines.nth(1).unwrap();
        assert!(header.contains("alignment=aligned"));
        assert!(header.contains("Properties=species:S:1:pos:R:3:id:I:1:motif:I:1"));
        for (i, line) in lines.enumerate() {
            let mut fields = line.split_whitespace().skip(1);
            for value in fields.by_ref().take(3) {
                assert_eq!(value, format!("{:.digits$}", value.parse::<f64>().unwrap()));
            }
            assert_eq!(fields.next().unwrap(), (100 + i).to_string());
            let motif = if matches!(i, 1..=8 | 121..=128) {
                "1"
            } else {
                "0"
            };
            assert_eq!(fields.next(), Some(motif));
            assert!(fields.next().is_none());
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn spin_fit_without_explicit_ids_survives_an_inserted_carbon() {
    let mut order = (0..tube().len()).collect::<Vec<_>>();
    // Natural ordering has repeated neighbor patterns. Shifting all input
    // positions by one must not introduce a spurious 45 degree spin.
    check_inserted_carbon(&order, 0);
    // Reorder the wall atoms so only a subset of unique patterns survives.
    order.sort_by_key(|i| (i * i * 73) % 257);
    check_inserted_carbon(&order, 30);
}

fn check_inserted_carbon(order: &[usize], insert: usize) {
    let dir = directory();
    let atoms = tube();
    let mut xyz = String::new();
    for pose in 0..2 {
        writeln!(xyz, "{}\ntimestep={pose}", atoms.len() + pose).unwrap();
        for (input_index, &i) in order.iter().enumerate() {
            if pose == 1 && input_index == insert {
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

fn numbers(s: &str) -> Vec<f64> {
    s.split_whitespace().map(|v| v.parse().unwrap()).collect()
}

fn box_field(header: &str, key: &str) -> Vec<f64> {
    numbers(header.split_once(key).unwrap().1.split('"').next().unwrap())
}

fn check_bonds(
    lines: &mut std::str::Lines<'_>,
    timestep: usize,
    half_box: Option<[f64; 3]>,
    mut expected: Vec<[usize; 2]>,
) {
    assert_eq!(lines.next(), Some("ITEM: TIMESTEP"));
    assert_eq!(lines.next().unwrap(), timestep.to_string());
    assert_eq!(lines.next(), Some("ITEM: NUMBER OF BONDS"));
    assert_eq!(lines.next().unwrap(), expected.len().to_string());
    let x = if half_box.is_some() { "pp" } else { "ff" };
    assert_eq!(lines.next().unwrap(), format!("ITEM: BOX BOUNDS {x} ff ff"));
    for axis in 0..3 {
        let bounds = numbers(lines.next().unwrap());
        assert_eq!(bounds.len(), 2);
        assert!(bounds[0] < bounds[1]);
        if let Some(half) = half_box {
            assert!((bounds[0] + half[axis]).abs() < 1e-6);
            assert!((bounds[1] - half[axis]).abs() < 1e-6);
        }
    }
    assert_eq!(lines.next(), Some("ITEM: BONDS batom1 batom2"));
    let mut actual = Vec::new();
    for line in lines.take(expected.len()) {
        let mut ids = line
            .split_whitespace()
            .map(|id| id.parse::<usize>().unwrap());
        actual.push([ids.next().unwrap(), ids.next().unwrap()]);
        assert!(ids.next().is_none());
    }
    // Order and endpoint orientation are immaterial. Multiplicity matters.
    for graph in [&mut actual, &mut expected] {
        for pair in graph.iter_mut() {
            pair.sort_unstable();
        }
        graph.sort_unstable();
    }
    assert_eq!(actual, expected);
}

#[test]
fn unwrap_uses_a_fixed_radius_and_the_original_bonds_across_the_seam() {
    let dir = directory();
    let mut atoms = tube();
    let radius = atoms[1].1[0];
    let mid = atoms.last().unwrap().1[2] / 2.;
    // This chain bends inward. Its final bond appears longer than the
    // cutoff after projection, so graph reconstruction on the sheet fails.
    let inner = radius - 1.;
    let (s, c) = 0.6_f64.sin_cos();
    atoms.push(("C", [inner, 0., -1.]));
    atoms.push(("C", [inner * c, inner * s, -2.]));
    atoms.insert(40, ("C", [15., 15., 0.]));
    let mut input = String::new();
    let mut expected = Vec::new();
    for (pose, scale) in [1., 1.04].into_iter().enumerate() {
        writeln!(
            input,
            "{}\ntimestep={pose} Lattice=\"50 0 0 0 50 0 0 0 50\" Properties=species:S:1:pos:R:3:id:I:1",
            atoms.len()
        )
        .unwrap();
        let mut carbons = Vec::new();
        for input_index in 0..atoms.len() {
            let i = (input_index + 23 * pose) % atoms.len();
            let (species, [x, y, z]) = atoms[i];
            // Offset the lattice slightly so no atom lies exactly on the seam.
            let angle = y.atan2(x) + 0.13;
            let r = scale * x.hypot(y);
            let (s, c) = (angle + pose as f64).sin_cos();
            let [a, b, d] = [r * c, r * s, z].map(|p| p.rem_euclid(50.));
            writeln!(input, "{species} {a} {b} {d} {}", 100 + i).unwrap();
            if i != 0 && i != 40 {
                carbons.push((
                    input_index + 1,
                    100 + i,
                    [r * angle.cos(), r * angle.sin(), z - mid],
                ));
            }
        }
        expected.push(carbons);
    }
    fs::write(dir.join("dump.xyz"), &input).unwrap();
    let read = |file: &str| fs::read_to_string(dir.join(file)).unwrap();
    run(&dir, &["-o", "base"]);
    assert!(!dir.join("base-unwrapped.xyz").exists());
    run(&dir, &["--unwrap", "-p", "8"]);
    assert!(!dir.join("aligned.xyz").exists());
    run(&dir, &["--unwrap", "--align", "-p", "8", "-o", "both"]);
    assert!(dir.join("both-aligned.xyz").is_file());
    for name in ["edge_info.txt", "edge_rings.txt"] {
        assert_eq!(read(name), read(&format!("base-{name}")));
        assert_eq!(read(name), read(&format!("both-{name}")));
    }
    let xyz = read("unwrapped.xyz");
    assert_eq!(xyz, read("both-unwrapped.xyz"));
    let dump = read("unwrapped-bonds.dump");
    assert_eq!(dump, read("both-unwrapped-bonds.dump"));
    // Starting at the expanded frame must set a fresh reference radius.
    run(&dir, &["--unwrap", "-r", "1,1,1"]);
    let selected = Frames::new(read("unwrapped.xyz").as_bytes())
        .next()
        .unwrap()
        .unwrap();
    assert!((selected.cell[0].unwrap() - 1.04 * TAU * radius).abs() < 1e-6);
    fs::remove_dir_all(dir).unwrap();

    let mut lines = xyz.lines();
    let mut bonds = dump.lines();
    let mut frames = Frames::new(xyz.as_bytes());
    let mut originals = Frames::new(input.as_bytes());
    for (pose, carbons) in expected.iter().enumerate() {
        let frame = frames.next().unwrap().unwrap();
        assert_eq!(frame.timestep, Some(pose as i64));
        // The XYZ reader also rejects duplicate IDs, including marker IDs.
        assert_eq!(frame.atoms.len(), carbons.len() + 32);
        assert_eq!(frame.cell[1..], [None, None]);
        assert!((frame.cell[0].unwrap() - TAU * radius).abs() < 1e-6);
        let header = lines.nth(1).unwrap();
        assert!(header.contains(
            "Properties=species:S:1:pos:R:3:id:I:1:source_row:I:1:neighbors:I:4:motif:I:1"
        ));
        let lattice = box_field(header, "Lattice=\"");
        let origin = box_field(header, "Origin=\"");
        let padded = |axis: usize| {
            frame
                .atoms
                .iter()
                .map(|a| a.pos[axis].abs())
                .fold(0., f64::max)
                + 20.
        };
        let half_box = [TAU * radius / 2., padded(1), padded(2)];
        for (i, extent) in half_box.into_iter().enumerate() {
            assert!((origin[i] + extent).abs() < 1e-6);
            assert!((lattice[i * 4] - 2. * extent).abs() < 1e-6);
        }
        let mut pairs = Vec::new();
        let mut seam = false;
        for (i, &(input_position, id, [x, y, z])) in carbons.iter().enumerate() {
            let fields: Vec<_> = lines.next().unwrap().split_whitespace().collect();
            assert_eq!(fields[0], "C");
            assert_eq!(fields[4], id.to_string());
            assert_eq!(fields[5], input_position.to_string());
            for (p, value) in [radius * y.atan2(x), radius - x.hypot(y), z]
                .into_iter()
                .zip(&fields[1..4])
            {
                assert_eq!(value.split_once('.').unwrap().1.len(), 8);
                assert!((p - value.parse::<f64>().unwrap()).abs() < 1e-7);
            }
            // Recover the 3D graph, including both chain bonds. The bond dump
            // uses atom IDs while the neighbors field uses one-based sheet indices.
            let mut neighbors = Vec::new();
            for (j, &(_, _, [u, v, w])) in carbons.iter().enumerate() {
                if i != j && (x - u).hypot(y - v).hypot(z - w) < 1.85 {
                    if i < j {
                        pairs.push([id, carbons[j].1]);
                    }
                    seam |=
                        (frame.atoms[i].pos[0] - frame.atoms[j].pos[0]).abs() > radius * TAU / 2.;
                    neighbors.push(j + 1);
                }
            }
            // All outer atoms on both rims remain zigzag sites, including the chain anchor.
            let motif = if (z.abs() - mid).abs() < 1e-6 {
                "1"
            } else {
                "0"
            };
            assert_eq!(fields[10..], [motif]);
            let mut actual: Vec<_> = fields[6..10]
                .iter()
                .map(|n| n.parse::<usize>().unwrap())
                .collect();
            actual[..neighbors.len()].sort_unstable();
            neighbors.resize(4, 0);
            assert_eq!(actual, neighbors);
        }
        assert!(seam);
        // Every marker on the two zigzag rims matches its projected atom
        // in x and z, even when reordering the input reverses the rim order.
        let original = originals.next().unwrap().unwrap();
        for (input_position, [x, z]) in ideal_rim_sites(&mut lines, &original, TAU * radius, 8) {
            let (_, _, [a, b, height]) = carbons.iter().find(|r| r.0 == input_position).unwrap();
            assert!((x - radius * b.atan2(*a)).abs() < 1e-7);
            assert!((z - height).abs() < 1e-7);
        }
        check_bonds(&mut bonds, pose, Some(half_box), pairs);
    }
    assert!(lines.next().is_none());
    assert!(bonds.next().is_none());
}

#[test]
fn marker_ids_wrap_without_colliding_with_explicit_atom_ids() {
    let dir = directory();
    // Reserve ID 1 for the omitted iron and 2 for a wall atom. Only one
    // marker fits above the input IDs in the signed 64-bit range.
    let input = snapshot(1, 0)
        .replace("100 Fe ", "1 Fe ")
        .replace("101 C ", "2 C ")
        .replace("102 C ", &format!("{} C ", i64::MAX - 1));
    fs::write(dir.join("dump.xyz"), input).unwrap();
    run(&dir, &["--unwrap"]);
    let bytes = fs::read(dir.join("unwrapped.xyz")).unwrap();
    fs::remove_dir_all(dir).unwrap();
    let frame = Frames::new(bytes.as_slice()).next().unwrap().unwrap();
    let ids = frame.atom_ids.unwrap();
    assert_eq!(ids.len(), 128 + 32);
    assert_eq!(&ids[128..131], &[i64::MAX as u64, 3, 4]);
}

#[test]
fn unwrap_keeps_empty_frames_and_unfitted_tube_coordinates() {
    let dir = directory();
    let input = "1\ntimestep=10\nFe 1 2 3\n7\ntimestep=20\nFe 2 3 4\n\
                 C 1.4 0 0\nC 0.7 1.2 0\nC -0.7 1.2 0\nC -1.4 0 0\nC -0.7 -1.2 0\nC 0.7 -1.2 0\n";
    // The same unsupported ring split across the x faces of a periodic cell.
    let split = "6\ntimestep=30 Lattice=\"10 0 0 0 10 0 0 0 10\" pbc=\"T F F\"\n\
                 C 1.4 0 0\nC 0.7 1.2 0\nC 9.3 1.2 0\nC 8.6 0 0\nC 9.3 -1.2 0\nC 0.7 -1.2 0\n";
    fs::write(dir.join("dump.xyz"), format!("{input}{split}")).unwrap();
    run(&dir, &["--unwrap", "--align"]);
    let xyz = fs::read_to_string(dir.join("unwrapped.xyz")).unwrap();
    let dump = fs::read_to_string(dir.join("unwrapped-bonds.dump")).unwrap();
    let aligned = fs::read(dir.join("aligned.xyz")).unwrap();
    fs::remove_dir_all(dir).unwrap();
    let mut bonds = dump.lines();
    check_bonds(&mut bonds, 10, None, vec![]);
    for time in [20, 30] {
        let ring = (1..=6).map(|i| [i, i % 6 + 1]).collect();
        check_bonds(&mut bonds, time, None, ring);
    }
    assert!(bonds.next().is_none());
    assert!(xyz.starts_with("0\n"));
    let header = xyz.lines().nth(3).unwrap();
    assert!(header.contains("alignment=unaligned"));
    assert!(header.contains("tube_size=6 edge_words=\"\""));
    assert!(
        header.contains("Properties=species:S:1:pos:R:3:source_row:I:1:neighbors:I:4:motif:I:1")
    );
    let sheet = Frames::new(xyz.as_bytes()).nth(1).unwrap().unwrap();
    let original = Frames::new(input.as_bytes()).nth(1).unwrap().unwrap();
    assert_eq!(sheet.cell, [None; 3]);
    assert_eq!(sheet.atoms, original.atoms[1..]);
    let whole = Frames::new(xyz.as_bytes()).nth(2).unwrap().unwrap();
    assert_eq!(whole.atoms, sheet.atoms);
    let original = Frames::new(aligned.as_slice()).nth(2).unwrap().unwrap();
    assert_eq!(original.atoms[3].pos[0], 8.6);
    assert!(
        xyz.lines()
            .nth(4)
            .unwrap()
            .starts_with("C 1.40000 0.00000 0.00000 2 ")
    );
}
