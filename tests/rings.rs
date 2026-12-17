//! Interface membership, persistence and the ordered CLI report.
use edge_analysis::{Analyzer, Frame, Frames, InterfaceRings, RingLifetime, RingTime, RingTracker};
use std::fmt::Write as _;
use std::fs;
use std::num::NonZeroUsize;
use std::process::{self, Command};

fn fixture(i: usize) -> Frame {
    Frames::new(include_bytes!("fixtures/rims.xyz").as_slice())
        .next_after(i)
        .unwrap()
        .unwrap()
}

#[test]
fn exposed_hexagons_and_interface_defects_are_counted_once_on_both_ends() {
    let mut analyzer = Analyzer::default();
    for (i, count) in [15, 15, 21, 22].into_iter().enumerate() {
        let (analysis, rings) = analyzer.analyze_with_rings(&fixture(i), 1.85).unwrap();
        assert_eq!(rings.atom_ids().len(), count);
        let faces = rings.atom_ids().filter(|r| r.len() == 6).count();
        // The two longer strips have buried hexagons on the tube wall.
        assert_eq!(analysis.hexagons - faces, [0, 0, 5, 2][i]);
        assert_eq!(faces, count - usize::from(i == 1));
        assert!(rings.atom_ids().all(|ids| ids.is_sorted() && ids[0] > 1));
        if i == 1 {
            assert!(rings.atom_ids().any(|ids| ids == [2, 3, 9, 51, 52]));
        }
        if i == 2 {
            assert!(rings.atom_ids().any(|ids| ids.ends_with(&[72, 73, 74, 75])));
        }
    }
}

#[test]
fn identities_follow_atom_sets_through_reordering_and_topology_reuse() {
    let mut frame = fixture(1);
    let mut analyzer = Analyzer::default();
    frame.atom_ids = Some((101..).take(frame.atoms.len()).collect());
    let (_, original) = analyzer.analyze_with_rings(&frame, 1.85).unwrap();
    frame.atoms.reverse();
    frame.atom_ids.as_mut().unwrap().reverse();
    let (_, reordered) = analyzer.analyze_with_rings(&frame, 1.85).unwrap();
    assert_eq!(original, reordered);

    // Replacing an atom in the pentagon leaves connectivity identical.
    frame.atom_ids.as_mut().unwrap()[0] = 1000;
    let (_, changed) = analyzer.analyze_with_rings(&frame, 1.85).unwrap();
    let mut tracker = RingTracker::default();
    for (frame, timestep, rings) in [
        (0, -10, InterfaceRings::default()),
        (2, -3, original),
        (5, 5, reordered),
        (8, 21, changed),
        (11, 34, InterfaceRings::default()),
    ] {
        tracker.observe(RingTime { frame, timestep }, rings);
    }
    let periods = tracker.finish(NonZeroUsize::MIN);
    assert_eq!(periods.len(), 16);
    let (a, b) = (&periods[0], &periods[1]);
    assert_eq!(a.atom_ids, [102, 103, 109, 151, 152]);
    assert_eq!(
        a.start,
        RingTime {
            frame: 2,
            timestep: -3
        }
    );
    assert_eq!(
        a.last_seen,
        RingTime {
            frame: 5,
            timestep: 5
        }
    );
    assert_eq!(a.samples, 2);
    assert_eq!(a.disappeared, Some(b.start));
    assert_ne!(a.id, b.id);
    assert_eq!(b.atom_ids, [102, 103, 109, 151, 1000]);
    assert_eq!(
        b.start,
        RingTime {
            frame: 8,
            timestep: 21
        }
    );
    assert_eq!(b.last_seen, b.start);
    assert_eq!(
        b.disappeared,
        Some(RingTime {
            frame: 11,
            timestep: 34
        })
    );
    assert!(
        periods[2..]
            .iter()
            .all(|period| period.size() == 6 && period.samples == 3)
    );

    frame.atom_ids.as_mut().unwrap().pop();
    assert_eq!(
        analyzer.analyze_with_rings(&frame, 1.85).unwrap_err(),
        "invalid_atom_ids"
    );
    // Restoring the length with another atom's ID still violates
    // the injectivity required by the ring key.
    frame.atom_ids.as_mut().unwrap().push(1000);
    assert_eq!(
        analyzer.analyze_with_rings(&frame, 1.85).unwrap_err(),
        "invalid_atom_ids"
    );
}

fn closed_periods(sightings: &[usize], last: usize, k: usize) -> Vec<RingLifetime> {
    let mut analyzer = Analyzer::default();
    let pentagon = fixture(1);
    let mut tracker = RingTracker::default();
    for frame in 0..=last {
        let rings = if sightings.contains(&frame) {
            analyzer.analyze_with_rings(&pentagon, 1.85).unwrap().1
        } else {
            InterfaceRings::default()
        };
        let timestep = (frame as i128).pow(2); // Irregular sampling.
        tracker.observe(RingTime { frame, timestep }, rings);
    }
    tracker.finish(NonZeroUsize::new(k).unwrap())
}

#[test]
fn only_confirmed_boundary_closures_exclude_the_entire_ring() {
    // The miss at 2 is bridged. Even the completed return at 7 is excluded.
    assert!(closed_periods(&[0, 1, 3, 4, 7, 8], 10, 2).is_empty());

    // Lone sightings at either endpoint cannot confirm closure.
    let periods = closed_periods(&[0, 2, 3, 6], 6, 2);
    assert_eq!(periods.len(), 15);
    assert_eq!((periods[0].start.frame, periods[0].end().frame), (2, 4));
    assert_eq!(periods, closed_periods(&[2, 3], 6, 2));
}

#[test]
fn omitting_a_ring_at_both_boundaries_keeps_other_ids_and_their_periods() {
    let mut analyzer = Analyzer::default();
    let mut tracker = RingTracker::default();
    let mut tube = fixture(1);
    // Changing only the fifth atom gives two pentagons sharing four atoms.
    // The original is closed at both ends and also during frames 4 and 5.
    tube.atom_ids = Some((1..=tube.atoms.len() as u64).collect());
    for (frame, atom) in [52, 52, 1000, 1000, 52, 52, 1000, 1000, 52, 52]
        .into_iter()
        .enumerate()
    {
        tube.atom_ids.as_mut().unwrap()[51] = atom;
        let (_, rings) = analyzer.analyze_with_rings(&tube, 1.85).unwrap();
        tracker.observe(
            RingTime {
                frame,
                timestep: frame as i128,
            },
            rings,
        );
    }
    let periods = tracker.finish(NonZeroUsize::new(2).unwrap());
    assert_eq!(periods.len(), 2);
    for (r, start) in periods.iter().zip([2, 6]) {
        assert_eq!(r.atom_ids, [2, 3, 9, 51, 1000]);
        assert_eq!(r.id, 16); // The first frame registered 15 other IDs.
        assert_eq!((r.start.frame, r.end().frame), (start, start + 2));
    }
}

#[test]
fn confirmed_gaps_split_closed_periods_and_preserve_ring_identity() {
    let sightings = [1, 2, 3, 7, 8, 9, 10];
    let periods = closed_periods(&sightings, 14, 2);
    assert_eq!(periods, closed_periods(&sightings, 14, 3));
    assert_eq!(periods.len(), 30);
    let (a, b) = (&periods[0], &periods[1]);
    assert_eq!((a.size(), b.size()), (5, 5));
    assert_eq!(a.id, b.id);
    assert_eq!((a.start.frame, a.last_seen.frame, a.samples), (1, 3, 3));
    assert_eq!(
        a.disappeared,
        Some(RingTime {
            frame: 4,
            timestep: 16
        })
    );
    assert_eq!((b.start.frame, b.last_seen.frame, b.samples), (7, 10, 4));
    assert_eq!(b.disappeared.unwrap().frame, 11);
    assert_eq!(b.end().timestep, 121);
    assert!(periods.windows(2).all(|pair| {
        let order = |r: &RingLifetime| (r.size(), r.start.frame, r.id);
        order(&pair[0]) < order(&pair[1])
    }));
    // At k=4 the first three sightings never confirm a ring.
    let strict = closed_periods(&sightings, 14, 4);
    assert_eq!(strict.len(), 15);
    assert_eq!(&strict[0], b);
}

#[test]
fn an_unfinished_return_excludes_earlier_completed_periods() {
    let sightings = [1, 2, 3, 5, 6, 9, 10];
    // Through frame 9 the return is unconfirmed. At 10 it closes the
    // ring, and a single miss at 11 is insufficient to open it again.
    let periods = closed_periods(&sightings, 9, 2);
    assert_eq!(periods.len(), 15);
    for r in periods {
        assert_eq!((r.start.frame, r.last_seen.frame, r.samples), (1, 6, 5));
        assert_eq!(r.disappeared.unwrap().frame, 7);
        assert_eq!(r.selection_end.frame, 9);
    }
    assert!(closed_periods(&sightings, 10, 2).is_empty());
    assert!(closed_periods(&sightings, 11, 2).is_empty());
    assert_eq!(closed_periods(&sightings, 12, 2).len(), 30);
}

#[test]
fn alternating_noise_requires_a_final_confirmed_opening() {
    let sightings = [1, 3, 5, 6, 8, 10];
    assert!(closed_periods(&sightings, 4, 2).is_empty());
    assert!(closed_periods(&sightings, 11, 2).is_empty());
    let periods = closed_periods(&sightings, 12, 2);
    assert_eq!(periods.len(), 15);
    let r = &periods[0];
    assert_eq!((r.start.frame, r.last_seen.frame, r.samples), (5, 10, 4));
    assert_eq!(
        r.end(),
        RingTime {
            frame: 11,
            timestep: 121
        }
    );
}

#[test]
fn an_isolated_return_cancels_a_pending_opening() {
    let sightings = [1, 2, 3, 6, 10, 11];
    // At k=3 the two misses before frame 6 are bridged. Frames 7–9
    // confirm opening and two later sightings cannot close it again.
    assert!(closed_periods(&sightings, 8, 3).is_empty());
    let periods = closed_periods(&sightings, 14, 3);
    assert_eq!(periods.len(), 15);
    let r = &periods[0];
    assert_eq!((r.start.frame, r.last_seen.frame, r.samples), (1, 6, 4));
    assert_eq!(r.disappeared.unwrap().frame, 7);
}

// Write the same geometry in two formats, with opposite atom order and
// explicit atom IDs distinct from the input positions in either file.
fn snapshot(frame: &Frame, time: i64, xyz: bool) -> String {
    let n = frame.atoms.len();
    let mut out = if xyz {
        format!(
            "{n}\ntimestep={time} Properties=species:S:1:pos:R:3:id:I:1 {}\n",
            " ".repeat(550_000)
        )
    } else {
        format!(
            "ITEM: TIMESTEP\n{time}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS ff ff ff\n0 50\n0 50\n0 50\nITEM: ATOMS element x y z id\n"
        )
    };
    for i in 0..n {
        let index = if xyz { i } else { n - i - 1 };
        let atom = &frame.atoms[index];
        let [x, y, z] = atom.pos;
        writeln!(out, "{} {x} {y} {z} {}", atom.species, 1000 + index).unwrap();
    }
    out
}

#[test]
fn cli_merges_batches_and_files_before_filtering() {
    let path = std::env::temp_dir().join(format!("edge-rings-{}", process::id()));
    fs::create_dir(&path).unwrap();
    let frame = fixture(1);
    let first = "0\ntimestep=80\n0\ntimestep=90\n".to_owned()
        + &snapshot(&frame, 100, true)
        + &snapshot(&frame, 110, true);
    let mut second = snapshot(&frame, 0, false) + &snapshot(&frame, 7, false);
    for time in [10, 20, 30, 40] {
        second += &snapshot(&Frame::default(), time, false);
    }
    fs::write(path.join("first"), first).unwrap();
    fs::write(path.join("second"), second).unwrap();

    let report = |threads: &str, args: &[&str]| {
        let result = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
            .current_dir(&path)
            .args(["-i", "first", "second", "-t", threads])
            .args(args)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let banner = String::from_utf8(result.stdout).unwrap();
        assert_eq!(banner.matches("E D G E   A N A L Y S I S").count(), 1);
        assert!(banner.contains("  Duplicate frames    1\n"));
        assert!(result.stderr.is_empty());
        assert!(path.join("edge_info.txt").is_file());
        fs::read_to_string(path.join("edge_rings.txt")).unwrap()
    };
    let all = report("1", &[]);
    assert_eq!(all, report("4", &["--min-ring-samples", "3"]));
    // With stride two the first selected miss after closure is at 130.
    // Misses beyond the selected range cannot confirm opening.
    assert_eq!(
        all.replace(" 120\n", " 130\n"),
        report("4", &["-r", "0,8,2"])
    );
    let empty = "# id size start_timestep end_timestep\n";
    assert_eq!(report("4", &["-r", "0,4,2"]), empty);
    assert_eq!(report("4", &["-r", "0,6,2"]), empty);
    assert_eq!(report("4", &["-r", "2,8,2"]), empty);
    assert_eq!(report("4", &["--min-ring-samples", "4"]), empty);
    fs::remove_dir_all(path).unwrap();

    assert_eq!(all.lines().count(), 16);
    for (i, line) in all.lines().skip(1).enumerate() {
        let fields: Vec<_> = line.split_whitespace().collect();
        assert_eq!(fields.len(), 4);
        assert_eq!(fields[1], if i == 0 { "5" } else { "6" });
        assert_eq!(&fields[2..], ["100", "120"]);
    }
}

#[test]
fn defect_means_weight_each_retained_id_once_across_reclosures() {
    let path = std::env::temp_dir().join(format!("edge-defect-means-{}", process::id()));
    fs::create_dir(&path).unwrap();
    let frame = fixture(1);
    // The pentagon contains atom 1001. Changing its ID for the middle
    // closure creates a second history of the same size.
    let gap = |step| snapshot(&Frame::default(), step, false);
    let input = [
        gap(0),
        snapshot(&frame, 1, false),
        gap(3),
        snapshot(&frame, 6, false).replace(" 1001\n", " 9001\n"),
        gap(12),
        snapshot(&frame, 21, false),
        gap(22),
    ]
    .concat();
    fs::write(path.join("input"), input).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
        .current_dir(&path)
        .args(["input", "--min-ring-samples", "1"])
        .output()
        .unwrap();
    fs::remove_dir_all(path).unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let stdout = String::from_utf8(result.stdout).unwrap();
    let (_, summary) = stdout.split_once("Mean times in timesteps").unwrap();
    let rows = summary.split_whitespace().collect::<Vec<_>>().join(" ");
    // ID A is closed for 2 + 1 and open for 18. ID B is closed for 6
    // and has no intervening open gap.
    assert!(rows.contains("5 3 2 9 4.50 13.50 Rings retained"), "{rows}");
}
