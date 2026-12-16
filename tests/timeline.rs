//! Duplicate detection and the continuous clock run before frame selection.
use edge_analysis::{Frame, Frames, trajectory::Format};

#[test]
fn continuous_time_keeps_raw_intervals_and_observes_skipped_frames() {
    // Includes an irregular interval before a reset, and a duplicate.
    let mut input = String::new();
    for step in [100, 105, 117, 0, 3, 3, 7] {
        input.push_str(&format!("1\ntimestep={step}\nFe 0 0 0\n"));
    }
    let mut frames = Frames::new(input.as_bytes());
    let mut frame = Frame::default();
    let mut times = Vec::new();
    while frames.read_into(&mut frame).unwrap() {
        times.push(frames.timeline().last().unwrap());
    }
    // The restart at 0 repeats 117. The interval from 0 to 3 survives,
    // even though the previous sampling interval was 12 steps.
    assert_eq!(times, [100, 105, 117, 120, 124]);
    assert_eq!(frames.timeline().duplicates(), 2);
    assert_eq!(frames.timeline().source_count(), 7);
    let mut frames = Frames::new(input.as_bytes());
    assert_eq!(frames.next_after(4).unwrap().unwrap().timestep, Some(7));
    assert_eq!(frames.timeline().last(), Some(124));

    let mut plain = Frames::new(&b"0\n\n0\n\n0\n\n"[..]);
    assert!(plain.next_after(2).unwrap().unwrap().timestep.is_none());
    assert_eq!(plain.timeline().last(), Some(2));
}

#[test]
fn restart_requires_exact_species_positions_and_periodic_cell() {
    // The restart changes atom order and auxiliary data but preserves geometry.
    // The separate changed frames test multiplicity, Fe motion, species,
    // a new period and an identical snapshot at a later raw step.
    let mut input = String::new();
    for (time, width, atoms) in [
        (900, 20, "C 1 0 0 1\nC 1 0 0 2\nFe 3 0 0 3"),
        (0, 20, "Fe 3 0 0 33\nC 1.0 0 0 22\nC 1 0 0 11"),
        (0, 20, "Fe 3 0 0\nFe 3 0 0\nC 1 0 0"),
        (0, 20, "Fe 3 0 0\nFe 3.00000001 0 0\nC 1 0 0"),
        (0, 20, "Fe 3 0 0\nFe 3.00000001 0 0\nN 1 0 0"),
        (0, 21, "Fe 3 0 0\nFe 3.00000001 0 0\nN 1 0 0"),
        (5, 21, "Fe 3 0 0\nFe 3.00000001 0 0\nN 1 0 0"),
    ] {
        input.push_str(&format!(
            "3\ntimestep={time} Lattice=\"{width} 0 0 0 20 0 0 0 20\"\n{atoms}\n"
        ));
    }
    let mut frames = Frames::new(input.as_bytes());
    let first = frames.next().unwrap().unwrap();
    assert_eq!(first.timestep, Some(900));
    assert_eq!(first.atoms[0].species, "C");
    let mut times = Vec::new();
    while let Some(item) = frames.next() {
        item.unwrap();
        times.push(frames.timeline().last().unwrap());
    }
    assert_eq!(times, [901, 902, 903, 904, 909]);
    assert_eq!(frames.timeline().duplicates(), 1);
}

#[test]
fn missing_timestamps_only_allow_removal_at_a_file_join() {
    let source = b"1\n\nC 1 2 3\n1\n\nC 1 2 3\n";
    let mut first = Frames::new(&source[..]);
    assert_eq!(first.by_ref().count(), 2);
    let mut second = Frames::new(&source[..]).with_timeline(first.timeline());
    let retained = second.next().unwrap().unwrap();
    assert_eq!(retained.timestep, None);
    assert!(second.next().is_none());
    assert_eq!(second.timeline().source_count(), 4);
    assert_eq!(second.timeline().next_index(), 3);
    assert_eq!(second.timeline().last(), Some(2));
    assert_eq!(second.timeline().duplicates(), 1);
}

#[test]
fn restart_copies_preserve_the_atom_id_at_each_cartesian_position() {
    let mut input = String::new();
    for (time, atoms) in [
        (10, "C 0 0 0 7\nC 1 0 0 8"),
        (0, "C 1 0 0 8\nC 0 0 0 7"), // same IDs, reordered
        (0, "C 1 0 0 7\nC 0 0 0 8"), // IDs swapped between positions
        (0, "C 1 0 0 7\nC 0 0 0 9"), // replacement at the same position
    ] {
        input.push_str(&format!(
            "2\ntimestep={time} Properties=species:S:1:pos:R:3:id:I:1\n{atoms}\n"
        ));
    }
    input.push_str("2\ntimestep=0\nC 1 0 0\nC 0 0 0\n");
    let mut frames = Frames::new(input.as_bytes());
    let retained: Vec<_> = frames
        .by_ref()
        .map(|frame| frame.unwrap().atom_ids)
        .collect();
    assert_eq!(
        retained,
        [Some(vec![7, 8]), Some(vec![7, 8]), Some(vec![7, 9]), None]
    );
    assert_eq!(frames.timeline().duplicates(), 1);
}

#[test]
fn empty_snapshots_still_record_changes_to_the_id_declaration() {
    let plain = "0\ntimestep=10\n";
    let ids = "0\ntimestep=10 Properties=id:I:1:species:S:1:pos:R:3\n";
    let input = format!("{plain}{ids}{ids}{plain}");
    let mut frames = Frames::new(input.as_bytes());
    let retained: Vec<_> = frames.by_ref().map(|f| f.unwrap().atom_ids).collect();
    assert_eq!(retained, [None, Some(vec![]), None]);
    assert_eq!(frames.timeline().duplicates(), 1);
    assert_eq!(frames.timeline().last(), Some(12));
}

#[test]
fn header_only_updates_forget_geometry_and_keep_full_timestamp_differences() {
    let input = format!("1\ntimestep={}\nC 1 2 3\n", i64::MIN);
    let mut first = Frames::new(input.as_bytes());
    first.next().unwrap().unwrap();
    let mut timeline = first.timeline();
    assert!(timeline.advance_header(Format::Lammps, "bad").is_err());
    assert_eq!(timeline.next_index(), 1);
    timeline
        .advance_header(Format::Lammps, &i64::MAX.to_string())
        .unwrap();

    // The intervening header carries no geometry. Even an exact repeat of
    // the first frame must be retained, and the previous interval exceeds i64.
    let mut rest = Frames::new(input.as_bytes()).with_timeline(timeline);
    rest.next().unwrap().unwrap();
    let mut timeline = rest.timeline();
    let interval = i128::from(i64::MAX) - i128::from(i64::MIN);
    assert_eq!(timeline.last(), Some(i128::from(i64::MAX) + interval));
    timeline.advance_header(Format::Xyz, "untimed").unwrap();
    assert_eq!(timeline.last(), Some(i128::from(i64::MAX) + 2 * interval));
    assert_eq!(timeline.next_index(), 4);
    assert_eq!(timeline.duplicates(), 0);
}
