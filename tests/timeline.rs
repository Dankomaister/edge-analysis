//! Duplicate detection and the continuous clock run before frame selection.
use edge_analysis::{Frame, Frames};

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
    // The restart reorders identical rows and changes auxiliary data.
    // The separate changed frames test multiplicity, Fe motion, species,
    // a new period and an identical snapshot at a later timestep.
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
