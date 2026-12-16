//! End-to-end contracts for both ends of a tube, including rejected rims.
mod common;

use edge_analysis::{Frames, Rim, analyze};

fn report(args: &[&str]) -> String {
    common::run(include_bytes!("fixtures/rims.xyz"), args, true).edges
}

#[test]
fn edge_report_marks_provisional_configurations_and_chiral_indices() {
    assert_eq!(report(&[]), include_str!("fixtures/rims.txt"));
}

#[test]
fn pentagon_is_reported_once_and_only_on_its_own_rim() {
    let frame = Frames::new(include_bytes!("fixtures/rims.xyz").as_slice())
        .next_after(1)
        .unwrap()
        .unwrap();
    let data = analyze(&frame, 1.85).unwrap();
    let [Rim::InterfaceDefect { rings }, Rim::Valid { .. }] = data.rims.as_slice() else {
        panic!("expected a pentagon and an intact opposite end");
    };
    assert_eq!(rings, &[vec![2, 3, 9, 52, 51]]);
    assert!(!data.edge_report(0).unwrap().valid());
    assert!(data.edge_report(1).unwrap().valid());
}

#[test]
fn unresolved_frame_has_one_placeholder() {
    let result = report(&["-r", "0,0,1", "--cutoff", "0.5"]);
    let fields = result
        .lines()
        .nth(1)
        .unwrap()
        .split_whitespace()
        .collect::<Vec<_>>();
    assert_eq!(
        fields,
        [
            "100", "None", "None", "None", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0"
        ]
    );
    assert_eq!(result.lines().count(), 2);
}

#[test]
fn a_dangling_hexagon_invalidates_only_its_own_rim() {
    let frame = Frames::new(include_bytes!("fixtures/rims.xyz").as_slice())
        .next_after(2)
        .unwrap()
        .unwrap();
    let data = analyze(&frame, 1.85).unwrap();
    let [Rim::FourOuter { groups }, Rim::Valid { .. }] = data.rims.as_slice() else {
        panic!("expected a dangling hexagon and an intact opposite end");
    };
    assert_eq!(groups, &[[72, 73, 74, 75]]);
    assert!(!data.edge_report(0).unwrap().valid());
    assert!(data.edge_report(1).unwrap().valid());
}
