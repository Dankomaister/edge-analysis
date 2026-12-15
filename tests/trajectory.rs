//! End-to-end contracts for both ends of a tube, including rejected rims.
mod common;
use common::report;
use edge_analysis::{Frames, Rim, analyze};

#[test]
fn compact_and_detailed_reports_match_the_original_analysis() {
    assert_eq!(report(&[]), include_str!("fixtures/rims.txt"));
    assert_eq!(report(&["--csv"]), include_str!("fixtures/rims.csv"));
}

#[test]
fn summary_excludes_provisional_words_and_breaks_ties_by_word() {
    assert_eq!(
        report(&["--summary"]),
        concat!(
            "sequence,L,n,m,occurrences,first_frame,first_rim\n",
            "0000000,7,7,0,2,0,2\n",
            "00101010101,11,6,5,2,3,1\n",
            "00000051,8,7,0,1,0,1\n",
            "0101010101,10,5,5,1,2,2\n"
        )
    );
}

#[test]
fn pentagon_is_reported_once_and_only_on_its_own_rim() {
    assert_eq!(
        report(&["--defects"]),
        "frame,timestep,rim,ring,size,atom_rows\n1,110,1,1,5,2 3 9 52 51\n"
    );
    let checks = report(&["--check-outer"]);
    let rows: Vec<_> = checks.lines().skip(1).collect();
    assert_eq!(rows.len(), 8);
    assert_eq!(rows[0], "0,100,1,ok,8,5,0,1,0,8,0,pass");
    assert_eq!(rows[2], "1,110,1,interface_defect,,,,,,,,not_applicable");
    assert_eq!(rows[4], "2,120,1,four_outer,,,,,,,,not_applicable");
    assert_eq!(rows.iter().filter(|r| r.ends_with(",0,pass")).count(), 6);
}

#[test]
fn unresolved_frame_has_one_placeholder_and_no_atom_records() {
    let args = ["--frame", "0", "--cutoff", "0.5"];
    let result = report(&args);
    let fields = result
        .lines()
        .nth(1)
        .unwrap()
        .split_whitespace()
        .collect::<Vec<_>>();
    assert_eq!(
        fields,
        [
            "100", "None", "None", "None", "0", "0", "0", "0", "0", "0", "0", "0", "0"
        ]
    );
    assert_eq!(result.lines().count(), 2);
    for mode in ["--atoms", "--klein", "--summary", "--motifs", "--defects"] {
        assert_eq!(report(&[&args[..], &[mode]].concat()).lines().count(), 1);
    }
    let detailed = report(&[&args[..], &["--csv"]].concat());
    let row: Vec<_> = detailed.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(row.len(), 22);
    assert_eq!(row[..4], ["0", "100", "no_rim", "0"]);
    assert!(row[4..].iter().all(|v| v.is_empty()));
}

#[test]
fn four_outer_export_keeps_all_species_row_order_and_metadata() {
    let exported = report(&["--four-outer-xyz"]);
    let comment = exported.lines().nth(1).unwrap();
    assert!(comment.contains("frame=2 local_frame=2 continuous_timestep=120 timestep=120"));
    assert!(comment.ends_with("outer_rows=\"72 73 74 75\""));
    let expected = Frames::new(include_bytes!("fixtures/rims.xyz").as_slice())
        .next_after(2)
        .unwrap()
        .unwrap();
    let mut frames = Frames::new(exported.as_bytes());
    let actual = frames.next().unwrap().unwrap();
    assert!(frames.next().is_none());
    assert_eq!(actual.timestep, expected.timestep);
    assert_eq!(actual.cell, expected.cell);
    assert_eq!(actual.atoms, expected.atoms);
    assert!(matches!(
        analyze(&actual, 1.85).unwrap().rims.as_slice(),
        [Rim::FourOuter { .. }, Rim::Valid { .. }]
    ));
    assert!(report(&["--four-outer-xyz", "--frame", "0"]).is_empty());
}
