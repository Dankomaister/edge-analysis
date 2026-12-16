//! Compare compact counts with per-atom annotations on the synthetic tubes.
use edge_analysis::{AtomType, Frames, KleinType, Rim, analyze, lattice::Edge};

const INPUT: &[u8] = include_bytes!("fixtures/rims.xyz");

#[test]
fn klein_display_matches_the_human_readable_name() {
    for (kind, name) in [
        (KleinType::Zigzag, "Klein zigzag"),
        (KleinType::Armchair, "Klein armchair"),
        (KleinType::ProtrudingHexagon, "Klein protruding hexagon"),
    ] {
        assert_eq!(kind.name(), name);
        assert_eq!(kind.to_string(), name.to_lowercase().replace(' ', "_"));
    }
}

#[test]
fn klein_site_keeps_its_hexagon_partners_and_attachment() {
    let frame = Frames::new(INPUT).next().unwrap().unwrap();
    let data = analyze(&frame, 1.85).unwrap();
    let atoms = data.rim_atoms(0).unwrap();
    let tip = &atoms[13];
    assert_eq!(tip.atom_row, 52);
    assert_eq!(tip.klein, Some(KleinType::ProtrudingHexagon));
    assert_eq!(tip.site.kind, Some(AtomType::Hexagon));
    assert_eq!(
        tip.site.partners.map(|p| p.map(|i| atoms[i].atom_row)),
        [Some(51), Some(53)]
    );
    assert_eq!(tip.attached_rows, [54]);

    let Rim::Valid { edge, .. } = &data.rims[0] else {
        panic!("expected a valid rim")
    };
    let motifs = edge.motifs().unwrap();
    assert_eq!(motifs[tip.site.motif].positions, [12, 13, 14]);
    // The anti-armchair pair spans the starting point of the rim.
    assert_eq!(motifs[atoms[0].site.motif].positions, [15, 0]);
}

#[test]
fn inconsistent_configuration_runs_or_rim_atoms_prevent_a_valid_report() {
    let frame = Frames::new(INPUT).next().unwrap().unwrap();
    for edit in 0..3 {
        let mut data = analyze(&frame, 1.85).unwrap();
        let Rim::Valid { edge, runs, atoms } = &mut data.rims[0] else {
            panic!("expected a valid rim")
        };
        match edit {
            // Same number of steps but a different sequence of turns.
            0 => *edge = Edge::from_labels(&[0; 8]).unwrap(),
            1 => runs.rotate_left(1),
            _ => atoms.truncate(14),
        }
        assert!(data.edge_report(0).is_none());
        assert!(data.rim_atoms(0).is_none());
        assert!(data.outer_edge_check(0).is_none());
    }
}

#[test]
fn outer_counts_match_the_compact_report() {
    let mut valid = 0;
    let mut klein_sites = 0;
    for frame in Frames::new(INPUT) {
        let frame = frame.unwrap();
        let data = analyze(&frame, 1.85).unwrap();
        assert_eq!(data.tube_size(), frame.atoms.len() - 1); // Exclude Fe.
        for index in 0..data.rims.len() {
            let report = data.edge_report(index).unwrap();
            assert_eq!(report.tube_size, data.tube_size());
            assert_eq!(report.tube_size_clean, data.tube_size_clean());
            let counts = data.outer_edge_check(index);
            if !report.valid() {
                // Both rejected rims in this fixture have a provisional edge configuration.
                assert!(report.configuration.is_some());
                assert_eq!(report.length(), 0);
                assert!(counts.is_none());
                assert!(data.rim_atoms(index).is_none());
                continue;
            }

            valid += 1;
            let counts = counts.unwrap();
            assert_eq!(counts.difference(), 0);
            assert_eq!(counts.outer_edge_atoms, report.length());
            assert_eq!(counts.zigzag_sites, report.atoms.zigzag);
            assert_eq!(2 * counts.armchair_pairs, report.atoms.armchair);
            assert_eq!(3 * counts.protruding_hexagons, report.atoms.hexagon);

            let atoms = data.rim_atoms(index).unwrap();
            assert_eq!(atoms.len(), 2 * report.length());
            let count = |kind| atoms.iter().filter(|a| a.klein == Some(kind)).count();
            assert_eq!(count(KleinType::Zigzag), report.klein.zigzag);
            assert_eq!(count(KleinType::Armchair), report.klein.armchair);
            assert_eq!(count(KleinType::ProtrudingHexagon), report.klein.hexagon);
            klein_sites += report.klein.zigzag + report.klein.armchair + report.klein.hexagon;
        }
    }
    assert_eq!(valid, 6);
    assert_eq!(klein_sites, 17);
}
