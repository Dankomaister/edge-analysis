//! The classifier is usable without a trajectory, atom positions or bond counts.
use edge_analysis::{
    AtomSite,
    AtomType::{Armchair, Hexagon, Other, Zigzag},
    MotifType::{
        AntiArmchairPair, AntiZigzagSite, ProtrudingHexagon, RecessedHexagon, ThreefoldRun,
        TwofoldRun,
    },
    classify_atoms, classify_motifs,
    lattice::Edge,
};

fn labels(configuration: &str) -> Vec<u8> {
    configuration.bytes().map(|b| b - b'0').collect()
}

#[test]
fn motif_names_and_atom_labels_for_each_group_size() {
    for (configuration, outer, inner, label) in [
        ("0", "zigzag_site", "anti_zigzag_site", "Z"),
        ("01", "armchair_pair", "anti_armchair_pair", "A"),
        ("021", "protruding_hexagon", "recessed_hexagon", "H"),
        ("0321", "twofold_run", "threefold_run", "other"),
    ] {
        let motifs = classify_motifs(&labels(configuration)).unwrap();
        assert_eq!(motifs.len(), 2);
        for motif in motifs {
            assert_eq!(motif.positions.len(), configuration.len());
            if motif.mesh_degree == 2 {
                assert_eq!(motif.kind.to_string(), outer);
                assert_eq!(motif.kind.atom_type().unwrap().to_string(), label);
            } else {
                assert_eq!(motif.kind.to_string(), inner);
                assert_eq!(motif.kind.atom_type(), None);
            }
        }
    }
}

#[test]
fn uniform_and_alternating_lattice_vector_labels() {
    for i in 0..6 {
        let sites = classify_atoms(&[i; 10]).unwrap();
        assert_eq!(sites.len(), 20);
        for (p, s) in sites.iter().enumerate() {
            assert_eq!(s.kind, (p % 2 == 1).then_some(Zigzag));
            assert_eq!(s.motif, p);
            assert_eq!(s.step, p / 2);
            assert_eq!(s.mesh_degree, if p % 2 == 0 { 3 } else { 2 });
            assert_eq!(s.partners, [None, None]);
        }
        let configuration = [i, (i + 1) % 6].repeat(8);
        let sites = classify_atoms(&configuration).unwrap();
        assert_eq!(sites.len(), 32);
        for block in sites.as_chunks::<4>().0 {
            assert_eq!(
                block.map(|s| s.kind),
                [None, Some(Armchair), Some(Armchair), None]
            );
            assert_eq!(block.map(|s| s.mesh_degree), [3, 2, 2, 3]);
        }
        assert_eq!(sites[0].partners, [Some(31), None]);
        assert_eq!(sites[31].partners, [None, Some(0)]);
    }
}

#[test]
fn vector_order_changes_motif_counts_even_at_fixed_chiral_indices() {
    for (configuration, indices, expected) in [
        // Count outer and inner atoms separately by motif size.
        ("01010101010", (6, 5), [[1, 10, 0], [1, 10, 0]]),
        ("00110010011", (6, 5), [[5, 6, 0], [5, 6, 0]]),
        ("000012100011", (6, 5), [[6, 6, 0], [7, 2, 3]]),
        ("00011000110010211", (8, 8), [[8, 6, 3], [7, 10, 0]]),
    ] {
        let edge = Edge::from_labels(&labels(configuration)).unwrap();
        assert_eq!(edge.chirality(), indices);
        let sites = edge.atom_sites().unwrap();
        let motifs = edge.motifs().unwrap();
        let outer = [Zigzag, Armchair, Hexagon]
            .map(|kind| sites.iter().filter(|s| s.kind == Some(kind)).count());
        let inner = [AntiZigzagSite, AntiArmchairPair, RecessedHexagon].map(|kind| {
            sites
                .iter()
                .filter(|s| s.kind.is_none() && motifs[s.motif].kind == kind)
                .count()
        });
        assert_eq!([outer, inner], expected, "{configuration}");
        assert_eq!(
            sites.iter().filter(|s| s.kind.is_some()).count(),
            configuration.len()
        );
        let bonds = |d| {
            sites
                .iter()
                .filter(|s| s.mesh_degree == d && s.partners[1].is_some())
                .count()
        };
        assert_eq!(bonds(2), bonds(3));
    }
}

#[test]
fn changing_the_starting_step_and_rotating_the_basis_preserves_motifs() {
    for configuration in ["021", "0321", "00011000110010211", "0000012110101105021"] {
        let original = labels(configuration);
        let sites = classify_atoms(&original).unwrap();
        let motifs = classify_motifs(&original).unwrap();
        for first_step in 0..original.len() {
            let mut labels = original.clone();
            labels.rotate_left(first_step);
            let offset = sites.iter().position(|s| s.step == first_step).unwrap();
            let n = sites.len();
            let mut expected = motifs.clone();
            for motif in &mut expected {
                for position in &mut motif.positions {
                    *position = (*position + n - offset) % n;
                }
            }
            expected.sort_by_key(|motif| motif.positions[0]);
            for _ in 0..6 {
                assert_eq!(classify_motifs(&labels).unwrap(), expected);
                let shifted = classify_atoms(&labels).unwrap();
                assert_eq!(shifted.len(), n);
                for (p, site) in shifted.iter().enumerate() {
                    let old = sites[(p + offset) % n];
                    let new = AtomSite {
                        step: (old.step + labels.len() - first_step) % labels.len(),
                        motif: expected
                            .iter()
                            .position(|m| m.positions.contains(&p))
                            .unwrap(),
                        partners: old.partners.map(|q| q.map(|i| (i + n - offset) % n)),
                        ..old
                    };
                    assert_eq!(*site, new);
                }
                for label in &mut labels {
                    *label = (*label + 1) % 6;
                }
            }
        }
    }
}

#[test]
fn only_the_protruding_hexagon_gets_h_when_adjacent_to_a_recessed_hexagon() {
    let configuration = labels("102");
    let motifs = classify_motifs(&configuration).unwrap();
    assert_eq!(motifs.len(), 2);
    assert_eq!(motifs[0].kind, ProtrudingHexagon);
    assert_eq!(motifs[0].positions, [2, 3, 4]);
    assert_eq!(motifs[1].kind, RecessedHexagon);
    assert_eq!(motifs[1].positions, [5, 0, 1]);
    let sites = classify_atoms(&configuration).unwrap();
    assert_eq!(sites.len(), 6);
    for (p, s) in sites.iter().enumerate() {
        assert_eq!(s.kind, (2..=4).contains(&p).then_some(Hexagon));
        assert_eq!(s.motif, [1, 1, 0, 0, 0, 1][p]);
        assert_eq!(s.mesh_degree, [3, 3, 2, 2, 2, 3][p]);
    }
    assert_eq!(sites[0].partners, [Some(5), Some(1)]);
}

#[test]
fn longer_motifs_stay_intact_across_the_starting_point() {
    let motifs = classify_motifs(&labels("0321")).unwrap();
    assert_eq!(motifs.len(), 2);
    assert_eq!(motifs[0].kind, TwofoldRun);
    assert_eq!(motifs[0].positions, [1, 2, 3, 4]);
    assert_eq!(motifs[1].kind, ThreefoldRun);
    assert_eq!(motifs[1].positions, [5, 6, 7, 0]);
    assert!(
        classify_atoms(&labels("0321"))
            .unwrap()
            .iter()
            .all(|s| s.kind == (s.mesh_degree == 2).then_some(Other))
    );
}

#[test]
fn reject_configurations_that_cannot_trace_a_balanced_rim() {
    assert!(classify_atoms(&[]).is_none());
    assert!(classify_atoms(&[6]).is_none());
    assert!(classify_motifs(&[]).is_none());
    assert!(classify_motifs(&[6]).is_none());
    for configuration in [
        "05432103",           // balanced, but zero translation
        "0123450",            // a full extra turn
        "001105113201101045", // two steps with no exposed sides
    ] {
        assert!(Edge::from_labels(&labels(configuration)).is_some());
        assert!(classify_atoms(&labels(configuration)).is_none());
        assert!(classify_motifs(&labels(configuration)).is_none());
    }
}
