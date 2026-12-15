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
use std::process::Command;

fn labels(word: &str) -> Vec<u8> {
    word.bytes().map(|b| b - b'0').collect()
}

#[test]
fn uniform_and_alternating_words() {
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
        let word = [i, (i + 1) % 6].repeat(8);
        let sites = classify_atoms(&word).unwrap();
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
fn vector_order_matters_even_at_fixed_chirality() {
    for (word, expected) in [
        // [Z, A, H] and unlabeled members by threefold motif.
        ("01010101010", [[1, 10, 0], [1, 10, 0]]),
        ("00110010011", [[5, 6, 0], [5, 6, 0]]),
        ("000012100011", [[6, 6, 0], [7, 2, 3]]),
        ("00011000110010211", [[8, 6, 3], [7, 10, 0]]),
    ] {
        let edge = Edge::from_labels(&labels(word)).unwrap();
        let sites = edge.atom_sites().unwrap();
        let motifs = edge.motifs().unwrap();
        let exposed = [Zigzag, Armchair, Hexagon]
            .map(|kind| sites.iter().filter(|s| s.kind == Some(kind)).count());
        let unlabeled = [AntiZigzagSite, AntiArmchairPair, RecessedHexagon].map(|kind| {
            sites
                .iter()
                .filter(|s| s.kind.is_none() && motifs[s.motif].kind == kind)
                .count()
        });
        assert_eq!([exposed, unlabeled], expected, "{word}");
        assert_eq!(
            sites.iter().filter(|s| s.kind.is_some()).count(),
            word.len()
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
fn cuts_relabelings_and_long_runs() {
    for word in ["021", "0321", "00011000110010211", "0000012110101105021"] {
        let original = labels(word);
        let sites = classify_atoms(&original).unwrap();
        let motifs = classify_motifs(&original).unwrap();
        for cut in 0..original.len() {
            let mut labels = original.clone();
            labels.rotate_left(cut);
            let offset = sites.iter().position(|s| s.step == cut).unwrap();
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
                        step: (old.step + labels.len() - cut) % labels.len(),
                        motif: expected
                            .iter()
                            .position(|m| m.positions.contains(&p))
                            .unwrap(),
                        partners: old.partners.map(|q| q.map(|i| (i + n - offset) % n)),
                        ..old
                    };
                    assert_eq!(*site, new);
                }
                for d in &mut labels {
                    *d = (*d + 1) % 6;
                }
            }
        }
    }
}

#[test]
fn only_the_protruding_hexagon_gets_h_when_adjacent_to_a_recessed_hexagon() {
    let word = labels("102");
    let motifs = classify_motifs(&word).unwrap();
    assert_eq!(motifs.len(), 2);
    assert_eq!(motifs[0].kind, ProtrudingHexagon);
    assert_eq!(motifs[0].positions, [2, 3, 4]);
    assert_eq!(motifs[1].kind, RecessedHexagon);
    assert_eq!(motifs[1].positions, [5, 0, 1]);
    let sites = classify_atoms(&word).unwrap();
    assert_eq!(sites.len(), 6);
    for (p, s) in sites.iter().enumerate() {
        assert_eq!(s.kind, (2..=4).contains(&p).then_some(Hexagon));
        assert_eq!(s.motif, [1, 1, 0, 0, 0, 1][p]);
        assert_eq!(s.mesh_degree, [3, 3, 2, 2, 2, 3][p]);
    }
    assert_eq!(sites[0].partners, [Some(5), Some(1)]);
}

#[test]
fn longer_motifs_stay_intact_across_the_cut() {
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
fn reject_words_without_an_exposed_zero_turn_tube_walk() {
    assert!(classify_atoms(&[]).is_none());
    assert!(classify_atoms(&[6]).is_none());
    assert!(classify_motifs(&[]).is_none());
    assert!(classify_motifs(&[6]).is_none());
    for word in [
        "05432103",           // balanced, but zero translation
        "0123450",            // a full extra turn
        "001105113201101045", // valid lattice sum, but two zero-side turns
    ] {
        assert!(Edge::from_labels(&labels(word)).is_some());
        assert!(classify_atoms(&labels(word)).is_none());
        assert!(classify_motifs(&labels(word)).is_none());
    }
}

#[test]
fn sequence_command_keeps_supplied_cut_and_has_no_row_ids() {
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
            .args(args)
            .output()
            .unwrap()
    };
    let out = run(&["--sequence", "10"]);
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        concat!(
            "position,step,direction,next_direction,mesh_degree,atom_type,partner_positions,motif\n",
            "0,0,1,0,3,,1,1\n",
            "1,1,0,1,3,,0,1\n",
            "2,1,0,1,2,A,3,2\n",
            "3,1,0,1,2,A,2,2\n",
        )
    );
    for (args, groups) in [
        (
            ["--sequence", "10", "--motifs"],
            "1,anti_armchair_pair,3,2,0 1\n2,armchair_pair,2,2,2 3\n",
        ),
        (
            ["--motifs", "--sequence", "01"],
            "1,armchair_pair,2,2,1 2\n2,anti_armchair_pair,3,2,3 0\n",
        ),
    ] {
        let out = run(&args);
        assert!(out.status.success());
        assert_eq!(
            String::from_utf8(out.stdout).unwrap(),
            format!("motif,motif_type,mesh_degree,atom_count,positions\n{groups}")
        );
    }
    for args in [
        &["--sequence", ""][..],
        &["--sequence", "006"],
        &["--sequence", "0123450"],
        &["--sequence", "0123450", "--motifs"],
        &["--sequence", "10", "--summary"],
        &["--sequence", "10", "dump.xyz"],
        &["--frame", "0", "--sequence", "10"],
    ] {
        let out = run(args);
        assert!(!out.status.success() && out.stdout.is_empty());
    }
}
