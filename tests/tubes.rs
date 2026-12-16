use edge_analysis::{
    Aligner, Analyzer, AtomType, KleinType, MotifType, Rim, analyze,
    xyz::{Atom, Frame},
};
use std::f64::consts::TAU;

/// Cut a strip from the honeycomb lattice and roll it without using the
/// analyzer's bond graph or lattice vector labels. Advancing (n,m) wraps once.
fn tube(n: i64, m: i64) -> Frame {
    let a = 1.42 * 3.0_f64.sqrt();
    let site = |u: f64, v: f64| (a * (u + v / 2.), -a * 3.0_f64.sqrt() * v / 2.);
    let (cx, cy) = site(n as f64, m as f64);
    let c = cx.hypot(cy);
    let r = c / TAU;
    let mut atoms = Vec::new();
    for i in 0..n {
        for j in -30..30 {
            for offset in [0., 1. / 3.] {
                let (x, y) = site(i as f64 + offset, f64::from(j) + offset);
                let z = (cx * y - cy * x) / c;
                if (-0.01..20.).contains(&z) {
                    let t = (cx * x + cy * y) / (c * r);
                    atoms.push(Atom {
                        species: "C".into(),
                        pos: [r * t.cos(), r * t.sin(), z],
                    });
                }
            }
        }
    }
    Frame {
        atoms,
        atom_ids: None,
        timestep: None,
        cell: [None; 3],
    }
}

fn check(frame: &Frame, indices: (i64, i64), configuration: &str) {
    let rims = analyze(frame, 1.85).unwrap().rims;
    assert_eq!(rims.len(), 2);
    let mut assigned = std::collections::BTreeSet::new();
    for rim in rims {
        let Rim::Valid { edge, atoms, .. } = rim else {
            panic!("expected an intact rim");
        };
        assert_eq!(edge.chirality(), indices);
        assert_eq!(edge.to_string(), configuration);
        assert_eq!(atoms.len(), 2 * configuration.len());
        // Each input atom can belong to at most one end.
        let sites = edge.atom_sites().unwrap();
        for (i, motif) in edge.motifs().unwrap().iter().enumerate() {
            for &p in &motif.positions {
                assert!(assigned.insert(atoms[p]));
                assert_eq!(sites[p].motif, i);
                assert_eq!(sites[p].kind.is_some(), motif.mesh_degree == 2);
            }
        }
        let atom = |input_position: usize| &frame.atoms[input_position - 1];
        for (i, &input_position) in atoms.iter().enumerate() {
            assert_eq!(atom(input_position).species, "C");
            let next = atoms[(i + 1) % atoms.len()];
            let mut distance = 0.0_f64;
            for (k, cell) in frame.cell.into_iter().enumerate() {
                let mut d = atom(input_position).pos[k] - atom(next).pos[k];
                if let Some(size) = cell {
                    d -= size * (d / size).round();
                }
                distance = distance.hypot(d);
            }
            assert!((1.38..1.43).contains(&distance));
        }
    }
    assert_eq!(assigned.len(), 4 * configuration.len());
}

#[test]
fn both_ends_preserve_repeated_patterns_and_handedness() {
    check(&tube(10, 0), (10, 0), "0000000000");
    check(&tube(9, 3), (9, 3), "000100010001");
    let mut frame = tube(6, 5);
    check(&frame, (6, 5), "00101010101");
    for atom in &mut frame.atoms {
        atom.pos[2] *= -1.;
    }
    check(&frame, (5, 6), "01010101011");
}

#[test]
fn rotated_reordered_tube_crossing_periodic_faces() {
    let mut frame = tube(6, 5);
    frame.atoms.reverse();
    frame.atoms.rotate_left(31);
    frame.cell = [Some(50.); 3];
    for atom in &mut frame.atoms {
        let [x, y, z] = atom.pos;
        atom.pos = [z - 10., x + 1., y - 2.].map(|p| p.rem_euclid(50.));
    }
    frame.atoms.insert(
        0,
        Atom {
            species: "Fe".into(),
            pos: frame.atoms[0].pos,
        },
    );
    check(&frame, (6, 5), "00101010101");
}

#[test]
fn slit_tube_has_no_complete_rim() {
    let mut frame = tube(6, 5);
    frame.atoms.retain(|a| a.pos[0] >= 0.);
    let analysis = analyze(&frame, 1.85).unwrap();
    assert!(analysis.hexagons > 0);
    assert!(analysis.rims.is_empty());
}

/// Two topmost carbons and their common neighbor form a zigzag at +x.
/// Join the two outer vertices by a polygonal arc extending above the tube.
fn attach_top_ring(size: usize) -> (Frame, Vec<usize>) {
    let mut frame = tube(10, 0);
    let mut ring = vec![77, 78, 96]; // one-based input positions on the existing rim
    let [x, y, z] = frame.atoms[ring[2] - 1].pos;
    let step = TAU / size as f64;
    let radius = y / step.sin();
    for j in 2..size - 1 {
        let angle = j as f64 * step;
        frame.atoms.push(Atom {
            species: "C".into(),
            pos: [
                x,
                radius * angle.sin(),
                z + radius * (step.cos() - angle.cos()),
            ],
        });
        ring.push(frame.atoms.len());
    }
    (frame, ring)
}

fn check_one_defect(frame: &Frame, mut ring: Vec<usize>, mut bottom: Vec<usize>) {
    let analysis = analyze(frame, 1.85).unwrap();
    for (i, rim) in analysis.rims.iter().enumerate() {
        let counts = analysis.outer_edge_check(i);
        let report = analysis.edge_report(i).unwrap();
        assert_eq!(report.valid(), matches!(rim, Rim::Valid { .. }));
        assert_eq!(report.configuration.unwrap().labels().len(), 10);
        match rim {
            Rim::Valid { .. } => {
                assert_eq!(report.length(), 10);
                assert_eq!(counts.unwrap().motif_sum(), 10);
            }
            Rim::FourOuter { .. } => panic!("expected an interface defect"),
            Rim::InterfaceDefect { .. } => {
                assert_eq!(report.length(), 0);
                assert!(counts.is_none());
                assert!(analysis.rim_atoms(i).is_none());
            }
        }
    }
    let mut rims = analysis.rims;
    rims.sort_by_key(|rim| matches!(rim, Rim::InterfaceDefect { .. }));
    let [
        Rim::Valid { edge, atoms, .. },
        Rim::InterfaceDefect { rings },
    ] = rims.as_mut_slice()
    else {
        panic!("expected one intact and one defective rim, got {rims:?}");
    };
    assert_eq!(edge.chirality(), (10, 0));
    assert_eq!(edge.to_string(), "0000000000");
    atoms.sort_unstable();
    bottom.sort_unstable();
    assert_eq!(*atoms, bottom);
    assert_eq!(rings.len(), 1);
    // The undirected ring can start at any atom and go either way.
    let offset = ring
        .iter()
        .position(|&input_position| input_position == rings[0][0])
        .unwrap();
    ring.rotate_left(offset);
    if rings[0][1] != ring[1] {
        ring[1..].reverse();
    }
    assert_eq!(rings[0], ring);
}

#[test]
fn klein_attaches_to_one_outer_atom_independently_of_chain_length() {
    let (protrusion, _) = attach_top_ring(6);
    for (mut frame, base, klein) in [
        (tube(10, 0), AtomType::Zigzag, KleinType::Zigzag),
        (tube(8, 8), AtomType::Armchair, KleinType::Armchair),
        (protrusion, AtomType::Hexagon, KleinType::ProtrudingHexagon),
    ] {
        let (p, top) = frame
            .atoms
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| a.pos[2].total_cmp(&b.pos[2]))
            .unwrap();
        let [x, y, z] = top.pos;
        let clean = analyze(&frame, 1.85).unwrap();
        assert_eq!(clean.rims.len(), 2);
        assert_eq!(clean.tube_size(), frame.atoms.len());
        // Cutting the strip can leave attached carbons on the other rim.
        let baseline = (0..clean.rims.len())
            .map(|i| {
                clean
                    .rim_atoms(i)
                    .unwrap()
                    .iter()
                    .filter(|atom| atom.klein.is_some())
                    .count()
            })
            .sum::<usize>();
        // A nearby iron atom cannot supply the extra C–C bond.
        frame.atoms.push(Atom {
            species: "Fe".into(),
            pos: [x, y, z + 1.],
        });
        let first = frame.atoms.len() + 1;
        for length in 0..=4 {
            if length > 0 {
                frame.atoms.push(Atom {
                    species: "C".into(),
                    pos: [x, y, z + 1.42 * f64::from(length)],
                });
            }
            let analysis = analyze(&frame, 1.85).unwrap();
            assert_eq!(analysis.rims.len(), clean.rims.len());
            assert_eq!(analysis.tube_size(), frame.atoms.len() - 1); // Exclude Fe.
            assert_eq!(analysis.tube_size_clean(), clean.tube_size_clean());
            let mut found = 0;
            let mut klein_sites = 0;
            for i in 0..analysis.rims.len() {
                let report = analysis.edge_report(i).unwrap();
                assert_eq!(report.string, clean.edge_report(i).unwrap().string);
                klein_sites += report.klein.armchair + report.klein.zigzag + report.klein.hexagon;
                let expected = clean.rim_atoms(i).unwrap();
                let actual = analysis.rim_atoms(i).unwrap();
                assert_eq!(expected.len(), actual.len());
                for (before, after) in expected.iter().zip(actual) {
                    assert_eq!(after.atom_row, before.atom_row);
                    assert_eq!(after.site, before.site);
                    if after.atom_row == p + 1 && length > 0 {
                        assert!(before.klein.is_none());
                        assert_eq!(after.site.kind, Some(base));
                        assert_eq!(after.klein, Some(klein));
                        assert_eq!(after.attached_rows, [first]);
                        found += 1;
                    } else {
                        assert_eq!(&after, before);
                    }
                }
            }
            assert_eq!(found, usize::from(length > 0));
            assert_eq!(klein_sites, baseline + found);
        }
    }
}

#[test]
fn disconnected_tubes_are_ranked_by_backbone_then_connected_size() {
    let first = tube(10, 0);
    let total = first.atoms.len();
    let backbone = analyze(&first, 1.85).unwrap().tube_size_clean();
    // Give the second tube three more carbons overall by extending a chain.
    // It wins only when its backbone is as large as the first tube's.
    for (n, expected) in [(9, total), (10, total + 3)] {
        let mut frame = first.clone();
        let mut other = tube(n, 0);
        let mut tip = other
            .atoms
            .iter()
            .max_by(|a, b| a.pos[2].total_cmp(&b.pos[2]))
            .unwrap()
            .clone();
        while other.atoms.len() < total + 3 {
            tip.pos[2] += 1.42;
            other.atoms.push(tip.clone());
        }
        for atom in &mut other.atoms {
            atom.pos[0] += 30.;
        }
        frame.atoms.extend(other.atoms);
        for _ in 0..2 {
            let mut analyzer = Analyzer::default();
            let (analysis, _, geometry) = analyzer.analyze_snapshot(&frame, 1.85).unwrap();
            assert_eq!(analysis.rims.len(), 4);
            assert_eq!(analysis.tube_size(), expected);
            assert_eq!(analysis.tube_size_clean(), backbone);
            let atoms = geometry.tube_atoms();
            assert_eq!(atoms.len(), expected);
            let wall = geometry.prepare_alignment().unwrap();
            let (xyz, _) = Aligner::default().align(wall);
            for atom in atoms {
                assert_eq!(atom.pos[0] > 15., n == 10);
                // The wall fit must center the same tube, including on an
                // equal-hexagon tie after reversing the input order.
                let [x, y, _] = xyz[atom.source_row - 1];
                assert!(x.hypot(y) < 5.);
            }
            frame.atoms.reverse();
        }
    }
}

#[test]
fn two_direct_carbons_give_one_klein_site_across_a_periodic_face() {
    let mut frame = tube(10, 0);
    let backbone = analyze(&frame, 1.85).unwrap().tube_size_clean();
    let [x, y, z] = frame.atoms[95].pos;
    let first = frame.atoms.len() + 1;
    for offset in [-1.2, 1.2] {
        frame.atoms.push(Atom {
            species: "C".into(),
            pos: [x + offset, y, z + 0.9],
        });
    }
    frame.cell = [Some(50.); 3];
    for atom in &mut frame.atoms {
        let [u, v, w] = atom.pos;
        atom.pos = [w - z - 0.4, u, v].map(|p| p.rem_euclid(50.));
    }
    let analysis = analyze(&frame, 1.85).unwrap();
    assert_eq!(analysis.rims.len(), 2);
    assert_eq!(analysis.tube_size(), frame.atoms.len());
    assert_eq!(analysis.tube_size_clean(), backbone);
    for i in 0..analysis.rims.len() {
        let atoms = analysis.rim_atoms(i).unwrap();
        let marked: Vec<_> = atoms.iter().filter(|a| a.klein.is_some()).collect();
        let report = analysis.edge_report(i).unwrap();
        assert_eq!(report.klein.zigzag, marked.len());
        if atoms.iter().any(|a| a.atom_row == 96) {
            assert_eq!(marked.len(), 1);
            assert_eq!(marked[0].atom_row, 96);
            assert_eq!(marked[0].klein, Some(KleinType::Zigzag));
            assert_eq!(marked[0].attached_rows, [first, first + 1]);
        } else {
            // The cut at z = 0 leaves one terminal carbon on each lower Z.
            assert_eq!(marked.len(), 10);
            for a in marked {
                assert_eq!(a.klein, Some(KleinType::Zigzag));
                assert_eq!(a.attached_rows, [a.atom_row + 1]);
            }
        }
    }
}

#[test]
fn attached_chain_and_protruding_hexagon_leave_both_rims_valid() {
    let (mut chain, _) = attach_top_ring(7);
    chain.atoms.pop(); // break the new cycle
    check(&chain, (10, 0), "0000000000");

    let (frame, ring) = attach_top_ring(6);
    let mut lengths = Vec::new();
    let analysis = analyze(&frame, 1.85).unwrap();
    for (i, rim) in analysis.rims.iter().enumerate() {
        let Rim::Valid { edge, atoms, .. } = rim else {
            panic!("a new hexagon should extend the rim");
        };
        assert_eq!(edge.chirality(), (10, 0));
        lengths.push(edge.labels().len());
        let counts = analysis.outer_edge_check(i).unwrap();
        assert_eq!(counts.outer_edge_atoms, edge.labels().len());
        assert_eq!(counts.difference(), 0);
        assert_eq!(counts.other_outer_atoms, 0);
        assert_eq!(counts.armchair_pairs, 0);
        let expected = if edge.labels().len() == 10 {
            (10, 0)
        } else {
            (8, 1)
        };
        assert_eq!((counts.zigzag_sites, counts.protruding_hexagons), expected);
        let motifs = edge.motifs().unwrap();
        let count = |kind| motifs.iter().filter(|m| m.kind == kind).count();
        assert_eq!(count(MotifType::ArmchairPair), 0);
        if edge.labels().len() == 10 {
            assert_eq!(count(MotifType::ZigzagSite), 10);
            assert_eq!(count(MotifType::ProtrudingHexagon), 0);
            continue;
        }
        assert_eq!(count(MotifType::ZigzagSite), 8);
        assert_eq!(count(MotifType::AntiArmchairPair), 2);
        assert_eq!(count(MotifType::ProtrudingHexagon), 1);
        let protrusion = motifs
            .iter()
            .find(|m| m.kind == MotifType::ProtrudingHexagon)
            .unwrap();
        let sites = edge.atom_sites().unwrap();
        let mut input_positions = Vec::new();
        for &p in &protrusion.positions {
            assert_eq!(sites[p].kind, Some(AtomType::Hexagon));
            assert_eq!(&motifs[sites[p].motif], protrusion);
            input_positions.push(atoms[p]);
        }
        input_positions.sort_unstable();
        assert_eq!(input_positions, ring[3..]);
    }
    lengths.sort_unstable();
    assert_eq!(lengths, [10, 11]);
}

#[test]
fn nonhexagonal_ring_only_invalidates_the_attached_end() {
    for size in [4, 5, 7, 8, 9] {
        let (mut frame, mut ring) = attach_top_ring(size);
        let mut bottom: Vec<_> = frame
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, atom)| (1.0..3.0).contains(&atom.pos[2]))
            .map(|(i, _)| i + 1)
            .collect();
        check_one_defect(&frame, ring.clone(), bottom.clone());

        // Move the new ring across a periodic seam and reverse the atom order.
        frame.cell = [Some(50.); 3];
        frame.atoms.reverse();
        for atom in &mut frame.atoms {
            let [x, y, z] = atom.pos;
            atom.pos = [z - 20., x, y].map(|p| p.rem_euclid(50.));
        }
        for input_position in ring.iter_mut().chain(&mut bottom) {
            *input_position = frame.atoms.len() + 1 - *input_position;
        }
        check_one_defect(&frame, ring, bottom);
    }
}
