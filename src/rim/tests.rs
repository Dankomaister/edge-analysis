use super::*;
use super::{
    bonds::{Neighbors, connect},
    boundary::boundaries,
    mesh::hexagons,
    trace::Trace,
    tube::select_tube,
};
use crate::Atom;

#[test]
fn tube_sizes_keep_the_fused_pentagon_and_count_the_whole_attached_branch() {
    let mut graph = vec![Neighbors::default(); 32];
    // A larger disconnected cycle without any hexagon is ineligible.
    for i in 0..11 {
        connect(&mut graph, i, (i + 1) % 11).unwrap();
    }
    assert_eq!(
        select_tube(&graph, &hexagons(&graph, None)).sizes,
        TubeSizes::default()
    );
    for start in [11, 17] {
        for i in 0..6 {
            connect(&mut graph, start + i, start + (i + 1) % 6).unwrap();
        }
    }
    // Fused pentagon 17–23–24–25–18 shares a bond with the second
    // hexagon. The four atoms in its branched tail count only in the total.
    for (u, v) in [
        (17, 23),
        (23, 24),
        (24, 25),
        (25, 18),
        (24, 26),
        (26, 27),
        (27, 28),
        (27, 29),
    ] {
        connect(&mut graph, u, v).unwrap();
    }
    let expected = TubeSizes {
        total: 13,
        clean: 9,
    };
    assert_eq!(select_tube(&graph, &hexagons(&graph, None)).sizes, expected);
    // The other component now has 17 atoms but a smaller backbone (6).
    // Its branches stay separate. Reverse a face to put its witness on
    // a DFS back edge.
    connect(&mut graph, 0, 11).unwrap();
    let mut faces = hexagons(&graph, None);
    faces.last_mut().unwrap()[1..].reverse();
    let tube = select_tube(&graph, &faces);
    assert_eq!(tube.sizes, expected);
    assert_eq!(tube.sheet_indices[17..30], (1..=13).collect::<Vec<_>>());
    assert!(tube.sheet_indices[..17].iter().all(|&index| index == 0));
}

#[test]
fn rings_attached_at_one_site_count_only_in_the_total_size() {
    let mut graph = vec![Neighbors::default(); 17];
    for start in [0, 11] {
        for i in 0..6 {
            connect(&mut graph, start + i, start + (i + 1) % 6).unwrap();
        }
    }
    // A triangle sharing vertex 0, a triangle on a single bond like
    // growth.dump frame 496384, and a hexagon on another single bond.
    for (u, v) in [
        (0, 6),
        (6, 7),
        (7, 0),
        (2, 8),
        (8, 9),
        (9, 10),
        (10, 8),
        (4, 11),
    ] {
        connect(&mut graph, u, v).unwrap();
    }
    let faces = hexagons(&graph, None);
    assert_eq!(faces.len(), 2);
    assert_eq!(
        select_tube(&graph, &faces).sizes,
        TubeSizes {
            total: 17,
            clean: 6
        }
    );
}

#[test]
fn backbone_matches_single_atom_deletions_for_three_extra_carbons() {
    // Independent of Tarjan's low links. Reach the original hexagon
    // after deleting each possible atom (or no atom for the total).
    fn reachable(graph: &Graph, cut: usize) -> [bool; 9] {
        let seed = usize::from(cut == 0);
        let mut reached = [false; 9];
        reached[seed] = true;
        let mut stack = vec![seed];
        while let Some(u) = stack.pop() {
            for &v in &graph[u] {
                if v != cut && !reached[v] {
                    reached[v] = true;
                    stack.push(v);
                }
            }
        }
        reached
    }

    // An attached branch, a separate cluster or a fused ring can form.
    // With only nine vertices, any other six-cycle shares at least
    // three atoms with the original, hence belongs to the same block.
    let options = [
        (0, 6),
        (1, 6),
        (2, 7),
        (3, 7),
        (4, 8),
        (5, 8),
        (6, 7),
        (7, 8),
        (8, 6),
    ];
    for mask in 0..1 << options.len() {
        let mut graph = vec![Neighbors::default(); 9];
        for i in 0..6 {
            connect(&mut graph, i, (i + 1) % 6).unwrap();
        }
        for (i, &(u, v)) in options.iter().enumerate() {
            if mask & (1 << i) != 0 {
                connect(&mut graph, u, v).unwrap();
            }
        }
        let connected = reachable(&graph, usize::MAX);
        let mut robust = connected;
        for cut in 0..graph.len() {
            let after = reachable(&graph, cut);
            for i in 0..graph.len() {
                robust[i] &= i == cut || after[i];
            }
        }
        let tube = select_tube(&graph, &hexagons(&graph, None));
        let count = |members: [bool; 9]| members.into_iter().filter(|&b| b).count();
        assert_eq!(tube.sizes.total, count(connected), "mask={mask}");
        assert_eq!(tube.sizes.clean, count(robust), "mask={mask}");
    }
}

#[test]
fn equal_backbones_select_the_larger_component_in_either_order() {
    let mut graph = vec![Neighbors::default(); 14];
    for start in [0, 6] {
        for i in 0..6 {
            connect(&mut graph, start + i, start + (i + 1) % 6).unwrap();
        }
    }
    connect(&mut graph, 6, 12).unwrap();
    connect(&mut graph, 12, 13).unwrap();
    let mut faces = hexagons(&graph, None);
    let expected = TubeSizes { total: 8, clean: 6 };
    assert_eq!(select_tube(&graph, &faces).sizes, expected);
    faces.reverse();
    let tube = select_tube(&graph, &faces);
    assert_eq!(tube.sizes, expected);
    assert_eq!(
        tube.sheet_indices,
        [0, 0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 6, 7, 8]
    );
}

#[test]
fn tube_size_tracks_bonds_outside_the_cached_hexagon_mesh() {
    let mut frame = Frame {
        timestep: None,
        atom_ids: None,
        cell: [None; 3],
        atoms: (0..6)
            .map(|i| {
                let a = f64::from(i) * std::f64::consts::FRAC_PI_3;
                Atom {
                    species: "C".into(),
                    pos: [a.cos(), a.sin(), 0.],
                }
            })
            .collect(),
    };
    // A carbon and an iron directly above adjacent hexagon atoms.
    for (i, species) in ["C", "Fe"].into_iter().enumerate() {
        let [x, y, _] = frame.atoms[i].pos;
        frame.atoms.push(Atom {
            species: species.into(),
            pos: [x, y, 1.],
        });
    }
    let mut analyzer = Analyzer::default();
    for (species, total, clean) in [("Fe", 7, 6), ("C", 8, 8), ("C", 8, 8), ("Fe", 7, 6)] {
        frame.atoms[7].species = species.into();
        let analysis = analyzer.analyze(&frame, 1.1).unwrap();
        assert_eq!(analysis.hexagons, 1);
        assert_eq!(analysis.tube_size(), total);
        assert_eq!(analysis.tube_size_clean(), clean);
    }
}

#[test]
fn ambiguous_orientation_preserves_interface_rings_without_a_configuration() {
    let frame = crate::Frames::new(include_bytes!("../../tests/fixtures/rims.xyz").as_slice())
        .next_after(1)
        .unwrap()
        .unwrap();
    let (graph, mut xyz) = bonds(&frame, 1.85).unwrap();
    let topology = Topology::build(graph, None).unwrap();
    // Keep the bonds fixed while forcing every triple product to zero.
    for p in &mut xyz {
        p[2] = 0.;
    }
    let mut outcomes = (0, 0);
    for sides in topology.mesh.loops {
        match trace(sides, &topology.faces, &xyz, &topology.outside, None) {
            Ok(Some(Trace {
                rim: Rim::InterfaceDefect { rings },
                provisional: None,
            })) => {
                assert_eq!(rings, [vec![2, 3, 9, 52, 51]]);
                outcomes.0 += 1;
            }
            Err("ambiguous_orientation") => outcomes.1 += 1,
            _ => panic!("expected a pentagon or an orientation error"),
        }
    }
    assert_eq!(outcomes, (1, 1));
}

#[test]
fn dangling_hexagons_invalidate_the_whole_rim() {
    let runs = vec![5, 1, 1, 1, 5, 1, 1, 1];
    let edge = Edge::from_labels(&[0, 3, 2, 1, 0, 3, 2, 1]).unwrap();
    let trace = Trace::from_mesh(edge, runs, (1..=16).collect());
    let Rim::FourOuter { groups } = &trace.rim else {
        panic!("expected a dangling hexagon");
    };
    assert_eq!(groups, &[[2, 3, 4, 5], [10, 11, 12, 13]]);
    let analysis = Analysis {
        provisional: vec![(0, trace.provisional.unwrap())],
        tube: TubeSizes {
            total: 16,
            clean: 16,
        },
        hexagons: 8,
        rims: vec![trace.rim],
        mesh_degrees: Vec::new(),
        outside: Vec::new(),
    };
    let report = analysis.edge_report(0).unwrap();
    assert!(!report.valid());
    assert_eq!(report.string, None);
    assert_eq!(report.atoms, AtomCounts::default());
    assert_eq!(report.klein, AtomCounts::default());
    assert_eq!(report.configuration.unwrap().labels().len(), 8);
    assert_eq!(report.length(), 0);
    assert!(analysis.outer_edge_check(0).is_none());
    assert!(analysis.rim_atoms(0).is_none());
}

#[test]
fn weighted_motif_count_checks_edge_length_against_the_mesh() {
    let mut analysis = Analysis {
        provisional: Vec::new(),
        tube: TubeSizes { total: 8, clean: 8 },
        hexagons: 4,
        rims: vec![Rim::Valid {
            edge: Edge::from_labels(&[0, 1, 0, 1]).unwrap(),
            runs: vec![3, 1, 3, 1],
            atoms: (1..=8).collect(),
        }],
        mesh_degrees: vec![3, 2, 2, 3, 3, 2, 2, 3, 0, 0],
        outside: vec![Neighbors::default(); 10],
    };
    let counts = analysis.outer_edge_check(0).unwrap();
    assert_eq!(counts.other_outer_atoms, 0);
    assert_eq!(counts.motif_sum(), 4);
    assert_eq!(counts.difference(), 0);
    assert!(analysis.outer_edge_check(1).is_none());
    // Only an outer atom reports a direct attachment.
    connect(&mut analysis.outside, 0, 8).unwrap();
    connect(&mut analysis.outside, 1, 9).unwrap();
    let sites = analysis.rim_atoms(0).unwrap();
    assert!(sites[0].attached_rows.is_empty());
    assert_eq!(sites[1].attached_rows, [10]);
    assert_eq!(sites[1].klein, Some(KleinType::Armchair));
    assert!(analysis.rim_atoms(1).is_none());
    // Change a mesh degree while keeping the edge configuration fixed.
    analysis.mesh_degrees[1] = 3;
    assert!(analysis.rim_atoms(0).is_none());
    let changed = analysis.outer_edge_check(0).unwrap();
    assert_eq!(changed.outer_edge_atoms, 3);
    assert_eq!(changed.difference(), -1);
}

#[test]
fn rejects_chords_and_shared_vertices_without_a_shared_bond() {
    let mut adj = vec![Neighbors::default(); 6];
    for (i, neighbors) in adj.iter_mut().enumerate() {
        neighbors.push((i + 5) % 6);
        neighbors.push((i + 1) % 6);
    }
    assert_eq!(hexagons(&adj, None), [[0, 1, 2, 3, 4, 5]]);
    adj[0].push(3);
    adj[3].push(0);
    assert!(hexagons(&adj, None).is_empty());
    let faces = [[0, 1, 2, 3, 4, 5], [0, 6, 7, 8, 9, 10]];
    let mut graph = vec![Neighbors::default(); 11];
    for face in &faces {
        for i in 0..6 {
            connect(&mut graph, face[i], face[(i + 1) % 6]).unwrap();
        }
    }
    assert!(matches!(
        boundaries(&faces, &mut graph),
        Err("nonmanifold_hexagons")
    ));
}

#[test]
fn local_search_matches_fresh_dfs_for_insertions_deletions_and_chords() {
    // Two disjoint hexagons. Bond 2–3 is as far from the starting atom 0
    // as a ring bond can be. Atom 12 is an external neighbor.
    let mut graph = vec![Neighbors::default(); 13];
    for base in [0, 6] {
        for i in 0..6 {
            connect(&mut graph, base + i, base + (i + 1) % 6).unwrap();
        }
    }
    let mut previous = None;
    for change in [
        None,
        Some((2, 3)),
        Some((2, 4)),
        Some((3, 12)),
        Some((7, 11)),
        None,
    ] {
        let mut adj = graph.clone();
        if let Some((a, b)) = change {
            if adj[a].contains(&b) {
                for (u, v) in [(a, b), (b, a)] {
                    let old = adj[u];
                    adj[u] = Neighbors::default();
                    for &w in &old {
                        if w != v {
                            adj[u].push(w);
                        }
                    }
                }
            } else {
                connect(&mut adj, a, b).unwrap();
            }
        }
        let faces = hexagons(&adj, previous.as_ref());
        assert_eq!(faces, hexagons(&adj, None));
        let mut outside = adj.clone();
        let mesh = boundaries(&faces, &mut outside).unwrap();
        let tube = select_tube(&adj, &faces);
        previous = Some(Topology {
            bonds: adj,
            faces,
            tube,
            mesh,
            outside,
        });
    }
}

#[test]
fn invalid_numeric_inputs_do_not_silently_drop_bonds() {
    let mut frame = Frame::default();
    for cutoff in [0., -1., f64::NAN, f64::INFINITY, 1e-200, 1e-155, 1e200] {
        assert_eq!(
            analyze(&frame, cutoff).unwrap_err(),
            "invalid_cutoff_or_cell"
        );
    }
    frame.atoms.push(Atom {
        species: "C".into(),
        pos: [0.; 3],
    });
    for coordinate in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        frame.atoms[0].pos[2] = coordinate;
        assert_eq!(analyze(&frame, 1.85).unwrap_err(), "invalid_coordinates");
    }
}

#[test]
fn ring_joins_across_periodic_images_and_leaves_open_axes_alone() {
    let square = [[5., 0., 9.], [6.5, 0., 9.], [6.5, 0., 10.5], [5., 0., 10.5]];
    let mut frame = Frame {
        atoms: square
            .into_iter()
            .map(|pos| Atom {
                species: "C".into(),
                pos,
            })
            .collect(),
        cell: [Some(6.), None, Some(10.)],
        ..Frame::default()
    };
    let graph = bonds(&frame, 1.6).unwrap().0;
    let shifts = [(0., 0.), (-12., 30.), (18., -10.), (-6., -20.)];
    for (atom, (dx, dz)) in frame.atoms.iter_mut().zip(shifts) {
        atom.pos[0] += dx;
        atom.pos[2] += dz;
    }
    let (wrapped, joined) = bonds(&frame, 1.6).unwrap();
    assert_eq!(wrapped, graph);
    assert_eq!(joined, square);
    frame.atoms[2].pos[1] += 6.;
    assert!(bonds(&frame, 1.6).unwrap().0[2].is_empty());
}

#[test]
fn strict_cutoff_and_periodic_network() {
    let mut frame = Frame {
        timestep: None,
        atom_ids: None,
        cell: [Some(6.), None, None],
        atoms: (0..4)
            .map(|i| Atom {
                species: "C".into(),
                pos: [1.5 * f64::from(i), 0., 0.],
            })
            .collect(),
    };
    assert!(
        bonds(&frame, 1.5)
            .unwrap()
            .0
            .iter()
            .all(|neighbors| neighbors.is_empty())
    );
    assert_eq!(bonds(&frame, 1.6).unwrap_err(), "periodic_network");
    assert_eq!(bonds(&frame, 3.).unwrap_err(), "invalid_cutoff_or_cell");
    frame.cell = [None; 3];
    assert_eq!(&*bonds(&frame, 1.6).unwrap().0[0], &[1]);
}

fn eight_atom_rim() -> [boundary::Side; 8] {
    std::array::from_fn(|from| boundary::Side {
        from,
        to: (from + 1) % 8,
        owner: 0,
    })
}

#[test]
fn shortest_path_ties_follow_persistent_atom_ids() {
    // Two equal paths from 8 to 11. Both incident bonds must pick the
    // same pentagon when the atoms at indices 9 and 10 swap.
    let sides = eight_atom_rim();
    let mut outside = vec![Neighbors::default(); 12];
    for (u, v) in [(0, 8), (8, 9), (8, 10), (9, 11), (10, 11), (11, 1)] {
        connect(&mut outside, u, v).unwrap();
    }
    let mut atom_ids: Vec<_> = (0..12).collect();
    for index in [9, 10] {
        let cycles = defects::interface_rings(&sides, &outside, Some(&atom_ids));
        assert_eq!(cycles, [vec![1, 2, 12, index + 1, 9]]);
        atom_ids.swap(9, 10);
    }
}

#[test]
fn a_chord_between_rim_atoms_selects_one_shortest_ring() {
    // Chord 0--4 splits an eight-atom rim into two pentagons. Starting
    // the search at opposite ends would select opposite halves.
    let sides = eight_atom_rim();
    let mut outside = vec![Neighbors::default(); 8];
    connect(&mut outside, 0, 4).unwrap();
    let mut atom_ids = [1, 2, 7, 6, 5, 4, 3, 8];
    for expected in [vec![1, 5, 6, 7, 8], vec![1, 2, 3, 4, 5]] {
        let cycles = defects::interface_rings(&sides, &outside, Some(&atom_ids));
        assert_eq!(cycles, [expected]);
        atom_ids.rotate_left(4);
    }

    let mut outside = vec![Neighbors::default(); 8];
    connect(&mut outside, 1, 5).unwrap();
    let cycles = defects::interface_rings(&sides, &outside, None);
    assert_eq!(cycles, [vec![2, 3, 4, 5, 6]]);
}
