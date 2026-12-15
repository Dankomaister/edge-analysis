//! Cross-check CLI annotations from independent rim, atom and motif tables.
mod common;
use common::report;
use std::collections::{BTreeMap, HashSet};

#[test]
fn klein_sites_are_filtered_without_renumbering_partners() {
    let atoms = report(&["--atoms"]);
    let klein = report(&["--klein"]);
    assert_eq!(atoms.lines().next(), klein.lines().next());
    let selected: Vec<_> = atoms
        .lines()
        .skip(1)
        .filter(|s| !s.split(',').nth(12).unwrap().is_empty())
        .collect();
    assert_eq!(selected, klein.lines().skip(1).collect::<Vec<_>>());
    assert_eq!(selected.len(), 17);
    // The central H has two partners on the perimeter and one attachment outside it.
    assert_eq!(
        selected[0],
        "0,100,1,13,52,6,5,1,2,H,51 53,11,klein_protruding_hexagon,54"
    );
}

#[test]
fn motifs_partition_every_valid_perimeter_including_the_cyclic_cut() {
    let atoms = report(&["--atoms"]);
    let motifs = report(&["--motifs"]);
    let mut positions = BTreeMap::new();
    let mut rows = HashSet::new();
    for line in atoms.lines().skip(1) {
        let f: Vec<_> = line.split(',').collect();
        assert_eq!(f.len(), 14);
        assert!(rows.insert((f[0], f[4])), "reused atom in {line}");
        let key = (f[0], f[1], f[2], f[3]);
        assert!(positions.insert(key, (f[4], f[8], f[9], f[11])).is_none());
    }
    assert_eq!(positions.len(), 2 * (8 + 7 + 7 + 10 + 11 + 11));
    assert!(motifs.contains("0,100,1,12,anti_armchair_pair,3,2,15 0,9 10\n"));
    for line in motifs.lines().skip(1) {
        let f: Vec<_> = line.split(',').collect();
        assert_eq!(f.len(), 9);
        let (degree, label, size) = match f[4] {
            "zigzag_site" => ("2", "Z", 1),
            "armchair_pair" => ("2", "A", 2),
            "protruding_hexagon" => ("2", "H", 3),
            "anti_zigzag_site" => ("3", "", 1),
            "anti_armchair_pair" => ("3", "", 2),
            "recessed_hexagon" => ("3", "", 3),
            _ => panic!("unexpected motif in {line}"),
        };
        assert_eq!(f[5], degree);
        assert_eq!(f[6], size.to_string());
        assert_eq!(f[7].split_whitespace().count(), size);
        assert_eq!(f[8].split_whitespace().count(), size);
        for (p, row) in f[7].split_whitespace().zip(f[8].split_whitespace()) {
            assert_eq!(
                positions.remove(&(f[0], f[1], f[2], p)),
                Some((row, degree, label, f[3]))
            );
        }
    }
    assert!(positions.is_empty());
}
