//! Reconstruct the ideal rim markers on the unrolled sheet from the edge configuration.
use edge_analysis::{Rim, TubeAtom, lattice::Edge};
use std::f64::consts::{FRAC_PI_3, TAU};

pub(super) struct Path<'a> {
    pub edge: &'a Edge,
    pub sites: Vec<[f64; 2]>,
}

// Rotate the chiral vector onto the sheet's x-axis. A negative winding
// rotates the entire path by pi, preserving its handedness.
fn lattice_vectors(edge: &Edge, width: f64, winding: f64) -> [[f64; 2]; 6] {
    let (unit_width, _, angle) = edge.geometry(1.).expect("nonzero chiral vector");
    let bond_length = width / unit_width;
    let step = winding * 3_f64.sqrt() * bond_length;
    std::array::from_fn(|i| {
        let (s, c) = (angle.to_radians() - i as f64 * FRAC_PI_3).sin_cos();
        [step * c, step * s]
    })
}

// The incoming lattice vector points to the hexagon owning the next k exposed sides.
// Trace their starting vertices in order. The endpoint of the last bond
// is already the first atom of the next run, including at the seam.
fn ideal_rim_sites(edge: &Edge, runs: &[usize], width: f64, winding: f64) -> Vec<[f64; 2]> {
    let steps = lattice_vectors(edge, width, winding);
    let mut sites = Vec::with_capacity(2 * runs.len());
    let (mut x, mut z) = (0., 0.);
    for (&label, &k) in edge.labels().iter().zip(runs) {
        let i = usize::from(label);
        x += steps[i][0];
        z += steps[i][1];
        for j in 0..k {
            // Each carbon lies at the centroid of three adjacent faces
            // in the ideal graphene lattice, starting at the inner site.
            let a = steps[(i + 3 + j) % 6];
            let b = steps[(i + 4 + j) % 6];
            sites.push([x + (a[0] + b[0]) / 3., z + (a[1] + b[1]) / 3.]);
        }
    }
    sites
}

pub(super) fn reconstruct<'a>(rim: &'a Rim, tube: &[TubeAtom], width: f64) -> Option<Path<'a>> {
    let Rim::Valid { edge, runs, atoms } = rim else {
        return None;
    };
    // The sheet contains only the selected tube. Its carbons stay in input
    // order, so look up each rim atom by input position, even with explicit IDs.
    let observed = atoms
        .iter()
        .map(|input_position| {
            let i = tube
                .binary_search_by_key(input_position, |a| a.source_row)
                .ok()?;
            let [x, _, z] = tube[i].pos;
            Some([x, z])
        })
        .collect::<Option<Vec<_>>>()?;

    // Count signed seam crossings along the physical bonds, including
    // the closing bond. Only a loop winding once represents a full rim.
    let winding: f64 = observed
        .iter()
        .zip(observed.iter().cycle().skip(1))
        .map(|(a, b)| ((a[0] - b[0]) / width).round())
        .sum();
    if winding.abs() != 1. {
        return None;
    }

    // Fit only a translation. Average x offsets on the circle so the
    // choice of periodic image at the seam does not affect the fit.
    let mut sites = ideal_rim_sites(edge, runs, width, winding);
    debug_assert_eq!(sites.len(), observed.len());
    let (mut sin, mut cos, mut dz) = (0., 0., 0.);
    for (&[u, v], &[x, z]) in observed.iter().zip(&sites) {
        let (s, c) = (TAU * (u - x) / width).sin_cos();
        sin += s;
        cos += c;
        dz += v - z;
    }
    let dx = width * sin.atan2(cos) / TAU;
    dz /= observed.len() as f64;
    for [x, z] in &mut sites {
        *x = (*x + dx + width / 2.).rem_euclid(width) - width / 2.;
        *z += dz;
    }
    Some(Path { edge, sites })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lattice_vectors_span_one_sheet_period_in_both_directions() {
        let width = 34.351;
        for configuration in [
            "0010100111001101",
            "000012100011",
            "001105113201101045",
            "0111",
        ] {
            let labels: Vec<_> = configuration.bytes().map(|b| b - b'0').collect();
            let edge = Edge::from_labels(&labels).unwrap();
            let (n, m) = edge.chirality();
            let length = width / ((n * n + n * m + m * m) as f64).sqrt();
            for sign in [-1., 1.] {
                let steps = lattice_vectors(&edge, width, sign);
                let (mut x, mut z) = (0., 0.);
                for &label in edge.labels() {
                    let [dx, dz] = steps[label as usize];
                    assert!((dx.hypot(dz) - length).abs() < 1e-12);
                    x += dx;
                    z += dz;
                }
                assert!((x - sign * width).abs() < 1e-12);
                assert!(z.abs() < 1e-12);
            }
        }
    }

    #[test]
    fn phase_fit_straddles_the_seam_and_uses_the_entire_rim() {
        let bond = 1.5;
        let step = bond * 3_f64.sqrt();
        let width = 6. * step;
        let wrap = |x: f64| (x + width / 2.).rem_euclid(width) - width / 2.;
        let rim = Rim::Valid {
            edge: Edge::from_labels(&[0; 6]).unwrap(),
            runs: vec![2; 6],
            atoms: (1..=12).collect(),
        };
        // A zigzag rim translated by half a period. Perturb the inner
        // and outer sites in opposite directions around the true offset.
        let mut tube: Vec<_> = (1..=12)
            .map(|input_position| {
                let offset = if input_position % 2 == 0 { 0.1 } else { -0.1 };
                let x = width / 2. + input_position as f64 * step / 2. + offset;
                let z =
                    4. + if input_position % 2 == 0 {
                        bond
                    } else {
                        bond / 2.
                    } + offset;
                TubeAtom {
                    source_row: input_position,
                    pos: [wrap(x), 0., z],
                    neighbors: [0; 4],
                }
            })
            .collect();
        let path = reconstruct(&rim, &tube, width).unwrap();
        assert_eq!(path.sites.len(), 12);
        for (i, [x, z]) in path.sites.into_iter().enumerate() {
            let expected_x = width / 2. + (i + 1) as f64 * step / 2.;
            let expected_z = 4. + if i % 2 == 0 { bond / 2. } else { bond };
            assert!(wrap(x - expected_x).abs() < 1e-12);
            assert!((z - expected_z).abs() < 1e-12);
        }
        assert!(reconstruct(&rim, &tube[1..], width).is_none());
        for atom in &mut tube {
            atom.pos[0] = 0.;
        }
        assert!(reconstruct(&rim, &tube, width).is_none());
    }
}
