//! Pair search when direct coordinate differences already give the nearest
//! image. Group eight comparisons to let LLVM vectorize without changing the
//! arithmetic, strict cutoff, or order in which neighbors are appended.
use super::bonds::{Graph, Neighbors, Point, connect};

pub(super) fn bonds(xyz: &[Point], carbons: &[usize], cutoff2: f64) -> Result<Graph, &'static str> {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx512f") {
            // SAFETY: this CPU and OS support the enabled instruction set.
            return unsafe { avx512(xyz, carbons, cutoff2) };
        }
        if is_x86_feature_detected!("avx2") {
            // SAFETY: as above, checked for the AVX2 version.
            return unsafe { avx2(xyz, carbons, cutoff2) };
        }
    }
    pairs(xyz, carbons, cutoff2)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
fn avx512(xyz: &[Point], carbons: &[usize], cutoff2: f64) -> Result<Graph, &'static str> {
    pairs(xyz, carbons, cutoff2)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn avx2(xyz: &[Point], carbons: &[usize], cutoff2: f64) -> Result<Graph, &'static str> {
    pairs(xyz, carbons, cutoff2)
}

// Inline the same portable kernel into each CPU-specific entry point.
#[inline(always)]
fn pairs(xyz: &[Point], carbons: &[usize], cutoff2: f64) -> Result<Graph, &'static str> {
    let mut adj = vec![Neighbors::default(); xyz.len()];
    let mut blocks = vec![[[0.0; 8]; 3]; carbons.len().div_ceil(8)];
    for (p, &i) in carbons.iter().enumerate() {
        for axis in 0..3 {
            blocks[p / 8][axis][p % 8] = xyz[i][axis];
        }
    }
    for (p, &i) in carbons.iter().enumerate() {
        let [a, b, c] = xyz[i];
        for (q, block) in blocks[..p.div_ceil(8)].iter().enumerate() {
            let mut mask = 0u8;
            for lane in 0..8 {
                let x = a - block[0][lane];
                let y = b - block[1][lane];
                let z = c - block[2][lane];
                mask |= u8::from(x * x + y * y + z * z < cutoff2) << lane;
            }
            // Enumerate set bits in increasing order and exclude the current
            // atom, any later atom, and padding in the last block.
            while mask != 0 {
                let j = q * 8 + mask.trailing_zeros() as usize;
                if j >= p {
                    break;
                }
                connect(&mut adj, i, carbons[j])?;
                mask &= mask - 1;
            }
        }
    }
    Ok(adj)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::trajectory::{Atom, Frame};

    #[test]
    fn compact_matches_periodic_bonds_and_joined_coordinates() {
        // Interleave non-carbons, scramble the spatial order and vary the
        // carbon count to cover every possible last-block length.
        let mut frame = Frame {
            timestep: None,
            atoms: Vec::new(),
            atom_ids: None,
            cell: [Some(200.0); 3],
        };
        let mut carbons = Vec::new();
        for i in 0..53 {
            if i % 4 == 0 {
                frame.atoms.push(Atom {
                    species: "Fe".into(),
                    pos: [0.; 3],
                });
            }
            carbons.push(frame.atoms.len());
            let j = f64::from(i * 19 % 53);
            frame.atoms.push(Atom {
                species: "C".into(),
                pos: [20.0 + j * 1.25, -5.2 + j.sin() * 0.1, 4.1 + j.cos() * 0.1],
            });
            let xyz: Vec<_> = frame.atoms.iter().map(|a| a.pos).collect();
            let expected =
                crate::rim::bonds::periodic_bonds(frame.cell, 1.85, xyz.clone(), &carbons).unwrap();
            assert_eq!(crate::rim::bonds::bonds(&frame, 1.85).unwrap(), expected);
            assert_eq!(pairs(&xyz, &carbons, 1.85 * 1.85).unwrap(), expected.0);
            // Dispatch normally selects only the highest available ISA.
            #[cfg(target_arch = "x86_64")]
            if is_x86_feature_detected!("avx2") {
                // SAFETY: AVX2 support checked above, including on AVX-512 hosts.
                let graph = unsafe { avx2(&xyz, &carbons, 1.85 * 1.85) }.unwrap();
                assert_eq!(graph, expected.0);
            }
        }
    }

    #[test]
    fn strict_cutoff_padding_and_fifth_neighbor() {
        // Padded zeros in the last block lie within the cutoff of the first carbon.
        let mut xyz = vec![[0.0; 3]; 9];
        for (i, p) in xyz.iter_mut().enumerate() {
            p[0] = i as f64;
        }
        let carbons: Vec<_> = (0..xyz.len()).collect();
        for search in [bonds, pairs] {
            let graph = search(&xyz, &carbons, 1.0).unwrap();
            assert!(graph.iter().all(|n| n.is_empty()));
            let graph = search(&xyz, &carbons, 1.0_f64.next_up()).unwrap();
            assert_eq!(&*graph[7], &[6, 8]);
            assert_eq!(&*graph[8], &[7]);
            assert_eq!(
                search(&xyz, &carbons, 36.0).unwrap_err(),
                "overcoordinated_carbon"
            );
        }
    }
}
