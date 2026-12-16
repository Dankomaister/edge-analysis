//! Count hexagon owners of each carbon bond and trace the exposed sides into loops.
use super::{bonds::Graph, mesh::Hexagon};

#[derive(Clone, Copy)]
pub(super) struct Side {
    pub(super) from: usize,
    pub(super) to: usize,
    pub(super) owner: usize,
}

pub(super) struct Boundaries {
    pub(super) loops: Vec<Vec<Side>>,
    pub(super) mesh_degrees: Vec<u8>,
}

/// Each exposed bond belongs to one hexagon. Each boundary atom must have
/// exactly two exposed bonds for the walk to be unambiguous.
/// Remove all mesh bonds from `outside` for the interface ring and Klein site tests.
pub(super) fn boundaries(
    faces: &[Hexagon],
    outside: &mut Graph,
) -> Result<Boundaries, &'static str> {
    let size = outside.len();
    // A bond is identified by its lower atom index and the neighbor's slot
    // there. Keep the graph intact until all face incidences are counted.
    const SHARED: usize = usize::MAX;
    let mut owners = vec![[0usize; 4]; size];
    for (id, face) in faces.iter().enumerate() {
        for (&a, &b) in face.iter().zip(face.iter().cycle().skip(1)) {
            let (u, v) = (a.min(b), a.max(b));
            let slot = outside[u]
                .iter()
                .position(|&w| w == v)
                .ok_or("nonmanifold_hexagons")?;
            let entry = &mut owners[u][slot];
            *entry = match *entry {
                0 => id + 1,
                SHARED => return Err("nonmanifold_hexagons"),
                _ => SHARED,
            };
        }
    }

    // Visit larger atom indices first. The slots at each smaller endpoint
    // are still in their original order when we inspect them.
    let mut exposed = vec![[(0usize, 0usize); 2]; size];
    let mut mesh_degrees = vec![0; size];
    for u in (0..size).rev() {
        let mut count = 0;
        let neighbors = outside[u];
        outside[u].clear();
        for (i, &v) in neighbors.iter().enumerate() {
            let owner = if u < v {
                owners[u][i]
            } else {
                let j = outside[v].iter().position(|&w| w == u).unwrap();
                owners[v][j]
            };
            if owner == 0 {
                outside[u].push(v);
                continue;
            }
            mesh_degrees[u] += 1;
            if owner != SHARED {
                if count == 2 {
                    return Err("nonmanifold_hexagons");
                }
                exposed[u][count] = (v, owner);
                count += 1;
            }
        }
        if mesh_degrees[u] > 3 || count == 1 {
            return Err("nonmanifold_hexagons");
        }
        // Begin each boundary walk with the neighbor of lower input index.
        if count == 2 && exposed[u][0].0 > exposed[u][1].0 {
            exposed[u].swap(0, 1);
        }
    }

    let mut loops = Vec::new();
    let mut seen = vec![false; size];
    for start in 0..size {
        if seen[start] || exposed[start][0].1 == 0 {
            continue;
        }
        let mut sides = Vec::new();
        let (mut prev, mut from) = (start, start);
        loop {
            seen[from] = true;
            let v = &exposed[from];
            let (to, owner) = v[usize::from(v[0].0 == prev)];
            let owner = owner - 1;
            sides.push(Side { from, to, owner });
            if to == start {
                break;
            }
            (prev, from) = (from, to);
        }
        loops.push(sides);
    }
    Ok(Boundaries {
        loops,
        mesh_degrees,
    })
}
