//! Induced six-cycles and cached connectivity. Coordinates are always frame-local.
use super::{
    bonds::Graph,
    boundary::{Boundaries, boundaries},
    tube::{TubeSizes, tube_sizes},
};

pub(super) type Hexagon = [usize; 6];

pub(super) struct Topology {
    pub(super) bonds: Graph,
    pub(super) faces: Vec<Hexagon>,
    pub(super) tube: TubeSizes,
    pub(super) mesh: Boundaries,
    pub(super) outside: Graph,
}

impl Topology {
    pub(super) fn build(bonds: Graph, previous: Option<&Self>) -> Result<Self, &'static str> {
        let faces = hexagons(&bonds, previous);
        let mut outside = bonds.clone();
        let mesh = boundaries(&faces, &mut outside)?;
        let tube = tube_sizes(&bonds, &faces);
        Ok(Self {
            bonds,
            faces,
            tube,
            mesh,
            outside,
        })
    }
}

/// Enumerate induced six-cycles once: minimum atom first, smaller neighbor second.
pub(super) fn hexagons(adj: &Graph, previous: Option<&Topology>) -> Vec<Hexagon> {
    fn extend(adj: &Graph, path: &mut Hexagon, len: usize, faces: &mut Vec<Hexagon>) {
        let last = path[len - 1];
        if len > 2 && adj[last].contains(&path[0]) {
            if len == 6 && path[1] < last {
                faces.push(*path);
            }
            return;
        }
        if len == 6 {
            return;
        }
        for &v in &adj[last] {
            if v <= path[0] || path[..len].contains(&v) {
                continue;
            }
            if len > 2 && path[1..len - 1].iter().any(|u| adj[v].contains(u)) {
                continue; // An extra bond inside the cycle is a chord.
            }
            path[len] = v;
            extend(adj, path, len + 1, faces);
        }
    }
    // Every possible edge or chord of a six-cycle touches a vertex at
    // distance <= 2 from its minimum vertex. If those adjacency lists
    // agree, the old and new rooted cycles agree in both directions.
    // Mark affected roots in the new graph (see Rim.lean).
    let previous = previous.filter(|t| t.bonds.len() == adj.len());
    let mut dirty = vec![previous.is_none(); adj.len()];
    let mut cached = &[][..];
    if let Some(t) = previous {
        cached = t.faces.as_slice();
        for (u, row) in adj.iter().enumerate() {
            if *row != t.bonds[u] {
                dirty[u] = true;
                for &v in row {
                    dirty[v] = true;
                    for &w in &adj[v] {
                        dirty[w] = true;
                    }
                }
            }
        }
    }

    let mut faces = Vec::with_capacity(cached.len());
    for (i, neighbors) in adj.iter().enumerate() {
        // Both searches enumerate faces grouped by their minimum vertex.
        while let Some((face, rest)) = cached.split_first() {
            if face[0] != i {
                break;
            }
            if !dirty[i] {
                faces.push(*face);
            }
            cached = rest;
        }
        if dirty[i] && neighbors.len() >= 2 {
            extend(adj, &mut [i; 6], 1, &mut faces);
        }
    }
    faces
}
