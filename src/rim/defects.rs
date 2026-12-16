//! Shortest nonhexagonal rings connected to a candidate perimeter.
use super::{bonds::Graph, boundary::Side};
use std::collections::VecDeque;

/// Return a shortest cycle through u--v. Removing this bond leaves a
/// return path exactly when the bond lies on a cycle (Interface.lean).
fn shortest_ring(graph: &Graph, u: usize, v: usize) -> Option<Vec<usize>> {
    let mut parent = vec![usize::MAX; graph.len()];
    let mut queue = VecDeque::from([v]);
    parent[v] = v;
    while let Some(a) = queue.pop_front() {
        for &b in &graph[a] {
            if (a == v && b == u) || parent[b] != usize::MAX {
                continue;
            }
            parent[b] = a;
            if b == u {
                let mut ring = vec![u];
                let mut i = u;
                while i != v {
                    i = parent[i];
                    ring.push(i);
                }
                return Some(ring);
            }
            queue.push_back(b);
        }
    }
    None
}

/// Use just this rim and C--C bonds owned by no hexagon. This prevents
/// composite loops through the tube wall from masquerading as defects.
pub(super) fn interface_rings(
    sides: &[Side],
    outside: &Graph,
    atom_ids: Option<&[u64]>,
) -> Vec<Vec<usize>> {
    if sides.iter().all(|side| outside[side.from].is_empty()) {
        return Vec::new();
    }
    let mut graph = outside.clone();
    for &Side { from, to, .. } in sides {
        graph[from].push(to);
        graph[to].push(from);
    }
    // Break ties between equally short paths the same way after a dump
    // reorders its rows. Keep the cached topology in original row order.
    if let Some(ids) = atom_ids {
        for neighbors in &mut graph {
            neighbors.sort_by_id(ids);
        }
    }
    let mut rings = Vec::new();
    for side in sides {
        let u = side.from;
        for &v in &outside[u] {
            // A chord occurs in both endpoints' outside lists. Its flag
            // is symmetric (Interface.nonhex_symm), but tied return paths
            // can differ by direction. Use the smaller ID as u just once.
            let v_on_rim = graph[v].len() > outside[v].len();
            if v_on_rim && atom_ids.map_or(v < u, |ids| ids[v] < ids[u]) {
                continue;
            }
            let Some(mut ring) = shortest_ring(&graph, u, v) else {
                continue; // a dangling chain
            };
            if ring.len() == 6 {
                continue;
            }
            // Ring diagnostics are undirected. Start at the smallest atom
            // row and take its smaller neighbor first to remove duplicates.
            let start = (0..ring.len()).min_by_key(|&i| ring[i]).unwrap();
            ring.rotate_left(start);
            if ring[1] > ring[ring.len() - 1] {
                ring[1..].reverse();
            }
            rings.push(ring.into_iter().map(|i| i + 1).collect::<Vec<_>>());
        }
    }
    rings.sort_unstable_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    rings.dedup();
    rings
}
