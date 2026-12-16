//! Detect nonhexagonal interface rings on a candidate rim.
use super::{bonds::Graph, boundary::Side};
use std::collections::VecDeque;

/// Find one shortest ring through bond u–v. Removing this bond leaves a
/// return path exactly when the bond lies on a ring (Interface.lean).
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

/// Test each extra bond touching the rim. Allow only the current loop and
/// bonds outside the hexagon mesh to exclude shortcuts through the wall.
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
    // When available, use atom IDs to break ties between equally short
    // paths even after the input order changes. Keep the cache in input order.
    if let Some(ids) = atom_ids {
        for neighbors in &mut graph {
            neighbors.sort_by_id(ids);
        }
    }
    let mut rings = Vec::new();
    for side in sides {
        let u = side.from;
        for &v in &outside[u] {
            // Test a chord between rim atoms once. The result is symmetric
            // (Interface.nonhex_symm), but tied paths can depend on direction.
            // Use the smaller atom ID or input index as u.
            let v_on_rim = graph[v].len() > outside[v].len();
            if v_on_rim && atom_ids.map_or(v < u, |ids| ids[v] < ids[u]) {
                continue;
            }
            let Some(mut ring) = shortest_ring(&graph, u, v) else {
                continue; // No return path through the allowed bonds.
            };
            if ring.len() == 6 {
                continue;
            }
            // To remove duplicates, start at the smallest input index and
            // visit the ring neighbor with lower index first.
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
