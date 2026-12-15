//! Tube membership by vertex-biconnected carbon blocks. See EdgeReport.Tube.
use super::{bonds::Graph, mesh::Hexagon};

/// Count vertices of the largest block with a hexagonal face.
pub(super) fn tube_size(bonds: &Graph, faces: &[Hexagon]) -> usize {
    if faces.is_empty() {
        return 0;
    }
    // A cycle lies in a single block. Mark one edge per hexagon, in
    // both adjacency lists, so either direction of traversal detects it.
    let mut witness = vec![0u8; bonds.len()];
    for &[a, b, ..] in faces {
        for (u, v) in [(a, b), (b, a)] {
            let slot = bonds[u].iter().position(|&w| w == v).unwrap();
            witness[u] |= 1 << slot;
        }
    }

    // Iterative Tarjan DFS. Instead of storing each block's edges, keep
    // the vertex count and witness flag for the part still open below u.
    struct Visit {
        u: usize,
        parent: usize,
        next: usize,
        low: usize,
        size: usize,
        marked: bool,
    }
    let mut order = vec![0; bonds.len()];
    let mut clock = 0;
    let mut stack = Vec::with_capacity(bonds.len());
    let mut largest = 0;
    for &[root, ..] in faces {
        if order[root] != 0 {
            continue;
        }
        clock += 1;
        order[root] = clock;
        stack.push(Visit {
            u: root,
            parent: root,
            next: 0,
            low: clock,
            size: 1,
            marked: false,
        });
        while let Some(node) = stack.last_mut() {
            let u = node.u;
            if let Some(&v) = bonds[u].get(node.next) {
                let marked = witness[u] & (1 << node.next) != 0;
                node.next += 1;
                if order[v] == 0 {
                    clock += 1;
                    order[v] = clock;
                    stack.push(Visit {
                        u: v,
                        parent: u,
                        next: 0,
                        low: clock,
                        size: 1,
                        marked,
                    });
                } else if v != node.parent && order[v] < order[u] {
                    // A back edge is counted only at its descendant end.
                    node.low = node.low.min(order[v]);
                    node.marked |= marked;
                }
                continue;
            }

            let child = stack.pop().unwrap();
            let Some(parent) = stack.last_mut() else {
                break;
            };
            if child.low >= order[parent.u] {
                // No back edge reaches above the parent. Close this block,
                // counting the parent once while retaining it for its own.
                if child.marked {
                    largest = largest.max(child.size + 1);
                }
            } else {
                parent.low = parent.low.min(child.low);
                parent.size += child.size;
                parent.marked |= child.marked;
            }
        }
    }
    largest
}
