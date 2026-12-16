//! Clean and total nanotube sizes. See EdgeReport.Tube.
use super::{Geometry, bonds::Graph, mesh::Hexagon};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct TubeSizes {
    pub total: usize,
    pub clean: usize,
}

#[derive(Default)]
pub(super) struct Tube {
    pub sizes: TubeSizes,
    // Map each zero-based input index to its one-based sheet index.
    // Zero marks atoms outside the nanotube.
    pub sheet_indices: Vec<usize>,
}

/// A carbon in the component counted by [crate::Analysis::tube_size].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TubeAtom {
    /// One-based input position in this frame, including all species.
    /// An explicit atom ID can differ from this position.
    pub source_row: usize,
    /// Cartesian position after joining the component across periodic faces.
    pub pos: [f64; 3],
    /// One-based sheet indices in [Geometry::tube_atoms], padded on the right with zeros.
    pub neighbors: [usize; 4],
}

impl Geometry<'_> {
    /// Connected tube atoms in input order with their original C–C bonds.
    /// Input positions and sheet indices are local to this frame even when
    /// the trajectory supplies persistent atom IDs.
    pub fn tube_atoms(&self) -> Vec<TubeAtom> {
        let tube = &self.topology.tube;
        let mut atoms = Vec::with_capacity(tube.sizes.total);
        for (i, &sheet_index) in tube.sheet_indices.iter().enumerate() {
            if sheet_index == 0 {
                continue;
            }
            let mut neighbors = [0; 4];
            for (slot, &j) in neighbors.iter_mut().zip(&self.topology.bonds[i]) {
                *slot = tube.sheet_indices[j];
                debug_assert_ne!(*slot, 0);
            }
            atoms.push(TubeAtom {
                source_row: i + 1,
                pos: self.xyz[i],
                neighbors,
            });
        }
        atoms
    }
}

/// The largest vertex-biconnected block containing a hexagon gives the
/// clean nanotube size. Its connected component gives the total size.
pub(super) fn select_tube(bonds: &Graph, faces: &[Hexagon]) -> Tube {
    if faces.is_empty() {
        return Tube::default();
    }
    // A ring lies in a single block. Mark one bond per hexagon in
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
    let mut best = TubeSizes::default();
    let mut start = 0;
    for &[root, ..] in faces {
        if order[root] != 0 {
            continue;
        }
        // This search visits each carbon reachable from the root once,
        // including branches that separate from the backbone at a cut vertex.
        let before = clock;
        let mut clean = 0;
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
                    clean = clean.max(child.size + 1);
                }
            } else {
                parent.low = parent.low.min(child.low);
                parent.size += child.size;
                parent.marked |= child.marked;
            }
        }
        let total = clock - before;
        // Break equal backbone sizes by the size of their own component.
        if (clean, total) > (best.clean, best.total) {
            best = TubeSizes { total, clean };
            start = before;
        }
    }
    // Each connected component occupies one uninterrupted span of DFS
    // numbers. Reuse that array so the export inherits the exact tie break.
    let mut sheet_index = 0;
    for visit in &mut order {
        *visit = if *visit > start && *visit <= start + best.total {
            sheet_index += 1;
            sheet_index
        } else {
            0
        };
    }
    debug_assert_eq!(sheet_index, best.total);
    Tube {
        sizes: best,
        sheet_indices: order,
    }
}
