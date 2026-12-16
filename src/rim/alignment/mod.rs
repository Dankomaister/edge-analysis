//! Align the nanotube after classifying the rim. Fit each wall after joining
//! periodic images. Only the final spin fit needs trajectory order.
mod geometry;
mod spin;

use super::{
    bonds::{Graph, Point, sub},
    mesh::{Hexagon, Topology},
    trace::centroid,
};
use crate::Frame;
use geometry::{axis, circle_center, cross, dot, unit};
pub use spin::Aligner;
use spin::Anchors;

/// Coordinates and mesh retained by [crate::Analyzer::analyze_snapshot].
pub struct Geometry<'a> {
    pub(super) frame: &'a Frame,
    pub(super) xyz: Vec<Point>,
    pub(super) topology: &'a Topology,
}

/// A centered wall and its atom correspondences, ready for [Aligner::align].
pub struct Alignment {
    xyz: Vec<Point>,
    basis: [Point; 3],
    oriented: bool,
    anchors: Anchors,
}

// Only traverse bonds in hexagons, so a chain to another cluster cannot
// bring unrelated face normals into the fit.
fn wall_faces(topology: &Topology) -> Vec<Hexagon> {
    let mut patch = vec![usize::MAX; topology.bonds.len()];
    let mut counts = Vec::new();
    let mut stack = Vec::new();
    for &[root, ..] in &topology.faces {
        if topology.tube.sheet_indices[root] == 0 {
            continue;
        }
        if patch[root] == usize::MAX {
            let id = counts.len();
            counts.push(0);
            stack.push(root);
            patch[root] = id;
            while let Some(u) = stack.pop() {
                for &v in &topology.bonds[u] {
                    if patch[v] == usize::MAX && !topology.outside[u].contains(&v) {
                        patch[v] = id;
                        stack.push(v);
                    }
                }
            }
        }
        counts[patch[root]] += 1;
    }
    let Some((largest, _)) = counts.iter().enumerate().max_by_key(|&(_, n)| n) else {
        return Vec::new();
    };
    topology
        .faces
        .iter()
        .copied()
        .filter(|f| patch[f[0]] == largest)
        .collect()
}

// The bond search already joined each carbon component. Translate
// components as units, so a tube longer than half a box is never split.
fn image_near(p: Point, origin: Point, cell: [Option<f64>; 3]) -> Point {
    std::array::from_fn(|i| match cell[i] {
        Some(l) => p[i] - ((p[i] - origin[i]) / l).round() * l,
        None => p[i],
    })
}

fn place_images(
    frame: &Frame,
    xyz: &mut [Point],
    bonds: &Graph,
    center: Point,
    wall: usize,
) -> Option<Point> {
    let iron: Vec<_> = frame
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (a.species == "Fe").then_some(i))
        .collect();
    if frame.cell.iter().any(Option::is_some) {
        let mut seen = vec![false; xyz.len()];
        // The iron particle is compact and lies outside the carbon bond network.
        for &i in &iron {
            xyz[i] = image_near(xyz[i], xyz[iron[0]], frame.cell);
            seen[i] = true;
        }
        let shift = |xyz: &mut [Point], indices: &[usize]| {
            let c = centroid(xyz, indices);
            let d = sub(c, image_near(c, center, frame.cell));
            for &i in indices {
                xyz[i] = sub(xyz[i], d);
            }
        };
        if !iron.is_empty() {
            shift(xyz, &iron);
        }
        let mut group = Vec::new();
        for root in 0..xyz.len() {
            if seen[root] {
                continue;
            }
            seen[root] = true;
            group.clear();
            group.push(root);
            let mut k = 0;
            while k < group.len() {
                for &v in &bonds[group[k]] {
                    if !seen[v] {
                        seen[v] = true;
                        group.push(v);
                    }
                }
                k += 1;
            }
            if !group.contains(&wall) {
                shift(xyz, &group);
            }
        }
    }
    (!iron.is_empty()).then(|| centroid(xyz, &iron))
}

impl Geometry<'_> {
    /// Estimate the axis from hexagon face normals and center the projected
    /// wall with a circle fit. The axis points away from the iron centroid
    /// when its projection resolves the sign. Returns `None` if the fit fails.
    /// The analyzed frame and its periodic cell stay unchanged.
    pub fn prepare_alignment(self) -> Option<Alignment> {
        let Self {
            frame,
            mut xyz,
            topology,
        } = self;
        let faces = wall_faces(topology);
        let mut count = vec![0; xyz.len()];
        for &i in faces.iter().flatten() {
            count[i] += 1;
        }
        let interior: Vec<_> = faces
            .iter()
            .copied()
            .filter(|f| f.iter().all(|&i| count[i] == 3))
            .collect();
        // Very short tubes can have no complete interior belt.
        let (faces, mut z) = match axis(&xyz, &interior) {
            Some(z) => (&interior, z),
            None => (&faces, axis(&xyz, &faces)?),
        };
        let mut indices: Vec<_> = faces.iter().flatten().copied().collect();
        indices.sort_unstable();
        indices.dedup();
        let center = centroid(&xyz, &indices);
        let iron = place_images(frame, &mut xyz, &topology.bonds, center, indices[0]);
        let projection = iron.map_or(0., |c| dot(z, sub(center, c)));
        let oriented = projection.abs() > 1e-8;
        // For a bare tube pick a reproducible initial sign. Corresponding
        // atoms can resolve either sign in subsequent frames.
        let direction = if oriented {
            projection
        } else {
            z.into_iter().max_by(|a, b| a.abs().total_cmp(&b.abs()))?
        };
        if direction < 0. {
            z = z.map(|v| -v);
        }
        let helper = if z[1].abs() < 0.9 {
            [0., 1., 0.]
        } else {
            [1., 0., 0.]
        };
        let x = unit(cross(helper, z))?;
        let basis = [x, cross(z, x), z];
        for p in &mut xyz {
            let d = sub(*p, center);
            *p = basis.map(|v| dot(v, d));
        }
        let [cx, cy] = circle_center(&xyz, &indices)?;
        for p in &mut xyz {
            p[0] -= cx;
            p[1] -= cy;
            if !p.iter().all(|v| v.is_finite()) {
                return None;
            }
        }
        let anchors = Anchors::new(frame, &topology.bonds, &indices, &xyz);
        Some(Alignment {
            xyz,
            basis,
            oriented,
            anchors,
        })
    }
}
