//! Orient a boundary in 3D and encode its hexagon-to-hexagon steps.
use super::{
    Rim,
    bonds::{Graph, Point, sub},
    boundary::Side,
    defects::interface_rings,
    mesh::Hexagon,
};
use crate::lattice::Edge;

pub(super) fn centroid(points: &[Point], ids: &[usize]) -> Point {
    std::array::from_fn(|i| ids.iter().map(|&v| points[v][i]).sum::<f64>() / ids.len() as f64)
}

fn triple([x, y, z]: Point, [a, b, c]: Point, [u, v, w]: Point) -> f64 {
    x * (b * w - c * v) + y * (c * u - a * w) + z * (a * v - b * u)
}

pub(super) struct Trace {
    pub(super) rim: Rim,
    pub(super) provisional: Option<Edge>,
}

impl Trace {
    /// The cut is at a face change, so even a run crossing the original
    /// start of the loop is contiguous here. A k-side run starts at an
    /// inner atom, followed by k-1 outer atoms (see EdgeReport.lean).
    pub(super) fn from_mesh(edge: Edge, runs: Vec<usize>, atoms: Vec<usize>) -> Self {
        if runs.contains(&5) {
            let mut groups = Vec::new();
            let mut start = 0;
            for k in runs {
                if k == 5 {
                    groups.push(std::array::from_fn(|i| atoms[start + 1 + i]));
                }
                start += k;
            }
            return Self {
                rim: Rim::FourOuter { groups },
                provisional: Some(edge),
            };
        }
        Self {
            rim: Rim::Valid { edge, runs, atoms },
            provisional: None,
        }
    }
}

pub(super) fn trace(
    mut sides: Vec<Side>,
    faces: &[Hexagon],
    xyz: &[Point],
    outside: &Graph,
    atom_ids: Option<&[u64]>,
) -> Result<Option<Trace>, &'static str> {
    let n = sides.len();
    let changes = |s: &[Side]| {
        (0..n)
            .filter(|&i| s[i].owner != s[(i + n - 1) % n].owner)
            .collect::<Vec<_>>()
    };
    // Zero total turn: each change of owner corresponds to one lattice step.
    let mut starts = changes(&sides);
    if n != 2 * starts.len() {
        return Ok(None);
    }

    let rings = interface_rings(&sides, outside, atom_ids);
    // A nonhexagonal interface always disqualifies this rim. Its exposed
    // mesh can still provide a provisional word for the trajectory table.
    let defective = !rings.is_empty();
    let defect = |provisional| {
        Some(Trace {
            rim: Rim::InterfaceDefect { rings },
            provisional,
        })
    };

    // Looking from outside the tube, keep the graphene on the right.
    let center = centroid(xyz, &sides.iter().map(|s| s.from).collect::<Vec<_>>());
    let mut score = 0.0;
    let mut magnitude = 0.0;
    for side in &sides {
        let a = xyz[side.from];
        let t = triple(
            sub(xyz[side.to], a),
            sub(centroid(xyz, &faces[side.owner]), a),
            sub(a, center),
        );
        score += t;
        magnitude += t.abs();
    }
    if !score.is_finite() || score.abs() <= 1e-8 * magnitude {
        if defective {
            return Ok(defect(None));
        }
        return Err("ambiguous_orientation");
    }
    if score > 0.0 {
        sides.reverse();
        for side in &mut sides {
            std::mem::swap(&mut side.from, &mut side.to);
        }
        starts = changes(&sides);
    }

    // End the last run at the next periodic copy of the first change.
    starts.push(starts[0] + n);
    let mut runs: Vec<_> = starts.windows(2).map(|w| w[1] - w[0]).collect();
    let candidate = Edge::from_runs(&runs);
    if defective {
        return Ok(defect(candidate.map(|(edge, _)| edge)));
    }
    let Some((edge, offset)) = candidate else {
        return Ok(None);
    };
    runs.rotate_left(offset);
    sides.rotate_left(starts[offset]);
    let atoms = sides.iter().map(|s| s.from + 1).collect();
    Ok(Some(Trace::from_mesh(edge, runs, atoms)))
}
