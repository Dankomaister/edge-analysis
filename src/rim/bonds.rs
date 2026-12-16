//! Construct the carbon graph and lift bonded components across periodic faces.
use super::compact;
use crate::Frame;

pub(super) type Point = [f64; 3];
pub(super) type Graph = Vec<Neighbors>;

/// A fifth bond disqualifies a frame. Keep the four possible edges inline.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Neighbors {
    vertices: [usize; 4],
    len: usize,
}

impl Neighbors {
    // When stripping mesh edges in boundary order, reuse the inline storage.
    pub(super) fn clear(&mut self) {
        self.len = 0;
    }

    pub(super) fn push(&mut self, vertex: usize) {
        self.vertices[self.len] = vertex;
        self.len += 1;
    }

    pub(super) fn sort_by_id(&mut self, ids: &[u64]) {
        self.vertices[..self.len].sort_unstable_by_key(|&v| ids[v]);
    }
}

impl std::ops::Deref for Neighbors {
    type Target = [usize];

    fn deref(&self) -> &[usize] {
        &self.vertices[..self.len]
    }
}

impl<'a> IntoIterator for &'a Neighbors {
    type Item = &'a usize;
    type IntoIter = std::slice::Iter<'a, usize>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

pub(super) fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}

/// Minimum-image C–C graph. Atom indices are preserved even in mixed systems.
pub(super) fn bonds(frame: &Frame, cutoff: f64) -> Result<(Graph, Vec<Point>), &'static str> {
    // Both kernels compare squared distances. Overflow or underflow
    // here could silently drop bonds even strictly inside the cutoff.
    let cutoff2 = cutoff * cutoff;
    if !cutoff2.is_normal()
        || cutoff <= 0.0
        || frame
            .cell
            .iter()
            .flatten()
            .any(|&l| !l.is_finite() || l <= 2.0 * cutoff)
    {
        return Err("invalid_cutoff_or_cell");
    }
    let mut xyz = Vec::with_capacity(frame.atoms.len());
    let mut carbons = Vec::with_capacity(frame.atoms.len());
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for (i, atom) in frame.atoms.iter().enumerate() {
        if !atom.pos.iter().all(|v| v.is_finite()) {
            return Err("invalid_coordinates");
        }
        xyz.push(atom.pos);
        if atom.species == "C" {
            carbons.push(i);
            for k in 0..3 {
                lo[k] = lo[k].min(atom.pos[k]);
                hi[k] = hi[k].max(atom.pos[k]);
            }
        }
    }

    // See Periodic.compact_bond and compact_lift. Use the same division as
    // the image correction, with a strict bound so half-cell ties fall back.
    // On bonded pairs each coordinate difference is smaller than cutoff.
    // Keeping both endpoints at least cutoff away from zero on the same
    // side makes their ratio at most two (Periodic.sterbenz_range), so
    // Sterbenz's lemma makes the subtraction and lift back to the original
    // coordinate exact. A nonperiodic frame never needs a lift.
    let direct = frame.cell.iter().all(Option::is_none)
        || (0..3).all(|k| {
            (lo[k] >= cutoff || hi[k] <= -cutoff)
                && frame.cell[k].is_none_or(|length| (hi[k] - lo[k]) / length < 0.5)
        });
    if direct {
        let adj = compact::bonds(&xyz, &carbons, cutoff2)?;
        return Ok((adj, xyz));
    }
    periodic_bonds(frame.cell, cutoff, xyz, &carbons)
}

// Keep vector registers live across neighbor insertions in the compact path.
#[inline(always)]
pub(super) fn connect(adj: &mut Graph, i: usize, j: usize) -> Result<(), &'static str> {
    if adj[i].len() >= 4 || adj[j].len() >= 4 {
        return Err("overcoordinated_carbon");
    }
    adj[i].push(j);
    adj[j].push(i);
    Ok(())
}

pub(super) fn periodic_bonds(
    cell: [Option<f64>; 3],
    cutoff: f64,
    mut xyz: Vec<Point>,
    carbons: &[usize],
) -> Result<(Graph, Vec<Point>), &'static str> {
    let mut adj = vec![Neighbors::default(); xyz.len()];
    let displacement = |a: Point, b: Point| {
        let mut d = sub(a, b);
        for (x, length) in d.iter_mut().zip(cell) {
            if let Some(l) = length {
                *x -= (*x / l).round() * l;
            }
        }
        d
    };
    for (p, &i) in carbons.iter().enumerate() {
        for &j in &carbons[..p] {
            let [x, y, z] = displacement(xyz[i], xyz[j]);
            if x * x + y * y + z * z < cutoff * cutoff {
                connect(&mut adj, i, j)?;
            }
        }
    }

    // Lift each finite component into one periodic image before taking centroids.
    // Periodic.lift_nearest and lift_check justify reusing an already
    // lifted position and checking its consistency around each cycle.
    let mut seen = vec![false; xyz.len()];
    let mut stack = Vec::new();
    for &start in carbons {
        if seen[start] || adj[start].is_empty() {
            continue;
        }
        seen[start] = true;
        stack.push(start);
        while let Some(i) = stack.pop() {
            for &j in &adj[i] {
                let delta = displacement(xyz[j], xyz[i]);
                let next = std::array::from_fn(|k| xyz[i][k] + delta[k]);
                if !seen[j] {
                    seen[j] = true;
                    xyz[j] = next;
                    stack.push(j);
                } else if sub(next, xyz[j]).iter().any(|d| d.abs() > cutoff) {
                    return Err("periodic_network");
                }
            }
        }
    }
    Ok((adj, xyz))
}
