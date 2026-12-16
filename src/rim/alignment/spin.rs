//! Register each cylindrical wall against the first usable one.
use super::{Alignment, Frame, Graph, Point, geometry::dot};

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Id(u64),
    Neighbors([isize; 4]),
}

struct Anchor {
    key: Key,
    rank: usize,
    xy: [f64; 2],
}

pub(super) struct Anchors(Vec<Anchor>);

impl Alignment {
    /// Median distance of the wall atoms from the fitted axis in ångströms.
    /// The remaining spin rotation preserves all of these distances.
    pub fn wall_radius(&self) -> f64 {
        let mut radii: Vec<_> = self
            .anchors
            .0
            .iter()
            .map(|a| a.xy[0].hypot(a.xy[1]))
            .collect();
        radii.sort_unstable_by(f64::total_cmp);
        let n = radii.len();
        radii[(n - 1) / 2].midpoint(radii[n / 2])
    }
}

impl Anchors {
    pub(super) fn new(frame: &Frame, bonds: &Graph, indices: &[usize], xyz: &[Point]) -> Self {
        // Offsets to bonded neighbors survive a uniform shift in input positions,
        // such as deleting a dissolved carbon before a block of wall atoms.
        let mut points = Vec::with_capacity(indices.len());
        for (rank, &i) in indices.iter().enumerate() {
            let key = if let Some(atom_ids) = &frame.atom_ids {
                Key::Id(atom_ids[i])
            } else {
                let mut offsets = [0; 4];
                for (slot, &j) in offsets.iter_mut().zip(&bonds[i]) {
                    *slot = j as isize - i as isize;
                }
                offsets.sort_unstable();
                Key::Neighbors(offsets)
            };
            let [x, y, _] = xyz[i];
            points.push(Anchor {
                key,
                rank,
                xy: [x, y],
            });
        }
        points.sort_unstable_by_key(|a| (a.key, a.rank));
        Self(points)
    }

    fn correspondences(&self, current: &Self) -> Vec<([f64; 2], [f64; 2])> {
        // Use repeated offsets only if the entire sequence of wall patterns
        // is preserved. Matching repeated keys by input position can
        // introduce an artificial rotation by a whole lattice period.
        let sequence = |a: &Anchor| (a.key, a.rank);
        let same = self
            .0
            .iter()
            .map(sequence)
            .eq(current.0.iter().map(sequence));
        if same {
            return self
                .0
                .iter()
                .zip(&current.0)
                .map(|(a, b)| (a.xy, b.xy))
                .collect();
        }
        let mut pairs = Vec::new();
        let same_key = |a: &Anchor, b: &Anchor| a.key == b.key;
        let mut candidates = current.0.chunk_by(same_key).peekable();
        for group in self.0.chunk_by(same_key) {
            let [a] = group else {
                continue;
            };
            while candidates.peek().is_some_and(|g| g[0].key < a.key) {
                candidates.next();
            }
            if let Some([b]) = candidates.peek().copied()
                && b.key == a.key
            {
                pairs.push((a.xy, b.xy));
            }
        }
        pairs
    }

    fn fit(&self, current: &Self, oriented: bool) -> Option<Rotation> {
        let mut pairs = self.correspondences(current);
        // An atom at the axis in either frame carries no azimuth. Counting
        // it as an inlier can make one informative match look like three.
        pairs.retain(|&([u, v], [x, y])| (x != 0. || y != 0.) && (u != 0. || v != 0.));
        if pairs.len() < 3 {
            return None;
        }
        // The two possible signs of an unoriented axis are related by a
        // half turn about x. Flip y and z together to preserve chirality.
        // See Alignment.spin_proper and Alignment.least_squares.
        let mut sums = [[0.; 2]; 2];
        for &([u, v], [x, y]) in &pairs {
            sums[0][0] += x * u + y * v;
            sums[0][1] += x * v - y * u;
            sums[1][0] += x * u - y * v;
            sums[1][1] += x * v + y * u;
        }
        let length = |[a, b]: [f64; 2]| a.hypot(b);
        let flip = !oriented && length(sums[1]) > length(sums[0]);
        let [c, s] = sums[usize::from(flip)];
        let initial = Rotation::new(c, s, flip)?;
        // A neighbor pattern can coincide by accident. For frames without atom IDs,
        // refit to the majority within 30 degrees of the common spin.
        let inferred = matches!(self.0.first()?.key, Key::Neighbors(_));
        let (mut cos, mut sin, mut weight, mut count) = (0., 0., 0., 0);
        for &([u, v], [x, y]) in &pairs {
            let y = initial.sign * y;
            let a = x * u + y * v;
            let b = x * v - y * u;
            let radius_product = a.hypot(b);
            if inferred && a * initial.c + b * initial.s < (3f64.sqrt() / 2.) * radius_product {
                continue;
            }
            cos += a;
            sin += b;
            weight += radius_product;
            count += 1;
        }
        if count < 3 || 2 * count <= pairs.len() || cos.hypot(sin) < 0.8 * weight {
            return None;
        }
        Rotation::new(cos, sin, flip)
    }
}

struct Rotation {
    c: f64,
    s: f64,
    sign: f64,
}

impl Rotation {
    fn new(c: f64, s: f64, flip: bool) -> Option<Self> {
        let norm = c.hypot(s);
        (norm.is_finite() && norm > 1e-12).then(|| Self {
            c: c / norm,
            s: s / norm,
            sign: if flip { -1. } else { 1. },
        })
    }

    fn apply(&self, [x, y, z]: Point) -> Point {
        [
            self.c * x - self.s * self.sign * y,
            self.s * x + self.c * self.sign * y,
            self.sign * z,
        ]
    }

    // Without reliable correspondences, transport the previous transverse
    // direction by the shortest rotation between the two tube axes.
    fn transport([old_x, _, old_z]: [Point; 3], wall: &Alignment) -> Self {
        let [x, y, mut z] = wall.basis;
        let flip = !wall.oriented && dot(old_z, z) < 0.;
        if flip {
            z = z.map(|v| -v);
        }
        let k = dot(old_x, z) / (1. + dot(old_z, z)).max(1e-12);
        let next = std::array::from_fn(|i| old_x[i] - k * (old_z[i] + z[i]));
        Self::new(
            dot(next, x),
            if flip { dot(next, y) } else { -dot(next, y) },
            flip,
        )
        .unwrap_or(Self {
            c: 1.,
            s: 0.,
            sign: 1.,
        })
    }
}

/// Keeps a fixed spin reference across a trajectory. Supply frames in order.
#[derive(Default)]
pub struct Aligner {
    reference: Option<Reference>,
}

struct Reference {
    anchors: Anchors,
    previous: [Point; 3],
}

impl Aligner {
    /// Finish an [Alignment] from [super::Geometry::prepare_alignment].
    /// Returns coordinates in input order and whether the reference spin
    /// was established or matched. False indicates an axis-only alignment.
    pub fn align(&mut self, mut wall: Alignment) -> (Vec<[f64; 3]>, bool) {
        let Some(reference) = &mut self.reference else {
            self.reference = Some(Reference {
                anchors: wall.anchors,
                previous: wall.basis,
            });
            return (wall.xyz, true);
        };
        let fit = reference.anchors.fit(&wall.anchors, wall.oriented);
        let locked = fit.is_some();
        let rotation = fit.unwrap_or_else(|| Rotation::transport(reference.previous, &wall));
        for p in &mut wall.xyz {
            *p = rotation.apply(*p);
        }
        let [x, y, z] = wall.basis;
        for i in 0..3 {
            let column = rotation.apply([x[i], y[i], z[i]]);
            for (row, v) in wall.basis.iter_mut().zip(column) {
                row[i] = v;
            }
        }
        reference.previous = wall.basis;
        (wall.xyz, locked)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn anchors(points: &[[f64; 2]]) -> Anchors {
        Anchors(
            points
                .iter()
                .enumerate()
                .map(|(rank, &xy)| Anchor {
                    key: Key::Neighbors([rank as isize; 4]),
                    rank,
                    xy,
                })
                .collect(),
        )
    }

    #[test]
    fn spin_needs_three_azimuths_and_refits_after_rejecting_outliers() {
        let sparse = anchors(&[[0., 0.], [1., 0.], [0., 1.]]);
        assert!(sparse.fit(&sparse, true).is_none());

        let reference = anchors(&[[1., 0.], [0., 1.], [-1., 0.], [0., -1.]]);
        // A 90 degree spin on the first three pairs and one spurious match.
        let current = anchors(&[[0., 1.], [-1., 0.], [0., -1.], [0., -1.]]);
        let rotation = reference.fit(&current, true).unwrap();
        assert_eq!(rotation.apply([2., 3., 4.]), [3., -2., 4.]);
    }

    #[test]
    fn unmatched_bare_wall_keeps_the_nearer_sign_and_transverse_direction() {
        let previous = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        let wall = Alignment {
            xyz: Vec::new(),
            basis: [[0., 1., 0.], [1., 0., 0.], [0., 0., -1.]],
            oriented: false,
            anchors: anchors(&[]),
        };
        let rotation = Rotation::transport(previous, &wall);
        assert_eq!(rotation.apply([3., 2., -4.]), [2., 3., 4.]);
    }
}
