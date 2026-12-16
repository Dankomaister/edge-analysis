//! Geometry of a locally cylindrical hexagon mesh.
use super::{Hexagon, Point, sub};

pub(super) fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross([x, y, z]: Point, [u, v, w]: Point) -> Point {
    [y * w - z * v, z * u - x * w, x * v - y * u]
}

pub(super) fn unit(p: Point) -> Option<Point> {
    let len = dot(p, p).sqrt();
    (len.is_finite() && len > 1e-12).then(|| p.map(|x| x / len))
}

// Sum oriented triangle areas around the first vertex. Reversing a
// face changes the normal's sign but leaves its outer product invariant.
fn normal(xyz: &[Point], face: &Hexagon) -> Option<Point> {
    let mut total = [0.; 3];
    for pair in face[1..].windows(2) {
        let v = cross(
            sub(xyz[pair[0]], xyz[face[0]]),
            sub(xyz[pair[1]], xyz[face[0]]),
        );
        for i in 0..3 {
            total[i] += v[i];
        }
    }
    unit(total)
}

// Symmetric Jacobi eigensolver for the 3x3 sum of n n^T. Apply each plane
// rotation to both sides of the matrix and accumulate eigenvectors as rows.
fn smallest_axis(mut m: [Point; 3]) -> Option<Point> {
    let mut basis = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let trace = m[0][0] + m[1][1] + m[2][2];
    for _ in 0..10 {
        let mut changed = false;
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            if m[i][j].abs() <= 1e-14 * trace {
                continue;
            }
            changed = true;
            let (s, c) = (0.5 * (2. * m[i][j]).atan2(m[i][i] - m[j][j])).sin_cos();
            for row in &mut m {
                (row[i], row[j]) = (c * row[i] + s * row[j], c * row[j] - s * row[i]);
            }
            for a in [&mut m, &mut basis] {
                for k in 0..3 {
                    (a[i][k], a[j][k]) = (c * a[i][k] + s * a[j][k], c * a[j][k] - s * a[i][k]);
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| m[i][i].total_cmp(&m[j][j]));
    let [i, j, _] = order;
    // A flat sheet has two near-zero eigenvalues. A nearly isotropic
    // set of faces has no preferred axis either.
    if m[j][j] < 0.05 * trace || m[i][i] >= 0.5 * m[j][j] {
        return None;
    }
    unit(basis[i])
}

pub(super) fn axis(xyz: &[Point], faces: &[Hexagon]) -> Option<Point> {
    let mut m = [[0.; 3]; 3];
    let mut normals = 0;
    for n in faces.iter().filter_map(|f| normal(xyz, f)) {
        normals += 1;
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += n[i] * n[j];
            }
        }
    }
    // A folded or collapsed face can have zero net area. It supplies
    // no direction and cannot count toward the minimum for a fit.
    if normals < 3 {
        return None;
    }
    smallest_axis(m)
}

// Algebraic circle fit in the plane perpendicular to the axis. The
// coordinates have zero mean, so the unknown constant drops out of both
// normal equations for the center.
pub(super) fn circle_center(xyz: &[Point], indices: &[usize]) -> Option<[f64; 2]> {
    let (mut xx, mut xy, mut yy, mut xr, mut yr) = (0., 0., 0., 0., 0.);
    for &i in indices {
        let [x, y, _] = xyz[i];
        xx += x * x;
        xy += x * y;
        yy += y * y;
        xr += x * (x * x + y * y);
        yr += y * (x * x + y * y);
    }
    let det = xx * yy - xy * xy;
    if det <= 1e-12 * (xx + yy).powi(2) {
        return None;
    }
    Some([
        (yy * xr - xy * yr) / (2. * det),
        (xx * yr - xy * xr) / (2. * det),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn axis_requires_three_usable_normals_and_ignores_face_orientation() {
        let mut xyz = Vec::new();
        for i in 0..6 {
            let (s, c) = (i as f64 * std::f64::consts::FRAC_PI_3).sin_cos();
            xyz.extend([[c, 0., s], [0., c, s], [-c, 1., s], [c, 0., 0.]]);
        }
        let face = |offset| std::array::from_fn(|i| 4 * i + offset);
        assert!(axis(&xyz, &[face(0), face(1), face(3)]).is_none());
        let z = axis(&xyz, &[face(0), face(1), face(2)]).unwrap();
        assert!((z[2].abs() - 1.).abs() < 1e-12);
        assert!(circle_center(&xyz, &face(3)).is_none());
    }

    #[test]
    fn least_eigenvector_for_an_arbitrary_direction_and_degenerate_cases() {
        let n = unit([2., -3., 5.]).unwrap();
        let m = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j) - n[i] * n[j]));
        assert!((dot(smallest_axis(m).unwrap(), n).abs() - 1.).abs() < 1e-13);
        assert!(smallest_axis([[0.; 3]; 3]).is_none());
        assert!(smallest_axis([[1., 0., 0.], [0., 0., 0.], [0., 0., 0.]]).is_none());
        assert!(smallest_axis([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]).is_none());
    }
}
