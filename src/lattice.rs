//! Exact lattice operations. See Lattice.lean and Rim.lean.
use std::fmt;

/// An oriented cyclic word in the six shortest graphene lattice directions.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Edge {
    labels: Vec<u8>,
    counts: [i64; 6],
}

impl Edge {
    /// Preserve the user's basis and traversal direction. Only the starting point changes.
    pub fn from_labels(labels: &[u8]) -> Option<Self> {
        let mut edge = Self::in_given_order(labels)?;
        edge.canonicalize();
        Some(edge)
    }

    pub(crate) fn in_given_order(labels: &[u8]) -> Option<Self> {
        if labels.is_empty() || labels.iter().any(|&i| i >= 6) {
            return None;
        }
        Some(Self::ordered(labels.to_vec()))
    }

    fn ordered(labels: Vec<u8>) -> Self {
        let mut counts = [0; 6];
        for &label in &labels {
            counts[label as usize] += 1;
        }
        Self { labels, counts }
    }

    fn canonicalize(&mut self) -> usize {
        let s = &self.labels;
        let rotation = |i| s[i..].iter().chain(&s[..i]);
        let offset = (0..s.len())
            .min_by(|&i, &j| rotation(i).cmp(rotation(j)))
            .unwrap_or(0);
        self.labels.rotate_left(offset);
        offset
    }

    /// The incoming step at each hexagon is followed by a clockwise turn
    /// of k - 2 for 1 to 5 exposed sides. Reject a net turn, even a full 360°.
    /// Return the cyclic offset too, so the atom trace can follow the labels.
    pub(crate) fn from_runs(runs: &[usize]) -> Option<(Self, usize)> {
        if runs.is_empty()
            || runs.iter().any(|k| !(1..=5).contains(k))
            || runs.iter().sum::<usize>() != 2 * runs.len()
        {
            return None;
        }
        let mut direction = 0;
        let mut labels = Vec::with_capacity(runs.len());
        for &k in runs {
            labels.push(direction);
            direction = ((usize::from(direction) + k + 4) % 6) as u8;
        }
        // Choose a unique basis by rotations only. A reflection would lose handedness.
        for _ in 0..6 {
            let mut edge = Self::ordered(labels);
            let (n, m) = edge.chirality();
            if n > 0 && m >= 0 {
                let offset = edge.canonicalize();
                return Some((edge, offset));
            }
            labels = edge.labels;
            for label in &mut labels {
                *label = (*label + 1) % 6;
            }
        }
        None // Zero translation: not a tube circuit.
    }

    /// Invert next = (direction + k - 2) mod 6, including the seam.
    pub(crate) fn decoded_runs(&self) -> impl Iterator<Item = usize> {
        self.labels
            .iter()
            .zip(self.labels.iter().cycle().skip(1))
            .map(|(&direction, &next)| usize::from((next + 8 - direction) % 6))
    }

    /// Public rim fields can be edited independently. Check the normalized
    /// word against the stored runs before attaching counts or atom rows.
    pub(crate) fn matches_trace(&self, runs: &[usize], atom_count: usize) -> bool {
        let (n, m) = self.chirality();
        if n <= 0 || m < 0 || atom_count != 2 * runs.len() || runs.len() != self.labels.len() {
            return false;
        }
        let mut sides = 0;
        for (k, &stored) in self.decoded_runs().zip(runs) {
            if k != stored || !(1..=4).contains(&k) {
                return false;
            }
            sides += k;
        }
        sides == atom_count
    }

    /// Incoming direction at each visited face, starting at the chosen cut.
    pub fn labels(&self) -> &[u8] {
        &self.labels
    }

    /// Multiplicities of labels 0 through 5 in one complete circuit.
    pub fn counts(&self) -> [i64; 6] {
        self.counts
    }

    /// Oriented chiral indices (n, m) in the basis of directions 0 and 1.
    /// Reflection may exchange the indices. They are never sorted by magnitude.
    pub fn chirality(&self) -> (i64, i64) {
        let [a, b, c, d, e, f] = self.counts;
        (a - c - d + f, b + c - e - f)
    }

    /// Ideal circumference, diameter (same unit as bond length), clockwise angle (degrees).
    /// Returns `None` for zero translation, a nonpositive or nonfinite bond
    /// length, or a circumference too large to represent.
    pub fn geometry(&self, bond_length: f64) -> Option<(f64, f64, f64)> {
        let (n, m) = self.chirality();
        if (n, m) == (0, 0) || !bond_length.is_finite() || bond_length <= 0.0 {
            return None;
        }
        let (n, m) = (n as f64, m as f64);
        let root3 = 3.0_f64.sqrt();
        let circumference = root3 * bond_length * (n * n + n * m + m * m).sqrt();
        if !circumference.is_finite() {
            return None;
        }
        let angle = (root3 * m).atan2(2.0 * n + m).to_degrees();
        Some((circumference, circumference / std::f64::consts::PI, angle))
    }
}

impl fmt::Display for Edge {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for label in &self.labels {
            write!(f, "{label}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edge(s: &str) -> Edge {
        Edge::from_labels(&s.bytes().map(|b| b - b'0').collect::<Vec<_>>()).unwrap()
    }

    fn runs(labels: &[u8]) -> Vec<usize> {
        labels
            .iter()
            .zip(labels.iter().cycle().skip(1))
            .map(|(&a, &b)| (b as i32 - a as i32 + 2).rem_euclid(6) as usize)
            .collect()
    }

    #[test]
    fn examples_from_edge_vectors() {
        for (s, counts) in [
            ("01010101010", [6, 5, 0, 0, 0, 0]),
            ("00110010011", [6, 5, 0, 0, 0, 0]),
            ("000012100011", [7, 4, 1, 0, 0, 0]),
            ("001105113201101045", [6, 7, 1, 1, 1, 2]),
        ] {
            let e = edge(s);
            assert_eq!(e.counts(), counts);
            assert_eq!(e.chirality(), (6, 5));
            let (c, d, a) = e.geometry(1.42).unwrap();
            assert!((c - 1.42 * 273.0_f64.sqrt()).abs() < 1e-10);
            assert!((d * std::f64::consts::PI - c).abs() < 1e-10);
            assert!((a - 26.996).abs() < 0.001);
        }
    }

    #[test]
    fn cyclic_not_multiset_or_reversal() {
        assert_eq!(edge("00101"), edge("10100"));
        assert_ne!(edge("01010101010"), edge("00110010011"));
        assert_ne!(edge("012"), edge("210"));
        assert_eq!(edge("101010").to_string(), "010101");
        assert!(Edge::from_labels(&[]).is_none());
        assert!(Edge::from_labels(&[6]).is_none());
        assert!(edge("03").geometry(1.42).is_none());
    }

    #[test]
    fn geometry_requires_finite_positive_dimensions() {
        let e = edge("0111");
        for length in [-1., 0., f64::INFINITY, f64::NAN, f64::MAX] {
            assert!(e.geometry(length).is_none());
        }
        let (_, _, angle) = e.geometry(1.42).unwrap();
        assert!((30.0..60.0).contains(&angle));
        assert!((angle + edge("0001").geometry(1.42).unwrap().2 - 60.).abs() < 1e-12);
    }

    #[test]
    fn runs_require_exposed_sides_and_a_nonzero_balanced_walk() {
        assert!(Edge::from_runs(&[]).is_none());
        assert!(Edge::from_runs(&[0, 4]).is_none());
        assert!(Edge::from_runs(&[6, 1, 1, 1, 1]).is_none());
        assert!(Edge::from_runs(&[1, 1, 1, 1, 1, 1, 5, 5]).is_none());
        assert!(Edge::from_runs(&[1; 6]).is_none());
        assert!(Edge::from_runs(&[3; 6]).is_none());
    }

    #[test]
    fn runs_encode_turns_with_arbitrary_start() {
        for s in ["000012100011", "0543021", "0111", "00000"] {
            let labels: Vec<_> = s.bytes().map(|i| i - b'0').collect();
            let mut runs = runs(&labels);
            for _ in 0..s.len() {
                let (e, _) = Edge::from_runs(&runs).unwrap();
                assert_eq!(e, edge(s));
                runs.rotate_left(1);
            }
        }
    }

    #[test]
    fn short_words_round_trip_at_the_same_step_and_atom_offsets() {
        // Check Atoms.canonical_trace on every word of up to six steps
        // already in the unique sector selected by the tracer.
        for len in 1..=6 {
            for mut code in 0..6usize.pow(len) {
                let labels: Vec<_> = (0..len)
                    .map(|_| {
                        let label = (code % 6) as u8;
                        code /= 6;
                        label
                    })
                    .collect();
                let raw = Edge::in_given_order(&labels).unwrap();
                let (n, m) = raw.chirality();
                if n <= 0 || m < 0 {
                    continue;
                }
                let mut ks = runs(&labels);
                let result = Edge::from_runs(&ks);
                let balanced = ks.iter().sum::<usize>() == 2 * labels.len();
                assert_eq!(
                    raw.matches_trace(&ks, 2 * labels.len()),
                    balanced && ks.iter().all(|k| (1..=4).contains(k))
                );
                if ks.contains(&0) || !balanced {
                    assert!(result.is_none());
                    assert!(raw.atom_sites().is_none());
                    continue;
                }
                let (edge, cut) = result.unwrap();
                assert!(cut < labels.len());
                assert_eq!(edge, Edge::from_labels(&labels).unwrap());
                let mut degrees: Vec<_> = raw
                    .atom_sites()
                    .unwrap()
                    .iter()
                    .map(|s| s.mesh_degree)
                    .collect();
                degrees.rotate_left(ks[..cut].iter().sum());
                ks.rotate_left(cut);
                assert_eq!(runs(edge.labels()), ks);
                let sites = edge.atom_sites().unwrap();
                assert!(sites.iter().map(|s| s.mesh_degree).eq(degrees));
                assert!(
                    sites.iter().map(|s| s.step).eq(ks
                        .iter()
                        .enumerate()
                        .flat_map(|(j, &k)| std::iter::repeat_n(j, k)))
                );

                // Rim.mirror_chiral swaps the indices. A zigzag vector
                // lands on the excluded axis and rotates back to (n, 0).
                ks.reverse();
                let (mirror, _) = Edge::from_runs(&ks).unwrap();
                assert_eq!(mirror.chirality(), if m == 0 { (n, 0) } else { (m, n) });
            }
        }
    }
}
