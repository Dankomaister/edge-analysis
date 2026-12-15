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
    /// of k - 2 for k exposed sides. Reject a net turn, even a full 360°.
    /// Return the cyclic offset too, so the atom trace can follow the labels.
    pub(crate) fn from_runs(runs: &[usize]) -> Option<(Self, usize)> {
        if runs.iter().sum::<usize>() != 2 * runs.len() {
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
    /// A zero translation has no tube geometry or chiral angle.
    pub fn geometry(&self, bond_length: f64) -> Option<(f64, f64, f64)> {
        let (n, m) = self.chirality();
        if (n, m) == (0, 0) || !bond_length.is_finite() || bond_length <= 0.0 {
            return None;
        }
        let (n, m) = (n as f64, m as f64);
        let root3 = 3.0_f64.sqrt();
        let circumference = root3 * bond_length * (n * n + n * m + m * m).sqrt();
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
    fn runs_encode_turns_with_arbitrary_start() {
        assert!(Edge::from_runs(&[1; 6]).is_none());
        assert!(Edge::from_runs(&[3; 6]).is_none());
        for s in ["000012100011", "001105113201101045", "0111", "00000"] {
            let labels: Vec<_> = s.bytes().map(|i| i - b'0').collect();
            let mut runs: Vec<_> = labels
                .iter()
                .zip(labels.iter().cycle().skip(1))
                .map(|(&a, &b)| ((b + 8 - a) % 6) as usize)
                .collect();
            for _ in 0..s.len() {
                let (e, _) = Edge::from_runs(&runs).unwrap();
                assert_eq!(e, edge(s));
                runs.rotate_left(1);
            }
        }
    }
}
