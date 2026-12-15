//! Fast path for the compact fixed-point coordinates in the two trajectories.
//! Any unrecognized form is handled by the ordinary parser.
use super::Atom;

// Recognize two whole digits and one to eight fractional digits followed
// by a space. Both operands are exact f64 integers (< 10^10), so the only
// rounding occurs at division. See SWCNT.Periodic.decimal_operands.
#[inline]
fn coord(input: &mut &[u8]) -> Option<f64> {
    let [a, b, b'.', tail @ ..] = *input else {
        return None;
    };
    if !a.is_ascii_digit() || !b.is_ascii_digit() {
        return None;
    }
    let mut m = i64::from((a - b'0') * 10 + (b - b'0'));
    let mut k = 0;
    while k < 8 && tail.get(k)?.is_ascii_digit() {
        m = 10 * m + i64::from(tail[k] - b'0');
        k += 1;
    }
    const SCALE: [f64; 9] = [1., 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8];
    if k == 0 || tail.get(k) != Some(&b' ') {
        return None;
    }
    *input = &tail[k + 1..];
    Some(m as f64 / SCALE[k])
}

#[inline]
pub(super) fn common(atom: &mut Atom, line: &str, extras: Option<usize>) -> Option<()> {
    // Keep comparisons with the previous frame at a known byte length.
    let mut text = match line.as_bytes() {
        [b'C', b' ', tail @ ..] => {
            atom.set_species("C");
            tail
        }
        [b'F', b'e', b' ', tail @ ..] => {
            atom.set_species("Fe");
            tail
        }
        _ => return None,
    };
    let mut pos = [0.; 3];
    for x in &mut pos {
        while let [b' ', tail @ ..] = text {
            text = tail;
        }
        *x = coord(&mut text)?;
    }
    if let Some(count) = extras {
        // The LAMMPS schema requires the exact number of trailing fields.
        let rest = &line[line.len() - text.len()..];
        if rest.trim_end().split_ascii_whitespace().count() != count {
            return None;
        }
    }
    atom.pos = pos;
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_decimals_match_standard_rounding() {
        for whole in 0..100 {
            for k in 1..=8 {
                let scale = 10_u32.pow(k);
                for fraction in [0, 1, scale / 3, scale - 1] {
                    let value = format!("{whole:02}.{fraction:0width$}", width = k as usize);
                    let text = format!("{value} tail");
                    let mut rest = text.as_bytes();
                    let actual = coord(&mut rest).unwrap();
                    assert_eq!(actual.to_bits(), value.parse::<f64>().unwrap().to_bits());
                    assert_eq!(rest, b"tail");
                }
            }
        }
    }

    #[test]
    fn unusual_tokens_leave_the_input_for_the_general_parser() {
        for text in [
            " 1.0 ",
            "12.123456789 ",
            "12.3e5 ",
            "-0.0 ",
            "12.3x ",
            "12. ",
        ] {
            let mut rest = text.as_bytes();
            assert_eq!(coord(&mut rest), None);
            assert_eq!(rest, text.as_bytes());
        }
    }
}
