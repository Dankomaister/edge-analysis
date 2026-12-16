//! Native LAMMPS text dumps with orthogonal bounds and an element column.
use super::{Atom, Frame, Frames, invalid, number};
use std::io::{self, BufRead};

struct Columns {
    count: usize,
    id: Option<usize>,
    element: usize,
    xyz: [usize; 3],
    scaled: bool,
}

impl Columns {
    fn parse(line: &str) -> io::Result<Self> {
        let fields: Vec<_> = line.split_ascii_whitespace().collect();
        let ["ITEM:", "ATOMS", names @ ..] = fields.as_slice() else {
            return Err(invalid("expected ITEM: ATOMS and column names"));
        };
        let column = |name| -> io::Result<Option<usize>> {
            let mut matches = names.iter().enumerate().filter(|(_, s)| **s == name);
            let first = matches.next().map(|(i, _)| i);
            if matches.next().is_some() {
                return Err(invalid(&format!("duplicate {name} column")));
            }
            Ok(first)
        };
        let element = column("element")?
            .ok_or_else(|| invalid("expected an element column to identify carbon"))?;
        // Prefer a complete Cartesian triplet. Never mix coordinate systems.
        for ([x, y, z], scaled) in [
            (["x", "y", "z"], false),
            (["xu", "yu", "zu"], false),
            (["xs", "ys", "zs"], true),
            (["xsu", "ysu", "zsu"], true),
        ] {
            if let (Some(i), Some(j), Some(k)) = (column(x)?, column(y)?, column(z)?) {
                return Ok(Self {
                    count: names.len(),
                    id: column("id")?,
                    element,
                    xyz: [i, j, k],
                    scaled,
                });
            }
        }
        Err(invalid("expected x y z, xu yu zu, xs ys zs or xsu ysu zsu"))
    }

    fn atom(&self, atom: &mut Atom, line: &str, lo: [f64; 3], lengths: [f64; 3]) -> io::Result<()> {
        let mut species = "";
        let mut pos = [0.; 3];
        let mut count = 0;
        for (i, field) in line.split_ascii_whitespace().enumerate() {
            count += 1;
            if i == self.element {
                species = field;
            } else if let Some(axis) = self.xyz.iter().position(|&col| col == i) {
                pos[axis] = number(field)?;
            }
        }
        if count != self.count {
            return Err(invalid(&format!(
                "expected {} atom fields, got {count}",
                self.count
            )));
        }
        if self.scaled {
            for axis in 0..3 {
                pos[axis] = lo[axis] + pos[axis] * lengths[axis];
                if !pos[axis].is_finite() {
                    return Err(invalid("scaled coordinate outside finite range"));
                }
            }
        }
        atom.set_species(species);
        atom.pos = pos;
        Ok(())
    }
}

fn periodicity(line: &str) -> io::Result<[bool; 3]> {
    let fields: Vec<_> = line.split_ascii_whitespace().collect();
    let ["ITEM:", "BOX", "BOUNDS", x, y, z] = fields.as_slice() else {
        return Err(invalid(
            "expected orthogonal ITEM: BOX BOUNDS with three boundary flags (triclinic cells are unsupported)",
        ));
    };
    let periodic = |flag: &str| match flag.as_bytes() {
        b"pp" => Ok(true),
        [b'f' | b's' | b'm', b'f' | b's' | b'm'] => Ok(false),
        _ => Err(invalid("invalid BOX BOUNDS boundary flags")),
    };
    Ok([periodic(x)?, periodic(y)?, periodic(z)?])
}

impl<R: BufRead> Frames<R> {
    fn required_line(&mut self) -> io::Result<&str> {
        if !self.read_line()? {
            return Err(invalid("unexpected end of LAMMPS frame"));
        }
        Ok(self.buf.trim())
    }

    pub(super) fn read_lammps(&mut self, frame: &mut Frame, skip_atoms: bool) -> io::Result<()> {
        if !self.buf.split_ascii_whitespace().eq(["ITEM:", "TIMESTEP"]) {
            return Err(invalid("expected ITEM: TIMESTEP"));
        }
        let timestep = self
            .required_line()?
            .parse()
            .map_err(|_| invalid("invalid timestep"))?;
        if !self
            .required_line()?
            .split_ascii_whitespace()
            .eq(["ITEM:", "NUMBER", "OF", "ATOMS"])
        {
            return Err(invalid("expected ITEM: NUMBER OF ATOMS"));
        }
        let count: usize = self
            .required_line()?
            .parse()
            .map_err(|_| invalid("invalid atom count"))?;
        let periodic = periodicity(self.required_line()?)?;
        let mut lo = [0.; 3];
        let mut lengths = [0.; 3];
        for axis in 0..3 {
            let mut values = self.required_line()?.split_ascii_whitespace();
            let (Some(lower), Some(upper), None) = (values.next(), values.next(), values.next())
            else {
                return Err(invalid(
                    "expected lower and upper bounds of an orthogonal box",
                ));
            };
            lo[axis] = number(lower)?;
            lengths[axis] = number(upper)? - lo[axis];
            if !lengths[axis].is_finite() || lengths[axis] <= 0. {
                return Err(invalid("box length must be finite and positive"));
            }
        }
        frame.cell = std::array::from_fn(|i| periodic[i].then_some(lengths[i]));
        frame.timestep = Some(timestep);
        let columns = Columns::parse(self.required_line()?)?;
        if skip_atoms {
            for _ in 0..count {
                self.line += 1;
                if self.reader.skip_until(b'\n')? == 0 {
                    return Err(invalid("unexpected end of LAMMPS atom list"));
                }
            }
        } else {
            self.read_atoms(
                frame,
                count,
                "unexpected end of LAMMPS frame",
                columns.id,
                |atom, line| {
                    if columns.element == 0
                        && columns.xyz == [1, 2, 3]
                        && !columns.scaled
                        && super::decimal::common(atom, line, Some(columns.count - 4)).is_some()
                    {
                        return Ok(());
                    }
                    columns.atom(atom, line.trim(), lo, lengths)
                },
            )?;
        }
        Ok(())
    }
}
