//! Parse plain and extended XYZ metadata and atom rows.
use super::{Atom, Frame, Frames, decimal, invalid, number};
use std::io::{self, BufRead};

struct Columns {
    species: usize,
    pos: usize,
    id: Option<usize>,
}

impl Columns {
    const PLAIN: Self = Self {
        species: 0,
        pos: 1,
        id: None,
    };

    fn parse(value: &str) -> io::Result<Self> {
        let mut fields = value.split(':');
        let (mut species, mut pos, mut id) = (None, None, None);
        let mut column = 0usize;
        while let Some(name) = fields.next() {
            let kind = fields.next();
            let width = fields
                .next()
                .and_then(|n| n.parse::<usize>().ok())
                .filter(|&n| n > 0)
                .ok_or_else(|| invalid("invalid Properties width"))?;
            match (name, kind, width) {
                ("species", Some("S"), 1) if species.is_none() => species = Some(column),
                ("pos", Some("R"), 3) if pos.is_none() => pos = Some(column),
                ("id", Some("I"), 1) if id.is_none() => id = Some(column),
                ("species" | "pos" | "id", _, _) => {
                    return Err(invalid(&format!("invalid or duplicate {name} property")));
                }
                _ => {}
            }
            column = column
                .checked_add(width)
                .ok_or_else(|| invalid("Properties column count overflow"))?;
        }
        Ok(Self {
            species: species.ok_or_else(|| invalid("expected species:S:1 property"))?,
            pos: pos.ok_or_else(|| invalid("expected pos:R:3 property"))?,
            id,
        })
    }

    fn atom(&self, atom: &mut Atom, line: &str) -> io::Result<()> {
        if self.species == 0 && self.pos == 1 && decimal::common(atom, line, None).is_some() {
            return Ok(());
        }
        let fields = line.split_whitespace();
        let species = fields
            .clone()
            .nth(self.species)
            .ok_or_else(|| invalid("missing species"))?;
        let mut fields = fields.skip(self.pos);
        let mut pos = [0.; 3];
        for coord in &mut pos {
            *coord = number(fields.next().ok_or_else(|| invalid("missing coordinate"))?)?;
        }
        atom.set_species(species);
        atom.pos = pos;
        Ok(())
    }
}

pub(super) struct Header {
    pub(super) timestep: Option<i64>,
    cell: [Option<f64>; 3],
    columns: Columns,
}

pub(super) fn header(mut text: &str) -> io::Result<Header> {
    let mut timestep = None;
    let mut columns = None;
    let mut lengths = None;
    let mut periodic = None;
    // Skip ordinary comment words and unneeded key/value pairs.
    while !text.is_empty() {
        let end = text
            .find(|c: char| c == '=' || c.is_whitespace())
            .unwrap_or(text.len());
        let key = &text[..end];
        text = text[end..].trim_start();
        let Some(rest) = text.strip_prefix('=') else {
            continue;
        };
        text = rest.trim_start();
        let value;
        if let Some(quote @ ('"' | '\'')) = text.chars().next() {
            (value, text) = text[1..]
                .split_once(quote)
                .ok_or_else(|| invalid("unterminated quoted header field"))?;
        } else {
            (value, text) = text.split_once(char::is_whitespace).unwrap_or((text, ""));
        }
        text = text.trim_start();
        match key {
            "timestep" if timestep.is_some() => return Err(invalid("duplicate timestep")),
            "timestep" => {
                timestep = Some(value.parse().map_err(|_| invalid("invalid timestep"))?);
            }
            "Properties" if columns.is_some() => return Err(invalid("duplicate Properties")),
            "Properties" => columns = Some(Columns::parse(value)?),
            "Lattice" if lengths.is_some() => return Err(invalid("duplicate Lattice")),
            "Lattice" => {
                let values = value
                    .split_whitespace()
                    .map(number)
                    .collect::<io::Result<Vec<_>>>()?;
                let [x, 0.0, 0.0, 0.0, y, 0.0, 0.0, 0.0, z] = values[..] else {
                    return Err(invalid("expected nine values in a diagonal Lattice"));
                };
                lengths = Some([x, y, z]);
            }
            "pbc" if periodic.is_some() => return Err(invalid("duplicate pbc")),
            "pbc" => {
                let flags = value
                    .split_whitespace()
                    .map(|s| match s {
                        "T" | "1" | "true" => Ok(true),
                        "F" | "0" | "false" => Ok(false),
                        _ => Err(invalid("invalid pbc flag")),
                    })
                    .collect::<io::Result<Vec<_>>>()?;
                periodic = Some(match flags[..] {
                    [all] => [all; 3],
                    [x, y, z] => [x, y, z],
                    _ => return Err(invalid("expected one or three pbc flags")),
                });
            }
            _ => {}
        }
    }

    let mut cell = [None; 3];
    for (i, active) in periodic
        .unwrap_or([lengths.is_some(); 3])
        .into_iter()
        .enumerate()
    {
        if active {
            let size = lengths.ok_or_else(|| invalid("pbc requires Lattice"))?[i];
            if size <= 0.0 {
                return Err(invalid("periodic box length must be positive"));
            }
            cell[i] = Some(size);
        }
    }
    Ok(Header {
        timestep,
        columns: columns.unwrap_or(Columns::PLAIN),
        cell,
    })
}

impl<R: BufRead> Frames<R> {
    pub(super) fn read_xyz(&mut self, frame: &mut Frame) -> io::Result<()> {
        let count: usize = self
            .buf
            .trim()
            .parse()
            .map_err(|_| invalid("invalid atom count"))?;
        if !self.read_line()? {
            return Err(invalid("missing XYZ comment line"));
        }
        let metadata = header(self.buf.trim())?;
        frame.timestep = metadata.timestep;
        frame.cell = metadata.cell;
        self.read_atoms(
            frame,
            count,
            "unexpected end of XYZ atom list",
            metadata.columns.id,
            |atom, line| metadata.columns.atom(atom, line),
        )
    }
}
