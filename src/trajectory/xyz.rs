//! Parse plain and extended XYZ metadata and atom rows.
use super::{Atom, Frame, Frames, decimal, invalid, number};
use std::io::{self, BufRead};

impl Atom {
    fn xyz(&mut self, line: &str) -> io::Result<()> {
        if decimal::common(self, line, None).is_some() {
            return Ok(());
        }
        let mut fields = line.split_whitespace();
        let species = fields.next().ok_or_else(|| invalid("missing species"))?;
        let mut pos = [0.; 3];
        for coord in &mut pos {
            *coord = number(fields.next().ok_or_else(|| invalid("missing coordinate"))?)?;
        }
        self.set_species(species);
        self.pos = pos;
        Ok(())
    }
}

pub(super) fn header(mut text: &str) -> io::Result<Frame> {
    let mut timestep = None;
    let mut lengths = None;
    let mut periodic = None;
    // Skip ordinary comment words and unneeded key/value pairs.
    while !text.is_empty() {
        let end = text.find(['=', ' ', '\t']).unwrap_or(text.len());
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
            "timestep" => {
                timestep = Some(value.parse().map_err(|_| invalid("invalid timestep"))?);
            }
            "Properties"
                if value != "species:S:1:pos:R:3" && !value.starts_with("species:S:1:pos:R:3:") =>
            {
                return Err(invalid("expected Properties=species:S:1:pos:R:3 first"));
            }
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
    Ok(Frame {
        timestep,
        atoms: Vec::new(),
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
        self.read_atoms(frame, count, "unexpected end of XYZ atom list", Atom::xyz)
    }
}
