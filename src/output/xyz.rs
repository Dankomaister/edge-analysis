//! Export each affected snapshot once, preserving all species and source rows.
use super::Snapshot;
use edge_analysis::Rim;
use std::io::{self, Write};

impl Snapshot<'_> {
    pub fn write_four_outer_xyz(&self, out: &mut impl Write) -> io::Result<()> {
        let rims = self.rims();
        if !rims.iter().any(|r| matches!(r, Rim::FourOuter { .. })) {
            return Ok(());
        }
        let frame = self.frame;
        let index = self.index;
        let timestep = self.timestep;
        let local = self.local_frame;
        writeln!(out, "{}", frame.atoms.len())?;
        write!(
            out,
            "Properties=species:S:1:pos:R:3 source={:?} frame={index} local_frame={local} continuous_timestep={timestep}",
            self.source
        )?;
        if let Some(raw) = frame.timestep {
            write!(out, " timestep={raw}")?;
        }
        if frame.cell.iter().any(Option::is_some) {
            let [x, y, z] = frame.cell.map(|v| v.unwrap_or(0.0));
            let [a, b, c] = frame.cell.map(|v| if v.is_some() { 'T' } else { 'F' });
            write!(
                out,
                " Lattice=\"{x} 0 0 0 {y} 0 0 0 {z}\" pbc=\"{a} {b} {c}\""
            )?;
        }
        write!(out, " outer_rows=\"")?;
        let mut separator = "";
        for rim in rims {
            if let Rim::FourOuter { groups } = rim {
                for [a, b, c, d] in groups {
                    write!(out, "{separator}{a} {b} {c} {d}")?;
                    separator = "|";
                }
            }
        }
        writeln!(out, "\"")?;
        for atom in &frame.atoms {
            let [x, y, z] = atom.pos;
            writeln!(out, "{} {x} {y} {z}", atom.species)?;
        }
        Ok(())
    }
}
