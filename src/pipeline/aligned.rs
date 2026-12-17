//! Share the ordered spin fit between both extended XYZ exports.
use super::markers::{self, Path};
use edge_analysis::{Aligner, Alignment, Analysis, AtomType, Frame, Rim, RingTime, TubeAtom};
use std::f64::consts::{PI, TAU};
use std::io::{self, BufWriter, Write};

const MARKER_Y: f64 = -2.;

pub(super) struct Snapshot {
    pub frame: Frame,
    pub motifs: Vec<u8>,
    pub wall: Option<Alignment>,
    pub tube: Vec<TubeAtom>,
    pub rims: Vec<Rim>,
}

// Both exports use the original atom order for lookup, even when the
// sheet contains only a subset. Only accepted rims have Z/A/H labels.
pub(super) fn motif_codes(analysis: Option<&Analysis>, atom_count: usize) -> Vec<u8> {
    let mut codes = vec![0; atom_count];
    let Some(data) = analysis else {
        return codes;
    };
    for i in 0..data.rims.len() {
        let Some(atoms) = data.rim_atoms(i) else {
            continue;
        };
        for atom in atoms {
            codes[atom.atom_row - 1] = match atom.site.kind {
                Some(AtomType::Zigzag) => 1,
                Some(AtomType::Armchair) => 2,
                Some(AtomType::Hexagon) => 3,
                Some(AtomType::Other) | None => 0,
            };
        }
    }
    codes
}

// The spin fit and reference radius span workers, gaps and input files.
#[derive(Default)]
pub(super) struct AlignmentState {
    aligned: bool,
    unwrapped: bool,
    aligner: Aligner,
    radius: Option<f64>,
    unaligned: usize,
    axis_only: usize,
    wide_report_steps: usize,
    wide_ids: usize,
}

pub(super) struct ExportFrame {
    time: RingTime,
    snapshot: Box<Snapshot>,
    status: &'static str,
    coordinates: Option<Vec<[f64; 3]>>,
    radius: Option<f64>,
}

impl AlignmentState {
    pub(super) fn fit(&mut self, time: RingTime, mut snapshot: Box<Snapshot>) -> ExportFrame {
        let (status, coordinates) = if let Some(wall) = snapshot.wall.take() {
            if self.unwrapped && self.radius.is_none() {
                self.radius = Some(wall.wall_radius());
            }
            let (xyz, locked) = self.aligner.align(wall);
            self.axis_only += usize::from(!locked);
            (if locked { "aligned" } else { "axis_only" }, Some(xyz))
        } else {
            self.unaligned += 1;
            ("unaligned", None)
        };
        if let Some(ids) = &snapshot.frame.atom_ids {
            // Preserve u64 identities even when a viewer uses signed IDs.
            let wide = if self.aligned {
                ids.iter().any(|&id| id > i64::MAX as u64)
            } else {
                snapshot
                    .tube
                    .iter()
                    .any(|a| ids[a.source_row - 1] > i64::MAX as u64)
            };
            self.wide_ids += usize::from(wide);
        }
        // Keep the exact continuous clock in every output. Restart offsets
        // can take it outside the raw input format's signed 64-bit range.
        self.wide_report_steps += usize::from(i64::try_from(time.timestep).is_err());
        ExportFrame {
            time,
            snapshot,
            status,
            coordinates,
            radius: self.radius,
        }
    }
}

impl ExportFrame {
    pub(super) fn write(
        self,
        aligned: Option<&mut impl Write>,
        unwrapped: Option<&mut [impl Write; 2]>,
        precision: usize,
    ) -> io::Result<()> {
        let Self {
            time,
            snapshot,
            status,
            coordinates,
            radius,
        } = self;
        let Snapshot {
            frame,
            motifs,
            mut tube,
            rims,
            ..
        } = *snapshot;
        let id = if frame.atom_ids.is_some() {
            ":id:I:1"
        } else {
            ""
        };
        let report_step = time.timestep;
        let index = time.frame;
        if let Some(out) = aligned {
            writeln!(out, "{}", frame.atoms.len())?;
            writeln!(
                out,
                "Properties=species:S:1:pos:R:3{id}:motif:I:1 timestep={report_step} frame={index} pbc=\"F F F\" alignment={status}"
            )?;
            for (i, atom) in frame.atoms.iter().enumerate() {
                let pos = coordinates.as_ref().map_or(atom.pos, |xyz| xyz[i]);
                write_atom(out, &frame, i, pos, precision)?;
                writeln!(out, " {}", motifs[i])?;
            }
        }
        if let Some([out, bonds]) = unwrapped {
            let (cell, paths) = unroll(&mut tube, coordinates.as_deref().zip(radius), &rims);
            let count = paths.iter().map(|p| p.sites.len()).sum::<usize>();
            writeln!(out, "{}", tube.len() + count)?;
            write!(
                out,
                "Properties=species:S:1:pos:R:3{id}:source_row:I:1:neighbors:I:4:motif:I:1 timestep={report_step} frame={index} alignment={status} tube_size={} edge_words=\"",
                tube.len()
            )?;
            // edge_words lists the configurations reconstructed as markers.
            // Write even an empty list so OVITO clears the previous frame's value.
            for (i, path) in paths.iter().enumerate() {
                let sep = if i == 0 { "" } else { " " };
                write!(out, "{sep}>{}", path.edge)?;
            }
            write!(out, "\" ")?;
            cell.write_xyz(out)?;
            write_bonds(bonds, report_step, &cell, &frame, &tube)?;
            for atom in tube {
                let i = atom.source_row - 1;
                write_atom(out, &frame, i, atom.pos, precision)?;
                let [a, b, c, d] = atom.neighbors;
                writeln!(out, " {} {a} {b} {c} {d} {}", atom.source_row, motifs[i])?;
            }
            write_markers(out, &paths, frame.atom_ids.as_deref(), precision)?;
        }
        Ok(())
    }
}

pub(super) struct Trajectory<'a, 'b> {
    aligned: Option<BufWriter<&'a mut dyn Write>>,
    unwrapped: Option<[BufWriter<&'b mut dyn Write>; 2]>,
    precision: usize,
    pub(super) state: AlignmentState,
}

impl<'a, 'b> Trajectory<'a, 'b> {
    pub(super) fn new(
        aligned: Option<&'a mut dyn Write>,
        unwrapped: Option<[&'b mut dyn Write; 2]>,
        precision: usize,
    ) -> Option<Self> {
        if aligned.is_none() && unwrapped.is_none() {
            return None;
        }
        fn buffer(out: &mut dyn Write) -> BufWriter<&mut dyn Write> {
            BufWriter::with_capacity(256 * 1024, out)
        }
        Some(Self {
            state: AlignmentState {
                aligned: aligned.is_some(),
                unwrapped: unwrapped.is_some(),
                ..AlignmentState::default()
            },
            aligned: aligned.map(buffer),
            unwrapped: unwrapped.map(|writers| writers.map(buffer)),
            precision,
        })
    }

    pub(super) fn write(&mut self, time: RingTime, snapshot: Box<Snapshot>) -> io::Result<()> {
        self.state.fit(time, snapshot).write(
            self.aligned.as_mut(),
            self.unwrapped.as_mut(),
            self.precision,
        )
    }

    pub(super) fn write_batch(
        &mut self,
        aligned: &[u8],
        unwrapped: &[Vec<u8>; 2],
    ) -> io::Result<()> {
        if let Some(out) = &mut self.aligned {
            out.write_all(aligned)?;
        }
        if let Some([xyz, bonds]) = &mut self.unwrapped {
            xyz.write_all(&unwrapped[0])?;
            bonds.write_all(&unwrapped[1])?;
        }
        Ok(())
    }

    pub(super) fn finish(mut self, diagnostics: &mut impl Write) -> io::Result<()> {
        if let Some(out) = &mut self.aligned {
            out.flush()?;
        }
        if let Some([xyz, bonds]) = &mut self.unwrapped {
            xyz.flush()?;
            bonds.flush()?;
        }
        self.state.report(diagnostics)
    }
}

impl AlignmentState {
    fn report(self, diagnostics: &mut impl Write) -> io::Result<()> {
        if self.unaligned > 0 {
            writeln!(
                diagnostics,
                "{} frame(s) written unaligned because the tube axis was uncertain",
                self.unaligned
            )?;
        }
        if self.axis_only > 0 {
            writeln!(
                diagnostics,
                "{} frame(s) aligned to z without a reliable spin match",
                self.axis_only
            )?;
        }
        if self.wide_report_steps > 0 {
            writeln!(
                diagnostics,
                "warning: {} exported frame(s) have report steps outside the signed 64-bit XYZ input range",
                self.wide_report_steps
            )?;
        }
        if self.wide_ids > 0 {
            writeln!(
                diagnostics,
                "warning: {} exported frame(s) have atom IDs above OVITO's signed 64-bit limit",
                self.wide_ids
            )?;
        }
        Ok(())
    }
}

fn write_markers(
    out: &mut impl Write,
    paths: &[Path<'_>],
    ids: Option<&[u64]>,
    precision: usize,
) -> io::Result<()> {
    // Reserve unique IDs above the input range. At the signed integer
    // limit used by OVITO, continue with unused positive IDs.
    let max_id = ids.and_then(|ids| ids.iter().max().copied()).unwrap_or(0);
    let mut next = max_id;
    for &[x, z] in paths.iter().flat_map(|path| &path.sites) {
        write!(
            out,
            "X {x:.precision$} {MARKER_Y:.precision$} {z:.precision$}"
        )?;
        if let Some(ids) = ids {
            next = if next >= i64::MAX as u64 { 1 } else { next + 1 };
            while next <= max_id && ids.contains(&next) {
                next += 1;
            }
            write!(out, " {next}")?;
        }
        writeln!(out, " 0 0 0 0 0 0")?;
    }
    Ok(())
}

fn write_atom(
    out: &mut impl Write,
    frame: &Frame,
    i: usize,
    [x, y, z]: [f64; 3],
    precision: usize,
) -> io::Result<()> {
    write!(
        out,
        "{} {x:.precision$} {y:.precision$} {z:.precision$}",
        frame.atoms[i].species
    )?;
    if let Some(ids) = &frame.atom_ids {
        write!(out, " {}", ids[i])?;
    }
    Ok(())
}

// The cut is the negative x half-plane of the aligned cylinder. Both
// representations of the seam (+/- pi) belong to the same periodic image.
fn project([x, y, z]: [f64; 3], radius: f64) -> [f64; 3] {
    let r = x.hypot(y);
    let angle = if r <= 1e-12 * radius {
        // An atom on the axis has no unique angle.
        0.
    } else {
        let theta = y.atan2(x);
        if theta == PI { -PI } else { theta }
    };
    [radius * angle, radius - r, z]
}

struct Cell {
    origin: [f64; 3],
    lengths: [f64; 3],
    radius: Option<f64>,
}

impl Cell {
    fn write_xyz(&self, out: &mut impl Write) -> io::Result<()> {
        let [lx, ly, lz] = self.lengths;
        let [x, y, z] = self.origin;
        write!(
            out,
            "Lattice=\"{lx} 0 0 0 {ly} 0 0 0 {lz}\" Origin=\"{x} {y} {z}\" "
        )?;
        match self.radius {
            Some(r) => writeln!(out, "pbc=\"T F F\" radius={r}"),
            None => writeln!(out, "pbc=\"F F F\""),
        }
    }
}

fn unroll<'a>(
    tube: &mut [TubeAtom],
    fit: Option<(&[[f64; 3]], f64)>,
    rims: &'a [Rim],
) -> (Cell, Vec<Path<'a>>) {
    const VACUUM: f64 = 20.;
    if let Some((xyz, radius)) = fit {
        let (mut depth, mut height) = (0_f64, 0_f64);
        for atom in tube.iter_mut() {
            atom.pos = project(xyz[atom.source_row - 1], radius);
            depth = depth.max(atom.pos[1].abs());
            height = height.max(atom.pos[2].abs());
        }
        let width = TAU * radius;
        let paths: Vec<_> = rims
            .iter()
            .filter_map(|rim| markers::reconstruct(rim, tube, width))
            .collect();
        if !paths.is_empty() {
            depth = depth.max(MARKER_Y.abs());
        }
        for [_, z] in paths.iter().flat_map(|path| &path.sites) {
            height = height.max(z.abs());
        }
        let lengths = [width, 2. * (depth + VACUUM), 2. * (height + VACUUM)];
        let cell = Cell {
            origin: lengths.map(|l| -l / 2.),
            lengths,
            radius: Some(radius),
        };
        return (cell, paths);
    }

    // Without a fit keep the whole 3D component and pad all three axes.
    let mut lo = tube.first().map_or([0.; 3], |atom| atom.pos);
    let mut hi = lo;
    for atom in tube {
        for i in 0..3 {
            lo[i] = lo[i].min(atom.pos[i]);
            hi[i] = hi[i].max(atom.pos[i]);
        }
    }
    let cell = Cell {
        origin: lo.map(|x| x - VACUUM),
        lengths: std::array::from_fn(|i| hi[i] - lo[i] + 2. * VACUUM),
        radius: None,
    };
    (cell, Vec::new())
}

// OVITO's XYZ reader treats neighbors as a particle property. Its Load
// trajectory modifier reads the same graph as a LAMMPS dump local file.
fn write_bonds(
    out: &mut impl Write,
    report_step: i128,
    cell: &Cell,
    frame: &Frame,
    tube: &[TubeAtom],
) -> io::Result<()> {
    let pairs = tube.iter().enumerate().flat_map(|(i, atom)| {
        atom.neighbors.into_iter().filter_map(move |j| {
            // Each edge occurs at both endpoints. This also skips zero padding.
            (j > i + 1).then_some((i + 1, j))
        })
    });
    let count = pairs.clone().count();
    writeln!(
        out,
        "ITEM: TIMESTEP\n{report_step}\nITEM: NUMBER OF BONDS\n{count}"
    )?;
    let x = if cell.radius.is_some() { "pp" } else { "ff" };
    writeln!(out, "ITEM: BOX BOUNDS {x} ff ff")?;
    for (lo, length) in cell.origin.into_iter().zip(cell.lengths) {
        writeln!(out, "{lo} {}", lo + length)?;
    }
    writeln!(out, "ITEM: BONDS batom1 batom2")?;
    // Neighbors use one-based sheet indices. Map each index back to the
    // input position to look up its explicit atom ID. Without IDs, OVITO
    // identifies particles by their position on the sheet itself.
    let id = |sheet_index: usize| match &frame.atom_ids {
        Some(ids) => ids[tube[sheet_index - 1].source_row - 1],
        None => sheet_index as u64,
    };
    for (a, b) in pairs {
        writeln!(out, "{} {}", id(a), id(b))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seam_and_axis_have_deterministic_coordinates() {
        for y in [0., -0.] {
            assert_eq!(project([-2., y, 4.], 2.), [-TAU, 0., 4.]);
            assert_eq!(project([-0., y, 4.], 2.), [0., 2., 4.]);
        }
    }
}
