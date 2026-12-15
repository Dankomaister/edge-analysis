//! CSV records use retained frame indices and original file timestamps.
use super::{Snapshot, list};
use crate::{cli::Output, pipeline::Frequency};
use edge_analysis::{AtomSite, Motif, Rim, classify_atoms, classify_motifs};
use std::error::Error;
use std::io::{self, Write};

const HEADER: &str = "frame,timestep,status,hexagons,rim,sequence,L,n0,n1,n2,n3,n4,n5,n,m,circumference_A,diameter_A,angle_deg,exposed_sides,boundary_atoms,defect_sizes,defect_atoms";

const SITE_FIELDS: &str = "step,direction,next_direction,mesh_degree,atom_type";
const MOTIF_FIELDS: &str = "motif,motif_type,mesh_degree,atom_count,positions";
const OUTER_HEADER: &str = "frame,timestep,rim,status,outer_edge_atoms,zigzag_sites,armchair_pairs,protruding_hexagons,other_outer_atoms,motif_sum,difference,check";

fn write_unchecked(
    out: &mut impl Write,
    frame: usize,
    time: &str,
    rim: &str,
    status: &str,
) -> io::Result<()> {
    // Leave all seven measurements blank when no valid word exists.
    writeln!(out, "{frame},{time},{rim},{status},,,,,,,,not_applicable")
}

fn write_motifs(
    out: &mut impl Write,
    motifs: &[Motif],
    frame: Option<(&str, &[usize])>,
) -> io::Result<()> {
    for (i, motif) in motifs.iter().enumerate() {
        if let Some((prefix, _)) = frame {
            write!(out, "{prefix},")?;
        }
        write!(
            out,
            "{},{},{},{},{}",
            i + 1,
            motif.kind,
            motif.mesh_degree,
            motif.positions.len(),
            list(&motif.positions)
        )?;
        if let Some((_, rows)) = frame {
            for (j, &p) in motif.positions.iter().enumerate() {
                let separator = if j == 0 { ',' } else { ' ' };
                write!(out, "{separator}{}", rows[p])?;
            }
        }
        writeln!(out)?;
    }
    Ok(())
}

/// Fields shared by trajectory and sequence output. Without atom rows, identify
/// partners by perimeter position.
fn write_site(
    out: &mut impl Write,
    labels: &[u8],
    site: &AtomSite,
    rows: Option<&[usize]>,
) -> io::Result<()> {
    let j = site.step;
    write!(
        out,
        "{j},{},{},{},",
        labels[j],
        labels[(j + 1) % labels.len()],
        site.mesh_degree
    )?;
    if let Some(kind) = site.kind {
        write!(out, "{kind}")?;
    }
    write!(out, ",")?;
    for (i, &q) in site.partners.iter().flatten().enumerate() {
        if i != 0 {
            write!(out, " ")?;
        }
        write!(out, "{}", rows.map_or(q, |r| r[q]))?;
    }
    write!(out, ",{}", site.motif + 1)
}

pub(super) fn write_header(out: &mut impl Write, mode: Output) -> io::Result<()> {
    match mode {
        Output::Csv => writeln!(out, "{HEADER}"),
        Output::Summary => writeln!(out, "sequence,L,n,m,occurrences,first_frame,first_rim"),
        Output::Defects => writeln!(out, "frame,timestep,rim,ring,size,atom_rows"),
        Output::Motifs => writeln!(out, "frame,timestep,rim,{MOTIF_FIELDS},atom_rows"),
        Output::CheckOuter => writeln!(out, "{OUTER_HEADER}"),
        Output::Atoms | Output::Klein => writeln!(
            out,
            "frame,timestep,rim,position,atom_row,{SITE_FIELDS},partner_rows,motif,klein_type,attached_rows"
        ),
        Output::Table | Output::FourOuterXyz => unreachable!("not a CSV report"),
    }
}

pub(crate) fn write_frequency(
    out: &mut impl Write,
    word: &str,
    frequency: &Frequency,
) -> io::Result<()> {
    let Frequency {
        chirality: (n, m),
        occurrences,
        first_frame,
        first_rim,
    } = frequency;
    writeln!(
        out,
        "{word},{},{n},{m},{occurrences},{first_frame},{first_rim}",
        word.len()
    )
}

pub(crate) fn write_sequence(
    out: &mut impl Write,
    word: &str,
    mode: Output,
) -> Result<(), Box<dyn Error>> {
    if word.is_empty() || !word.bytes().all(|b| (b'0'..=b'5').contains(&b)) {
        return Err("--sequence needs a nonempty string of digits 0..5".into());
    }
    let labels: Vec<_> = word.bytes().map(|b| b - b'0').collect();
    let invalid =
        "word requires a nonzero translation, 1..5 exposed sides per step and zero net turn";
    if mode == Output::Motifs {
        let motifs = classify_motifs(&labels).ok_or(invalid)?;
        writeln!(out, "{MOTIF_FIELDS}")?;
        write_motifs(out, &motifs, None)?;
    } else {
        let sites = classify_atoms(&labels).ok_or(invalid)?;
        writeln!(out, "position,{SITE_FIELDS},partner_positions,motif")?;
        for (p, site) in sites.iter().enumerate() {
            write!(out, "{p},")?;
            write_site(out, &labels, site, None)?;
            writeln!(out)?;
        }
    }
    Ok(())
}

impl Snapshot<'_> {
    fn raw_time(&self) -> String {
        self.frame
            .timestep
            .map(|t| t.to_string())
            .unwrap_or_default()
    }

    fn unresolved_status(&self) -> &str {
        self.analysis.as_ref().err().copied().unwrap_or("no_rim")
    }

    /// Return the number of inconsistent rims for the final exit status.
    pub fn write_checks(&self, out: &mut impl Write) -> Result<usize, Box<dyn Error>> {
        let index = self.index;
        let time = self.raw_time();
        let mut mismatches = 0;
        let Some(analysis) = self.resolved() else {
            write_unchecked(out, index, &time, "", self.unresolved_status())?;
            return Ok(0);
        };
        for (i, rim) in analysis.rims.iter().enumerate() {
            let id = i + 1;
            let status = match rim {
                Rim::InterfaceDefect { .. } => "interface_defect",
                Rim::FourOuter { .. } => "four_outer",
                Rim::Valid { .. } => {
                    let check = analysis
                        .outer_edge_check(i)
                        .ok_or_else(|| self.inconsistent(id))?;
                    let difference = check.difference();
                    let outcome = if difference == 0 {
                        "pass"
                    } else {
                        mismatches += 1;
                        "mismatch"
                    };
                    writeln!(
                        out,
                        "{index},{time},{id},ok,{},{},{},{},{},{},{difference},{outcome}",
                        check.outer_edge_atoms,
                        check.zigzag_sites,
                        check.armchair_pairs,
                        check.protruding_hexagons,
                        check.other_outer_atoms,
                        check.motif_sum()
                    )?;
                    continue;
                }
            };
            write_unchecked(out, index, &time, &id.to_string(), status)?;
        }
        Ok(mismatches)
    }

    pub fn write_csv(
        &self,
        out: &mut impl Write,
        mode: Output,
        bond_length: f64,
    ) -> Result<(), Box<dyn Error>> {
        let index = self.index;
        let time = self.raw_time();
        let Some(analysis) = self.resolved() else {
            if mode == Output::Csv {
                let status = self.unresolved_status();
                let hexagons = self
                    .analysis
                    .as_ref()
                    .map(|a| a.hexagons.to_string())
                    .unwrap_or_default();
                writeln!(out, "{index},{time},{status},{hexagons}{}", ",".repeat(18))?;
            }
            return Ok(());
        };
        let hexagons = analysis.hexagons;
        for (i, rim) in analysis.rims.iter().enumerate() {
            let id = i + 1;
            match (mode, rim) {
                (Output::Csv, Rim::Valid { edge, runs, atoms }) => {
                    let (n, m) = edge.chirality();
                    let [a, b, c, d, e, f] = edge.counts();
                    let (circ, diam, angle) = edge
                        .geometry(bond_length)
                        .ok_or("undefined tube geometry")?;
                    writeln!(
                        out,
                        "{index},{time},ok,{hexagons},{id},{edge},{},{a},{b},{c},{d},{e},{f},{n},{m},{circ:.6},{diam:.6},{angle:.6},{},{},,",
                        edge.labels().len(),
                        list(runs),
                        list(atoms)
                    )?;
                }
                (Output::Csv, Rim::FourOuter { .. }) => {
                    writeln!(
                        out,
                        "{index},{time},four_outer,{hexagons},{id}{}",
                        ",".repeat(17)
                    )?;
                }
                (Output::Csv, Rim::InterfaceDefect { rings }) => {
                    let sizes: Vec<_> = rings.iter().map(Vec::len).collect();
                    let rows = rings.iter().map(|r| list(r)).collect::<Vec<_>>().join("|");
                    // Leave sequence through boundary_atoms empty.
                    writeln!(
                        out,
                        "{index},{time},interface_defect,{hexagons},{id}{},{},{rows}",
                        ",".repeat(15),
                        list(&sizes)
                    )?;
                }
                (Output::Defects, Rim::InterfaceDefect { rings }) => {
                    for (j, ring) in rings.iter().enumerate() {
                        writeln!(
                            out,
                            "{index},{time},{id},{},{},{}",
                            j + 1,
                            ring.len(),
                            list(ring)
                        )?;
                    }
                }
                (Output::Motifs, Rim::Valid { edge, atoms, .. }) => {
                    let motifs = edge
                        .motifs()
                        .filter(|_| atoms.len() == 2 * edge.labels().len())
                        .ok_or_else(|| self.inconsistent(id))?;
                    let prefix = format!("{index},{time},{id}");
                    write_motifs(out, &motifs, Some((&prefix, atoms)))?;
                }
                (Output::Atoms | Output::Klein, Rim::Valid { edge, atoms, .. }) => {
                    let sites = analysis.rim_atoms(i).ok_or_else(|| self.inconsistent(id))?;
                    for (p, atom) in sites.iter().enumerate() {
                        if mode == Output::Klein && atom.klein.is_none() {
                            continue;
                        }
                        write!(out, "{index},{time},{id},{p},{},", atom.atom_row)?;
                        write_site(out, edge.labels(), &atom.site, Some(atoms))?;
                        write!(out, ",")?;
                        if let Some(kind) = atom.klein {
                            write!(out, "{kind}")?;
                        }
                        writeln!(out, ",{}", list(&atom.attached_rows))?;
                    }
                }
                // Site and defect tables contain only applicable rims.
                _ => {}
            }
        }
        Ok(())
    }
}
