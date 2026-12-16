//! Space-separated records use continuous timesteps and retain provisional words.
use super::Snapshot;
use edge_analysis::EdgeReport;
use std::io::{self, Write};

pub(crate) const TABLE_HEADER: &str = "# timestep        configuration               string chirality tube_size length N_A N_Z N_H N_kA N_kZ N_kH valid";

fn write_report(out: &mut impl Write, timestep: i128, report: &EdgeReport<'_>) -> io::Result<()> {
    let (word, chirality) = match report.configuration {
        Some(edge) => {
            let (n, m) = edge.chirality();
            (format!(">{edge}"), format!("({n},{m})"))
        }
        None => ("None".to_owned(), "None".to_owned()),
    };
    let string = report.string.as_deref().unwrap_or("None");
    let atoms = report.atoms;
    let klein = report.klein;
    writeln!(
        out,
        "{timestep:>10} {word:>20} {string:>20} {chirality:>9} {:>9} {:>6} {:>3} {:>3} {:>3} {:>4} {:>4} {:>4} {:>5}",
        report.tube_size,
        report.length(),
        atoms.armchair,
        atoms.zigzag,
        atoms.hexagon,
        klein.armchair,
        klein.zigzag,
        klein.hexagon,
        u8::from(report.valid())
    )
}

impl Snapshot<'_> {
    pub fn write_table(&self, out: &mut impl Write) -> io::Result<()> {
        match &self.analysis {
            Ok(data) if !data.rims.is_empty() => {
                for i in 0..data.rims.len() {
                    let report = data.edge_report(i).ok_or_else(|| {
                        io::Error::other(format!(
                            "inconsistent perimeter in frame {}, rim {}",
                            self.index,
                            i + 1
                        ))
                    })?;
                    write_report(out, self.timestep, &report)?;
                }
            }
            result => {
                let missing = EdgeReport {
                    tube_size: result.as_ref().map_or(0, |data| data.tube_size()),
                    ..EdgeReport::default()
                };
                write_report(out, self.timestep, &missing)?;
            }
        }
        Ok(())
    }
}
