//! Space-separated records use continuous timesteps and retain provisional words.
use edge_analysis::{Analysis, EdgeReport, RingLifetime};
use std::io::{self, Write};

pub(crate) const TABLE_HEADER: &str = "# timestep        configuration               string chirality tube_size length N_A N_Z N_H N_kA N_kZ N_kH valid";

pub(crate) fn write_rings(out: &mut impl Write, runs: &[RingLifetime]) -> io::Result<()> {
    writeln!(out, "# id size start_timestep end_timestep")?;
    for run in runs {
        writeln!(
            out,
            "{} {} {} {}",
            run.id,
            run.size(),
            run.start.timestep,
            run.end().timestep
        )?;
    }
    Ok(())
}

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

pub(crate) fn write_frame(
    out: &mut impl Write,
    index: usize,
    timestep: i128,
    analysis: Option<&Analysis>,
) -> io::Result<()> {
    // Keep a row for unresolved frames, including a known tube size if available.
    let Some(data) = analysis.filter(|data| !data.rims.is_empty()) else {
        let missing = EdgeReport {
            tube_size: analysis.map_or(0, Analysis::tube_size),
            ..EdgeReport::default()
        };
        return write_report(out, timestep, &missing);
    };
    for i in 0..data.rims.len() {
        let report = data.edge_report(i).ok_or_else(|| {
            io::Error::other(format!(
                "inconsistent perimeter in frame {index}, rim {}",
                i + 1
            ))
        })?;
        write_report(out, timestep, &report)?;
    }
    Ok(())
}
