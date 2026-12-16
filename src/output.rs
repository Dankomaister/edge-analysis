//! Space-separated records use continuous timesteps and retain provisional words.
use edge_analysis::{Analysis, EdgeReport, RingLifetime};
use std::io::{self, Write};

pub(crate) const TABLE_HEADER: &str = "# timestep        configuration               string chirality tube_size tube_size_clean length N_A N_Z N_H N_kA N_kZ N_kH valid";

fn decimal_width(value: i128) -> usize {
    let digits = value.unsigned_abs().checked_ilog10().unwrap_or(0) + 1;
    digits as usize + usize::from(value < 0)
}

pub(crate) fn write_rings(out: &mut impl Write, runs: &[RingLifetime]) -> io::Result<()> {
    // Measure the entire report so a wide value never shifts just one row.
    let mut id = "# id".len();
    let mut size = "size".len();
    let mut start = "start_timestep".len();
    let mut end = "end_timestep".len();
    for run in runs {
        id = id.max(decimal_width(run.id as i128));
        size = size.max(decimal_width(run.size() as i128));
        start = start.max(decimal_width(run.start.timestep));
        end = end.max(decimal_width(run.end().timestep));
    }
    writeln!(
        out,
        "# {:>label$} {:>size$} {:>start$} {:>end$}",
        "id",
        "size",
        "start_timestep",
        "end_timestep",
        label = id - 2
    )?;
    for run in runs {
        writeln!(
            out,
            "{:>id$} {:>size$} {:>start$} {:>end$}",
            run.id,
            run.size(),
            run.start.timestep,
            run.end().timestep
        )?;
    }
    Ok(())
}

fn write_report(out: &mut impl Write, timestep: i128, report: &EdgeReport<'_>) -> io::Result<()> {
    let valid = report.valid();
    let (word, chirality) = match report.configuration {
        Some(edge) => {
            let (n, m) = edge.chirality();
            let (prefix, suffix) = if valid { (">", "") } else { ("*", "*") };
            (format!("{prefix}{edge}"), format!("({n},{m}){suffix}"))
        }
        None => ("None".to_owned(), "None".to_owned()),
    };
    let string = report.string.as_deref().unwrap_or("None");
    let atoms = report.atoms;
    let klein = report.klein;
    writeln!(
        out,
        "{timestep:>10} {word:>20} {string:>20} {chirality:>9} {:>9} {:>15} {:>6} {:>3} {:>3} {:>3} {:>4} {:>4} {:>4} {:>5}",
        report.tube_size,
        report.tube_size_clean,
        report.length(),
        atoms.armchair,
        atoms.zigzag,
        atoms.hexagon,
        klein.armchair,
        klein.zigzag,
        klein.hexagon,
        u8::from(valid)
    )
}

pub(crate) fn write_frame(
    out: &mut impl Write,
    index: usize,
    timestep: i128,
    analysis: Option<&Analysis>,
) -> io::Result<()> {
    // Keep a row for unresolved frames, including both tube sizes when available.
    let Some(data) = analysis.filter(|data| !data.rims.is_empty()) else {
        let missing = EdgeReport {
            tube_size: analysis.map_or(0, Analysis::tube_size),
            tube_size_clean: analysis.map_or(0, Analysis::tube_size_clean),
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

#[cfg(test)]
mod tests {
    use super::*;
    use edge_analysis::RingTime;

    #[test]
    fn wide_ring_values_keep_the_header_and_earlier_rows_aligned() {
        let period = |id, size, start, end| {
            let start = RingTime {
                frame: 1,
                timestep: start,
            };
            let end = RingTime {
                frame: 2,
                timestep: end,
            };
            RingLifetime {
                id,
                atom_ids: (1..=size).collect(),
                start,
                last_seen: start,
                disappeared: Some(end),
                selection_end: end,
                samples: 1,
            }
        };
        let rows = [
            period(7, 5, 0, 9),
            period(123456, 6, -123456789012345, 123456789012345),
        ];
        let mut out = Vec::new();
        write_rings(&mut out, &rows).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            concat!(
                "#   id size   start_timestep    end_timestep\n",
                "     7    5                0               9\n",
                "123456    6 -123456789012345 123456789012345\n",
            )
        );
    }
}
