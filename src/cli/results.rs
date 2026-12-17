//! Final summary, printed only after every requested file has been saved.
use super::banner::{
    BOLD, MESH, RESET, RIM, VEC_0, VEC_5, colour_enabled, field, path_name, section, width,
};
use super::{Options, progress::clock};
use crate::pipeline::Results;
use std::io::{self, Write};
use std::time::Duration;

fn fraction(count: usize, total: usize) -> String {
    format!("{:.2}%", 100.0 * count as f64 / total as f64)
}

fn mean(total: u128, rings: usize) -> String {
    if rings == 0 {
        return "—".into();
    }
    let rings = rings as u128;
    let whole = total / rings;
    let remainder = total % rings;
    if remainder == 0 {
        return whole.to_string();
    }
    // Keep the continuous clock exact even above the integer range of f64.
    let hundredths = (100 * remainder + rings / 2) / rings;
    format!("{}.{:02}", whole + hundredths / 100, hundredths % 100)
}

fn table_header(out: &mut impl Write, heading: &str, colour: bool) -> io::Result<()> {
    let rule = "─".repeat(heading.chars().count());
    if colour {
        writeln!(out, "  {BOLD}{heading}{RESET}\n  {MESH}{rule}{RESET}")
    } else {
        writeln!(out, "  {heading}\n  {rule}")
    }
}

fn write_results(out: &mut impl Write, results: &Results, colour: bool) -> io::Result<()> {
    writeln!(out, "{}\n", section("Results", colour))?;
    field(out, "Frames analysed", results.processed)?;
    field(out, "Duplicate frames", results.duplicates)?;
    if colour && results.unresolved > 0 {
        field(
            out,
            "Unresolved frames",
            format_args!("{VEC_5}{}{RESET}", results.unresolved),
        )?;
    } else {
        field(out, "Unresolved frames", results.unresolved)?;
    }
    writeln!(out)?;

    let invalid = results.defective + results.dangling;
    let total = results.valid + invalid;
    let digits = total.to_string().len();
    field(out, "Rims detected", total)?;
    for (label, count, style) in [
        ("Valid rims", results.valid, VEC_0),
        ("Invalid rims", invalid, RIM),
        ("  Interface defects", results.defective, RIM),
        ("  Dangling hexagons", results.dangling, RIM),
    ] {
        let value = if total > 0 {
            format!("{count:>digits$}  ({})", fraction(count, total))
        } else {
            "0".into()
        };
        if colour && count > 0 {
            field(out, label, format_args!("{style}{value}{RESET}"))?;
        } else {
            field(out, label, value)?;
        }
    }
    writeln!(out)?;

    let configurations: usize = results
        .chiralities
        .iter()
        .map(|row| row.configurations)
        .sum();
    field(out, "Chiralities", results.chiralities.len())?;
    field(out, "Edge configurations", configurations)?;
    writeln!(out)?;
    if !results.chiralities.is_empty() {
        table_header(
            out,
            "Chirality           Fraction      Valid rims       Configurations",
            colour,
        )?;
        for row in &results.chiralities {
            let (n, m) = row.indices;
            writeln!(
                out,
                "  {:<13} {:>14} {:>15} {:>20}",
                format!("({n},{m})"),
                fraction(row.rims, results.valid),
                row.rims,
                row.configurations
            )?;
        }
        writeln!(out)?;
    }

    if !results.defects.is_empty() {
        writeln!(out, "  Interface defects\n  Mean times in timesteps\n")?;
        table_header(
            out,
            "Size     Frames    Rings       Open        Closed        Lifetime",
            colour,
        )?;
        for (size, row) in &results.defects {
            writeln!(
                out,
                "  {size:>4} {:>10} {:>8} {:>10} {:>13} {:>15}",
                row.frames,
                row.rings,
                mean(row.open, row.rings),
                mean(row.closed, row.rings),
                mean(row.open + row.closed, row.rings)
            )?;
        }
        writeln!(out)?;
    }
    field(out, "Rings retained", results.retained)?;
    field(out, "Closed periods", results.periods)?;
    writeln!(out)
}

pub(super) fn print(opts: &Options, results: &Results, elapsed: Duration) -> io::Result<()> {
    let mut out = io::stdout().lock();
    let colour = colour_enabled();
    write_results(&mut out, results, colour)?;
    writeln!(out, "{}\n", section("Output", colour))?;
    field(&mut out, "Edge report", path_name(&opts.edge_output))?;
    field(&mut out, "Ring report", path_name(&opts.ring_output))?;
    if let Some(path) = &opts.aligned_output {
        field(&mut out, "Aligned trajectory", path_name(path))?;
    }
    if let Some([sheet, bonds]) = &opts.unwrapped_output {
        field(&mut out, "Unwrapped sheet", path_name(sheet))?;
        field(&mut out, "Unwrapped bonds", path_name(bonds))?;
    }

    let rule = "─".repeat(width());
    let (grey, bold, teal, orange, reset) = if colour {
        (MESH, BOLD, VEC_0, RIM, RESET)
    } else {
        ("", "", "", "", "")
    };
    writeln!(out, "\n{grey}{rule}{reset}\n")?;
    writeln!(
        out,
        "  {bold}{teal}Analysis completed successfully.{reset}\n"
    )?;
    let time = clock(elapsed.as_secs());
    let millis = elapsed.subsec_millis();
    field(
        &mut out,
        "Total runtime",
        format_args!("{bold}{orange}{time}.{millis:03}{reset}"),
    )?;
    writeln!(out)?;
    out.flush()
}

#[cfg(test)]
mod tests {
    use super::mean;

    #[test]
    fn timestep_means_preserve_large_values_and_distinguish_zero_from_missing() {
        assert_eq!(mean(0, 0), "—");
        assert_eq!(mean(0, 3), "0");
        assert_eq!(mean(2, 3), "0.67");
        assert_eq!(mean(999, 1000), "1.00");
        assert_eq!(mean(2 * (1_u128 << 64) + 1, 2), "18446744073709551616.50");
    }
}
