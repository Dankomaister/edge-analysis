//! Classify the supplied cyclic word without changing its starting position.
use edge_analysis::classify_atoms;
use std::error::Error;
use std::io::Write;

pub(crate) fn write_sequence(out: &mut impl Write, word: &str) -> Result<(), Box<dyn Error>> {
    if word.is_empty() || !word.bytes().all(|b| (b'0'..=b'5').contains(&b)) {
        return Err("--sequence needs a nonempty string of digits 0..5".into());
    }
    let labels: Vec<_> = word.bytes().map(|b| b - b'0').collect();
    let sites = classify_atoms(&labels).ok_or(
        "word requires a nonzero translation, 1..5 exposed sides per step and zero net turn",
    )?;
    writeln!(
        out,
        "position,step,direction,next_direction,mesh_degree,atom_type,partner_positions,motif"
    )?;
    for (position, site) in sites.iter().enumerate() {
        let step = site.step;
        write!(
            out,
            "{position},{step},{},{},{},",
            labels[step],
            labels[(step + 1) % labels.len()],
            site.mesh_degree
        )?;
        if let Some(kind) = site.kind {
            write!(out, "{kind}")?;
        }
        write!(out, ",")?;
        for (i, partner) in site.partners.iter().flatten().enumerate() {
            if i != 0 {
                write!(out, " ")?;
            }
            write!(out, "{partner}")?;
        }
        writeln!(out, ",{}", site.motif + 1)?;
    }
    Ok(())
}
