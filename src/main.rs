use cli::{Options, Output};
use edge_analysis::trajectory::Timeline;
use edge_analysis::{
    Analyzer, AtomSite, EdgeReport, Frame, Frames, Motif, Rim, classify_atoms, classify_motifs,
};
use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::error::Error;
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Write};
use std::path::Path;

mod cli;
mod parallel;

const REPORT_HEADER: &str = "# timestep        configuration               string chirality tube_size length N_A N_Z N_H N_kA N_kZ N_kH valid";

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

const HEADER: &str = "frame,timestep,status,hexagons,rim,sequence,L,n0,n1,n2,n3,n4,n5,n,m,circumference_A,diameter_A,angle_deg,exposed_sides,boundary_atoms,defect_sizes,defect_atoms";

fn list(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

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

struct Worker<'a> {
    analyzer: Analyzer,
    frame: Frame,
    source: &'a Path,
    file_start: usize,
    local_frame: usize,
}

impl<'a> Worker<'a> {
    fn new(source: &'a Path, file_start: usize) -> Self {
        Self {
            analyzer: Analyzer::default(),
            frame: Frame::default(),
            source,
            file_start,
            local_frame: 0,
        }
    }

    // Keep every species and the original row order. The comment carries
    // the selected rows so standard four-column XYZ viewers still work.
    fn write_four_outer_xyz(
        &self,
        out: &mut impl Write,
        index: usize,
        timestep: i128,
        rims: &[Rim],
    ) -> io::Result<()> {
        let frame = &self.frame;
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
                for rows in groups {
                    write!(out, "{separator}{}", list(rows))?;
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

    fn consume(
        &mut self,
        mut frames: Frames<impl io::BufRead>,
        opts: &Options,
        out: &mut impl Write,
        stats: &mut Stats,
    ) -> Result<Timeline, Box<dyn Error>> {
        let first = frames.timeline().next_index();
        let Some(mut index) = opts.range.first(first) else {
            return Ok(frames.timeline());
        };
        let mut skip = index - first;
        while frames.read_after_into(&mut self.frame, skip)? {
            let timeline = frames.timeline();
            self.local_frame = timeline.source_count() - 1 - self.file_start;
            let timestep = timeline
                .last()
                .expect("a parsed frame has a continuous time");
            stats.process(out, opts, self, index, timestep)?;
            let Some(next) = index.checked_add(opts.range.step) else {
                break;
            };
            if next > opts.range.stop {
                break;
            }
            skip = opts.range.step - 1;
            index = next;
        }
        // A skip may reach EOF before its target. Carry all observed frames
        // and their timing into the next input, even when none were selected.
        Ok(frames.timeline())
    }
}

#[derive(Default)]
struct Stats {
    processed: usize,
    valid: usize,
    defective: usize,
    four_outer: usize,
    unresolved_frames: usize,
    mismatches: usize,
    counts: BTreeMap<(String, i64, i64), (usize, usize, usize)>,
}

impl Stats {
    // Merging in input order preserves the first frame and rim of each word.
    fn merge(&mut self, batch: Self) {
        self.processed += batch.processed;
        self.valid += batch.valid;
        self.defective += batch.defective;
        self.four_outer += batch.four_outer;
        self.unresolved_frames += batch.unresolved_frames;
        self.mismatches += batch.mismatches;
        for (key, (count, index, id)) in batch.counts {
            self.counts.entry(key).or_insert((0, index, id)).0 += count;
        }
    }

    fn process(
        &mut self,
        out: &mut impl Write,
        opts: &Options,
        worker: &mut Worker<'_>,
        index: usize,
        timestep: i128,
    ) -> Result<(), Box<dyn Error>> {
        self.processed += 1;
        let frame = &worker.frame;
        let result = worker.analyzer.analyze(frame, opts.cutoff);
        let rims = result.as_ref().map_or(&[][..], |data| data.rims.as_slice());
        if rims.is_empty() {
            self.unresolved_frames += 1;
        }
        let mut four_outer = false;
        for rim in rims {
            match rim {
                Rim::Valid { .. } => self.valid += 1,
                Rim::InterfaceDefect { .. } => self.defective += 1,
                Rim::FourOuter { .. } => {
                    self.four_outer += 1;
                    four_outer = true;
                }
            }
        }
        // A snapshot can have multiple affected groups or rims.
        if opts.output == Output::FourOuterXyz {
            if four_outer {
                worker.write_four_outer_xyz(out, index, timestep, rims)?;
            }
            return Ok(());
        }
        if opts.output == Output::Edges && !opts.csv {
            match &result {
                Ok(data) if !data.rims.is_empty() => {
                    for i in 0..data.rims.len() {
                        let report = data.edge_report(i).ok_or_else(|| {
                            format!("inconsistent perimeter in frame {index}, rim {}", i + 1)
                        })?;
                        write_report(out, timestep, &report)?;
                    }
                }
                _ => write_report(
                    out,
                    timestep,
                    &EdgeReport {
                        tube_size: result.as_ref().map_or(0, |data| data.tube_size()),
                        ..EdgeReport::default()
                    },
                )?,
            }
            return Ok(());
        }
        let time = frame.timestep.map(|t| t.to_string()).unwrap_or_default();
        let (status, hexagons, candidates) = match &result {
            Ok(data) => ("no_rim", data.hexagons.to_string(), data.rims.as_slice()),
            Err(reason) => (*reason, String::new(), &[][..]),
        };
        if candidates.is_empty() {
            match opts.output {
                Output::Edges => {
                    writeln!(out, "{index},{time},{status},{hexagons}{}", ",".repeat(18))?
                }
                Output::CheckOuter => write_unchecked(out, index, &time, "", status)?,
                _ => {}
            }
        }
        for (i, candidate) in candidates.iter().enumerate() {
            let id = i + 1;
            match candidate {
                Rim::FourOuter { .. } => match opts.output {
                    Output::Edges => writeln!(
                        out,
                        "{index},{time},four_outer,{hexagons},{id}{}",
                        ",".repeat(17)
                    )?,
                    Output::CheckOuter => {
                        write_unchecked(out, index, &time, &id.to_string(), "four_outer")?
                    }
                    _ => {}
                },
                Rim::InterfaceDefect { rings } => {
                    match opts.output {
                        Output::Edges => {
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
                        Output::Defects => {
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
                        Output::CheckOuter => {
                            write_unchecked(out, index, &time, &id.to_string(), "interface_defect")?
                        }
                        Output::Summary
                        | Output::Atoms
                        | Output::Klein
                        | Output::Motifs
                        | Output::FourOuterXyz => {}
                    }
                }
                Rim::Valid { edge, runs, atoms } => {
                    let (n, m) = edge.chirality();
                    match opts.output {
                        Output::Edges => {
                            let [a, b, c, d, e, f] = edge.counts();
                            let (circ, diam, angle) = edge
                                .geometry(opts.bond_length)
                                .ok_or("undefined tube geometry")?;
                            writeln!(
                                out,
                                "{index},{time},ok,{hexagons},{id},{edge},{},{a},{b},{c},{d},{e},{f},{n},{m},{circ:.6},{diam:.6},{angle:.6},{},{},,",
                                edge.labels().len(),
                                list(runs),
                                list(atoms)
                            )?;
                        }
                        Output::Summary => {
                            let entry = self
                                .counts
                                .entry((edge.to_string(), n, m))
                                .or_insert((0usize, index, id));
                            entry.0 += 1;
                        }
                        Output::Defects | Output::FourOuterXyz => {}
                        Output::CheckOuter => {
                            let check = result
                                .as_ref()
                                .ok()
                                .and_then(|a| a.outer_edge_check(i))
                                .ok_or_else(|| {
                                    format!("inconsistent perimeter in frame {index}, rim {id}")
                                })?;
                            let difference = check.difference();
                            let outcome = if difference == 0 {
                                "pass"
                            } else {
                                self.mismatches += 1;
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
                        }
                        Output::Motifs => {
                            let motifs = edge
                                .motifs()
                                .filter(|_| atoms.len() == 2 * edge.labels().len())
                                .ok_or_else(|| {
                                    format!("inconsistent perimeter in frame {index}, rim {id}")
                                })?;
                            let prefix = format!("{index},{time},{id}");
                            write_motifs(out, &motifs, Some((&prefix, atoms)))?;
                        }
                        Output::Atoms | Output::Klein => {
                            let rim_atoms = result
                                .as_ref()
                                .ok()
                                .and_then(|a| a.rim_atoms(i))
                                .ok_or_else(|| {
                                    format!("inconsistent perimeter in frame {index}, rim {id}")
                                })?;
                            for (p, atom) in rim_atoms.iter().enumerate() {
                                if opts.output == Output::Klein && atom.klein.is_none() {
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
                    }
                }
            }
        }
        Ok(())
    }
}

fn analyze_file(
    path: &Path,
    timeline: Timeline,
    opts: &Options,
    out: &mut impl Write,
    stats: &mut Stats,
) -> Result<Timeline, Box<dyn Error>> {
    let file = File::open(path)?;
    let metadata = file.metadata()?;
    if opts.threads > 1 && metadata.is_file() && metadata.len() > parallel::BLOCK as u64 {
        parallel::run(file, path, metadata.len(), timeline, opts, out, stats)
    } else {
        let file_start = timeline.source_count();
        let frames =
            Frames::new(BufReader::with_capacity(256 * 1024, file)).with_timeline(timeline);
        Worker::new(path, file_start).consume(frames, opts, out, stats)
    }
}

fn report(opts: &Options, writer: &mut dyn Write) -> Result<(), Box<dyn Error>> {
    let mut out = BufWriter::new(writer);
    if let Some(word) = &opts.sequence {
        if word.is_empty() || !word.bytes().all(|b| (b'0'..=b'5').contains(&b)) {
            return Err("--sequence needs a nonempty string of digits 0..5".into());
        }
        let labels: Vec<_> = word.bytes().map(|b| b - b'0').collect();
        let invalid =
            "word requires a nonzero translation, 1..5 exposed sides per step and zero net turn";
        if opts.output == Output::Motifs {
            let motifs = classify_motifs(&labels).ok_or(invalid)?;
            writeln!(out, "{MOTIF_FIELDS}")?;
            write_motifs(&mut out, &motifs, None)?;
        } else {
            let sites = classify_atoms(&labels).ok_or(invalid)?;
            writeln!(out, "position,{SITE_FIELDS},partner_positions,motif")?;
            for (p, site) in sites.iter().enumerate() {
                write!(out, "{p},")?;
                write_site(&mut out, &labels, site, None)?;
                writeln!(out)?;
            }
        }
        return Ok(out.flush()?);
    }
    match opts.output {
        Output::FourOuterXyz => {}
        Output::Edges => writeln!(out, "{}", if opts.csv { HEADER } else { REPORT_HEADER })?,
        Output::Summary => writeln!(out, "sequence,L,n,m,occurrences,first_frame,first_rim")?,
        Output::Defects => writeln!(out, "frame,timestep,rim,ring,size,atom_rows")?,
        Output::Motifs => writeln!(out, "frame,timestep,rim,{MOTIF_FIELDS},atom_rows")?,
        Output::CheckOuter => writeln!(out, "{OUTER_HEADER}")?,
        Output::Atoms | Output::Klein => writeln!(
            out,
            "frame,timestep,rim,position,atom_row,{SITE_FIELDS},partner_rows,motif,klein_type,attached_rows"
        )?,
    }
    let mut stats = Stats::default();
    let mut timeline = Timeline::default();
    for path in &opts.inputs {
        if opts.range.first(timeline.next_index()).is_none() {
            break;
        }
        timeline = analyze_file(path, timeline, opts, &mut out, &mut stats).map_err(|e| {
            if broken_pipe(e.as_ref()) {
                e
            } else {
                format!("{}: {e}", path.display()).into()
            }
        })?;
    }
    let Stats {
        processed,
        valid,
        defective,
        four_outer,
        unresolved_frames,
        mismatches,
        counts,
    } = stats;
    if opts.output == Output::Summary {
        let mut rows: Vec<_> = counts.into_iter().collect();
        rows.sort_by_key(|(_, (count, _, _))| Reverse(*count));
        for ((word, n, m), (count, frame, rim)) in rows {
            writeln!(out, "{word},{},{n},{m},{count},{frame},{rim}", word.len())?;
        }
    }
    out.flush()?;
    if processed == 0 {
        return Err("input is empty or requested frame is beyond end of file".into());
    }
    eprintln!(
        "{processed} frame(s), {valid} valid rim(s), {defective} rim(s) with interface defects"
    );
    if timeline.duplicates() > 0 {
        eprintln!(
            "{} duplicate restart frame(s) removed",
            timeline.duplicates()
        );
    }
    if four_outer > 0 {
        eprintln!("{four_outer} rim(s) with four consecutive outer atoms");
    }
    if unresolved_frames > 0 {
        eprintln!("{unresolved_frames} frame(s) without a resolved rim");
    }
    if opts.output == Output::CheckOuter {
        if mismatches != 0 {
            return Err(format!(
                "{mismatches} of {valid} outer edge counts disagree with the motif sum"
            )
            .into());
        }
        eprintln!("{valid} outer edge count(s) checked, 0 mismatches");
    }
    Ok(())
}

// Compare file identities on Unix so symlinks and hard links are covered.
fn same_file(input: &Path, output: &Path) -> io::Result<bool> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let a = input.metadata()?;
        let b = output.metadata()?;
        Ok(a.dev() == b.dev() && a.ino() == b.ino())
    }
    #[cfg(not(unix))]
    {
        Ok(input.canonicalize()? == output.canonicalize()?)
    }
}

fn run() -> Result<(), Box<dyn Error>> {
    let opts = Options::parse();
    let Some(path) = &opts.destination else {
        return report(&opts, &mut io::stdout().lock());
    };
    if path.try_exists()? {
        for input in &opts.inputs {
            if same_file(input, path).map_err(|e| format!("{}: {e}", input.display()))? {
                return Err(format!("output would overwrite input {}", input.display()).into());
            }
        }
        // Streams and devices such as /dev/null cannot be replaced by rename.
        if !path.metadata()?.is_file() {
            return report(&opts, &mut File::options().write(true).open(path)?);
        }
    }
    // A parse error in a later trajectory must not leave a partial table
    // under the requested name. Stage the report on the same filesystem.
    let tmp = path.with_file_name(format!(".edge-analysis-{}.tmp", std::process::id()));
    let mut file = File::create_new(&tmp).map_err(|e| format!("{}: {e}", path.display()))?;
    let result = report(&opts, &mut file);
    drop(file);
    let result = result.and_then(|()| {
        fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()).into())
    });
    if result.is_err() {
        let _ = fs::remove_file(tmp);
    }
    result
}

fn broken_pipe(error: &(dyn Error + 'static)) -> bool {
    error
        .downcast_ref::<io::Error>()
        .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe)
}

fn main() -> std::process::ExitCode {
    if let Err(e) = run() {
        if broken_pipe(e.as_ref()) {
            return std::process::ExitCode::SUCCESS;
        }
        eprintln!("edge-analysis: {e}");
        return std::process::ExitCode::FAILURE;
    }
    std::process::ExitCode::SUCCESS
}
