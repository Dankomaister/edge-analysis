//! Keep destination files intact until analysis succeeds.
mod banner;
mod hardware;
mod options;
mod progress;
mod results;

use crate::pipeline;
pub(crate) use options::Options;
pub(crate) use progress::Progress;
use std::error::Error;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::Path;
use std::time::Instant;

type Result<T = ()> = std::result::Result<T, Box<dyn Error>>;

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

fn check_destinations(opts: &Options) -> Result {
    let mut existing = Vec::new();
    let paths = [&opts.edge_output, &opts.ring_output]
        .into_iter()
        .chain(&opts.aligned_output)
        .chain(opts.unwrapped_output.iter().flatten());
    for path in paths {
        let exists = path.try_exists()?;
        for input in &opts.inputs {
            // A bounded selection can finish before a later file is needed.
            // A missing file cannot alias an existing one. Opening it, if
            // necessary, is the reader's responsibility on every run.
            if input == path || (exists && input.try_exists()? && same_file(input, path)?) {
                return Err(format!("output would overwrite input {}", input.display()).into());
            }
        }
        if exists {
            for &other in &existing {
                if same_file(path, other)? {
                    return Err(format!(
                        "{} and {} refer to the same file",
                        path.display(),
                        other.display()
                    )
                    .into());
                }
            }
            existing.push(path.as_path());
        }
    }
    Ok(())
}

fn write_file<T>(
    path: &Path,
    report: &str,
    write: impl FnOnce(&mut dyn Write) -> Result<T>,
) -> Result<T> {
    // Streams and devices such as /dev/null cannot be replaced by rename.
    if path.try_exists()? && !path.metadata()?.is_file() {
        return write(&mut File::options().write(true).open(path)?);
    }
    // A parse error in a later trajectory must not leave a partial file
    // under the requested name. Stage the output on the same filesystem.
    let tmp = path.with_file_name(format!(
        ".edge-analysis-{}-{report}.tmp",
        std::process::id()
    ));
    let mut file = File::create_new(&tmp).map_err(|e| format!("{}: {e}", path.display()))?;
    let result = write(&mut file);
    drop(file);
    let result = result.and_then(|value| {
        fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(value)
    });
    if result.is_err() {
        let _ = fs::remove_file(tmp);
    }
    result
}

fn write_aligned<T>(
    opts: &Options,
    write: impl FnOnce(Option<&mut dyn Write>) -> Result<T>,
) -> Result<T> {
    match &opts.aligned_output {
        Some(path) => write_file(path, "aligned", |out| write(Some(out))),
        None => write(None),
    }
}

fn write_unwrapped<T>(
    opts: &Options,
    write: impl FnOnce(Option<[&mut dyn Write; 2]>) -> Result<T>,
) -> Result<T> {
    let Some([xyz, bonds]) = &opts.unwrapped_output else {
        return write(None);
    };
    write_file(xyz, "unwrapped", |xyz| {
        write_file(bonds, "bonds", |bonds| write(Some([xyz, bonds])))
    })
}

pub(crate) fn run() -> Result {
    let started = Instant::now();
    let opts = Options::parse();
    banner::print_banner(&opts)?;
    check_destinations(&opts)?;
    let mut progress = Progress::new(&opts);
    // Print diagnostics below the live display once all reports are in place.
    let mut diagnostics = Vec::new();
    let results = write_file(&opts.edge_output, "edges", |edges| {
        write_file(&opts.ring_output, "rings", |rings| {
            write_aligned(&opts, |aligned| {
                write_unwrapped(&opts, |unwrapped| {
                    pipeline::run(
                        &opts,
                        edges,
                        rings,
                        aligned,
                        unwrapped,
                        &mut progress,
                        &mut diagnostics,
                    )
                })
            })
        })
    })?;
    progress.finish()?;
    io::stderr().write_all(&diagnostics)?;
    results::print(&opts, &results, started.elapsed())?;
    Ok(())
}
