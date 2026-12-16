//! Keep destination files intact until analysis succeeds.
mod options;

use crate::pipeline;
pub(crate) use options::Options;
use std::error::Error;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::Path;

type Result = std::result::Result<(), Box<dyn Error>>;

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

fn write_file(path: &Path, report: &str, write: impl FnOnce(&mut dyn Write) -> Result) -> Result {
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
    let result = result.and_then(|()| {
        fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()).into())
    });
    if result.is_err() {
        let _ = fs::remove_file(tmp);
    }
    result
}

fn write_aligned(opts: &Options, write: impl FnOnce(Option<&mut dyn Write>) -> Result) -> Result {
    match &opts.aligned_output {
        Some(path) => write_file(path, "aligned", |out| write(Some(out))),
        None => write(None),
    }
}

fn write_unwrapped(
    opts: &Options,
    write: impl FnOnce(Option<[&mut dyn Write; 2]>) -> Result,
) -> Result {
    let Some([xyz, bonds]) = &opts.unwrapped_output else {
        return write(None);
    };
    write_file(xyz, "unwrapped", |xyz| {
        write_file(bonds, "bonds", |bonds| write(Some([xyz, bonds])))
    })
}

pub(crate) fn run() -> Result {
    let opts = Options::parse();
    check_destinations(&opts)?;
    write_file(&opts.edge_output, "edges", |edges| {
        write_file(&opts.ring_output, "rings", |rings| {
            write_aligned(&opts, |aligned| {
                write_unwrapped(&opts, |unwrapped| {
                    pipeline::run(&opts, edges, rings, aligned, unwrapped)
                })
            })
        })
    })
}
