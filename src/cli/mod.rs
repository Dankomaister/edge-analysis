//! Keep destination files intact until analysis succeeds.
mod options;

use crate::pipeline;
pub(crate) use options::Options;
use std::error::Error;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};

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

fn write_file(
    inputs: &[PathBuf],
    path: &Path,
    report: &str,
    write: impl FnOnce(&mut dyn Write) -> Result,
) -> Result {
    if path.try_exists()? {
        for input in inputs {
            if same_file(input, path).map_err(|e| format!("{}: {e}", input.display()))? {
                return Err(format!("output would overwrite input {}", input.display()).into());
            }
        }
        // Streams and devices such as /dev/null cannot be replaced by rename.
        if !path.metadata()?.is_file() {
            return write(&mut File::options().write(true).open(path)?);
        }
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
        Some(path) => write_file(&opts.inputs, path, "aligned", |out| write(Some(out))),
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
    write_file(&opts.inputs, xyz, "unwrapped", |xyz| {
        write_file(&opts.inputs, bonds, "bonds", |bonds| {
            write(Some([xyz, bonds]))
        })
    })
}

pub(crate) fn run() -> Result {
    let opts = Options::parse();
    // The generated filenames are distinct, but existing links can alias.
    let mut paths = vec![&opts.edge_output, &opts.ring_output];
    paths.extend(&opts.aligned_output);
    paths.extend(opts.unwrapped_output.iter().flatten());
    for (i, a) in paths.iter().enumerate() {
        for b in &paths[..i] {
            if a.try_exists()? && b.try_exists()? && same_file(a, b)? {
                return Err(
                    format!("{} and {} refer to the same file", a.display(), b.display()).into(),
                );
            }
        }
    }
    let inputs = &opts.inputs;
    write_file(inputs, &opts.edge_output, "edges", |edges| {
        write_file(inputs, &opts.ring_output, "rings", |rings| {
            write_aligned(&opts, |aligned| {
                write_unwrapped(&opts, |unwrapped| {
                    pipeline::run(&opts, edges, rings, aligned, unwrapped)
                })
            })
        })
    })
}
