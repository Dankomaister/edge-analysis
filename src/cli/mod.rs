//! Keep both destination files intact until analysis succeeds.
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

fn same_destination(a: &Path, b: &Path) -> io::Result<bool> {
    if a.try_exists()? && b.try_exists()? {
        return same_file(a, b);
    }
    // New files have no identity yet. Compare the parent directories to
    // catch aliases such as "dir/../out" and "./out" before staging either.
    if a.file_name() != b.file_name() {
        return Ok(false);
    }
    same_file(&a.with_file_name("."), &b.with_file_name("."))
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
    // A parse error in a later trajectory must not leave a partial table
    // under the requested name. Stage the report on the same filesystem.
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

pub(crate) fn run() -> Result {
    let opts = Options::parse();
    if let (Some(edges), Some(rings)) = (&opts.destination, &opts.rings)
        && same_destination(edges, rings)?
    {
        return Err("--output and --rings must be different files".into());
    }

    let analyze = |edges: &mut dyn Write| match &opts.rings {
        Some(path) => write_file(&opts.inputs, path, "rings", |rings| {
            pipeline::run(&opts, edges, Some(rings))
        }),
        None => pipeline::run(&opts, edges, None),
    };
    let result = match &opts.destination {
        Some(path) => write_file(&opts.inputs, path, "edges", analyze),
        None => analyze(&mut io::stdout().lock()),
    };
    // An early pipe close can be normal for a single streamed table.
    // With --rings it would silently discard the staged lifetime report.
    match result {
        Err(e) if opts.rings.is_none() && crate::broken_pipe(e.as_ref()) => Ok(()),
        result => result,
    }
}
