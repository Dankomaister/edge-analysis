//! Keep the destination intact until the entire report succeeds.
mod options;

use crate::{output, pipeline};
pub(crate) use options::{Options, Output};
use std::error::Error;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

fn report(opts: &Options, writer: &mut dyn Write) -> Result<(), Box<dyn Error>> {
    let mut out = BufWriter::new(writer);
    if let Some(word) = &opts.sequence {
        output::write_sequence(&mut out, word, opts.output)?;
        out.flush()?;
        Ok(())
    } else {
        pipeline::run(opts, &mut out)
    }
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

pub(crate) fn run() -> Result<(), Box<dyn Error>> {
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
