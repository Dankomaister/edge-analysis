//! Entry point for the edge-analysis command.
mod cli;
mod output;
mod pipeline;

use std::error::Error;
use std::io;

fn broken_pipe(error: &(dyn Error + 'static)) -> bool {
    error
        .downcast_ref::<io::Error>()
        .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe)
}

fn main() -> std::process::ExitCode {
    if let Err(e) = cli::run() {
        if broken_pipe(e.as_ref()) {
            return std::process::ExitCode::SUCCESS;
        }
        eprintln!("edge-analysis: {e}");
        return std::process::ExitCode::FAILURE;
    }
    std::process::ExitCode::SUCCESS
}
