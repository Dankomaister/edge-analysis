//! Entry point for the edge-analysis command.
mod cli;
mod output;
mod pipeline;

fn main() -> std::process::ExitCode {
    if let Err(e) = cli::run() {
        eprintln!("edge-analysis: {e}");
        return std::process::ExitCode::FAILURE;
    }
    std::process::ExitCode::SUCCESS
}
