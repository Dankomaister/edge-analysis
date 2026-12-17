//! Run each single-input CLI check in its own working directory.
use std::{fs, process, thread};

#[derive(PartialEq)]
pub struct Reports {
    pub edges: String,
    rings: String,
    status: process::ExitStatus,
    banner: String,
    stderr: Vec<u8>,
}

pub fn run(input: &[u8], args: &[&str], success: bool) -> Reports {
    let dir = std::env::temp_dir().join(format!(
        "edge-reports-{}-{:?}",
        process::id(),
        thread::current().id()
    ));
    fs::create_dir(&dir).unwrap();
    // Both formats use the same path so detection must use the contents.
    fs::write(dir.join("input"), input).unwrap();
    let output = process::Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
        .current_dir(&dir)
        .args(args)
        .arg("input")
        .output()
        .unwrap();
    assert_eq!(
        output.status.success(),
        success,
        "{args:?} {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let read = |name: &str| {
        let path = dir.join(name);
        if success {
            fs::read_to_string(path).unwrap()
        } else {
            assert!(!path.exists());
            String::new()
        }
    };
    // Compare the entire display except for worker count and timing.
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.matches("100.0%").count(), usize::from(success));
    let banner = stdout
        .lines()
        .filter(|line| {
            !line.starts_with("  Analysis threads    ")
                && !line.starts_with("  Processing speed    ")
                && !line.starts_with("  Elapsed time        ")
                && !line.starts_with("  Total runtime       ")
        })
        .collect::<Vec<_>>()
        .join("\n");
    let reports = Reports {
        edges: read("edge_info.txt"),
        rings: read("edge_rings.txt"),
        status: output.status,
        banner,
        stderr: output.stderr,
    };
    fs::remove_dir_all(dir).unwrap();
    reports
}
