//! Run each single-input CLI check in its own working directory.
use std::{fs, process, thread};

#[derive(PartialEq)]
pub struct Reports {
    pub edges: String,
    rings: String,
    status: process::ExitStatus,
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
    assert!(output.stdout.is_empty());
    let read = |name: &str| {
        let path = dir.join(name);
        if success {
            fs::read_to_string(path).unwrap()
        } else {
            assert!(!path.exists());
            String::new()
        }
    };
    let reports = Reports {
        edges: read("edge_info.txt"),
        rings: read("edge_rings.txt"),
        status: output.status,
        stderr: output.stderr,
    };
    fs::remove_dir_all(dir).unwrap();
    reports
}
