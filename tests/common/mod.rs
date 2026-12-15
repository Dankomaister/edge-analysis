//! Exercise the real binary on four synthetic, two-ended tubes.
use std::process::Command;

pub const RIMS: &str = "tests/fixtures/rims.xyz";

pub fn report(args: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
        .arg(RIMS)
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{args:?} {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}
