//! Exercise the real CLI and compare every output byte and diagnostic.
mod common;

use std::process::Command;

fn compare(data: &[u8], args: &[&str], success: bool) {
    let run = |n: &str| common::run(data, &[&["--threads", n][..], args].concat(), success);
    let serial = run("1");
    let parallel = run("4");
    assert!(parallel == serial, "output differs for {args:?}");
}

#[test]
fn xyz_large_comments_blanks_and_unterminated_last_atom() {
    // Includes both an incomplete frame larger than the prefix buffer
    // and a frame spanning more than one whole input block.
    let mut input = format!("\n1\r\ntimestep=500 {}\nC 1 1 1\r\n\n", "a".repeat(90_003)).repeat(37);
    input.push_str(&format!(
        "2\ntimestep=0 {}\nFe 1 2 3\nC 1 2 3\n",
        "b".repeat(2_100_000)
    ));
    input.push_str("1\ntimestep=999\nC 0 0 0");
    compare(input.as_bytes(), &[], true);
    compare(input.as_bytes(), &["-r", "0,99,3"], true);
    input.push_str("\n2\n\nC 0 0 0\n");
    compare(input.as_bytes(), &[], false);
}

#[test]
fn lammps_varying_counts_and_global_error_lines() {
    let mut input = String::new();
    for i in 0..171 {
        let n = 1 + i % 3;
        let time = (i % 90) * 500;
        input.push_str(&format!(
            "  \n ITEM:  TIMESTEP\r\n{time}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp ff\n0 50\n0 50\n0 50\nITEM: ATOMS element x y z note\n"
        ));
        input.push_str(&format!("C 20.0 21.0 22.0 {}\r\n", "z".repeat(14_001)).repeat(n));
    }
    compare(input.trim_end().as_bytes(), &[], true);
    compare(input.as_bytes(), &["-r", "0,200,7"], true);
    compare(input.as_bytes(), &["-r", "0,5000,5000"], true);
    // Break an atom in the middle block. Later workers waiting for the
    // spin must stop without masking the original parser diagnostic.
    let mut broken = input.clone();
    let middle = broken.len() / 2;
    let coordinate = middle + broken[middle..].find("20.0").unwrap();
    broken.replace_range(coordinate..coordinate + 4, "oops");
    compare(broken.as_bytes(), &["--align", "--unwrap"], false);
    let bad = format!("{input}ITEM: TIMESTEP\n4\nITEM: NUMBER OF ATOMS\ninvalid\n");
    compare(bad.as_bytes(), &[], false);
    input.push_str("1\nXYZ comment\nC 1 2 3\n");
    compare(input.as_bytes(), &[], false);
}

#[test]
fn invalid_utf8_at_a_batch_boundary_is_reported_at_the_same_line() {
    let mut data = b"1\ntimestep=0\nFe 1 1 1".to_vec();
    data.resize(1024 * 1024 - 1, b' ');
    data.extend_from_slice(b"\n\xff\n");
    compare(&data, &[], false);
    compare(&data, &["-r", "0,0,1"], true);
}

#[test]
fn parallel_matches_serial_on_sampled_rims() {
    // Padding pushes each frame into a separate batch without making
    // the debug test analyze hundreds of identical nanotubes.
    let sample = include_str!("fixtures/rims.xyz")
        .replace("pbc=", &format!("{}pbc=", " ".repeat(600_000)))
        .repeat(2);
    compare(sample.as_bytes(), &[], true);
    compare(sample.as_bytes(), &["-r", "0,99,3"], true);
    compare(sample.as_bytes(), &["-r", "2,6,4"], true);
}

#[test]
fn threads_requires_a_positive_integer() {
    for value in ["0", "-1", "1.5", "bad"] {
        let output = Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
            .args(["--threads", value])
            .output()
            .unwrap();
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("--threads"));
    }
}
