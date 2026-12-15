//! Exercise the real CLI and compare every output byte and diagnostic.
use std::io::Write;
use std::process::{self, Command, Output};

fn compare(data: &[u8], args: &[&str], success: bool) {
    let path = std::env::temp_dir().join(format!(
        "edge-parallel-{}-{}",
        process::id(),
        std::thread::current().name().unwrap()
    ));
    let mut file = std::fs::File::create_new(&path).unwrap();
    file.write_all(data).unwrap();
    drop(file);
    let run = |n: &str| -> Output {
        Command::new(env!("CARGO_BIN_EXE_edge-analysis"))
            .args(["--threads", n])
            .args(args)
            .arg(&path)
            .output()
            .unwrap()
    };
    let serial = run("1");
    let parallel = run("4");
    std::fs::remove_file(path).unwrap();
    assert_eq!(
        serial.status.success(),
        success,
        "{}",
        String::from_utf8_lossy(&serial.stderr)
    );
    assert_eq!(parallel.status, serial.status);
    assert_eq!(parallel.stderr, serial.stderr);
    assert!(parallel.stdout == serial.stdout, "CSV differs for {args:?}");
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
    compare(input.as_bytes(), &["--stride", "3"], true);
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
    compare(input.as_bytes(), &["--stride", "7"], true);
    compare(input.as_bytes(), &["--stride", "5000"], true);
    let bad = format!("{input}ITEM: TIMESTEP\n4\nITEM: NUMBER OF ATOMS\ninvalid\n");
    compare(bad.as_bytes(), &[], false);
    input.push_str("1\nXYZ comment\nC 1 2 3\n");
    compare(input.as_bytes(), &[], false);
}

#[test]
fn parallel_modes_match_serial_on_sampled_rims() {
    // Padding pushes each frame into a separate batch without making
    // the debug test analyze hundreds of identical nanotubes.
    let sample = include_str!("fixtures/rims.xyz")
        .replace("pbc=", &format!("{}pbc=", " ".repeat(600_000)))
        .repeat(2);
    compare(sample.as_bytes(), &[], true);
    compare(sample.as_bytes(), &["--stride", "3"], true);
    for mode in [
        "--four-outer-xyz",
        "--csv",
        "--atoms",
        "--klein",
        "--check-outer",
        "--defects",
        "--motifs",
        "--summary",
    ] {
        compare(sample.as_bytes(), &[mode], true);
    }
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
