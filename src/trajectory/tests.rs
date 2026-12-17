use super::{Format, Frame, Frames, xyz::header};
use std::io::BufReader;

const NATIVE: &str = concat!(
    "ITEM: TIMESTEP\n42\nITEM: NUMBER OF ATOMS\n2\n",
    "ITEM: BOX BOUNDS pp pp ff\n0 10\n0 20\n0 30\n",
    "ITEM: ATOMS element x y z energy coord\n",
    "Fe     12.3456   17.1000 29.99999999 -4.7 0\n",
    "C 01.2 02.03 03.004 -8 3\n",
);

#[test]
fn read_into_reuses_storage_and_resets_metadata() {
    let input = b"2\ntimestep=9 Lattice=\"10 0 0 0 10 0 0 0 10\"\nC 00.0 01.0 02.0 0\nFe 1 2 3\n\
                      2\n\nC 11.0 22.00 33.000 extra\nN -0.0 1.0e-12 12.3456789012\n1\n\nO 2 3 4";
    let mut frames = Frames::new(&input[..]);
    let mut frame = Frame::default();
    assert!(frames.read_into(&mut frame).unwrap());
    let atoms = frame.atoms.as_ptr();
    let species = frame.atoms[0].species.as_ptr();
    assert!(frames.read_into(&mut frame).unwrap());
    assert_eq!(frame.atoms.as_ptr(), atoms);
    assert_eq!(frame.atoms[0].species.as_ptr(), species);
    assert_eq!(frame.cell, [None; 3]);
    assert_eq!(frame.timestep, None);
    assert_eq!(frame.atoms[0].pos, [11., 22., 33.]);
    assert_eq!(frame.atoms[1].species, "N");
    assert_eq!(
        frame.atoms[1].pos.map(f64::to_bits),
        [-0.0, 1.0e-12, 12.3456789012].map(f64::to_bits)
    );
    assert!(frames.read_into(&mut frame).unwrap());
    assert_eq!(frame.atoms.len(), 1);
    assert_eq!(frame.atoms[0].species, "O");
    assert!(!frames.read_into(&mut frame).unwrap());
}

#[test]
fn chunk_boundaries_preserve_atom_records_and_absolute_errors() {
    let truncated = NATIVE.replace("03.004 -8 3", "03.004 -8");
    let input = format!("{NATIVE}{truncated}");
    for size in [1, 13, 61, 127, 198, 1024] {
        let reader = BufReader::with_capacity(size, input.as_bytes());
        let mut frames = Frames::with_line_offset(reader, 100, Some(Format::Lammps));
        let mut frame = Frame::default();
        assert_eq!(frames.bytes_consumed(), 0);
        assert!(frames.read_into(&mut frame).unwrap());
        assert_eq!(frames.bytes_consumed(), NATIVE.len() as u64);
        assert_eq!(frame.atoms[0].pos, [12.3456, 17.1, 29.99999999]);
        assert_eq!(frame.atoms[1].pos, [1.2, 2.03, 3.004]);
        let err = frames.read_into(&mut frame).unwrap_err();
        assert_eq!(
            err.to_string(),
            "LAMMPS line 122: expected 6 atom fields, got 5"
        );
        assert!(frames.next().is_none());
    }
}

#[test]
fn chunk_format_is_fixed_and_bad_utf8_is_reported_at_its_line() {
    let mut fixed = Frames::with_line_offset(NATIVE.as_bytes(), 12, Some(Format::Xyz));
    let err = fixed.next().unwrap().unwrap_err();
    assert_eq!(err.to_string(), "XYZ line 13: invalid atom count");
    let data = b"2\n\nC 11.0 12.0 13.0 0\nFe 11.0 12.0 13.0 \xff\n";
    let mut invalid = Frames::with_line_offset(&data[..], 900, Some(Format::Xyz));
    let err = invalid.next().unwrap().unwrap_err();
    assert!(err.to_string().contains("XYZ line 904"));
}

#[test]
fn mixed_frames_preserve_atom_order_and_reset_metadata() {
    let input = b"2\nLattice=\"10 0 0 0 12 0 0 0 15\" Properties=species:S:1:pos:R:3:e:R:1 timestep=50000 pbc=\"T F T\"\nFe 1 2 3 -8\nC 4 5 6 -4\n\n1\nplain XYZ\nC -1.5e1 0 0";
    let mut frames = Frames::new(&input[..]);
    let first = frames.next().unwrap().unwrap();
    assert_eq!(first.timestep, Some(50000));
    assert_eq!(first.cell, [Some(10.), None, Some(15.)]);
    assert_eq!(first.atoms[0].species, "Fe");
    assert_eq!(first.atoms[1].pos, [4., 5., 6.]);
    let second = frames.next().unwrap().unwrap();
    assert_eq!(second.timestep, None);
    assert_eq!(second.cell, [None; 3]);
    assert_eq!(second.atoms[0].pos, [-15., 0., 0.]);
    assert!(frames.next().is_none());
}

#[test]
fn rejects_bad_columns_and_unsupported_cells() {
    for comment in [
        "Properties=species:S:1",
        "Properties=pos:R:3",
        "Properties=id:I:1:species:S:1:pos:R:2",
        "Properties=species:S:1:pos:R:3:id:I:2",
        "Properties=species:S:1:pos:R:3:id:R:1",
        "Properties=id:I:1:species:S:1:pos:R:3:id:I:1",
        "Properties=species:S:1:pos:R:3:id:I",
        "pbc=\"T T T\"",
        "pbc=\"F F\"",
        "pbc=\"unknown\"",
        "pbc=\"false",
        "Lattice=\"1 2 0 0 1 0 0 0 1\"",
        "Lattice=\"0 0 0 0 1 0 0 0 1\"",
    ] {
        assert!(header(comment).is_err(), "{comment}");
    }
    let overflow = format!("Properties=species:S:1:pos:R:3:extra:I:{}", usize::MAX);
    assert!(header(&overflow).is_err());
}

#[test]
fn repeated_xyz_metadata_cannot_silently_change_time_or_geometry() {
    for (field, line) in [
        ("timestep", "comment\u{a0}timestep=1 timestep=2"),
        (
            "Properties",
            "Properties=species:S:1:pos:R:3 Properties=pos:R:3:species:S:1",
        ),
        ("pbc", "pbc=T pbc=F"),
        (
            "Lattice",
            "Lattice='1 0 0 0 1 0 0 0 1' Lattice='2 0 0 0 2 0 0 0 2'",
        ),
    ] {
        let err = header(line).err().unwrap();
        assert_eq!(err.to_string(), format!("duplicate {field}"));
    }
}

#[test]
fn pbc_accepts_one_or_three_flags_and_skips_quoted_metadata() {
    let lattice = "Lattice='10 0 0 0 20 0 0 0 30'";
    let input = format!(
        "0\nnote='pbc=F timestep=1' pbc = true {lattice}\n0\n{lattice} pbc='1 0 false'\n0\npbc=F\n"
    );
    let mut frames = Frames::new(input.as_bytes());
    let periodic = frames.next().unwrap().unwrap();
    assert_eq!(periodic.cell, [Some(10.), Some(20.), Some(30.)]);
    assert_eq!(periodic.timestep, None);
    let partial = frames.next().unwrap().unwrap();
    assert_eq!(partial.cell, [Some(10.), None, None]);
    assert_eq!(frames.next().unwrap().unwrap().cell, [None; 3]);
}

#[test]
fn truncated_xyz_reports_the_missing_field_at_the_absolute_line() {
    for (input, message) in [
        ("1\n", "XYZ line 2: missing XYZ comment line"),
        (
            "1\nProperties=pos:R:3:species:S:1\n1 2 3\n",
            "XYZ line 3: missing species",
        ),
    ] {
        let err = Frames::new(input.as_bytes()).next().unwrap().unwrap_err();
        assert_eq!(err.to_string(), message);
    }
}

#[test]
fn extended_xyz_ids_follow_declared_columns_and_reset_on_plain_xyz() {
    let input = b"2\nProperties=id:I:1:species:S:1:pos:R:3\n42 Fe 0 0 0\n0 C 1 2 3\n\
                  2\nProperties=species:S:1:pos:R:3:force:R:3:id:I:1\n\
                  C 01.0 02.0 03.0 4 5 6 0\nFe 00.0 00.0 00.0 0 0 0 42\n\
                  2\n\nC 1 2 3 0\nFe 0 0 0 42\n";
    let mut frames = Frames::new(&input[..]);
    let mut frame = Frame::default();
    assert!(frames.read_into(&mut frame).unwrap());
    assert_eq!(frame.atom_ids, Some(vec![42, 0]));
    assert_eq!(frame.atoms[1].species, "C");
    assert_eq!(frame.atoms[1].pos, [1., 2., 3.]);
    assert_eq!(frame.atom_id(2), 0);
    assert!(frames.read_into(&mut frame).unwrap());
    assert_eq!(frame.atom_ids, Some(vec![0, 42]));
    assert_eq!(frame.atom_id(1), 0);
    assert!(frames.read_into(&mut frame).unwrap());
    assert_eq!(frame.atom_ids, None);
    assert_eq!((frame.atom_id(1), frame.atom_id(2)), (1, 2));
}

#[test]
fn lammps_ids_are_read_even_with_compact_coordinates() {
    let explicit = NATIVE
        .replace("energy coord", "energy id")
        .replace("-8 3", "-8 18446744073709551615");
    let input = explicit + &NATIVE.replace("TIMESTEP\n42", "TIMESTEP\n43");
    let mut frames = Frames::new(input.as_bytes());
    let mut frame = Frame::default();
    assert!(frames.read_into(&mut frame).unwrap());
    assert_eq!(frame.atom_ids, Some(vec![0, u64::MAX]));
    assert!(frames.read_into(&mut frame).unwrap());
    assert_eq!(frame.atom_ids, None);
}

#[test]
fn lammps_column_counts_and_ids_use_the_same_field_boundaries() {
    let input = NATIVE.replace("coord", "id");
    // Both compact and general parsing must recognize the extra field.
    // Otherwise an auxiliary value can silently become an atom's ID.
    for record in ["C 01.2 02.03 03.004", "C 1 2 3"] {
        let malformed = input.replace("C 01.2 02.03 03.004 -8 3", &format!("{record} -8\u{a0}5 3"));
        let err = Frames::new(malformed.as_bytes())
            .next()
            .unwrap()
            .unwrap_err();
        assert_eq!(
            err.to_string(),
            "LAMMPS line 11: expected 6 atom fields, got 7"
        );
    }
}

#[test]
fn declared_ids_must_be_present_valid_and_unique_per_frame() {
    let xyz = "2\nProperties=species:S:1:pos:R:3:id:I:1\nFe 1 2 3 4\nC 1 2 3";
    for (input, message) in [
        (xyz.to_string(), "missing atom ID"),
        (format!("{xyz} 4"), "duplicate atom ID 4"),
        (format!("{xyz} -5"), "invalid atom ID"),
        (
            NATIVE.replace("energy coord", "id id"),
            "duplicate id column",
        ),
        (NATIVE.replace("energy", "id"), "invalid atom ID"),
        (
            NATIVE.replace("coord", "id").replace("-8 3", "-8 0"),
            "duplicate atom ID 0",
        ),
    ] {
        let err = Frames::new(input.as_bytes()).next().unwrap().unwrap_err();
        assert!(err.to_string().contains(message), "{err}");
    }
}

#[test]
fn malformed_frames_report_line_and_stop() {
    for input in ["1\n\n", "1\n\nC 1 2", "1\n\nC 0 0 NaN\n1\n\nC 0 1 2"] {
        let mut frames = Frames::new(input.as_bytes());
        assert!(
            frames
                .next()
                .unwrap()
                .unwrap_err()
                .to_string()
                .contains("line 3")
        );
        assert!(frames.next().is_none());
    }
}
