# Command line and trajectory input

[Project overview](../README.md) · [Output fields](output-formats.md) · [Analysis method](method.md)

Build with `cargo build --release --locked`. The following commands run from the repository root and use the [synthetic test input](../tests/fixtures/).

```sh
target/release/edge-analysis --help
target/release/edge-analysis -i tests/fixtures/rims.xyz -r 0 3 2
target/release/edge-analysis tests/fixtures/rims.xyz --csv -o rims.csv
target/release/edge-analysis -i tests/fixtures/rims.xyz --summary
target/release/edge-analysis -i tests/fixtures/rims.xyz --four-outer-xyz -o four-outer.xyz
```

The range selects both ends of frames 0 and 2. The summary counts the six accepted rims across all four frames. The XYZ export contains frame 2 once, including its intact opposite end.

## Inputs and options

Pass a single path or use `-i FILE...` (`--input`) for a list in chronological order. Repeating `-i` appends to the list. With no path, the program opens `dump.xyz`. Each file has one format, detected from its first nonempty line. You can combine XYZ and LAMMPS files in one run.

| Option | Effect |
|---|---|
| `-o FILE`, `--output FILE` | Write the report to this path. By default the report goes to standard output. |
| `--frame N` | Select one retained frame, starting at index 0. |
| `--stride N` | Select frames 0, N, 2N, … for a positive N. |
| `-r START STOP STEP`, `--range` | Select START, START + STEP, … through **inclusive** STOP. `-r 0,3,2` also works. |
| `-t N`, `--threads N` | Set a positive worker count. Defaults to all available CPUs. Use `-t 1` to read serially. |
| `-c R`, `--cutoff R` | Infer a C–C bond at a minimum-image distance strictly below R in Å. Default 1.85. |
| `--bond-length B` | Set the ideal C–C length in Å for the geometry in `--csv`. Default 1.42. Bond detection is independent of B. |
| `-h`, `--help`, `-V`, `--version` | Show a short option list, detailed help or the program version. |

Use at most one frame selector. All three act on the same global frame indices across files. The range requires `0 ≤ START ≤ STOP` and `STEP > 0`. A stop beyond the last frame is fine. An empty selection produces an error.

Choose one [report](output-formats.md) per run. Use the default compact table for a time series, `--csv` for geometry and rejection reasons, `--summary` for word frequencies, `--defects` for rings, `--atoms`, `--motifs` or `--klein` for annotations, `--check-outer` to compare atom counts, or `--four-outer-xyz` to extract affected snapshots.

## Frames and restarts

**Duplicate detection runs before selection.** A restart copy consumes no frame index. The clock still observes retained frames skipped by a range or stride.

1. When both adjacent snapshots have timestamps, compare their geometry only if the new raw timestep is equal to or smaller than the preceding one. This applies within a file and at file boundaries. Identical snapshots at increasing times are retained.
2. When either timestamp is absent, compare only at a file join. Identical untimed frames within one file remain separate observations.
3. Drop the new snapshot only for an exact match of the periodic cell and the full collection of species and parsed Cartesian coordinates, including multiplicities. Row order and auxiliary data may change. Motion of even one non-carbon atom counts as a change. The comparison uses no tolerance or periodic rewrapping.

The default report uses **continuous timesteps**. A first dated snapshot starts at its raw timestep. An untimed first snapshot starts at zero. The reader adds an offset to subsequent raw times. If that would fail to advance the clock, it advances by the previous positive interval (initially one) and adjusts the offset. An untimed snapshot also advances by that interval. A dropped copy with a timestamp anchors its raw time to the last retained instant, so the sampling interval after a restart can change.

For a fixed geometry, the [timeline test](../tests/timeline.rs) gives the following sequence.

| Raw timestep | Retained frame | Continuous timestep | What happened |
|---:|---:|---:|---|
| 100 | 0 | 100 | First snapshot |
| 105 | 1 | 105 | Interval of 5 |
| 117 | 2 | 117 | Interval of 12 |
| 0 | — | — | Restart copy of frame 2 |
| 3 | 3 | 120 | First interval after the reset is 3 |
| 3 | — | — | Repeated snapshot |
| 7 | 4 | 124 | Interval of 4 |

For this input, `--stride 2` selects frames 0, 2 and 4. The compact table shows times 100, 117 and 124. Detailed CSV rows show the raw times 100, 117 and 7. A missing raw time is an empty field. These are simulation steps. Conversion to physical time depends on the integration timestep used in the simulation.

## XYZ and extended XYZ

Each snapshot starts with an atom count and a required comment line, which can be blank. Supply that many atom rows in the form `species x y z`. Additional columns are ignored. Use finite Cartesian coordinates in Å. Only the exact species `C` enters the bond graph. Row numbers include **all** species.

A supported extended XYZ comment is

```text
Properties=species:S:1:pos:R:3 timestep=100 Lattice="50 0 0 0 50 0 0 0 80" pbc="T T F"
```

- `timestep` is an optional signed 64-bit integer.
- `Properties`, if present, must begin with `species:S:1:pos:R:3`. Extra properties may follow a colon.
- `Lattice` must give nine values for a diagonal cell. Its presence enables all three periodic axes by default. Without it, the default is an open box.
- `pbc` takes one flag for all axes or three in x, y, z order. Use `T`, `1` or `true` and `F`, `0` or `false`. Every periodic axis needs a positive length from `Lattice`.

## LAMMPS text dumps

Supply the standard `ITEM: TIMESTEP`, `ITEM: NUMBER OF ATOMS`, `ITEM: BOX BOUNDS` and `ITEM: ATOMS` sections in order. A snapshot with two rows might begin and end as follows.

```text
ITEM: TIMESTEP
100
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp ff
-10 10
-10 10
0 40
ITEM: ATOMS id element xs ys zs
42 Fe 0.50 0.50 0.20
73 C 0.60 0.50 0.25
```

Use orthogonal bounds, one lower and upper pair per axis, with `upper > lower`. The flag `pp` means periodic. Pairs of `f`, `s` and `m` are nonperiodic. Triclinic cells are unsupported. For either file format, each periodic length must exceed twice the cutoff for the analysis to resolve the frame.

The `element` column is required. Numeric atom types alone do not identify carbon. Column order can vary and the parser selects the first complete coordinate set in the following order.

| Columns | Interpretation |
|---|---|
| `x y z` | Cartesian coordinates |
| `xu yu zu` | Unwrapped Cartesian coordinates |
| `xs ys zs` | Scaled coordinates |
| `xsu ysu zsu` | Scaled unwrapped coordinates |

Scaled coordinates convert to `lower + fraction × (upper − lower)`. Supply lengths in Å. Atom rows must match the declared column count. The analyzer ignores IDs, velocities and other unused columns. A reported atom row is its one-based position in the snapshot, which can change if the dump reorders atoms.

## Classify a lattice word

```sh
target/release/edge-analysis --sequence 00101
target/release/edge-analysis --sequence 00101 --motifs
```

Use digits 0 through 5 without the compact table's `>` prefix. The classifier preserves the supplied starting point. The word must have a nonzero lattice translation, one to five exposed sides per step and zero net turn. See [the method](method.md#encoding-the-rim) for these tests.

`--sequence` accepts `--atoms` (the default), `--motifs` and `-o`. It needs no trajectory. The word alone cannot establish physical validity, detect interface defects or identify attached carbons.

## Diagnostics and file handling

Counts and diagnostics go to standard error. A rejected rim or an unresolved frame is a reported outcome. Inspect `--csv` for its [status](output-formats.md#status-values). Parsing and I/O errors, invalid arguments, empty selections and failed outer-count checks return a nonzero exit status.

For ordinary files, `-o` stages the report in the destination directory and replaces the destination only on success. An input file cannot also be the output. Standard output and streams can contain partial results if a later record fails.

Large regular files can be processed in parallel. Reports retain input order. For validation of every atom row, run without a selector. A bounded selection can stop before the rest of the input, and workers can skip decoding unselected LAMMPS rows.

Rust callers can chain files by passing `frames.timeline()` from the previous reader to `Frames::new(reader).with_timeline(...)`. Read `Frame::timestep` for raw time and `frames.timeline().last()` for continuous time. See the [library documentation](../src/lib.rs) for a complete analysis loop.
