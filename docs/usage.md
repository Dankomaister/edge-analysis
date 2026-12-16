# Command line and trajectory input

[Project overview](../README.md) · [Output fields](output-formats.md) · [Analysis method](method.md)

Build with `cargo build --release --locked`. The following commands run from the repository root and use the [synthetic test input](../tests/fixtures/).

```sh
target/release/edge-analysis --help
target/release/edge-analysis -i tests/fixtures/rims.xyz -r 0 3 2
target/release/edge-analysis tests/fixtures/rims.xyz -r 1 1 1 -o sample
```

The first range selects both ends of frames 0 and 2 and writes `edge_info.txt` and `edge_rings.txt`. The second selects frame 1 and writes `sample-edge_info.txt` and `sample-edge_rings.txt`, preserving the first pair.

## Inputs and options

Pass a single path or use `-i FILE...` (`--input`) for a list in chronological order. Repeating `-i` appends to the list. With no path, the program opens `dump.xyz`. Each file has one format, detected from its first nonempty line. You can combine XYZ and LAMMPS files in one run.

| Option | Effect |
|---|---|
| `-o PREFIX`, `--output PREFIX` | Prepend `PREFIX-` to all output filenames. The default reports are `edge_info.txt` and `edge_rings.txt`. |
| `--align` | Also write the selected frames to `aligned.xyz` with the CNT centered on the z-axis. |
| `--unwrap` | Write the connected CNT as a sheet in `unwrapped.xyz` and its [bonds for OVITO](#viewing-bonds-in-ovito) in `unwrapped-bonds.dump`. Works alone or with `--align`. |
| `-p N`, `--precision N` | Write XYZ coordinates with N decimal places. Accepts 0 through 65535. The default is 5. Use 0 for whole ångströms. |
| `--min-ring-samples N` | Require N consecutive detections to confirm closure and N consecutive misses to confirm opening. Default 2, minimum 1. |
| `-r START STOP STEP`, `--range` | Select START, START + STEP, … through **inclusive** STOP. `-r 0,3,2` also works. |
| `-t N`, `--threads N` | Set a positive worker count. Defaults to all available CPUs. Use `-t 1` to read serially. |
| `-c R`, `--cutoff R` | Infer a C–C bond at a minimum-image distance strictly below R in Å. Default 1.85. R must be positive and its square must be a normal finite 64-bit floating-point number. |
| `-h`, `--help`, `-V`, `--version` | Show a short option list, detailed help or the program version. |

Omitting `--range` processes all retained frames. Use `-r 25 25 1` for frame 25 alone or `-r 0 1000 10` for every tenth frame through frame 1000. The range requires `0 ≤ START ≤ STOP` and `STEP > 0`. A stop beyond the last frame is fine. An empty selection produces an error.

Every analysis writes the [compact table](output-formats.md#compact-table) and the [closed periods for uncensored rings](output-formats.md#interface-ring-lifetimes). The prefix can include a directory. For example, `-o results/run1` writes `results/run1-edge_info.txt` and `results/run1-edge_rings.txt`. The directory must already exist.

## Motif labels in both XYZ exports

The last column of both `aligned.xyz` and `unwrapped.xyz` is the integer property `motif:I:1`. The analyzer assigns it on the original structure for each frame, before alignment or projection.

| `motif` | Atoms |
|---|---|
| 0 | All atoms without an assigned outer motif, including Fe, inner atoms and atoms on rejected rims |
| 1 | Each zigzag site (Z) |
| 2 | Both atoms of each armchair pair (A) |
| 3 | All three exposed atoms of each protruding hexagon (H) |

Every valid rim contributes labels in the aligned file. The unwrapped file includes only the selected tube and its markers. A rim atom with a carbon attachment keeps its own code. The attached carbon does not inherit that code. In OVITO, select `motif` as the input property for **Color coding** and set the range to 0–3 to keep the colors consistent across frames.

## Aligned trajectory

```sh
target/release/edge-analysis -i growth.dump --align --precision 8 -o run1
```

This writes `run1-aligned.xyz` with eight decimal places alongside the two reports. The writer rounds only the exported x, y and z coordinates. Analysis and alignment use full precision. Each selected snapshot contributes one frame, even when it has multiple rims or a rejected rim. The analyzer computes all rim and ring observations from the original structure before alignment. The export uses the same range, restart filtering and continuous time as the reports.

The extended XYZ file keeps atom order, species, positions and explicit IDs when available. It omits auxiliary input columns such as velocities and per-atom energies. The header records the global `frame` index, continuous `timestep` and an `alignment` status. The export is nonperiodic because rotating the structure relative to the original box can change periodic contacts.

| Status | Meaning |
|---|---|
| `aligned` | The CNT points along +z. This frame establishes the spin reference or matches it. |
| `axis_only` | The axis is aligned. Too few reliable wall atoms matched the reference to remove spin. |
| `unaligned` | The analyzer could not obtain a reliable wall axis. The writer uses the input coordinates at the requested precision. |

With a compact Fe particle, the tube points away from Fe. The mean height of the selected wall atoms is zero. After periodic imaging, the same rigid transformation moves all atoms, including the particle. See [the alignment method](method.md#optional-trajectory-alignment) for periodic imaging and the choice of reference.

**Use persistent atom IDs when available.** Without IDs, the spin fit estimates correspondences using the row offsets of bonded neighbors. This can handle some insertions and deletions. Arbitrary permutations and symmetric walls can make the spin ambiguous. This estimate is used only for the trajectory export. Ring tracking still requires stable rows if IDs are absent.

## Unwrapped trajectory

```sh
target/release/edge-analysis -i growth.dump --unwrap -o run1
target/release/edge-analysis -i growth.dump --align --unwrap --precision 8 -o run2
```

The first command writes `run1-unwrapped.xyz` and `run1-unwrapped-bonds.dump` alongside the two reports. The second writes the same outputs with the `run2-` prefix and adds `run2-aligned.xyz` from the same alignment. Both commands analyze the original structure and round the coordinates only when writing each file.

Each selected frame begins with **exactly `tube_size` carbons**, once each in input order. This includes the backbone, cap and every attached branch. Fe and disconnected carbon clusters are excluded. The XYZ count also includes the [`X` markers](#reconstructed-edge-markers) following the carbons. There is one snapshot per frame even when the report has two rims. A frame with `tube_size=0` has an empty atom list.

View the sheet along the y-axis. The x direction follows the circumference, z preserves the aligned height and y measures displacement toward the axis from the reference cylinder. The [reference radius](method.md#unrolling-the-aligned-tube) stays fixed after the first successful fit. The header records the `radius`, `Lattice` and `Origin` in ångströms. Only x is periodic, so the two edges of the sheet meet without duplicating any atoms. The y and z bounds are symmetric about zero. They leave at least 20 Å of vacuum on each side of the carbons and `X` markers before coordinate rounding.

The extended XYZ rows contain species, x, y, z, the original `id` if present, and three additional properties.

| Property | Meaning |
|---|---|
| `source_row:I:1` | One-based atom row in the original frame, counting all species. |
| `neighbors:I:4` | Up to four bonded neighbors given by one-based atom rows **in this unwrapped frame**. Zero pads unused slots. |
| `motif:I:1` | The [motif code](#motif-labels-in-both-xyz-exports) of the atom at `source_row` in the aligned frame. |

Use the neighbor columns to recover the original bonds. A distance cutoff on the sheet can change connectivity, especially on the cap and attached chains. Each bond appears at both endpoints. These row numbers are local to the frame. Use explicit IDs for tracking across frames.

The [alignment status](#aligned-trajectory) applies to both exports. An `axis_only` frame still has a sheet, but the spin match was uncertain. For `alignment=unaligned`, the unwrapped file keeps the selected carbons together across periodic boundaries in 3D and marks the snapshot nonperiodic. Skip those frames when measuring sheet coordinates.

### Reconstructed edge markers

View the sheet along y and give particle type `X` a contrasting color and a smaller radius in OVITO. Each `X` marks the [reconstructed position](method.md#reconstructing-the-edge-word) of one perimeter carbon in the plane y = −2 Å. The markers follow the exposed bonds in boundary order. For each word, the last marker is one ideal C–C bond from a periodic image of the first before rounding.

The header lists the reconstructed words in report order. A word of length $L$ yields $L$ inner and $L$ outer atoms. For example, `tube_size=252 edge_words=">0010100111001101"` means 252 carbon rows followed by 32 markers, for 284 XYZ rows in total. With two rims, `edge_words=">00000051 >0000000"` gives a group of 16 markers followed by a group of 14. Only valid rims that wind once around the selected tube are drawn. A frame with no such rim or no alignment has `edge_words=""`.

Markers have zero in `source_row`, every `neighbors` slot and `motif`. If the input has atom IDs, markers get unique IDs within each frame. Numbering starts above the largest input ID and wraps to unused positive IDs at the signed 64-bit limit. These IDs do not track physical atoms over time. The bond dump and Python modifier preserve only the C–C bonds. Filter on `source_row > 0` to keep just the carbons.

### Viewing bonds in OVITO

The analyzer preserves unsigned 64-bit IDs. OVITO uses signed 64-bit particle identifiers, so the CLI warns if an exported ID exceeds `9223372036854775807`. For such data, assign a consistent set of smaller IDs across the input frames before exporting for OVITO.

[OVITO's XYZ reader](https://www.ovito.org/docs/current/reference/file_formats/input/xyz.html#bond-generation) imports `neighbors` as a particle property. To display the original C–C bonds in **OVITO Basic or Pro**, use the matching [LAMMPS dump local](https://www.ovito.org/docs/current/reference/file_formats/input/lammps_dump_local.html) file.

1. Open `run1-unwrapped.xyz` with **Generate bonds** off.
2. Add the [Load trajectory](https://www.ovito.org/docs/current/reference/pipelines/modifiers/load_trajectory.html) modifier. In its panel, load `run1-unwrapped-bonds.dump`.
3. If prompted for column mapping, map `batom1` to `Particle Identifiers.1` and `batom2` to `Particle Identifiers.2`. Inspect the result in the **Bonds** tab.

The dump contains each bond once, using the original atom IDs when available and one-based rows in the unwrapped XYZ otherwise. Both files include the same frames in the same order, including empty frames. Keep the pair together because OVITO matches frames by order. The periodic x boundary lets OVITO draw bonds across the seam.

**Using the XYZ alone.** In OVITO Pro, add a [Python script](https://www.ovito.org/docs/current/reference/pipelines/modifiers/python_script.html) modifier immediately after import and use [`tools/ovito_bonds.py`](../tools/ovito_bonds.py) as its code. It reads `neighbors` for each frame and sets the periodic image of each bond. You can also use it with the standalone OVITO Python module from the repository root.

```python
from ovito.io import import_file
from tools.ovito_bonds import modify

pipeline = import_file("run1-unwrapped.xyz")
pipeline.modifiers.append(modify)
data = pipeline.compute(0)
```

## Tracking interface rings

```sh
target/release/edge-analysis -i part1.dump part2.dump -o combined
target/release/edge-analysis -i growth.xyz --min-ring-samples 3 -r 0 1000 10
```

In the second command, detections at frames 20, 30 and 40 confirm closure at frame 20. Misses at 50 and 60 followed by a detection at 70 leave the ring closed. A third consecutive miss at 70 would instead confirm opening at frame 50. Only selected frames count. An unresolved frame counts as a miss. See [the sampling rule](method.md#ring-tracking-and-sampling).

The tracker excludes an entire ring ID if its filtered state is closed at either end of the selection. Starting the range at frame 20 would exclude this ring even if it later opens and closes again. Stopping at frame 60 would also exclude it because two misses cannot confirm opening at this threshold. The selection spans all input files, so the tracker applies this check only at the two ends of the combined selection.

Use the LAMMPS `id` column or an extended XYZ `id:I:1` property to track atoms across row permutations. IDs must be unique unsigned 64-bit integers within a frame. Without declared IDs the tracker uses one-based row numbers, including non-carbon rows. Keep this order stable and use consistent numbering across files. If you mix labeled and unlabeled frames, the explicit IDs must agree with the corresponding row numbers in the unlabeled frames for identities to carry across.

## Frames and restarts

**Duplicate detection runs before selection.** A restart copy consumes no frame index. The clock still observes retained frames skipped by the range.

1. When both adjacent snapshots have timestamps, compare their geometry only if the new raw timestep is equal to or smaller than the preceding one. This applies within a file and at file boundaries. Identical snapshots at increasing times are retained.
2. When either timestamp is absent, compare only at a file join. Identical untimed frames within one file remain separate observations.
3. Drop the new snapshot only for an exact match of the periodic cell and the full collection of declared IDs, species and parsed Cartesian coordinates, including multiplicities. Row order and auxiliary data may change. Adding or removing ID declarations, moving an ID to a different position or moving even one non-carbon atom counts as a change. The comparison uses no tolerance or periodic rewrapping.

The report uses **continuous timesteps**. A first dated snapshot starts at its raw timestep. An untimed first snapshot starts at zero. The reader adds an offset to subsequent raw times. If that would fail to advance the clock, it advances by the previous positive interval (initially one) and adjusts the offset. An untimed snapshot also advances by that interval. A dropped copy with a timestamp anchors its raw time to the last retained instant, so the sampling interval after a restart can change.

The continuous clock uses signed 128-bit integers. All reports and exports keep that value exactly. If restart offsets take an exported timestep outside the signed 64-bit input range, the CLI warns that the XYZ reader cannot read it back.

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

For this input, `-r 0 4 2` selects frames 0, 2 and 4. The compact table shows times 100, 117 and 124. The corresponding raw times in `Frame::timestep` are 100, 117 and 7. These are simulation steps. Conversion to physical time depends on the integration timestep used in the simulation.

## XYZ and extended XYZ

Each snapshot starts with an atom count and a required comment line, which can be blank. Plain XYZ uses `species x y z` followed by any ignored columns. Use finite Cartesian coordinates in Å. Only the exact species `C` enters the bond graph. Row numbers include **all** species.

The reader recognizes `timestep`, `Properties`, `Lattice` and `pbc` once each per frame. Repeating any of these fields is an error. For example, a supported extended XYZ comment is

```text
Properties=species:S:1:pos:R:3 timestep=100 Lattice="50 0 0 0 50 0 0 0 80" pbc="T T F"
```

- `timestep` is an optional signed 64-bit integer.
- `Properties`, if present, must include `species:S:1` and `pos:R:3`. Properties can appear in any order. For example, `Properties=id:I:1:species:S:1:pos:R:3` declares rows like `42 C 1.0 2.0 3.0`.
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

Scaled coordinates convert to `lower + fraction × (upper − lower)`. Supply lengths in Å. Atom rows must match the declared column count. The reader preserves the optional `id` column and ignores velocities and other unused columns. In Rust, `Frame::atom_id(row)` maps a one-based input row to its ID or the row fallback.

## Diagnostics and file handling

Counts and diagnostics go to standard error. A rejected rim or an unresolved frame has `valid=0` in the compact table. For individual rejection reasons, see the [Rust analysis results](output-formats.md#rust-analysis-results). Parsing and I/O errors, invalid arguments and empty selections return a nonzero exit status.

For ordinary files the CLI stages all requested outputs in the destination directory and replaces each file after successful analysis. Use a different prefix for each run to keep earlier results. Each output must be distinct from the inputs and the other outputs.

Large regular files can be processed in parallel. Reports retain input order. Serial and parallel readers validate atom rows in skipped frames on the way to each selection. A bounded range can stop at its last selected frame, even when STOP falls between strides. Run without `--range` to validate the entire input.

Rust callers can chain files by passing `frames.timeline()` from the previous reader to `Frames::new(reader).with_timeline(...)`. Read `Frame::timestep` for raw time and `frames.timeline().last()` for continuous time. See the [library documentation](../src/lib.rs) for a complete analysis loop.
