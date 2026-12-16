# SWCNT edge analysis

`edge-analysis` traces the rims of single-walled carbon nanotubes in **XYZ and LAMMPS molecular dynamics trajectories**. It finds the exposed edges of the carbon hexagons, determines the oriented chiral indices $(n,m)$, and identifies zigzag sites, armchair pairs, protruding hexagons, Klein sites, and interface defects.

<p align="center">
  <img src="docs/guide/figures/molecule.svg" width="640" alt="Carbon nanotube joined to an iron particle. The detected carbon rim is highlighted in orange.">
</p>

The orange bonds mark the rim where the tube meets an iron particle. The analyzer follows the local carbon network, so you can use it without specifying a tube axis or a target chirality.

[Illustrated guide (PDF)](docs/guide/SWCNT-edge-analysis.pdf) · [Command line](docs/usage.md) · [Output fields](docs/output-formats.md) · [Method](docs/method.md) · [Lattice conventions](docs/edge-vectors.md)

## Build and run

Use a current stable Rust toolchain with Cargo. From a terminal, run

```sh
git clone https://github.com/Dankomaister/edge-analysis.git
cd edge-analysis
cargo build --release --locked
target/release/edge-analysis -i tests/fixtures/rims.xyz -r 0 0 1
cat edge_info.txt
```

By default, each run writes two files in the working directory. **`edge_info.txt`** contains the rim table and **`edge_rings.txt`** contains the closed periods of uncensored interface rings.

The [synthetic test input](tests/fixtures/) contains four structures. The range `-r 0 0 1` selects just the first frame. Frame 0 is an open $(7,0)$ tube. Its two ends produce two rows at timestep 100. With only one frame, the ring file contains just its header.

```text
# timestep        configuration               string chirality tube_size tube_size_clean length N_A N_Z N_H N_kA N_kZ N_kH valid
       100            >00000051               ZZZZZH     (7,0)        53              45      8   0   5   3    0    0    1     1
       100             >0000000              ZZZZZZZ     (7,0)        53              45      7   0   7   0    0    7    0     1
```

The first rim has five zigzag sites (`Z`) and one protruding hexagon (`H`). The hexagon contributes three outer atoms, giving a length of eight. One of those three atoms carries a carbon attachment, so `N_kH` is one.

The [tube sizes](docs/method.md#tube-size) apply to the entire frame. Here `tube_size` counts 53 connected carbon atoms and `tube_size_clean` counts 45 atoms in the backbone. Their difference gives **8 attached carbon atoms** across the tube, including every atom in an attached chain.

**Filter on `valid=1` before counting edge configurations.** Valid configurations start with `>`. On a rejected rim, `*0000000` and `(7,0)*` mark a provisional configuration and chirality derived from the remaining hexagons. The rim has `length=0` because its outer atoms could not be assigned. Both tube sizes are still reported.

## Analyze trajectories

```sh
target/release/edge-analysis -i trajectory.xyz
target/release/edge-analysis -i growth.dump -o run1 --min-ring-samples 3
target/release/edge-analysis -i part1.dump part2.dump -r 0 1000 10
```

Use `-o PREFIX` or `--output PREFIX` to name both reports. The second command writes `run1-edge_info.txt` and `run1-edge_rings.txt`. To place both in an existing `results/` directory, use `-o results/run1`.

Add [`--align`](docs/usage.md#aligned-trajectory) to export a copy of the selected frames with the CNT centered on the z-axis and its spin registered to the first usable wall. For example, `target/release/edge-analysis -i growth.dump --align -o run1` also writes `run1-aligned.xyz`. Both reports always use the original coordinates and periodic cell.

Use [`--unwrap`](docs/usage.md#unwrapped-trajectory) to unroll the CNT into a sheet. Each frame in `unwrapped.xyz` starts with exactly `tube_size` carbon atoms and their original C–C neighbors, including attached chains. On the sheet, [`X` markers](docs/usage.md#reconstructed-edge-markers) follow the carbons and show the ideal inner and outer atoms of each valid rim that winds once around the selected tube. Alignment runs internally. If the axis fit fails, that frame keeps its 3D coordinates and has no markers. Add `--align` to also keep the full 3D trajectory.

```sh
target/release/edge-analysis -i growth.dump --align --unwrap -o run1
```

The `X` markers lie in the plane y = −2 Å. The sheet includes at least 20 Å of vacuum on each side along y and z before coordinate rounding. To [view the original bonds in OVITO](docs/usage.md#viewing-bonds-in-ovito), open `run1-unwrapped.xyz` and add `run1-unwrapped-bonds.dump` with the **Load trajectory** modifier.

Both XYZ exports include a [`motif` column](docs/usage.md#motif-labels-in-both-xyz-exports) for coloring atoms in OVITO. The codes are 0 for unassigned atoms, 1 for zigzag, 2 for armchair and 3 for protruding hexagons. Coordinates default to five decimal places. Use `--precision 8` or `-p 8` to write eight decimal places.

Input files form one timeline. The reader removes duplicate restart snapshots before numbering frames and reconstructs continuous timesteps. Use `-r START STOP STEP` to select retained frames. The stop is inclusive. See [frame selection and restarts](docs/usage.md#frames-and-restarts) for the exact rules.

`edge_rings.txt` contains [one row per closed period](docs/output-formats.md#interface-ring-lifetimes) for exposed hexagons and nonhexagonal interface defects. Rows are grouped by size and ordered by the start of each period. The tracker matches the set of atom IDs across frames. **Keep the same row order when the input has no IDs.**

By default two consecutive detections confirm closure and two consecutive misses confirm opening. Use `--min-ring-samples 1` for immediate confirmation. If the filtered state is closed at the first or last selected frame, the report excludes **every period of that ring ID**. A retained ring's lifespan runs from its first closure to its last opening, including time open in between.

The default C–C bond cutoff is **1.85 Å**. Review the [assumptions and limitations](docs/method.md#assumptions-and-limitations) before interpreting results from a new simulation.

## Library and verification

The [Rust library](src/lib.rs) exposes the streaming reader, analyzer, and sequence classifiers. Build the API documentation and run the tests with

```sh
cargo doc --locked --no-deps --open
cargo test --locked
```

The tests use synthetic structures and require no simulation downloads. The [Lean 4 proofs](proofs/) check the mathematical model separately. With the pinned Lean toolchain installed, run `lake build` from the repository root. See [what is verified](docs/method.md#verification) for the scope of each check.

## Citation and license

Please cite the software using [CITATION.cff](CITATION.cff) and record the commit and cutoff used in your analysis. Distributed under the [MIT license](LICENSE).
