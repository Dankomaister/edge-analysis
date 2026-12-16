# SWCNT edge analysis

`edge-analysis` traces the rims of single-walled carbon nanotubes in **XYZ and LAMMPS molecular dynamics trajectories**. It follows exposed carbon bonds around each open end, determines the edge configuration and chiral indices $(n,m)$, and identifies zigzag sites, armchair pairs, protruding hexagons, Klein sites and interface defects.

<p align="center">
  <img src="docs/guide/figures/molecule.svg" width="640" alt="Carbon nanotube joined to an iron particle. The detected carbon rim is highlighted in orange.">
</p>

The orange bonds mark the **rim** where the nanotube meets the iron catalyst. The analyzer follows the local carbon network, so you can use it without specifying a tube axis or a target chirality.

[Illustrated guide (PDF)](docs/guide/SWCNT-edge-analysis.pdf) · [Command line](docs/usage.md) · [Output fields](docs/output-formats.md) · [Method and terminology](docs/method.md) · [Lattice conventions](docs/edge-vectors.md)

## Build and run

Use a current stable Rust toolchain with Cargo. From a terminal, run

```sh
git clone https://github.com/Dankomaister/edge-analysis.git
cd edge-analysis
cargo build --release --locked
target/release/edge-analysis -i tests/fixtures/rims.xyz -r 0 0 1
cat edge_info.txt
```

By default, each run writes two reports in the working directory. The **edge report** (`edge_info.txt`) describes each candidate rim. The **ring report** (`edge_rings.txt`) lists the closed periods of uncensored interface rings.

The [synthetic test input](tests/fixtures/) contains four structures. The range `-r 0 0 1` selects just the first frame, an open $(7,0)$ nanotube. Its two ends give two rims at report step 100. With only one frame, the ring report contains just its header.

```text
# timestep        configuration               string chirality tube_size tube_size_clean length N_A N_Z N_H N_kA N_kZ N_kH valid
       100            >00000051               ZZZZZH     (7,0)        53              45      8   0   5   3    0    0    1     1
       100             >0000000              ZZZZZZZ     (7,0)        53              45      7   0   7   0    0    7    0     1
```

For the first rim, three fields describe the same circuit.

- **Edge configuration** (`configuration`). The eight lattice vector labels in `>00000051` trace the path between hexagon centers. The leading `>` marks an accepted rim.
- **Outer motif string** (`string`). The six letters in `ZZZZZH` represent five zigzag sites and one protruding hexagon.
- **Edge length** (`length`). Each zigzag site contributes one outer atom and the protruding hexagon contributes three, giving eight outer atoms. One of those three atoms carries a carbon attachment, so it is a Klein site and `N_kH` is one.

Both [nanotube sizes](docs/method.md#nanotube-size) apply to the entire frame. The total nanotube size (`tube_size`) counts 53 connected carbon atoms and the clean nanotube size (`tube_size_clean`) counts 45 backbone atoms. Their difference gives **8 attached carbon atoms** across the tube, including every atom in an attached chain.

**Filter on `valid=1` before counting edge configurations.** On a rejected rim, `*0000000` and `(7,0)*` indicate a provisional edge configuration and chiral indices derived from the remaining hexagons. The analyzer reports zero for the edge length and all six atom counts on a rejected rim. The physical rim can still have outer atoms.

## Analyze trajectories

```sh
target/release/edge-analysis -i trajectory.xyz
target/release/edge-analysis -i growth.dump -o run1 --min-ring-samples 3
target/release/edge-analysis -i part1.dump part2.dump -r 0 1000 10
```

Use `-o PREFIX` or `--output PREFIX` to name both reports. The second command writes `run1-edge_info.txt` and `run1-edge_rings.txt`. To place both in an existing `results/` directory, use `-o results/run1`.

Add [`--align`](docs/usage.md#aligned-trajectory) to center the nanotube on the z-axis and match its spin to the first usable wall. For example, `target/release/edge-analysis -i growth.dump --align -o run1` also writes `run1-aligned.xyz`. Both reports use the original coordinates and periodic cell.

Use [`--unwrap`](docs/usage.md#unwrapped-trajectory) to unroll the nanotube into a sheet. Each frame in `unwrapped.xyz` starts with exactly `tube_size` carbon atoms and their original C–C neighbors, including attached chains. The [ideal rim markers](docs/usage.md#ideal-rim-markers) (`X`) follow the carbons. They show the ideal positions of the inner and outer atoms of each accepted rim that winds once around the selected tube. Alignment runs internally. If the axis fit fails, that frame keeps its 3D coordinates and has no markers. Add `--align` to also keep the full 3D trajectory.

```sh
target/release/edge-analysis -i growth.dump --align --unwrap -o run1
```

The `X` markers lie in the plane $y'=-2$ Å. The sheet includes at least 20 Å of vacuum on each side along $y'$ and $z'$ before coordinate rounding. To [view the original bonds in OVITO](docs/usage.md#viewing-bonds-in-ovito), open `run1-unwrapped.xyz` and add `run1-unwrapped-bonds.dump` with the **Load trajectory** modifier.

Both XYZ exports include a [`motif` column](docs/usage.md#motif-labels-in-both-xyz-exports) for coloring atoms in OVITO. The codes are 1 for zigzag sites, 2 for both atoms of each armchair pair, 3 for all three outer atoms of each protruding hexagon and 0 for other sites. Coordinates default to five decimal places. Use `--precision 8` or `-p 8` to write eight decimal places.

Input files form one timeline. The reader removes restart copies before numbering frames from zero and maintains a continuous clock. Use `-r START STOP STEP` to select retained frames. The stop is inclusive. See [frame selection and restarts](docs/usage.md#frames-and-restarts) for the exact rules.

`edge_rings.txt` lists [closed periods](docs/output-formats.md#interface-ring-lifetimes) for exposed hexagons and nonhexagonal interface rings. The report groups periods by ring size and orders them by start time. The analyzer tracks each ring by its set of atom IDs. **Keep atom order fixed across frames when the input has no explicit IDs.**

By default two consecutive detections confirm closure and two consecutive misses confirm opening. Use `--min-ring-samples 1` for immediate confirmation. If the filtered state is closed at the first or last selected frame, the report excludes **every period of that ring ID**. A retained ring's lifespan runs from its first closure to its last opening, including time open in between.

The default C–C bond cutoff is **1.85 Å**. Review the [assumptions and limitations](docs/method.md#assumptions-and-limitations) before interpreting results from a new simulation.

## Library and verification

The [Rust library](src/lib.rs) exposes the streaming reader, analyzer and classifiers for rim atoms and motifs. Build the API documentation and run the tests with

```sh
cargo doc --locked --no-deps --open
cargo test --locked
```

The tests use synthetic structures and the edge configuration from frame 586 of the guide. They require no simulation downloads. The [Lean 4 proofs](proofs/) check the mathematical model separately. With the pinned Lean toolchain installed, run `lake build` from the repository root. See [what is verified](docs/method.md#verification) for the scope of each check.

## Citation and license

Please cite the software using [CITATION.cff](CITATION.cff) and record the commit and cutoff used in your analysis. Distributed under the [MIT license](LICENSE).
