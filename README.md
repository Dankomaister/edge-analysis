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
```

The [synthetic test input](tests/fixtures/) contains four structures. The range `-r 0 0 1` selects just the first frame. Frame 0 is an open $(7,0)$ tube. Its two ends produce two rows at timestep 100.

```text
# timestep        configuration               string chirality tube_size length N_A N_Z N_H N_kA N_kZ N_kH valid
       100            >00000051               ZZZZZH     (7,0)        45      8   0   5   3    0    0    1     1
       100             >0000000              ZZZZZZZ     (7,0)        45      7   0   7   0    0    7    0     1
```

The first rim has five zigzag sites (`Z`) and one protruding hexagon (`H`). The hexagon contributes three outer atoms, giving a length of eight. One of those three atoms carries a carbon attachment, so `N_kH` is one.

**Filter on `valid=1` before counting edge configurations.** A rejected rim can still have a provisional word and chirality.

## Analyze trajectories

```sh
target/release/edge-analysis -i trajectory.xyz -o edges.txt
target/release/edge-analysis -i growth.dump -o edges.txt --rings rings.txt
target/release/edge-analysis -i part1.dump part2.dump -r 0 1000 10
```

Input files form one timeline. The reader removes duplicate restart snapshots before numbering frames and reconstructs continuous timesteps. Use `-r START STOP STEP` to select retained frames. The stop is inclusive. See [frame selection and restarts](docs/usage.md#frames-and-restarts) for the exact rules.

`--rings FILE` writes [one row per closed period](docs/output-formats.md#interface-ring-lifetimes) for exposed hexagons and nonhexagonal interface defects. Rows are grouped by size and ordered by the start of each period. The tracker matches the set of atom IDs across frames. **Keep the same row order when the input has no IDs.**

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
