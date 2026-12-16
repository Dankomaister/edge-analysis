# Reading the nanotube rim

[Open the illustrated guide (30 pages)](SWCNT-edge-analysis.pdf)

How can the edge of a single-walled carbon nanotube change while its chiral indices stay the same? The guide follows an **(8,8) nanotube** at an iron catalyst through 10,001 snapshots of a molecular dynamics simulation. Start with atom 199 in frame 586. Its three carbon bonds show why one atom can belong to an armchair pair and carry an attachment at the same time.

Click a topic on the cover to jump to a page. The top-left heading returns to the cover. The seven bars in the footer jump between chapters. File and proof links point to [the analyzed version, 0.7.2](https://github.com/Dankomaister/edge-analysis/tree/363103cff7566abc652f2296282ebbd16cb55ac8).

| Pages | What to look for |
|---|---|
| 1–4 | The catalyst junction with and without metal, why 34 rim atoms give an edge length of 17, and how attachments affect nanotube size |
| 5–8 | From carbon bonds to six boundary loops and one candidate rim |
| 9–13 | A pentagon opening, two rings sharing a bond, the five closed periods of pentagon 637 and the test for a dangling hexagon |
| 14–19 | Graphene lattice vectors, orientation, turns and the edge configuration that gives chiral indices (8,8) |
| 20–24 | Inner and outer atoms, motifs that cross the starting point, the complete 34-atom circuit and Klein sites |
| 25–27 | Alignment, unwrapping, ideal rim markers and original C–C bonds in OVITO |
| 28 | The clock reset at frame 5516 and the continuous simulation steps used for ring histories |
| 29–30 | Results for the full trajectory, scope of the proofs, commands and all 14 edge report fields |

## About the examples

The PDF contains the diagrams and measurements needed to follow the examples. The original research trajectory is outside the repository. Frame indices start at zero. This trajectory has no explicit atom IDs, so the analyzer numbers atoms from one in input order, including the metal atoms. Tracking a ring across frames assumes that order stays fixed.

On page 12 the first four examples come from frame 586. The fifth is a schematic of a dangling hexagon. None of the 10,001 frames showed five consecutive exposed sides on one hexagon at the default 1.85 Å cutoff.

## Analyze a trajectory

From the repository root, replace `trajectory.xyz` with the path to your simulation and adjust the frame range to suit it. The analyzer also accepts LAMMPS text dumps. The results below describe the original (8,8) simulation.

```sh
cargo build --release --locked
target/release/edge-analysis -i trajectory.xyz
target/release/edge-analysis -i trajectory.xyz -r 586 586 1 --align --unwrap -o rim
```

- **The full run** writes `edge_info.txt` and `edge_rings.txt`. It sets the continuous clock and ring numbering used in the guide. The analyzer accepted 9,391 rims with 531 distinct edge configurations and rejected 610 rims with interface defects. The ring report contains 797 closed periods across 436 retained ring IDs. Changing the selection can change both IDs and which periods survive filtering.
- **Frame 586 alone** sets its own alignment and radius. The option `-o rim` adds `rim-` to every filename so the full reports remain intact. The 246 tube carbons and 34 ideal markers give 280 sites in `rim-unwrapped.xyz`. Load `rim-unwrapped-bonds.dump` alongside it to recover the 359 original bonds. The default ring filter needs two consecutive samples to confirm a change, so the single-frame ring report contains only the header.

See the [method](../method.md), [lattice conventions](../edge-vectors.md), [command line](../usage.md) and [report fields](../output-formats.md) for additional details.

## Rebuild the PDF

The LaTeX source includes all required figures. Rebuilding needs no trajectory or analyzer installation. Install pdfLaTeX, latexmk and the TeX Live packages for TikZ, New PX, Source Sans Pro and Inconsolata. From the repository root, run

```sh
cd docs/guide
latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir=build SWCNT-edge-analysis.tex
cp build/SWCNT-edge-analysis.pdf .
```

### Regenerate the frame 586 projections

This optional step requires the original research trajectory, its single-frame `rim` export above, Python 3 and `rsvg-convert` from librsvg. From the repository root, substitute the original trajectory path in

```sh
python3 docs/guide/figures/project.py trajectory.xyz rim
```

The script draws eight vector PDFs for pages 1–3, 17 and 25–27 from the original, aligned and unwrapped coordinates. It uses the exported neighbor lists and the ordered rim atoms from `Analysis::rim_atoms(0)`. The other diagrams use the included TikZ sources and the two-view projection of frame 2307. Rebuild the guide after changing a figure.

[Return to the project](../../README.md)
