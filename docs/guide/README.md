# Reading the nanotube rim

[Open the illustrated guide](SWCNT-edge-analysis.pdf). The 23-page guide follows the analyzer from a carbon bond graph to an oriented edge word, an atom-by-atom interpretation and a history of interface rings. Click an entry on the cover to jump to a section, or click the SWCNT heading to return.

| Pages | Topic |
|---|---|
| 2–3 | Periodic distances, carbon bonds, hexagons and boundary loops |
| 4–6 | Interface defects, the decision process and fused rings |
| 7–9 | Orientation in 3D, lattice turns and chiral indices |
| 10–11 | Unrolled paths, circumference, diameter and chiral angle |
| 12–16 | Atom labels, cyclic cuts and motifs |
| 17–18 | Independent outer atom counts and Klein attachments |
| 19–20 | Test coverage, Lean proofs and command-line options |
| 21–22 | LAMMPS input, duplicates, continuous time, the edge table and both tube sizes |
| 23 | Ring identity, consecutive samples and closed periods |

The numbered MD frames illustrate a research trajectory. Its coordinates are not distributed. Run the command-line examples from the repository root with the [synthetic test structures](../../tests/fixtures/). For the illustrative timeline on page 23, substitute your own trajectory for `growth.dump`.

Each analysis writes two files in the current directory by default. `edge_info.txt` contains the edge table and `edge_rings.txt` contains the ring periods.

In the edge table, `tube_size` counts the connected tube including attached carbons. `tube_size_clean` counts the backbone alone, including fused caps and rings. Page 22 shows how their difference relates to the three attachments in frame 586.

Use `-o PREFIX` or `--output PREFIX` to give all outputs a common prefix. For example, `-o sample` writes `sample-edge_info.txt` and `sample-edge_rings.txt`. Use `-o results/sample` to place both files in an existing `results/` directory.

The optional [aligned and unwrapped trajectories](../usage.md#aligned-trajectory) share the same selection and clock as the reports. Use `--align` for a 3D copy and `--unwrap` for the sheet, ideal rim markers and original C–C bonds. The [method notes](../method.md#optional-trajectory-alignment) explain the axis and spin fits and how to interpret the exported coordinates.

## Rebuild the PDF

The LaTeX source includes all required figures. Install pdfLaTeX, latexmk and the TeX Live packages for TikZ, New PX, Source Sans Pro and Inconsolata. From the repository root, run

```sh
cd docs/guide
latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir=build SWCNT-edge-analysis.tex
cp build/SWCNT-edge-analysis.pdf .
```

[Return to the project](../../README.md)
