# Output formats

[Project overview](../README.md) · [Command line](usage.md) · [Analysis method](method.md)

The CLI writes a [compact table](#compact-table) for trajectory inputs, an [XYZ file](#four-outer-xyz-export) with `--four-outer-xyz` or a [position table](#sequence-output) with `--sequence`.

## Compact table

The default report has a `#` header and one line per candidate rim. Split data lines on whitespace. Each unresolved frame gets one placeholder line. See the [complete report](../tests/fixtures/rims.txt) for the four [synthetic frames](../tests/fixtures/rims.xyz).

**Filter on `valid=1` before counting configurations.** Six of the eight rims in the fixture are valid. At timesteps 110 and 120, one end is rejected and the opposite end is accepted.

| Column | Meaning |
|---|---|
| `timestep` | Reconstructed step along the [continuous trajectory](usage.md#frames-and-restarts). |
| `configuration` | `>` followed by the oriented word, or `None`. The prefix protects leading zeroes. |
| `string` | One letter per outer motif, in the order of the word. `Z` is a zigzag site, `A` an armchair pair and `H` a protruding hexagon. Rejected rows have `None`. |
| `chirality` | Oriented `(n,m)` of the displayed word, or `None`. |
| `tube_size` | Carbon count in the largest vertex-biconnected block containing a hexagon, shared by all rims in the frame. Zero if unavailable. |
| `length` | Number of lattice steps in the displayed word. Zero if there is no word. |
| `N_A`, `N_Z`, `N_H` | Numbers of individual outer **atoms** of each type, including those with attachments. |
| `N_kA`, `N_kZ`, `N_kH` | Subsets of the corresponding counts with at least one directly attached off-mesh carbon. Each decorated atom counts once. |
| `valid` | `1` for an accepted rim and `0` otherwise. |

For a valid rim, `length = N_A + N_Z + N_H`. The string `ZZZZZH` represents six motifs and eight outer atoms. A rejected rim can retain a provisional mesh word, chirality and length. Its six atom counts are all zero.

## Four-outer XYZ export

`--four-outer-xyz` writes each selected frame containing at least one rim with four consecutive outer atoms once. The result is empty if no such rim exists. Each snapshot preserves all species in source order and gives Cartesian coordinates in Å. Auxiliary columns are omitted.

The XYZ comment records the following fields in addition to the properties and periodic cell metadata.

| Field | Meaning |
|---|---|
| `source` | Input file path as supplied to the program. |
| `frame` | Zero-based retained frame across all input files, after removal of restart copies and before range selection. |
| `local_frame` | Zero-based physical snapshot within its source file, counting dropped copies. |
| `continuous_timestep` | Reconstructed step used in the compact table. |
| `timestep` | Raw input step, omitted when unavailable. |
| `outer_rows` | Four one-based atom rows per group, in rim order. A vertical bar separates groups. The numbering includes every species and ignores LAMMPS IDs. |

## Sequence output

`--sequence WORD` writes one comma-separated row per boundary position, starting at the supplied cut. There are two positions per lattice step on average. For example, `--sequence 10` produces

```text
position,step,direction,next_direction,mesh_degree,atom_type,partner_positions,motif
0,0,1,0,3,,1,1
1,1,0,1,3,,0,1
2,1,0,1,2,A,3,2
3,1,0,1,2,A,2,2
```

| Fields | Meaning |
|---|---|
| `position` | Zero-based index around the boundary. |
| `step`, `direction`, `next_direction` | Zero-based index of the incoming step, its direction label and the following cyclic label. |
| `mesh_degree`, `atom_type` | Degree 2 means outer, degree 3 means inner. Outer atoms are `Z`, `A` or `H`. A group of four outer atoms gets `other`. Inner atoms have an empty label. |
| `partner_positions` | Adjacent positions of the same mesh degree in the motif, in previous-then-next order. A space separates two partners. |
| `motif` | One-based group number. Each maximal cyclic block of equal degree has one number, even across the cut. |

A word describes the boundary without source atom rows or attachment information. See [the decoding rule](method.md#from-steps-to-atoms).

## Rust analysis results

For a rejection reason or individual atom rows, use [`analyze` or `Analyzer::analyze`](../src/rim/mod.rs) from Rust. Each entry in `Analysis::rims` represents one candidate. A `Rim::Valid` contains the edge, exposed runs and ordered atom rows. A `Rim::InterfaceDefect` contains the detected rings. A `Rim::FourOuter` contains the groups of four outer atoms. All atom rows are one-based within the original snapshot.

An empty list means no rim qualified. A structural error such as `nonmanifold_hexagons` prevents analysis of the whole frame. The compact table gives both cases a placeholder. The [library documentation](../src/lib.rs) shows how to iterate through frames.
