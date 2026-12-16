# Trajectory report

[Project overview](../README.md) · [Command line](usage.md) · [Analysis method](method.md)

## Compact table

The CLI writes a table with a `#` header and one line per candidate rim. Split data lines on whitespace. Each unresolved frame gets one placeholder line. See the [complete report](../tests/fixtures/rims.txt) for the four [synthetic frames](../tests/fixtures/rims.xyz).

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

## Rust analysis results

For a rejection reason or individual atom rows, use [`analyze` or `Analyzer::analyze`](../src/rim/mod.rs) from Rust. Each entry in `Analysis::rims` represents one candidate. A `Rim::Valid` contains the edge, exposed runs and ordered atom rows. A `Rim::InterfaceDefect` contains the detected rings. A `Rim::FourOuter` contains the groups of four outer atoms. All atom rows are one-based within the original snapshot.

An empty list means no rim qualified. A structural error such as `nonmanifold_hexagons` prevents analysis of the whole frame. The compact table gives both cases a placeholder. The [library documentation](../src/lib.rs) shows how to iterate through frames.
