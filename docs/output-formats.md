# Output formats

[Project overview](../README.md) · [Command line](usage.md) · [Analysis method](method.md)

The [synthetic trajectory](../tests/fixtures/rims.xyz) has four frames and eight candidate rims. Compare its [compact table](../tests/fixtures/rims.txt) with its [detailed CSV](../tests/fixtures/rims.csv) to see how the two rejected rims are represented.

**For configuration statistics, select `valid=1` in the compact table or `status=ok` in the detailed CSV.** The `--summary` report already applies this filter.

## Indices and times

| Field | Convention |
|---|---|
| `frame` | Zero-based retained frame across all input files, after removal of restart copies and before range selection. |
| `local_frame` | Zero-based physical snapshot within its source file, counting dropped copies. Present in the XYZ export. |
| `timestep` | Continuous in the compact table. Original input value in CSV and exported XYZ, absent or blank when unavailable. See [frames and restarts](usage.md#frames-and-restarts). |
| `rim` | One-based candidate number within this frame. Detection order can change across frames. |
| `ring`, `motif` | One-based number within the rim. |
| `position`, `step` | Zero-based boundary position and incoming lattice step, respectively. |
| `atom_row` and row lists | One-based index into the snapshot's atom rows, including all species. LAMMPS IDs are ignored. |

Join trajectory tables on `frame` and `rim`. Repeated raw timestamps can occur. Atom rows are local to the frame, so check the source ordering before tracking an atom over time. **Import `sequence` as text** to retain leading zeroes and long words. Within a CSV field, spaces separate list items and `|` separates rings.

## Compact table

The default report has a `#` header and one line per candidate rim. Split data lines on whitespace. Each unresolved frame gets one placeholder line.

| Column | Meaning |
|---|---|
| `timestep` | Reconstructed step along the continuous trajectory. |
| `configuration` | `>` followed by the oriented word, or `None`. The prefix protects leading zeroes. |
| `string` | One letter per outer motif, in the order of the word. `Z` is a zigzag site, `A` an armchair pair and `H` a protruding hexagon. Rejected rows have `None`. |
| `chirality` | Oriented `(n,m)` of the displayed word, or `None`. |
| `tube_size` | Carbon count in the largest vertex-biconnected block containing a hexagon, shared by all rims in the frame. Zero if unavailable. |
| `length` | Number of lattice steps in the displayed word. Zero if there is no word. |
| `N_A`, `N_Z`, `N_H` | Numbers of individual outer **atoms** of each type, including those with attachments. |
| `N_kA`, `N_kZ`, `N_kH` | Subsets of the corresponding counts with at least one directly attached off-mesh carbon. Each decorated atom counts once. |
| `valid` | `1` for an accepted rim and `0` otherwise. |

For a valid rim, `length = N_A + N_Z + N_H`. The string `ZZZZZH` represents six motifs and eight outer atoms. A rejected rim can retain a provisional mesh word, chirality and length. Its six atom counts are all zero.

## Detailed CSV

`--csv` gives one record per candidate rim or one per unresolved frame. Fields without a defined value are empty.

| Fields | Meaning |
|---|---|
| `frame`, `timestep`, `status`, `hexagons`, `rim` | Frame, raw step, outcome, frame-wide number of chordless carbon six-cycles when available and candidate number. |
| `sequence`, `L` | Least cyclic shift of the oriented digit word and its full length. Repeated patterns retain every step. |
| `n0` through `n5` | Multiplicities of the six lattice directions. Their sum is `L`. |
| `n`, `m` | [Oriented chiral indices](edge-vectors.md). A reflection can exchange them. |
| `circumference_A`, `diameter_A`, `angle_deg` | Ideal circumference and diameter in Å and clockwise chiral angle in degrees. Linear dimensions use `--bond-length`. |
| `exposed_sides` | Number of consecutive exposed bonds owned by each visited hexagon in word order. |
| `boundary_atoms` | One-based atom rows in the same traversal, starting at an owner change. The last atom bonds to the first. |
| `defect_sizes`, `defect_atoms` | Sizes and ordered atom lists of the interface rings. |

Only `ok` rows have sequence through boundary fields. For those rows, the `L` run lengths in `exposed_sides` sum to `2L`, the number of entries in `boundary_atoms`. Split that list using the run lengths to recover the atoms associated with each step.

### Status values

| Status | Interpretation |
|---|---|
| `ok` | Accepted rim with a nonzero lattice translation. |
| `interface_defect` | A tested bond closes a shortest ring of size other than six at this interface. See `--defects`. |
| `four_outer` | A hexagon exposes five consecutive sides, giving four consecutive outer atoms. See `--four-outer-xyz`. |
| `no_rim` | No candidate rim survived the loop and encoding tests. |
| `invalid_cutoff_or_cell` | The cutoff is invalid or a periodic length is at most twice the cutoff. |
| `overcoordinated_carbon` | More than four C–C neighbors were inferred for at least one carbon. |
| `periodic_network` | A bonded component winds through the periodic cell and cannot be consistently unwrapped. |
| `nonmanifold_hexagons` | The inferred mesh has incompatible face incidences, degrees or boundary branches. |
| `ambiguous_orientation` | The signed orientation score is nonfinite or too close to cancellation. |

`interface_defect` and `four_outer` apply to one rim. Another rim in the same frame can still be valid. The remaining non-`ok` outcomes leave `rim` blank. Analysis continues with the next selected frame.

## Frequencies and defect rings

`--summary` writes `sequence,L,n,m,occurrences,first_frame,first_rim`. Each valid rim contributes one observation, including both ends if both qualify. Frequencies have no time weighting. Rows sort by decreasing occurrence count and then lexicographically by word.

`--defects` writes `frame,timestep,rim,ring,size,atom_rows` for each distinct detected interface ring. A cycle starts at its smallest atom row and visits the smaller of its two neighboring rows next. The closing atom is implicit. Rings sort by size and then by their row lists.

## Atoms, Klein sites and motifs

`--atoms` emits every boundary position of each valid rim. `--klein` uses the same columns and keeps only decorated outer atoms.

| Fields | Meaning |
|---|---|
| `frame`, `timestep`, `rim`, `position`, `atom_row` | Map the perimeter position back to the source snapshot. |
| `step`, `direction`, `next_direction` | Incoming word index, its label and the following cyclic label. |
| `mesh_degree`, `atom_type` | Degree 2 means outer, degree 3 means inner. Outer atoms are `Z`, `A` or `H`. Inner atoms have an empty label. |
| `partner_rows` | Adjacent atoms of the same mesh degree in the motif, in previous-then-next order. |
| `motif` | Group number shared with `--motifs`. |
| `klein_type`, `attached_rows` | `klein_zigzag`, `klein_armchair` or `klein_protruding_hexagon` and the directly attached carbon rows. Both fields are empty for undecorated and inner atoms. |

For instance, frame 0, rim 1 in the fixture has an `H` at row 52. Its motif partners are rows 51 and 53. Its attachment is row 54. This contributes one to `N_kH` and the three motif members together contribute three to `N_H`.

`--motifs` writes `frame,timestep,rim,motif,motif_type,mesh_degree,atom_count,positions,atom_rows`. Each maximal cyclic block of equal degree appears once. A block can span the last and first positions.

| Atoms in block | Outer, degree 2 | Inner, degree 3 |
|---|---|---|
| 1 | `zigzag_site` | `anti_zigzag_site` |
| 2 | `armchair_pair` | `anti_armchair_pair` |
| 3 | `protruding_hexagon` | `recessed_hexagon` |
| 4 or more | `twofold_run` (direct word input only) | `threefold_run` |

With `--sequence`, the atom and motif tables omit trajectory and atom-row identifiers. `partner_positions` replaces `partner_rows` and attachment fields are absent. A four-atom outer run gets the diagnostic label `other`.

## Outer count check

`--check-outer` compares `outer_edge_atoms` measured directly on the mesh with the word-derived total

```text
motif_sum = zigzag_sites + 2 × armchair_pairs + 3 × protruding_hexagons + other_outer_atoms
difference = outer_edge_atoms − motif_sum
```

`other_outer_atoms` is zero on accepted rims. The `check` column is `pass` or `mismatch`. A mismatch makes the command fail. Invalid rows have empty measurements and `not_applicable`. Use standard output to inspect mismatches even if the command fails.

## Four-outer XYZ export

`--four-outer-xyz` writes each selected frame containing at least one `four_outer` rim once. The result is empty if no such rim exists. Each snapshot preserves all species in source order and gives Cartesian coordinates in Å. Auxiliary columns are omitted.

The comment includes `source`, `frame`, `local_frame`, `continuous_timestep`, raw `timestep` when present, periodic cell metadata when needed, and `outer_rows`. The latter lists four one-based rows per group in rim order, with groups separated by `|`. The source path is included in the exported file.
