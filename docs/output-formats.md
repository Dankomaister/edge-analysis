# Trajectory reports

[Project overview](../README.md) · [Command line](usage.md) · [Analysis method](method.md)

Each run writes both reports. The default names are `edge_info.txt` and `edge_rings.txt`. With `-o sample` the names become `sample-edge_info.txt` and `sample-edge_rings.txt`.

## Compact table

The edge table contains a `#` header and one line per candidate rim. Split data lines on whitespace. Each unresolved frame gets one placeholder line. See the [complete report](../tests/fixtures/rims.txt) for the four [synthetic frames](../tests/fixtures/rims.xyz).

**Filter on `valid=1` before counting configurations.** Six of the eight rims in the fixture are valid. At timesteps 110 and 120, one end is rejected and the opposite end is accepted.

| Column | Meaning |
|---|---|
| `timestep` | Reconstructed step along the [continuous trajectory](usage.md#frames-and-restarts). |
| `configuration` | The oriented lattice word starts with `>` for an accepted rim and `*` for a provisional word. Both prefixes preserve leading zeroes. The value is `None` if no word is available. |
| `string` | One letter per outer motif, in the order of the word. `Z` is a zigzag site, `A` an armchair pair and `H` a protruding hexagon. Rejected rows have `None`. |
| `chirality` | Oriented indices `(n,m)` for an accepted rim, `(n,m)*` for a provisional word, or `None` if no word is available. |
| `tube_size` | All carbon atoms connected to the tube through C–C bonds, including attached monomers, dimers, chains and branches. |
| `tube_size_clean` | Carbon atoms in the [tube backbone](method.md#tube-size), including fused rings and excluding pendant attachments. This is the former `tube_size` value. |
| `length` | Number of assigned outer edge atoms, `N_A + N_Z + N_H`. Zero when `valid=0`. |
| `N_A`, `N_Z`, `N_H` | Numbers of individual outer **atoms** of each type, including those with attachments. |
| `N_kA`, `N_kZ`, `N_kH` | Subsets of the corresponding counts with at least one directly attached off-mesh carbon. Each decorated atom counts once. |
| `valid` | `1` for an accepted rim and `0` otherwise. |

The string `ZZZZZH` represents six motifs and eight outer atoms. The two rows below show opposite ends of the same tube at timestep 110 in the synthetic trajectory.

```text
# timestep        configuration               string chirality tube_size tube_size_clean length N_A N_Z N_H N_kA N_kZ N_kH valid
       110             *0000000                 None    (7,0)*        51              44      0   0   0   0    0    0    0     0
       110             >0000000              ZZZZZZZ     (7,0)        51              44      7   0   7   0    0    7    0     1
```

The pentagon at the first end invalidates its physical edge assignment. The stars identify the word and chirality obtained from the remaining hexagonal mesh. Zero in `length` and all six count columns means the assignment is unavailable.

Both tube sizes apply to the whole frame. Count attached carbons **once per frame** using `tube_size - tube_size_clean`, here `51 - 44 = 7`. This includes every atom of each attached chain. The `N_k` columns count decorated edge sites on one rim. If no backbone can be identified, both tube sizes are zero.

## Interface ring lifetimes

The ring table contains one row per closed period of each [uncensored ring](method.md#ring-tracking-and-sampling). Groups follow increasing size. Within each group, rows follow the start of each period, with ties ordered by ring ID. An empty result contains the header alone.

Values align to the right under each heading. If a value needs more space, the entire column widens. Split rows on whitespace when reading the file.

```text
# id size start_timestep end_timestep
   1    5              1            7
   1    5              9           11
```

Here the selected timesteps are 0 through 12 and the threshold is two. Pentagon 1 is present at 1–3, 5–6 and 9–10. The isolated miss at 4 leaves it closed. The misses at 7 and 8 confirm opening at 7. The misses at 11 and 12 confirm the final opening at 11.

Starting the selection at 1 would make this ID left-censored. Stopping at 11 would leave only one final miss and make it right-censored. Either change removes both rows.

| Column | Meaning |
|---|---|
| `id` | One-based ring number for a distinct set of atom IDs. Numbers are assigned on first detection, breaking ties by lexicographic order of sorted atom IDs. Filtering can leave gaps in the numbering. |
| `size` | Number of atoms in the ring. |
| `start_timestep` | First continuous timestep of the consecutive detections confirming closure. |
| `end_timestep` | First continuous timestep of the consecutive misses confirming opening. This endpoint is exclusive. |

Group rows by ID in start order. In this example the two closed durations are `7 - 1 = 6` and `11 - 9 = 2` simulation steps. The intervening open duration is `9 - 7 = 2` steps. The ring's **lifespan** includes that gap and equals `last end_timestep - first start_timestep`, here `11 - 1 = 10` steps.

For formation intervals, take the earliest start per ID, sort those times across IDs and subtract consecutive values. For destruction intervals, repeat with the latest end per ID. Simultaneous events give zero intervals. These intervals describe only retained IDs. A disappearance from the interface can also reflect burial in the wall or loss of a resolved rim.

## Rust analysis results

For a rejection reason or individual atom rows, use [`analyze` or `Analyzer::analyze`](../src/rim/mod.rs) from Rust. Each entry in `Analysis::rims` represents one candidate. A `Rim::Valid` contains the edge, exposed runs and ordered atom rows. A `Rim::InterfaceDefect` contains the detected rings. A `Rim::FourOuter` contains the groups of four outer atoms. All atom rows are one-based within the original snapshot.

An empty list means no rim qualified. A structural error such as `nonmanifold_hexagons` prevents analysis of the whole frame. The compact table gives both cases a placeholder. The [library documentation](../src/lib.rs) shows how to iterate through frames.

`Analyzer::analyze_with_rings` also returns the unique atom sets for the frame. Pass these in trajectory order to [`RingTracker::observe`](../src/rings.rs), using `InterfaceRings::default()` for an unresolved observation. `RingTracker::finish` returns one `RingLifetime` record per closed period of each retained ID. Each includes the sorted `atom_ids` and the frame number and continuous timestep for `start`, `last_seen`, `disappeared` and `selection_end`. The tracker always sets `disappeared` to `Some` for these records. The `samples` count includes actual detections within a closed period and excludes misses. Use `size()` for the atom count and `end()` for the reported endpoint.
