# Trajectory reports

[Project overview](../README.md) · [Command line](usage.md) · [Analysis method](method.md)

Each run writes both reports. The default names are `edge_info.txt` and `edge_rings.txt`. With `-o sample` the names become `sample-edge_info.txt` and `sample-edge_rings.txt`.

## Edge report

The edge report (`edge_info.txt`) contains a `#` header and one line per candidate rim. Split data lines on whitespace. Each unresolved frame gets one placeholder line. See the [complete report](../tests/fixtures/rims.txt) for the four [synthetic frames](../tests/fixtures/rims.xyz).

**Filter on `valid=1` before counting edge configurations.** The analyzer accepts six of the eight rims in the test input. At report steps 110 and 120, one end is rejected and the opposite end is accepted.

| Column | Meaning |
|---|---|
| `timestep` | Report step on the [continuous simulation clock](usage.md#frames-and-restarts). |
| `configuration` | Edge configuration, one incoming lattice vector label per [run of exposed sides](method.md#from-turns-to-chiral-indices). The leading `>` marks an accepted rim and `*` marks a provisional configuration. Keep all leading zeros. `None` means no configuration is available. |
| `string` | One letter per outer motif in rim order from the canonical cut. `Z` is a zigzag site, `A` an armchair pair and `H` a protruding hexagon. `None` for a rejected rim or unresolved frame. |
| `chirality` | Chiral indices `(n,m)` for an accepted rim, `(n,m)*` for a provisional configuration, or `None` when no configuration is available. |
| `tube_size` | Total nanotube size. Count all connected nanotube carbons, including every carbon in attached chains and branches. |
| `tube_size_clean` | Clean nanotube size. Count only the [backbone carbons](method.md#nanotube-size), including fused rings. This is the former `tube_size` value. |
| `length` | Edge length. Count the outer edge atoms of an accepted rim, `N_A + N_Z + N_H`. The report gives zero when `valid=0`. |
| `N_A`, `N_Z`, `N_H` | Numbers of individual **outer atoms** in armchair pairs, zigzag sites and protruding hexagons, respectively. Include atoms with attachments. |
| `N_kA`, `N_kZ`, `N_kH` | Numbers of **Klein sites** in the corresponding outer atom counts. Each outer atom with at least one carbon bond outside the hexagon mesh counts once. |
| `valid` | `1` for an accepted rim and `0` otherwise. |

In [frame 586 of the illustrated guide](guide/SWCNT-edge-analysis.pdf), the edge configuration `>00100101010021101` has 17 lattice vector labels. The outer motif string `ZAZAAAZHZA` has ten letters. Four zigzag sites, five armchair pairs and one protruding hexagon give $4+2(5)+3(1)=17$ outer atoms. The complete rim includes 17 inner atoms as well.

The following example shows opposite ends of the same nanotube at report step 110 in the synthetic trajectory.

```text
# timestep        configuration               string chirality tube_size tube_size_clean length N_A N_Z N_H N_kA N_kZ N_kH valid
       110             *0000000                 None    (7,0)*        51              44      0   0   0   0    0    0    0     0
       110             >0000000              ZZZZZZZ     (7,0)        51              44      7   0   7   0    0    7    0     1
```

The analyzer rejects the first rim because of a pentagon at the interface. The asterisks mark the provisional edge configuration and chiral indices from the remaining hexagons. The rejected rim still has outer atoms, but the analyzer reports zero in `length` and all six count columns.

Both nanotube sizes apply to the whole frame. Count attached carbons **once per frame** using `tube_size - tube_size_clean`, here `51 - 44 = 7`. This includes every atom of each attached chain. The `N_k` columns count Klein sites on one rim. If no backbone can be identified, both nanotube sizes are zero.

## Interface ring lifetimes

The ring report (`edge_rings.txt`) lists each closed period of each [uncensored interface ring](method.md#ring-tracking-and-sampling). It groups periods by increasing ring size, then sorts them by start step and ring ID. An empty report contains only the header.

Values align to the right under each heading. If a value needs more space, the entire column widens. Split lines on whitespace when reading the file.

```text
# id size start_timestep end_timestep
   1    5              1            7
   1    5              9           11
```

Here the selected frames span report steps 0 through 12 with a stride of one and a confirmation threshold of two observations. Pentagon 1 is present at 1–3, 5–6 and 9–10. The isolated miss at 4 leaves it closed. The misses at 7 and 8 confirm opening at 7. The misses at 11 and 12 confirm the final opening at 11.

Starting the selection at 1 would make this ID left-censored. Stopping at 11 would leave only one final miss and make it right-censored. Either change removes both periods.

| Column | Meaning |
|---|---|
| `id` | One-based ring ID for a distinct set of atom IDs. The tracker assigns ring IDs on first detection, breaking ties by lexicographic order of sorted atom IDs. Filtering can leave gaps in the numbering. |
| `size` | Number of atoms in the ring. |
| `start_timestep` | Report step of the first detection in the streak that confirms closure. |
| `end_timestep` | Report step of the first miss in the streak that confirms opening. This endpoint is exclusive. |

Group periods by ring ID in start order. In this example the two closed durations are `7 - 1 = 6` and `11 - 9 = 2` simulation steps. The intervening open duration is `9 - 7 = 2` steps. The ring's **lifespan** includes that gap and equals `last end_timestep - first start_timestep`, here `11 - 1 = 10` steps.

For formation intervals, take the earliest start per ID, sort those times across IDs and subtract consecutive values. For destruction intervals, repeat with the latest end per ID. Simultaneous events give zero intervals. These intervals describe only retained IDs. A disappearance from the interface can also reflect burial in the wall or loss of a resolved rim.

## Rust analysis results

Use [`analyze` or `Analyzer::analyze`](../src/rim/mod.rs) to inspect individual atoms and rejection reasons. Each entry in `Analysis::rims` represents one candidate rim.

| Rust variant | Meaning in the guide | Atom data |
|---|---|---|
| `Rim::Valid` | Accepted rim | Edge configuration, run lengths and rim atoms in boundary order |
| `Rim::InterfaceDefect` | Nonhexagonal interface ring | Atoms around each detected defect ring |
| `Rim::FourOuter` | Dangling hexagon | Groups of four consecutive outer atoms |

These variants store one-based **input positions**, counting all species. To obtain the **atom ID**, call `frame.atom_id(position)`. For an accepted rim, [`Analysis::rim_atoms`](../src/rim/sites.rs) gives each position in `atom_row`, its motif and partners in `site`, its Klein classification in `klein` and the input positions of directly attached carbons in `attached_rows`.

`site.motif` is a zero-based index into the list returned by `Edge::motifs`. Each entry in `site.partners` is either `None` or a zero-based position in the rim’s `atoms` list.

An empty list means no rim qualified. A structural error such as `nonmanifold_hexagons` prevents analysis of the whole frame. The edge report gives both cases a placeholder. The [library documentation](../src/lib.rs) shows how to iterate through frames.

`Analyzer::analyze_with_rings` also returns the unique atom sets for the frame. Pass these in trajectory order to [`RingTracker::observe`](../src/rings.rs), using `InterfaceRings::default()` for an unresolved observation. `RingTracker::finish` returns one `RingLifetime` record per closed period of each retained ID. Each includes the sorted `atom_ids` and the frame index and report step for `start`, `last_seen`, `disappeared` and `selection_end`. The tracker always sets `disappeared` to `Some` for these records. The `samples` count includes actual detections within a closed period and excludes misses. Use `size()` for the atom count and `end()` for the reported endpoint.
