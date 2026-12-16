# Synthetic regression data

`rims.xyz` contains four independent rolled honeycomb strips with two open ends each.
The timestamps let the tests distinguish otherwise similar records. The file
has no explicit atom IDs, so the analyzer uses one-based input positions
across all species. Each frame starts with Fe. The first carbon therefore
has atom ID 2 and sheet index 1 in the unwrapped export.

| Frame | Tube | Construction |
|---|---|---|
| 0 | (7,0) | A protruding hexagon shares two sides with the wall, leaving four exposed sides. A carbon attaches to its middle outer atom, making it a Klein site. |
| 1 | (7,0) | A pentagon replaces that hexagon. The other end remains valid. |
| 2 | (5,5) | A dangling hexagon shares one armchair bond, leaving four consecutive outer atoms. |
| 3 | (6,5) | Both ends of the chiral tube are intact. |

The strips use a 1.42 Å C–C distance before rolling. All four fit inside a
50 Å periodic cube. These coordinates are synthetic and do not describe
a time evolution.

At a 1.85 Å cutoff all carbons in each frame belong to the same connected
component, so `tube_size` equals the atom count minus one for Fe.
`tube_size_clean` excludes 8, 7, 0 and 2 attached carbons respectively.
The fused pentagon in frame 1 belongs to the backbone. The rejected rims
at report steps 110 and 120 retain both tube sizes and have zero length.
An asterisk precedes each provisional edge configuration and follows its
chiral indices in the `chirality` column.
Inspect any change in ordering, orientation or classification before updating
the reference table.
