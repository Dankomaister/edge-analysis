# Synthetic regression data

`rims.xyz` contains four independent rolled honeycomb strips with two open ends each.
The timestamps let the tests distinguish otherwise similar records. Each frame
starts with one Fe atom so off-by-one errors in carbon row indices are visible.

| Frame | Tube | Construction |
|---|---|---|
| 0 | (7,0) | A new hexagon shares two sides with the rim. A carbon attaches to its middle outer atom. |
| 1 | (7,0) | A pentagon replaces that hexagon. The other end remains valid. |
| 2 | (5,5) | A new hexagon shares one armchair bond, leaving four consecutive outer atoms. |
| 3 | (6,5) | Both ends of the chiral tube are intact. |

The strips use a 1.42 Å C–C distance before rolling. All four fit inside a
50 Å periodic cube. These coordinates are synthetic and do not describe
a time evolution. The expected table captures the original analyzer's
results at a 1.85 Å cutoff. Inspect any change in ordering, orientation or
classification before updating the reference table.
