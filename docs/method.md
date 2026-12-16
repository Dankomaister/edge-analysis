# How the analyzer finds a nanotube rim

[Project overview](../README.md) · [Illustrated guide](guide/SWCNT-edge-analysis.pdf) · [Lattice conventions](edge-vectors.md) · [Output fields](output-formats.md)

The analyzer traces the last complete hexagons around each open end of a single-walled carbon nanotube. The physical boundary is a loop of exposed carbon bonds. The lattice word follows the centers of the hexagons that own those bonds. Keeping the two paths aligned lets the program map each lattice step back to atom rows in the trajectory.

## Building the carbon mesh

1. **Infer bonds.** For every pair of carbon atoms, use the minimum-image displacement along periodic axes. Connect them if their separation is strictly below the cutoff, 1.85 Å by default. Each periodic length must exceed twice the cutoff. Unwrap each connected component along its bonds. A component that winds around the cell has no consistent finite embedding.
2. **Find faces.** Enumerate chordless six-cycles. A chord is an additional bond between nonconsecutive atoms in the cycle. Each such six-cycle defines a hexagon in the mesh.
3. **Trace exposed sides.** A bond owned by two hexagons lies inside the mesh. A bond owned by one hexagon belongs to the boundary. Bonds with no owner remain available for the interface and attachment tests. Exposed bonds must form disjoint simple loops.
4. **Select candidates.** For each loop, count exposed bonds $B$ and changes of owner $L$, including the transition back to the start. Keep loops with $B=2L$. This is the zero net turn condition derived below.

The [bond search](../src/rim/bonds.rs) is quadratic in the number of carbon atoms. Each worker keeps one previous [topology](../src/rim/mesh.rs). Matching ordered adjacency lists allow reuse of the mesh. When connectivity changes, the cycle search can still reuse unaffected neighborhoods. Bonds, unwrapped positions and orientation scores are evaluated for each analyzed frame.

### Tube size

The [tube size calculation](../src/rim/tube.rs) uses the same C–C bonds and periodic boundaries as the rim analysis. It computes two counts for the same tube in one iterative Tarjan traversal.

- **`tube_size_clean`** counts the carbon atoms in the largest vertex-biconnected block containing a detected hexagon. This backbone stays connected if any one of its atoms is removed. Fused cap and interface rings belong to the backbone. A branch joined through a single atom or bond stays outside it.
- **`tube_size`** counts every carbon reachable from any backbone atom by following C–C bonds, including the backbone itself. Each atom counts once. Disconnected carbon clusters and non-carbon atoms are excluded.

If several components have equally large qualifying backbones, the one with more connected carbons supplies both counts. With no detected hexagon both counts are zero. Every rim in the frame receives the same values, even when the rim is invalid.

`tube_size - tube_size_clean` counts the attached carbons. A chain of four attached through one edge atom adds four to the difference and decorates one edge site. A pendant ring joined through a single bond also counts as an attachment. This rule uses connectivity, so it includes branches attached elsewhere on the tube as well as at open ends. If a chain closes a ring by bonding to a second backbone atom, it can become part of the clean backbone without changing the total.

## Interface defects

Build a graph from the current boundary and all C–C bonds owned by no hexagon. For each of those extra bonds incident on the boundary, temporarily exclude the bond and search for a shortest return path between its endpoints.

- A missing path means the bond closes no ring. A dangling chain can still qualify as an attachment.
- A path of $d$ bonds closes a ring of size $d+1$. Any such shortest ring with size other than six gives `Rim::InterfaceDefect` on this rim. The other end is tested separately.

The [search](../src/rim/defects.rs) excludes routes through the interior mesh and imposes no ring-size limit. Each extra bond is tested once per rim. If both endpoints lie on the rim, the search starts at the endpoint with the larger atom ID (or larger row number without IDs). Otherwise it starts at the off-rim endpoint. With explicit IDs, the search visits neighbors in ascending ID order so row permutations give the same tie break. It keeps one shortest cycle per tested bond and removes duplicate cycles.

A defective interface takes precedence over a four-outer assignment. The remaining mesh may still supply a provisional word in the compact table.

## Ring tracking and sampling

The [tracker](../src/rings.rs) takes the union of two collections across all reported rims in a selected frame.

- Each hexagon owning at least one exposed side of a reported rim contributes its six atoms, including on rejected rims. A hexagon buried in the wall no longer counts as an interface ring.
- Each nonhexagonal ring found by the interface search contributes all its atoms.

Sort the IDs of a cycle to obtain its key. A cycle has distinct atoms and the input IDs are unique, so two keys agree exactly when the atom sets agree. The key ignores the traversal direction, starting atom and rim number. Repeated detections count once per selected frame. If the file supplies no IDs, [row order must be stable](usage.md#tracking-interface-rings).

Each key starts **open**. After processing the trajectory, the tracker requires $k$ consecutive selected observations to change either state. Set $k$ with `--min-ring-samples` (default 2).

| Current state | Evidence required | Result |
|---|---|---|
| Open | $k$ consecutive detections | Start a closed period at the first of those detections. |
| Closed | $k$ consecutive misses | End the closed period at the first of those misses. |

To assign the state at a selected frame, look at the $k$ observations starting there. An all-present window sets the state to closed, an all-absent window sets it to open, and a mixed or incomplete window preserves the previous state. Confirmation therefore comes $k-1$ observations after the reported transition. The tracker stores consecutive detections as runs and counts the intervening misses. It can apply the rule once per run because every complete window within the same run gives the same state.

The [report](output-formats.md#interface-ring-lifetimes) applies censoring to the **entire ring ID** after filtering. A ring must be open at both ends of the selected trajectory to contribute any rows.

- **Left-censored.** A streak of at least $k$ detections starting at the first selected frame makes the initial state closed. The ring may have formed before observation began, so the tracker excludes all its periods, including later reclosures.
- **Right-censored.** If a confirmed closure still lacks $k$ consecutive misses at the end, the tracker excludes all periods, including earlier completed ones. An opening confirmed on the last selected frame counts.

For $k=2$, suppose ring 42 is detected in frames 1–2, 5–6, 9–10 and 13–14 of a selection spanning frames 1 through 14. It is closed at both boundaries. Even the complete periods $[5,7)$ and $[9,11)$ are excluded. In contrast, an isolated detection while open at either boundary cannot confirm a closure and does not disqualify an ID.

An unresolved selected frame counts as a miss. Here **open** means absent from the detected interface. Burial in the wall and loss of a resolved rim can have the same effect as a broken bond.

For evenly spaced selected frames with interval $\Delta t$, the first and last observations in a confirming window span $(k-1)\Delta t$. The rule counts observations even when intervals vary. Choose $k$ with the sampling interval and the shortest event of interest in mind. The filter can suppress real short events, and events between observations can be missed. Nyquist–Shannon reconstruction requires a bandwidth bound which the binary observations do not supply.

## Encoding the rim

### Orientation in three dimensions

Let $O$ be the centroid of the boundary atoms. For each oriented bond $A \to B$, let $H$ be the center of the owning hexagon. The [orientation calculation](../src/rim/trace.rs) sums the scalar triple products

$$
t_{AB} = \det(B-A, H-A, A-O), \qquad T = \sum_{A \to B} t_{AB}.
$$

Choose the traversal with $T<0$. Viewed from outside the tube, this keeps the graphene on the right. Translation and proper rotation preserve the score. Reversing the traversal changes its sign. If $T$ is nonfinite or $|T| \leq 10^{-8}\sum |t_{AB}|$, the orientation is ambiguous. A previously detected interface defect can still be reported without a word.

### From turns to chiral indices

Cut the cyclic path at a change of owner. Let $k_j$ be the number of consecutive exposed sides belonging to the hexagon entered by step $j$. For an incoming lattice direction $s_j$, each extra exposed side adds one clockwise turn of 60°. The [direction rule](../src/lattice.rs) is

$$
s_{j+1} = (s_j + k_j - 2) \bmod 6.
$$

There are $L$ runs and $\sum_j k_j=B$. The signed turn in units of 60° is $B-2L$. Requiring it to vanish excludes a full extra rotation even when the final direction agrees with the initial one.

Let $n_i$ count occurrences of label $i$. The translation on the unrolled graphene sheet has [lattice coordinates](edge-vectors.md)

$$
n=n_0-n_2-n_3+n_5,\qquad m=n_1+n_2-n_4-n_5.
$$

Discard zero translations. Rotate the six labels together to choose the basis with $n>0$ and $m\geq 0$. This retains handedness. A reflected $(6,5)$ tube can give $(5,6)$, so the clockwise angle can exceed 30°. Choose the lexicographically smallest cyclic shift, preserving the traversal direction and all repeated steps. Rotate the run list by the same number of steps and the atom list by the sum of the corresponding run lengths.

## From steps to atoms

Each run starts with one inner atom of mesh degree three. Its remaining $k_j-1$ atoms have mesh degree two and lie on the outer edge. Since $B=2L$, there are exactly $L$ of each kind. Mesh degree counts only bonds in hexagons.

| Exposed sides $k_j$ | Consecutive outer atoms | Assignment |
|---:|---:|---|
| 1 | 0 | No outer motif |
| 2 | 1 | Zigzag site, `Z` |
| 3 | 2 | Armchair pair, `A` |
| 4 | 3 | Protruding hexagon, `H` |
| 5 | 4 | Reject the rim as `Rim::FourOuter` |

The [atom decoder](../src/atoms.rs) recovers the run lengths from successive labels, including the last-to-first turn. The [motif partition](../src/motifs.rs) groups maximal cyclic blocks of the same degree. Every position belongs to one motif, including groups that cross the word cut. Inner atoms have a motif and no Z/A/H label.

An outer atom is a [Klein site](../src/rim/sites.rs) if it has a Z/A/H label and at least one direct C–C bond owned by no hexagon. Extra neighbors and longer chains add no further count for that atom. The library method `Analysis::outer_edge_check` compares the number of degree-two boundary atoms with the number of Z sites plus twice the A pairs plus three times the H motifs.

The [edge report](output-formats.md#compact-table) counts assigned outer atoms in `length`. For an accepted rim this equals the number of lattice steps. A nonhexagonal interface ring or four consecutive outer atoms invalidate the assignment, so the report sets `length` to zero. If the mesh still yields a word, the report marks its configuration with a leading `*` and its chirality with a trailing `*`.

## Optional trajectory alignment

[`--align`](usage.md#aligned-trajectory) and [`--unwrap`](usage.md#unwrapped-trajectory) share the same [alignment](../src/rim/alignment/mod.rs) after the analyzer has classified each original frame. The fit is independent of whether the rim received a valid word.

1. Within the component counted by `tube_size`, select the connected patch with the most fused hexagons. Keep faces whose six vertices each belong to three hexagons. Ignore faces with degenerate area normals. If fewer than three usable normals remain or they fail to define an axis, try the whole patch. This allows short open tubes.
2. Compute each face's unit area normal $u_i$ and form $M=\sum_i u_i u_i^T$. The unit eigenvector with smallest eigenvalue minimizes $\sum_i (u_i\cdot a)^2$ over unit directions $a$. Reversing any face leaves $M$ unchanged. To reject flat or nearly isotropic meshes, require the middle eigenvalue to be at least 5% of the trace and more than twice the smallest eigenvalue.
3. Keep each bonded carbon component whole. In periodic frames, gather the compact Fe particle around its first atom and translate it and the other disconnected groups to their nearest images relative to the wall center. Choose the axis sign pointing away from the Fe centroid. Without this cue, choose an initial sign and test both signs against the reference on subsequent frames. Reversing the axis also reverses one transverse direction to preserve handedness.
4. Rotate the wall upright, subtract its mean height and fit a circle to the projected wall atoms for the xy origin. The first usable selected frame defines the azimuth. For matched xy coordinates $(x_i,y_i)$ and reference positions $(X_i,Y_i)$, the [least-squares spin](../src/rim/alignment/spin.rs) is

$$
\theta=\operatorname{atan2}\left(\sum_i(x_iY_i-y_iX_i),\sum_i(x_iX_i+y_iY_i)\right).
$$

The spin fit uses common atom IDs when both frames supply them. A pair with either atom on the axis supplies no spin information and is excluded. Mixing labeled and unlabeled frames gives no matches against the other format. For unlabeled trajectories, each wall atom has a sorted list of differences between its bonded neighbors' row numbers and its own. If the full sequence is unchanged, pair the wall atoms in order. Otherwise use only patterns unique in both frames. For these inferred matches, keep the chosen axis sign and refit using the majority within 30° of the initial estimate. Require at least three matches and a resultant length of at least 80% of the sum of the individual lengths. If the match fails, transport the previous transverse direction to the new axis and mark the frame `axis_only`. The reference stays fixed across workers, rejected rims and file boundaries.

## Unrolling the aligned tube

The [component search](../src/rim/tube.rs) visits every atom of a connected component consecutively. Its discovery numbers identify the exact set counted by `tube_size`, including all branches. The export assigns these atoms consecutive rows in input order and translates their original neighbor lists into those row numbers.

Let $R$ be the median distance from the fitted axis of the wall atoms in the first successfully aligned selected frame. Using the same $R$ throughout the trajectory keeps the sheet width fixed. For an aligned position $(x,y,z)$, the [projection](../src/pipeline/aligned.rs) is

$$
r=\sqrt{x^2+y^2},\qquad \theta=\operatorname{atan2}(y,x),\qquad
(x',y',z')=(R\theta,\ R-r,\ z).
$$

The angular interval is $[-\pi,\pi)$ with the seam on the negative x side of the aligned cylinder. The sheet repeats along x with period $2\pi R$. At the axis the angle is undefined, so the export assigns zero to atoms within $10^{-12}R$ of it. Angles near the axis are sensitive to small displacements. The projection preserves radial and axial motion but can distort bond lengths away from the reference cylinder.

### Reconstructing the edge word

The [marker calculation](../src/pipeline/markers.rs) uses the [lattice vectors](edge-vectors.md) of each valid rim in the selected component that winds once around the fitted axis. Without an axis fit the export retains the component in 3D and emits no markers. For sheet width $W=2\pi R$ and chiral indices $(n,m)$, the effective bond length is

$$
\ell_{\mathrm{CC}}=\frac{W}{\sqrt{3(n^2+nm+m^2)}}.
$$

Each center-to-center step has length $\sqrt{3}\,\ell_{\mathrm{CC}}$. Rotate the chiral vector onto the x-axis, choosing the sign from the signed seam crossings of the measured rim. Turning both axes together preserves handedness. The steps sum to $(+W,0)$ or $(-W,0)$ in the x–z plane.

For each step, reconstruct the starting vertices of its $k_j$ exposed bonds in [boundary order](#from-steps-to-atoms). The first vertex is an inner carbon and the next $k_j-1$ are outer carbons. Each vertex is the centroid of three neighboring hexagon centers in the ideal lattice. The next run supplies the shared endpoint. This gives one marker per boundary position, $2L$ in all for a word of length $L$. The final bond connects to the periodic copy of the first site. The ideal reconstruction can overlap itself.

Match the sites to the measured rim atom rows and fit a single translation using the circular mean of the x offsets and the arithmetic mean of the z offsets. The export writes one `X` per translated site at $y=-2$ Å. Consecutive sites, including the last and first across the periodic boundary, are separated by $\ell_{\mathrm{CC}}$ before rounding.

Along y and z, the half-length of the sheet cell is 20 Å plus the largest absolute coordinate on that axis, including both carbons and `X` markers before rounding.

## Assumptions and limitations

- The method assumes a finite, locally honeycomb tube with an identifiable outside. The cutoff and interpretation of chordless six-rings as faces are modeling choices. Inspect representative frames and check sensitivity to the cutoff on new simulations.
- Strong distortion, collapse, missing rings and overcoordination can change the inferred boundary or prevent a result. The rim analysis does not complete missing rings, assume a global tube axis or enforce constant chirality across frames. The optional export fits one straight axis per frame, so bends remain visible.
- The interface test is local to recognized candidate loops. A buried wall defect or a detached ring can escape this test. Damage that destroys the loop can leave no qualifying rim or cause a mesh error.
- Only exposed hexagons contribute to the inferred word. A lattice sum alone does not establish a realizable boundary. The Rust function `classify_atoms` works from the word alone, without coordinates or attachment information.
- The library method `Edge::geometry` calculates ideal tube dimensions from $(n,m)$ and a supplied bond length. The MD structure can be strained.

## Verification

Run the following checks from the repository root. The Rust suite uses [synthetic structures](../tests/fixtures/) and generated inputs. Lean uses the standard library from the [pinned toolchain](../lean-toolchain).

```sh
cargo fmt --all -- --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --locked
cargo test --locked --release
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps
lake build
```

After the build, CI replays each compiled proof module through the Lean kernel. On Linux, run `lake env leanchecker -v $(basename -a -s .lean proofs/*.lean)` to repeat that check.

The [tube tests](../tests/tubes.rs) cover chiralities, reflections, rotations, wrapping, attachments and defects. [Trajectory tests](../tests/trajectory.rs) compare the complete compact report and check which rim is rejected for a pentagon or four consecutive outer atoms. [Annotation tests](../tests/annotations.rs) cross-check the counts against individual atoms. [Timeline](../tests/timeline.rs), [CLI](../tests/cli.rs), [LAMMPS](../tests/lammps.rs) and [parallel](../tests/parallel.rs) tests check parser behavior, restart copies, continuous time, global selection and output order.

The [lattice tests](../src/lattice.rs) enumerate all words of up to six steps in the reporting sector and check the run, atom and reflection formulas. The [mesh tests](../src/rim/tests.rs) compare the backbone calculation with single-atom deletions on 512 graphs. The [ring filter tests](../src/rings.rs) compare streaks with sliding windows for all ten-frame detection histories, including the sample counts and last sightings. The [alignment tests](../tests/alignment.rs) check rigid motions, seam bonds, marker positions and consistency between exports and reports.

The Lean files state results about the mathematical model under explicit hypotheses.

| Proof | Scope |
|---|---|
| [Periodic](../proofs/Periodic.lean) | Minimum images, consistency of periodic lifts, scaled coordinates, distance bounds and arithmetic used by the bond search. |
| [Rim](../proofs/Rim.lean) | Six-cycle reuse, owner changes, turns, closure, reflected chiral indices, unrolled displacements and ideal marker positions along the perimeter. |
| [Interface](../proofs/Interface.lean) | Return paths, shortest cycles and direction independence of the defect decision, assuming correct search results. |
| [Rings](../proofs/Rings.lean) | Exposed owners and defects, atom-set identity, persistent numeric IDs, maximal runs, symmetric confirmation, transition dates, exclusion of censored IDs, duration, lifespan and report ordering. |
| [Orientation](../proofs/Orientation.lean) | Translation, rotation, reflection, cyclic shift and traversal reversal of the score. |
| [Alignment](../proofs/Alignment.lean) | Handedness of the spin rotation and least-squares optimality for a fixed set of matches and a normalized resultant. The axis fit, correspondence choice and outlier tests remain assumptions. |
| [Lattice](../proofs/Lattice.lean) | Vector counts, translations, basis choice, cyclic equivalence and geometry. |
| [Atoms](../proofs/Atoms.lean) | Run inversion, perimeter degrees and the corresponding step and atom offsets at the canonical cut. |
| [AtomTypes](../proofs/AtomTypes.lean) | Degree-dependent labels, turns and equal counts of twofold and threefold same-degree bonds. |
| [Motifs](../proofs/Motifs.lean) | Cyclic partition, unique membership and the weighted outer atom count. |
| [Klein](../proofs/Klein.lean) | Direct attachments, locality and counting a decorated site once. |
| [EdgeReport](../proofs/EdgeReport.lean) | Validity, outer atom counts and reported length, connected and clean tube sizes given the graph decomposition, attached carbon count, duplicate handling and increasing time. |
| [Batches](../proofs/Batches.lean) | Frame selection, the last index on the stride and ordered coverage across file and batch boundaries. |

The choice of a physical rim, the Rust implementation, floating-point roundoff and numerical evaluation of geometry remain outside the formal proofs.
