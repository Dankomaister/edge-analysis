# How the analyzer finds a nanotube rim

[Project overview](../README.md) · [Illustrated guide](guide/SWCNT-edge-analysis.pdf) · [Lattice conventions](edge-vectors.md) · [Output fields](output-formats.md)

A **rim** is a closed path of exposed carbon bonds around the open end of a nanotube. To describe its shape, follow a second path between the centers of the hexagons that own those bonds. The incoming lattice vector labels along this path form the **edge configuration**. The analyzer keeps the two paths in step so it can map each label back to specific rim atoms.

## Terminology in the guide, code and proofs

In [frame 586 of the illustrated guide](guide/SWCNT-edge-analysis.pdf), the rim contains 34 atoms. Its 17 outer atoms form ten outer motifs. The table shows how the analyzer describes that same rim at each stage. The Lean names are relative to the `SWCNT` namespace.

| Guide term | Frame 586 | Rust | Lean |
|---|---|---|---|
| Run of exposed sides | Two bonds from atom 185 through 298 to 304 | `Rim::Valid` field `runs` | `Atoms.decode` |
| Edge configuration | `00100101010021101` | `lattice::Edge::labels` | `Edge` (list of `Label`) |
| Chiral indices | $(8,8)$ | `lattice::Edge::chirality` | `chiral` |
| Mesh degree | 3 at inner atom 304, 2 at outer atom 199 | `AtomSite::mesh_degree` | `Atoms.rimDegrees` |
| Outer motif | Armchair pair 199 and 168 | `MotifType::ArmchairPair` | `Motifs.Motif.armchairPair` |
| Outer motif string | `ZAZAAAZHZA` | `EdgeReport::string` | `EdgeReport.motifString` |
| Edge length | 17 outer atoms | `EdgeReport::length` | `EdgeReport.namedLength` |
| Klein site | Atom 199 carries carbon 204 | `RimAtom::klein` | `Klein.classify` |
| Dangling hexagon | None. Five exposed sides would disqualify the rim. | `Rim::FourOuter` | `EdgeReport.dangling_hexagon_rejected` |
| Total and clean nanotube sizes | 246 connected carbons, 243 in the backbone | `Analysis::tube_size`, `Analysis::tube_size_clean` | `EdgeReport.Tube.sizes` |

The [edge report](output-formats.md#edge-report) uses `configuration` for the lattice vector labels and `string` for the outer motif letters. Its `chirality` field gives the chiral indices. The [ring report](output-formats.md#interface-ring-lifetimes) tracks a ring by its set of atom IDs across frames.

## Building the hexagon mesh

1. **Infer bonds.** For every pair of carbon atoms, use the minimum-image displacement along periodic axes. Connect them if their separation is strictly below the cutoff, 1.85 Å by default. Each periodic length must exceed twice the cutoff. Unwrap each connected component along its bonds. A component that winds around the cell has no consistent finite embedding.
2. **Find faces.** Enumerate chordless six-cycles. A chord is an additional bond between nonconsecutive atoms in the cycle. Each such six-cycle defines a face of the hexagon mesh.
3. **Trace exposed sides.** A bond owned by two hexagons lies inside the mesh. A bond owned by one hexagon belongs to the boundary. Bonds with no owner remain available for the interface and attachment tests. Exposed bonds must form disjoint simple loops.
4. **Select candidates.** For each loop, count exposed bonds $B$ and changes of owner $L$, including the transition back to the start. A **balanced loop** satisfies $B=2L$. Only balanced loops become candidate rims. This is the zero net turn condition derived below.

The [bond search](../src/rim/bonds.rs) is quadratic in the number of carbon atoms. Each worker keeps one previous [topology](../src/rim/mesh.rs). Matching ordered adjacency lists allow reuse of the mesh. When connectivity changes, the cycle search can still reuse unaffected neighborhoods. Bonds, unwrapped positions and orientation scores are evaluated for each analyzed frame.

### Nanotube size

The [nanotube size calculation](../src/rim/tube.rs) uses the same C–C bonds and periodic boundaries as the rim analysis. It computes two counts for the same tube in one iterative Tarjan traversal.

- **Clean nanotube size** (`tube_size_clean`) counts the carbon atoms in the largest vertex-biconnected block containing a detected hexagon. This backbone stays connected if any one of its atoms is removed. Fused cap and interface rings belong to the backbone. A branch joined through a single atom or bond stays outside it.
- **Total nanotube size** (`tube_size`) counts every carbon reachable from any backbone atom by following C–C bonds, including the backbone itself. Each atom counts once. Disconnected carbon clusters and non-carbon atoms are excluded.

If several components have equally large qualifying backbones, the one with more connected carbons supplies both counts. With no detected hexagon both counts are zero. Every rim in the frame receives the same values, even on a rejected rim.

The difference `tube_size - tube_size_clean` counts all attached carbons, including branches away from the rim. A chain of four attached to one outer atom contributes four carbons to the difference and just one [Klein site](#from-steps-to-atoms) on an accepted rim. A ring linked to the backbone by a single bond also counts as an attachment.

Interface rings often open and close. Including attachments makes the total size less sensitive to these fluctuations. In the guide, the bond between atoms 183 and 159 breaks between frames 2307 and 2308. Both atoms leave the backbone but stay connected to the tube. The clean size falls from 236 to 234 while the total stays at 242.

## Interface defects

Build a graph from the current boundary and all C–C bonds owned by no hexagon. For each of those extra bonds incident on the boundary, temporarily exclude the bond and search for a shortest return path between its endpoints.

- If there is no return path, the bond closes no ring in the interface graph. The bond may connect an attached chain to the rim.
- A path of $d$ bonds closes a ring of size $d+1$. Any such shortest ring with size other than six gives `Rim::InterfaceDefect` on this rim. The other end is tested separately.

The [search](../src/rim/defects.rs) excludes routes through the interior mesh and imposes no ring-size limit. Each extra bond is tested once per rim. If both endpoints lie on the rim, the search starts at the endpoint with the larger atom ID. Otherwise it starts at the endpoint outside the rim. With explicit IDs, the search visits neighbors in ascending atom ID order so reordering atoms preserves the tie break. Without explicit IDs, the analyzer uses one-based input positions as IDs and visits neighbors in the order stored in the graph. The analyzer keeps one shortest cycle per tested bond and removes duplicates.

An interface defect takes precedence over a [dangling hexagon](#from-steps-to-atoms). The remaining hexagon mesh may still give a provisional edge configuration and chiral indices.

## Ring tracking and sampling

The [tracker](../src/rings.rs) takes the union of two collections across all reported rims in a selected frame.

- Each hexagon owning at least one exposed side of a reported rim contributes its six atoms, including on rejected rims. A hexagon buried in the wall no longer counts as an interface ring.
- Each nonhexagonal ring found by the interface search contributes all its atoms.

Sort the IDs of a cycle to obtain its key. A cycle has distinct atoms and the input IDs are unique, so two keys agree exactly when the atom sets agree. The key ignores the traversal direction, starting atom and rim number. Repeated detections count once per selected frame. If the file supplies no IDs, [atom order must be stable](usage.md#tracking-interface-rings).

Each ring starts **open**. The analyzer requires $N$ consecutive selected observations to confirm either change. Set $N$ with `--min-ring-samples` (default 2).

| Current state | Evidence required | Result |
|---|---|---|
| Open | $N$ consecutive detections | Start a closed period at the first of those detections. |
| Closed | $N$ consecutive misses | End the closed period at the first of those misses. |

To assign the state at a selected frame, look at the $N$ observations starting there. An all-present window sets the state to closed, an all-absent window sets it to open, and a mixed or incomplete window preserves the previous state. Confirmation therefore comes $N-1$ observations after the reported transition. The tracker stores consecutive detections as streaks and counts the intervening misses. It can apply the rule once per streak because every complete window within the same streak gives the same state.

The [report](output-formats.md#interface-ring-lifetimes) applies censoring to the **entire ring ID** after filtering. A ring must be open at both ends of the selected trajectory to contribute any closed periods.

- **Left-censored.** A streak of at least $N$ detections starting at the first selected frame makes the initial state closed. The ring may have formed before observation began, so the tracker excludes all its periods, including later reclosures.
- **Right-censored.** If a confirmed closure still lacks $N$ consecutive misses at the end, the tracker excludes all periods, including earlier completed ones. An opening confirmed on the last selected frame counts.

For $N=2$, suppose ring 42 is detected in frames 1–2, 5–6, 9–10 and 13–14 of a selection spanning frames 1 through 14. It is closed at both boundaries. Even the complete periods $[5,7)$ and $[9,11)$ are excluded. A single detection at either boundary while the ring is open leaves it open.

An unresolved selected frame counts as a miss. Here **open** means absent from the detected interface. Burial in the wall and loss of a resolved rim can have the same effect as a broken bond.

For evenly spaced selected frames with interval $\Delta t$, the first and last observations in a confirming window span $(N-1)\Delta t$. The rule counts observations even when intervals vary. Choose $N$ with the sampling interval and the shortest event of interest in mind. The filter can suppress real short events, and events between observations can be missed. Nyquist–Shannon reconstruction requires a bandwidth bound which the binary observations do not supply.

## Encoding the rim

### Orientation in three dimensions

Let $O$ be the centroid of the boundary atoms. For each oriented bond $A \to B$, let $H$ be the center of the owning hexagon. The [orientation calculation](../src/rim/trace.rs) sums the scalar triple products

$$
t_{AB} = \det(B-A, H-A, A-O), \qquad T = \sum_{A \to B} t_{AB}.
$$

Choose the traversal with $T<0$. Viewed from outside the tube, this keeps the graphene on the right. Translation and proper rotation preserve the score. Reversing the traversal changes its sign. If $T$ is nonfinite or $|T| \leq 10^{-8}\sum |t_{AB}|$, the orientation is ambiguous. A previously detected interface defect can still be reported without an edge configuration.

### From turns to chiral indices

Cut the cyclic path at a change of face. A **run** consists of consecutive exposed sides on one hexagon. Number the runs from $j=0$. Let $k_j$ count the exposed sides in run $j$ and let $s_j$ label the incoming lattice vector. The path turns clockwise by $(k_j-2)\times60^\circ$. The [next lattice vector label](../src/lattice.rs) is

$$
s_{j+1} = (s_j + k_j - 2) \bmod 6.
$$

There are $L$ runs and $\sum_j k_j=B$. The signed turn in units of 60° is $B-2L$. Requiring it to vanish excludes a full extra rotation even when the final direction agrees with the initial one.

Let $n_i$ count the steps with label $i$. The lattice vectors sum to the **chiral vector** $\mathbf C_h=n\mathbf a_0+m\mathbf a_1$ on the unrolled graphene sheet. Its [chiral indices](edge-vectors.md) are

$$
n=n_0-n_2-n_3+n_5,\qquad m=n_1+n_2-n_4-n_5.
$$

A zero chiral vector gives no edge configuration. The analyzer still reports any interface defect it found on that loop. For a nonzero chiral vector, rotate the six labels together to choose the basis with $n>0$ and $m\geq 0$. This retains handedness. A reflected $(6,5)$ tube can give $(5,6)$, so the clockwise chiral angle can exceed 30°.

Choose the **canonical cut** by taking the smallest cyclic shift of the edge configuration in dictionary order. Keep the traversal direction and all repeated steps. Rotate the run list by the same number of steps and the rim atom list by the sum of the corresponding run lengths.

## From steps to atoms

The **mesh degree** counts bonds belonging to at least one hexagon. Each run starts with an **inner edge atom** of mesh degree 3. Its remaining $k_j-1$ atoms are **outer edge atoms** of mesh degree 2. Since $B=2L$, there are exactly $L$ of each kind. An extra bond to an attached carbon leaves the mesh degree unchanged.

| Exposed sides $k_j$ | Consecutive outer atoms | Outer motif or rejection |
|---:|---:|---|
| 1 | 0 | No outer motif |
| 2 | 1 | Zigzag site, `Z` |
| 3 | 2 | Armchair pair, `A` |
| 4 | 3 | Protruding hexagon, `H` |
| 5 | 4 | Dangling hexagon. Reject the rim as `Rim::FourOuter` |

The [atom decoder](../src/atoms.rs) recovers each run length as $k_j=(s_{j+1}-s_j+2)\bmod 6$, including the last-to-first turn. A [motif](../src/motifs.rs) is a maximal group of consecutive rim atoms of the same mesh degree. A motif can cross the canonical cut. One, two or three consecutive inner atoms form an anti-zigzag site, an anti-armchair pair or a recessed hexagon, respectively. Longer inner motifs are allowed. Only outer motifs contribute letters to the motif string.

A **dangling hexagon** shares just one bond with the wall. Its five exposed sides give four consecutive outer atoms. The analyzer rejects this rim. A single carbon attached by one bond lies outside the hexagon mesh and can occur on an accepted rim.

When decoding an edge configuration directly, `classify_motifs` identifies the four outer atoms of a dangling hexagon as `MotifType::TwofoldRun`. `classify_atoms` labels each of them `AtomType::Other`. The three outer atoms of a protruding hexagon each carry `AtomType::Hexagon` (H).

An outer atom on an accepted rim is a [Klein site](../src/rim/sites.rs) if it has at least one direct carbon bond outside the hexagon mesh. It keeps its Z, A or H label and counts once, regardless of how many carbons it carries. The library method `Analysis::outer_edge_check` compares the number of outer atoms counted from mesh degrees with the number of zigzag sites plus twice the number of armchair pairs plus three times the number of protruding hexagons.

The **edge length** (`length`) counts outer edge atoms on an accepted rim. It equals the number of lattice vectors $L$. For a rejected rim the analyzer reports zero for `length` and all six atom counts. A leading `*` on the edge configuration and a trailing `*` on the chiral indices mark provisional results.

## Optional trajectory alignment

[`--align`](usage.md#aligned-trajectory) and [`--unwrap`](usage.md#unwrapped-trajectory) share the same [alignment](../src/rim/alignment/mod.rs) after the analyzer has classified each original frame. The fit can use the nanotube wall even when the analyzer rejects the rim.

1. Within the component counted by `tube_size`, select the connected patch with the most fused hexagons. Keep faces whose six vertices each belong to three hexagons. Ignore faces with degenerate area normals. If fewer than three usable normals remain or they fail to define an axis, try the whole patch. This allows short open tubes.
2. Compute each face's unit area normal $u_i$ and form $M=\sum_i u_i u_i^T$. The unit eigenvector with smallest eigenvalue minimizes $\sum_i (u_i\cdot v)^2$ over unit axes $v$. Reversing any face leaves $M$ unchanged. To reject flat or nearly isotropic meshes, require the middle eigenvalue to be at least 5% of the trace and more than twice the smallest eigenvalue.
3. Keep each bonded carbon component whole. In periodic frames, gather the compact Fe particle around its first atom and translate it and the other disconnected groups to their nearest images relative to the wall center. Choose the axis sign pointing away from the Fe centroid. Without this cue, choose an initial sign and test both signs against the reference on subsequent frames. Reversing the axis also reverses one transverse direction to preserve handedness.
4. Rotate the wall upright, subtract its mean height and fit a circle to the projected wall atoms for the xy origin. The first usable selected frame defines the azimuth. For matched xy coordinates $(x_i,y_i)$ and reference positions $(X_i,Y_i)$, the [least-squares spin](../src/rim/alignment/spin.rs) is

$$
\theta=\operatorname{atan2}\left(\sum_i(x_iY_i-y_iX_i),\sum_i(x_iX_i+y_iY_i)\right).
$$

The spin fit uses common explicit atom IDs when both frames supply them. A pair with either atom on the axis supplies no spin information and is excluded. Mixing labeled and unlabeled frames gives no matches against the other format. For unlabeled trajectories, each wall atom has a sorted list of differences between the input positions of its bonded neighbors and its own input position. If the full sequence is unchanged, pair the wall atoms in order. Otherwise use only patterns unique in both frames. For these inferred matches, keep the chosen axis sign and refit using the majority within 30° of the initial estimate. Require at least three matches and a resultant length of at least 80% of the sum of the individual lengths. If the match fails, transport the previous transverse direction to the new axis and mark the frame `axis_only`. The reference stays fixed across workers, rejected rims and file boundaries.

## Unrolling the aligned tube

The [component search](../src/rim/tube.rs) visits every atom of a connected component consecutively. Its discovery numbers identify the exact set counted by `tube_size`, including all branches. The export gives these atoms one-based sheet indices in input order. The neighbor lists use those indices. The field `source_row` gives each carbon's original one-based input position, counting all species.

Let $R$ be the median distance from the fitted axis of the wall atoms in the first successfully aligned selected frame. Using the same $R$ throughout the trajectory keeps the sheet width fixed. For an aligned position $(x,y,z)$, the [projection](../src/pipeline/aligned.rs) is

$$
r=\sqrt{x^2+y^2},\qquad \theta=\operatorname{atan2}(y,x),\qquad
(x',y',z')=(R\theta,\ R-r,\ z).
$$

The angular interval is $[-\pi,\pi)$ with the seam on the negative $x$ side of the aligned cylinder. The sheet repeats along $x'$ with period $W=2\pi R$. At the axis the angle is undefined, so the export assigns zero to atoms within $10^{-12}R$ of it. Angles near the axis are sensitive to small displacements. The projection preserves radial and axial motion but can distort bond lengths away from the reference cylinder.

### Placing the ideal rim on the sheet

The [marker calculation](../src/pipeline/markers.rs) uses the [lattice vectors](edge-vectors.md) of each accepted rim that belongs to the selected nanotube and winds once around its fitted axis. Without an axis fit the export retains the component in 3D and emits no markers. For sheet width $W=2\pi R$ and chiral indices $(n,m)$, the effective bond length is

$$
\ell_{\mathrm{CC}}=\frac{W}{\sqrt{3(n^2+nm+m^2)}}.
$$

Each center-to-center step has length $\sqrt{3}\,\ell_{\mathrm{CC}}$. Rotate the chiral vector onto the $x'$-axis, choosing the sign from the signed seam crossings of the measured rim. Turning both axes together preserves handedness. The steps sum to $(+W,0)$ or $(-W,0)$ in the $x',z'$ plane.

For each step, reconstruct the starting vertices of its $k_j$ exposed bonds in [boundary order](#from-steps-to-atoms). The first vertex is an inner carbon and the next $k_j-1$ are outer carbons. Each vertex is the centroid of three neighboring hexagon centers in the ideal lattice. The next run supplies the shared endpoint. This gives one marker per rim atom, $2L$ in all for an edge configuration of $L$ lattice vectors. The final bond connects to the periodic copy of the first site. The ideal reconstruction can overlap itself.

Match the ideal sites to the measured rim atoms in boundary order and fit a single translation using the circular mean of the $x'$ offsets and the arithmetic mean of the $z'$ offsets. The export writes one `X` per translated site at $y'=-2$ Å. Consecutive sites, including the last and first across the periodic boundary, are separated by $\ell_{\mathrm{CC}}$ before rounding.

Along $y'$ and $z'$, the half-length of the sheet cell is 20 Å plus the largest absolute coordinate on that axis, including both carbons and `X` markers before rounding.

## Assumptions and limitations

- The method assumes a finite, locally honeycomb tube with an identifiable outside. The cutoff and interpretation of chordless six-rings as faces are modeling choices. Inspect representative frames and check sensitivity to the cutoff on new simulations.
- Strong distortion, collapse, missing rings and overcoordination can change the inferred boundary or prevent a result. The rim analysis does not complete missing rings, assume a global tube axis or enforce constant chirality across frames. The optional export fits one straight axis per frame, so bends remain visible.
- The interface test is local to recognized candidate loops. A buried wall defect or a detached ring can escape this test. Damage that destroys the loop can leave no qualifying rim or cause a mesh error.
- Only exposed hexagons contribute to the edge configuration. A nonzero chiral vector alone cannot establish that a rim is physically realizable. The library function `classify_atoms` works from the lattice vector labels alone, without coordinates or attachment information.
- The library method `Edge::geometry` calculates ideal tube dimensions from $(n,m)$ and a supplied bond length. The simulated nanotube can be strained.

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

The [tube tests](../tests/tubes.rs) cover different chiral indices, reflections, rotations, wrapping, attachments and defects. [Trajectory tests](../tests/trajectory.rs) compare the complete edge report and check which rim the analyzer rejects for a pentagon or a dangling hexagon. [Annotation tests](../tests/annotations.rs) cross-check the counts against individual atoms. [Timeline](../tests/timeline.rs), [CLI](../tests/cli.rs), [LAMMPS](../tests/lammps.rs) and [parallel](../tests/parallel.rs) tests check parser behavior, restart copies, the continuous clock, global selection and output order.

The [lattice tests](../src/lattice.rs) enumerate all lattice vector label sequences of up to six steps in the reporting sector and check the run, atom and reflection formulas. The [mesh tests](../src/rim/tests.rs) compare the backbone calculation with single-atom deletions on 512 graphs. The [ring filter tests](../src/rings.rs) compare streaks with sliding windows for all ten-frame detection histories, including the sample counts and last sightings. The [alignment tests](../tests/alignment.rs) check rigid motions, seam bonds, marker positions and consistency between exports and reports.

The Lean files state results about the mathematical model under explicit hypotheses.

| Proof | Scope |
|---|---|
| [Periodic](../proofs/Periodic.lean) | Minimum images, consistency of periodic lifts, scaled coordinates, distance bounds and arithmetic used by the bond search. |
| [Rim](../proofs/Rim.lean) | Six-cycle reuse, owner changes, turns, closure, reflected chiral indices, unrolled displacements and ideal marker positions along the rim. |
| [Interface](../proofs/Interface.lean) | Return paths, shortest cycles and direction independence of the defect decision, assuming correct search results. |
| [Rings](../proofs/Rings.lean) | Exposed hexagons and interface defects, atom ID sets, persistent ring IDs, detection streaks, symmetric confirmation, transition dates, exclusion of censored IDs, duration, lifespan and report ordering. |
| [Orientation](../proofs/Orientation.lean) | Translation, rotation, reflection, cyclic shift and traversal reversal of the score. |
| [Alignment](../proofs/Alignment.lean) | Handedness of the spin rotation and least-squares optimality for a fixed set of matches and a normalized resultant. The axis fit, correspondence choice and outlier tests remain assumptions. |
| [Lattice](../proofs/Lattice.lean) | Lattice vector counts, chiral indices, basis choice, cyclic equivalence and geometry. |
| [Atoms](../proofs/Atoms.lean) | Run inversion, mesh degrees along the rim and the corresponding step and atom offsets at the canonical cut. |
| [AtomTypes](../proofs/AtomTypes.lean) | Degree-dependent labels, turns and equal counts of bonds between outer partners and between inner partners. |
| [Motifs](../proofs/Motifs.lean) | Cyclic partition, unique membership and the weighted outer atom count. |
| [Klein](../proofs/Klein.lean) | Direct attachments, locality and counting each Klein site once. |
| [EdgeReport](../proofs/EdgeReport.lean) | Rim acceptance, outer motif string, edge length, total and clean nanotube sizes given the graph decomposition, attached carbon count, restart copies and increasing report steps. |
| [Batches](../proofs/Batches.lean) | Frame selection, the last index on the stride and ordered coverage across file and batch boundaries. |

The choice of a physical rim, the Rust implementation, floating-point roundoff and numerical evaluation of geometry remain outside the formal proofs.
