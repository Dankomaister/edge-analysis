use crate::{AtomSite, AtomType, MotifType, lattice::Edge, xyz::Frame};
use std::collections::VecDeque;
use std::fmt;

#[derive(Debug)]
pub enum Rim {
    Valid {
        edge: Edge,
        /// Exposed sides of each visited hexagon, aligned with incoming labels.
        runs: Vec<usize>,
        /// One-based atom rows within this frame, in boundary order.
        atoms: Vec<usize>,
    },
    /// A nonhexagonal interface has no graphene edge word.
    /// Each ring lists one-based atom rows once, in cyclic order.
    InterfaceDefect { rings: Vec<Vec<usize>> },
    /// An otherwise intact rim contains four consecutive outer atoms.
    /// Each group lists their one-based input rows in boundary order.
    FourOuter { groups: Vec<[usize; 4]> },
}

#[derive(Debug)]
pub struct Analysis {
    // Diagnostic words for invalid mesh loops, never a valid assignment.
    provisional: Vec<(usize, Edge)>,
    tube_size: usize,
    pub hexagons: usize,
    pub rims: Vec<Rim>,
    // Number of distinct C–C bonds in at least one hexagon, indexed by
    // zero-based atom position. Measured before the lattice word is built.
    mesh_degrees: Vec<u8>,
    // C–C bonds in no hexagon, also used to test for interface rings.
    outside: Graph,
}

/// Per-atom annotation for an outer Z, A or H with an attached carbon.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum KleinType {
    Zigzag,
    Armchair,
    ProtrudingHexagon,
}

impl KleinType {
    /// Human-readable name. The CSV and `Display` use snake case.
    pub fn name(self) -> &'static str {
        match self {
            Self::Zigzag => "Klein zigzag",
            Self::Armchair => "Klein armchair",
            Self::ProtrudingHexagon => "Klein protruding hexagon",
        }
    }
}

impl fmt::Display for KleinType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Zigzag => "klein_zigzag",
            Self::Armchair => "klein_armchair",
            Self::ProtrudingHexagon => "klein_protruding_hexagon",
        })
    }
}

/// One position on a valid rim, combining the lattice word and the carbon graph.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RimAtom {
    /// One-based row in the frame, including non-carbon rows in the numbering.
    pub atom_row: usize,
    /// Original word-derived label, partners and motif membership.
    pub site: AtomSite,
    /// Named Klein type, if this outer atom has both a Z/A/H label and an attachment.
    pub klein: Option<KleinType>,
    /// Direct carbon neighbors outside the hexagon mesh, as one-based rows.
    /// Reported for outer edge atoms only.
    pub attached_rows: Vec<usize>,
}

/// Two counts of the outer edge atoms of one valid rim. The mesh supplies
/// the first count and the lattice word supplies the motif counts.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct OuterEdgeCheck {
    pub outer_edge_atoms: usize,
    pub zigzag_sites: usize,
    pub armchair_pairs: usize,
    pub protruding_hexagons: usize,
    /// Kept for report compatibility. Zero on every accepted rim.
    pub other_outer_atoms: usize,
}

impl OuterEdgeCheck {
    /// Weighted contribution of all outer motifs. See Motifs.weighted_outer_rim.
    pub fn motif_sum(&self) -> usize {
        self.zigzag_sites
            + 2 * self.armchair_pairs
            + 3 * self.protruding_hexagons
            + self.other_outer_atoms
    }

    /// A positive value means the motifs account for too few outer edge atoms.
    pub fn difference(&self) -> i128 {
        self.outer_edge_atoms as i128 - self.motif_sum() as i128
    }
}

mod report;
pub use report::{AtomCounts, EdgeReport};

impl Analysis {
    /// Number of carbons in the largest vertex-biconnected block of the
    /// C–C graph containing a detected hexagon, or zero if none exists.
    /// Fused cap and interface rings contribute their atoms. Branches
    /// attached by a single bond or through a single atom stay separate.
    pub fn tube_size(&self) -> usize {
        self.tube_size
    }

    /// All atoms of a valid rim in boundary order, using a zero-based rim index.
    /// Returns `None` for a missing, defective or inconsistent rim.
    /// Only the first bond to each attached carbon matters (see `Klein.lean`).
    pub fn rim_atoms(&self, rim_index: usize) -> Option<Vec<RimAtom>> {
        let Rim::Valid { edge, atoms, .. } = self.rims.get(rim_index)? else {
            return None;
        };
        let sites = edge.atom_sites()?;
        if sites.len() != atoms.len() {
            return None;
        }
        let mut result = Vec::with_capacity(atoms.len());
        for (&atom_row, site) in atoms.iter().zip(sites) {
            let index = atom_row.checked_sub(1)?;
            if *self.mesh_degrees.get(index)? != site.mesh_degree {
                return None;
            }
            let mut attached_rows = Vec::new();
            if site.mesh_degree == 2 {
                attached_rows.extend(self.outside.get(index)?.iter().map(|&v| v + 1));
            }
            let klein = match site.kind {
                _ if attached_rows.is_empty() => None,
                Some(AtomType::Zigzag) => Some(KleinType::Zigzag),
                Some(AtomType::Armchair) => Some(KleinType::Armchair),
                Some(AtomType::Hexagon) => Some(KleinType::ProtrudingHexagon),
                Some(AtomType::Other) | None => None,
            };
            result.push(RimAtom {
                atom_row,
                site,
                klein,
                attached_rows,
            });
        }
        Some(result)
    }

    /// Check the rim at the zero-based index in [Analysis::rims].
    /// Returns `None` for a missing rim, a defect or an undecodable boundary.
    pub fn outer_edge_check(&self, rim_index: usize) -> Option<OuterEdgeCheck> {
        let Rim::Valid { edge, atoms, .. } = self.rims.get(rim_index)? else {
            return None;
        };
        let mut counts = OuterEdgeCheck {
            outer_edge_atoms: 0,
            zigzag_sites: 0,
            armchair_pairs: 0,
            protruding_hexagons: 0,
            other_outer_atoms: 0,
        };
        // Count outer edge atoms directly on the mesh, independently of
        // the labels, motif membership and word length.
        for &row in atoms {
            let degree = self.mesh_degrees.get(row.checked_sub(1)?)?;
            counts.outer_edge_atoms += usize::from(*degree == 2);
        }
        for motif in edge.motifs()? {
            match motif.kind {
                MotifType::ZigzagSite => counts.zigzag_sites += 1,
                MotifType::ArmchairPair => counts.armchair_pairs += 1,
                MotifType::ProtrudingHexagon => counts.protruding_hexagons += 1,
                MotifType::TwofoldRun => return None,
                MotifType::AntiZigzagSite
                | MotifType::AntiArmchairPair
                | MotifType::RecessedHexagon
                | MotifType::ThreefoldRun => {}
            }
        }
        Some(counts)
    }
}

type Point = [f64; 3];
type Graph = Vec<Neighbors>;
type Hexagon = [usize; 6];

/// A fifth bond disqualifies a frame. Keep the four possible edges inline.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Neighbors {
    vertices: [usize; 4],
    len: usize,
}

impl Neighbors {
    fn push(&mut self, vertex: usize) {
        self.vertices[self.len] = vertex;
        self.len += 1;
    }
}

impl std::ops::Deref for Neighbors {
    type Target = [usize];

    fn deref(&self) -> &[usize] {
        &self.vertices[..self.len]
    }
}

impl<'a> IntoIterator for &'a Neighbors {
    type Item = &'a usize;
    type IntoIter = std::slice::Iter<'a, usize>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}

fn centroid(points: &[Point], ids: &[usize]) -> Point {
    std::array::from_fn(|i| ids.iter().map(|&v| points[v][i]).sum::<f64>() / ids.len() as f64)
}

fn triple([x, y, z]: Point, [a, b, c]: Point, [u, v, w]: Point) -> f64 {
    x * (b * w - c * v) + y * (c * u - a * w) + z * (a * v - b * u)
}

/// Minimum-image C–C graph. Atom indices are preserved even in mixed systems.
fn bonds(frame: &Frame, cutoff: f64) -> Result<(Graph, Vec<Point>), &'static str> {
    if !cutoff.is_finite()
        || cutoff <= 0.0
        || frame
            .cell
            .iter()
            .flatten()
            .any(|&l| !l.is_finite() || l <= 2.0 * cutoff)
    {
        return Err("invalid_cutoff_or_cell");
    }
    let xyz: Vec<_> = frame.atoms.iter().map(|a| a.pos).collect();
    let mut carbons = Vec::with_capacity(xyz.len());
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for (i, atom) in frame.atoms.iter().enumerate() {
        if atom.species == "C" {
            carbons.push(i);
            for k in 0..3 {
                lo[k] = lo[k].min(atom.pos[k]);
                hi[k] = hi[k].max(atom.pos[k]);
            }
        }
    }

    // See Periodic.compact_bond and compact_lift. Use the same division as
    // the image correction, with a strict bound so half-cell ties fall back.
    // On bonded pairs each coordinate difference is smaller than cutoff.
    // Keeping both endpoints at least cutoff away from zero on the same
    // side makes their ratio at most two (Periodic.sterbenz_range), so
    // Sterbenz's lemma makes the subtraction and lift back to the original
    // coordinate exact. A nonperiodic frame never needs a lift.
    let direct = frame.cell.iter().all(Option::is_none)
        || (0..3).all(|k| {
            (lo[k] >= cutoff || hi[k] <= -cutoff)
                && frame.cell[k].is_none_or(|length| (hi[k] - lo[k]) / length < 0.5)
        });
    if direct {
        let adj = compact::bonds(&xyz, &carbons, cutoff * cutoff)?;
        return Ok((adj, xyz));
    }
    periodic_bonds(frame.cell, cutoff, xyz, &carbons)
}

mod compact;

// Keep vector registers live across neighbor insertions in the compact path.
#[inline(always)]
fn connect(adj: &mut Graph, i: usize, j: usize) -> Result<(), &'static str> {
    if adj[i].len() >= 4 || adj[j].len() >= 4 {
        return Err("overcoordinated_carbon");
    }
    adj[i].push(j);
    adj[j].push(i);
    Ok(())
}

fn periodic_bonds(
    cell: [Option<f64>; 3],
    cutoff: f64,
    mut xyz: Vec<Point>,
    carbons: &[usize],
) -> Result<(Graph, Vec<Point>), &'static str> {
    let mut adj = vec![Neighbors::default(); xyz.len()];
    let displacement = |a: Point, b: Point| {
        let mut d = sub(a, b);
        for (x, length) in d.iter_mut().zip(cell) {
            if let Some(l) = length {
                *x -= (*x / l).round() * l;
            }
        }
        d
    };
    for (p, &i) in carbons.iter().enumerate() {
        for &j in &carbons[..p] {
            let [x, y, z] = displacement(xyz[i], xyz[j]);
            if x * x + y * y + z * z < cutoff * cutoff {
                connect(&mut adj, i, j)?;
            }
        }
    }

    // Lift each finite component into one periodic image before taking centroids.
    let mut seen = vec![false; xyz.len()];
    let mut stack = Vec::new();
    for &start in carbons {
        if seen[start] || adj[start].is_empty() {
            continue;
        }
        seen[start] = true;
        stack.push(start);
        while let Some(i) = stack.pop() {
            for &j in &adj[i] {
                let delta = displacement(xyz[j], xyz[i]);
                let next = std::array::from_fn(|k| xyz[i][k] + delta[k]);
                if !seen[j] {
                    seen[j] = true;
                    xyz[j] = next;
                    stack.push(j);
                } else if sub(next, xyz[j]).iter().any(|d| d.abs() > cutoff) {
                    return Err("periodic_network");
                }
            }
        }
    }
    Ok((adj, xyz))
}

/// Enumerate induced six-cycles once: minimum atom first, smaller neighbor second.
fn hexagons(adj: &Graph, previous: Option<&Topology>) -> Vec<Hexagon> {
    fn extend(adj: &Graph, path: &mut Hexagon, len: usize, faces: &mut Vec<Hexagon>) {
        let last = path[len - 1];
        if len > 2 && adj[last].contains(&path[0]) {
            if len == 6 && path[1] < last {
                faces.push(*path);
            }
            return;
        }
        if len == 6 {
            return;
        }
        for &v in &adj[last] {
            if v <= path[0] || path[..len].contains(&v) {
                continue;
            }
            if len > 2 && path[1..len - 1].iter().any(|u| adj[v].contains(u)) {
                continue; // An extra bond inside the cycle is a chord.
            }
            path[len] = v;
            extend(adj, path, len + 1, faces);
        }
    }
    // Every possible edge or chord of a six-cycle touches a vertex at
    // distance <= 2 from its minimum vertex. If those adjacency lists
    // agree, the old and new rooted cycles agree in both directions.
    // Mark affected roots in the new graph (see Rim.lean).
    let previous = previous.filter(|t| t.bonds.len() == adj.len());
    let mut dirty = vec![previous.is_none(); adj.len()];
    let mut cached = &[][..];
    if let Some(t) = previous {
        cached = t.faces.as_slice();
        for (u, row) in adj.iter().enumerate() {
            if *row != t.bonds[u] {
                dirty[u] = true;
                for &v in row {
                    dirty[v] = true;
                    for &w in &adj[v] {
                        dirty[w] = true;
                    }
                }
            }
        }
    }

    let mut faces = Vec::with_capacity(cached.len());
    for (i, neighbors) in adj.iter().enumerate() {
        // Both searches enumerate faces grouped by their minimum vertex.
        while let Some((face, rest)) = cached.split_first() {
            if face[0] != i {
                break;
            }
            if !dirty[i] {
                faces.push(*face);
            }
            cached = rest;
        }
        if dirty[i] && neighbors.len() >= 2 {
            extend(adj, &mut [i; 6], 1, &mut faces);
        }
    }
    faces
}

#[derive(Clone, Copy)]
struct Side {
    from: usize,
    to: usize,
    owner: usize,
}

struct Boundaries {
    loops: Vec<Vec<Side>>,
    mesh_degrees: Vec<u8>,
}

/// Keep only C–C bonds incident on exactly one hexagon. The remaining graph
/// must be a disjoint union of simple loops for the rim walk to be unambiguous.
/// Remove all mesh bonds from `outside` for interface and Klein detection.
fn boundaries(faces: &[Hexagon], outside: &mut Graph) -> Result<Boundaries, &'static str> {
    let size = outside.len();
    // A bond is identified by its smaller endpoint and the neighbor's slot
    // there. Keep the graph intact until all face incidences are counted.
    const SHARED: usize = usize::MAX;
    let mut owners = vec![[0usize; 4]; size];
    for (id, face) in faces.iter().enumerate() {
        for (&a, &b) in face.iter().zip(face.iter().cycle().skip(1)) {
            let (u, v) = (a.min(b), a.max(b));
            let slot = outside[u]
                .iter()
                .position(|&w| w == v)
                .ok_or("nonmanifold_hexagons")?;
            let entry = &mut owners[u][slot];
            *entry = match *entry {
                0 => id + 1,
                SHARED => return Err("nonmanifold_hexagons"),
                _ => SHARED,
            };
        }
    }

    // Visit larger endpoints first. The slots at each smaller endpoint
    // are still in their original order when we inspect them.
    let mut perimeter = vec![[(0usize, 0usize); 2]; size];
    let mut degree = vec![0; size];
    for u in (0..size).rev() {
        let mut count = 0;
        let row = outside[u];
        outside[u].len = 0;
        for (i, &v) in row.iter().enumerate() {
            let owner = if u < v {
                owners[u][i]
            } else {
                let j = outside[v].iter().position(|&w| w == u).unwrap();
                owners[v][j]
            };
            if owner == 0 {
                outside[u].push(v);
                continue;
            }
            degree[u] += 1;
            if owner != SHARED {
                if count == 2 {
                    return Err("nonmanifold_hexagons");
                }
                perimeter[u][count] = (v, owner);
                count += 1;
            }
        }
        if degree[u] > 3 || count == 1 {
            return Err("nonmanifold_hexagons");
        }
        // The first step follows the smaller neighbor, as in a sorted edge map.
        if count == 2 && perimeter[u][0].0 > perimeter[u][1].0 {
            perimeter[u].swap(0, 1);
        }
    }

    let mut loops = Vec::new();
    let mut seen = vec![false; size];
    for start in 0..size {
        if seen[start] || perimeter[start][0].1 == 0 {
            continue;
        }
        let mut sides = Vec::new();
        let (mut prev, mut from) = (start, start);
        loop {
            seen[from] = true;
            let v = &perimeter[from];
            let (to, owner) = v[usize::from(v[0].0 == prev)];
            let owner = owner - 1;
            sides.push(Side { from, to, owner });
            if to == start {
                break;
            }
            (prev, from) = (from, to);
        }
        loops.push(sides);
    }
    Ok(Boundaries {
        loops,
        mesh_degrees: degree,
    })
}

/// Return a shortest cycle through u--v. Removing this bond leaves a
/// return path exactly when the bond lies on a cycle (Interface.lean).
fn shortest_ring(graph: &Graph, u: usize, v: usize) -> Option<Vec<usize>> {
    let mut parent = vec![usize::MAX; graph.len()];
    let mut queue = VecDeque::from([v]);
    parent[v] = v;
    while let Some(a) = queue.pop_front() {
        for &b in &graph[a] {
            if (a == v && b == u) || parent[b] != usize::MAX {
                continue;
            }
            parent[b] = a;
            if b == u {
                let mut ring = vec![u];
                let mut i = u;
                while i != v {
                    i = parent[i];
                    ring.push(i);
                }
                return Some(ring);
            }
            queue.push_back(b);
        }
    }
    None
}

/// Use just this rim and C--C bonds owned by no hexagon. This prevents
/// composite loops through the tube wall from masquerading as defects.
fn interface_rings(sides: &[Side], outside: &Graph) -> Vec<Vec<usize>> {
    let mut graph = outside.clone();
    for &Side { from, to, .. } in sides {
        graph[from].push(to);
        graph[to].push(from);
    }
    let mut rings = Vec::new();
    for side in sides {
        let u = side.from;
        for &v in &outside[u] {
            let Some(mut ring) = shortest_ring(&graph, u, v) else {
                continue; // a dangling chain
            };
            if ring.len() == 6 {
                continue;
            }
            // Ring diagnostics are undirected. Start at the smallest atom
            // row and take its smaller neighbor first to remove duplicates.
            let start = (0..ring.len()).min_by_key(|&i| ring[i]).unwrap();
            ring.rotate_left(start);
            if ring[1] > ring[ring.len() - 1] {
                ring[1..].reverse();
            }
            rings.push(ring.into_iter().map(|i| i + 1).collect::<Vec<_>>());
        }
    }
    rings.sort_unstable_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    rings.dedup();
    rings
}

struct Trace {
    rim: Rim,
    provisional: Option<Edge>,
}

impl Trace {
    /// The cut is at a face change, so even a run crossing the original
    /// start of the loop is contiguous here. A k-side run starts at an
    /// inner atom, followed by k-1 outer atoms (see EdgeReport.lean).
    fn from_mesh(edge: Edge, runs: Vec<usize>, atoms: Vec<usize>) -> Self {
        if runs.contains(&5) {
            let mut groups = Vec::new();
            let mut start = 0;
            for k in runs {
                if k == 5 {
                    groups.push(std::array::from_fn(|i| atoms[start + 1 + i]));
                }
                start += k;
            }
            return Self {
                rim: Rim::FourOuter { groups },
                provisional: Some(edge),
            };
        }
        Self {
            rim: Rim::Valid { edge, runs, atoms },
            provisional: None,
        }
    }
}

fn trace(
    mut sides: Vec<Side>,
    faces: &[Hexagon],
    xyz: &[Point],
    outside: &Graph,
) -> Result<Option<Trace>, &'static str> {
    let n = sides.len();
    let changes = |s: &[Side]| {
        (0..n)
            .filter(|&i| s[i].owner != s[(i + n - 1) % n].owner)
            .collect::<Vec<_>>()
    };
    // Zero total turn: each change of owner corresponds to one lattice step.
    let mut starts = changes(&sides);
    if n != 2 * starts.len() {
        return Ok(None);
    }

    let rings = interface_rings(&sides, outside);
    // A nonhexagonal interface always disqualifies this rim. Its exposed
    // mesh can still provide a provisional word for the trajectory table.
    let defective = !rings.is_empty();
    let defect = |provisional| {
        Some(Trace {
            rim: Rim::InterfaceDefect { rings },
            provisional,
        })
    };

    // Looking from outside the tube, keep the graphene on the right.
    let center = centroid(xyz, &sides.iter().map(|s| s.from).collect::<Vec<_>>());
    let mut score = 0.0;
    let mut magnitude = 0.0;
    for side in &sides {
        let a = xyz[side.from];
        let t = triple(
            sub(xyz[side.to], a),
            sub(centroid(xyz, &faces[side.owner]), a),
            sub(a, center),
        );
        score += t;
        magnitude += t.abs();
    }
    if !score.is_finite() || score.abs() <= 1e-8 * magnitude {
        if defective {
            return Ok(defect(None));
        }
        return Err("ambiguous_orientation");
    }
    if score > 0.0 {
        sides.reverse();
        for side in &mut sides {
            std::mem::swap(&mut side.from, &mut side.to);
        }
        starts = changes(&sides);
    }

    // End the last run at the next periodic copy of the first change.
    starts.push(starts[0] + n);
    let mut runs: Vec<_> = starts.windows(2).map(|w| w[1] - w[0]).collect();
    let candidate = Edge::from_runs(&runs);
    if defective {
        return Ok(defect(candidate.map(|(edge, _)| edge)));
    }
    let Some((edge, offset)) = candidate else {
        return Ok(None);
    };
    runs.rotate_left(offset);
    sides.rotate_left(starts[offset]);
    let atoms = sides.iter().map(|s| s.from + 1).collect();
    Ok(Some(Trace::from_mesh(edge, runs, atoms)))
}

/// Report all supported boundaries, without assuming a tube axis, a specific
/// chirality, or a particular number of open ends. Errors describe the frame.
pub fn analyze(frame: &Frame, cutoff: f64) -> Result<Analysis, &'static str> {
    Analyzer::default().analyze(frame, cutoff)
}

/// Stateful variant of [`analyze`] for a series of frames. The last mesh
/// can be reused only when every ordered adjacency list matches exactly.
#[derive(Default)]
pub struct Analyzer {
    previous: Option<Topology>,
}

struct Topology {
    bonds: Graph,
    faces: Vec<Hexagon>,
    tube_size: usize,
    mesh: Boundaries,
    outside: Graph,
}

fn tube_size(bonds: &Graph, faces: &[Hexagon]) -> usize {
    if faces.is_empty() {
        return 0;
    }
    // A cycle lies in a single block. Mark one edge per hexagon, in
    // both adjacency lists, so either direction of traversal detects it.
    let mut witness = vec![0u8; bonds.len()];
    for &[a, b, ..] in faces {
        for (u, v) in [(a, b), (b, a)] {
            let slot = bonds[u].iter().position(|&w| w == v).unwrap();
            witness[u] |= 1 << slot;
        }
    }

    // Iterative Tarjan DFS. Instead of storing each block's edges, keep
    // the vertex count and witness flag for the part still open below u.
    struct Visit {
        u: usize,
        parent: usize,
        next: usize,
        low: usize,
        size: usize,
        marked: bool,
    }
    let mut order = vec![0; bonds.len()];
    let mut clock = 0;
    let mut stack = Vec::with_capacity(bonds.len());
    let mut largest = 0;
    for &[root, ..] in faces {
        if order[root] != 0 {
            continue;
        }
        clock += 1;
        order[root] = clock;
        stack.push(Visit {
            u: root,
            parent: root,
            next: 0,
            low: clock,
            size: 1,
            marked: false,
        });
        while let Some(node) = stack.last_mut() {
            let u = node.u;
            if let Some(&v) = bonds[u].get(node.next) {
                let marked = witness[u] & (1 << node.next) != 0;
                node.next += 1;
                if order[v] == 0 {
                    clock += 1;
                    order[v] = clock;
                    stack.push(Visit {
                        u: v,
                        parent: u,
                        next: 0,
                        low: clock,
                        size: 1,
                        marked,
                    });
                } else if v != node.parent && order[v] < order[u] {
                    // A back edge is counted only at its descendant end.
                    node.low = node.low.min(order[v]);
                    node.marked |= marked;
                }
                continue;
            }

            let child = stack.pop().unwrap();
            let Some(parent) = stack.last_mut() else {
                break;
            };
            if child.low >= order[parent.u] {
                // No back edge reaches above the parent. Close this block,
                // counting the parent once while retaining it for its own.
                if child.marked {
                    largest = largest.max(child.size + 1);
                }
            } else {
                parent.low = parent.low.min(child.low);
                parent.size += child.size;
                parent.marked |= child.marked;
            }
        }
    }
    largest
}

impl Analyzer {
    /// Recompute all bonds, periodic positions and orientation scores.
    pub fn analyze(&mut self, frame: &Frame, cutoff: f64) -> Result<Analysis, &'static str> {
        let (adj, xyz) = bonds(frame, cutoff)?;
        if self.previous.as_ref().is_none_or(|t| t.bonds != adj) {
            let faces = hexagons(&adj, self.previous.as_ref());
            let mut outside = adj.clone();
            let mesh = boundaries(&faces, &mut outside)?;
            let tube_size = tube_size(&adj, &faces);
            self.previous = Some(Topology {
                bonds: adj,
                faces,
                tube_size,
                mesh,
                outside,
            });
        }
        let topology = self.previous.as_ref().unwrap();
        let mut rims = Vec::new();
        let mut provisional = Vec::new();
        for sides in &topology.mesh.loops {
            if let Some(traced) = trace(sides.clone(), &topology.faces, &xyz, &topology.outside)? {
                if let Some(word) = traced.provisional {
                    provisional.push((rims.len(), word));
                }
                rims.push(traced.rim);
            }
        }
        Ok(Analysis {
            provisional,
            tube_size: topology.tube_size,
            hexagons: topology.faces.len(),
            rims,
            mesh_degrees: topology.mesh.mesh_degrees.clone(),
            outside: topology.outside.clone(),
        })
    }
}

#[cfg(test)]
#[path = "../tests/common/mod.rs"]
mod common;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::xyz::{Atom, Frames};
    use std::{
        fs::File,
        io::{BufRead, BufReader},
    };

    #[test]
    fn tube_size_keeps_fused_pentagon_and_excludes_branched_chains() {
        let mut graph = vec![Neighbors::default(); 32];
        // A larger disconnected cycle without any hexagon is ineligible.
        for i in 0..11 {
            connect(&mut graph, i, (i + 1) % 11).unwrap();
        }
        assert_eq!(tube_size(&graph, &hexagons(&graph, None)), 0);
        for start in [11, 17] {
            for i in 0..6 {
                connect(&mut graph, start + i, start + (i + 1) % 6).unwrap();
            }
        }
        // Fused pentagon 17–23–24–25–18 shares an edge with the second
        // hexagon. The other hexagon and the branched tail do not count.
        for (u, v) in [
            (17, 23),
            (23, 24),
            (24, 25),
            (25, 18),
            (24, 26),
            (26, 27),
            (27, 28),
            (27, 29),
        ] {
            connect(&mut graph, u, v).unwrap();
        }
        assert_eq!(tube_size(&graph, &hexagons(&graph, None)), 9);
        // Even when reached from a hexagon, the 11-cycle is a separate
        // block with no witness edge. Reverse a face traversal to put its
        // witness on a DFS back edge instead of the first tree edge.
        connect(&mut graph, 0, 11).unwrap();
        let mut faces = hexagons(&graph, None);
        faces.last_mut().unwrap()[1..].reverse();
        assert_eq!(tube_size(&graph, &faces), 9);
    }

    #[test]
    fn tube_size_excludes_pendant_rings_even_if_they_are_hexagons() {
        let mut graph = vec![Neighbors::default(); 17];
        for start in [0, 11] {
            for i in 0..6 {
                connect(&mut graph, start + i, start + (i + 1) % 6).unwrap();
            }
        }
        // A triangle sharing vertex 0, a triangle on a single bond like
        // growth.dump frame 496384, and a hexagon on another single bond.
        for (u, v) in [
            (0, 6),
            (6, 7),
            (7, 0),
            (2, 8),
            (8, 9),
            (9, 10),
            (10, 8),
            (4, 11),
        ] {
            connect(&mut graph, u, v).unwrap();
        }
        let faces = hexagons(&graph, None);
        assert_eq!(faces.len(), 2);
        assert_eq!(tube_size(&graph, &faces), 6);
    }

    #[test]
    fn tube_size_tracks_nonmesh_bonds_in_the_cached_topology() {
        let mut frame = Frame {
            timestep: None,
            cell: [None; 3],
            atoms: (0..6)
                .map(|i| {
                    let a = f64::from(i) * std::f64::consts::FRAC_PI_3;
                    Atom {
                        species: "C".into(),
                        pos: [a.cos(), a.sin(), 0.],
                    }
                })
                .collect(),
        };
        // A carbon and an iron directly above adjacent hexagon atoms.
        for (i, species) in ["C", "Fe"].into_iter().enumerate() {
            let [x, y, _] = frame.atoms[i].pos;
            frame.atoms.push(Atom {
                species: species.into(),
                pos: [x, y, 1.],
            });
        }
        let mut analyzer = Analyzer::default();
        for (species, expected) in [("Fe", 6), ("C", 8), ("C", 8), ("Fe", 6)] {
            frame.atoms[7].species = species.into();
            let analysis = analyzer.analyze(&frame, 1.1).unwrap();
            assert_eq!(analysis.hexagons, 1);
            assert_eq!(analysis.tube_size(), expected);
        }
    }

    #[test]
    fn four_outer_groups_invalidate_the_whole_rim() {
        let runs = vec![5, 1, 1, 1, 5, 1, 1, 1];
        let edge = Edge::from_labels(&[0, 3, 2, 1, 0, 3, 2, 1]).unwrap();
        let trace = Trace::from_mesh(edge, runs, (1..=16).collect());
        let Rim::FourOuter { groups } = &trace.rim else {
            panic!("expected four_outer");
        };
        assert_eq!(groups, &[[2, 3, 4, 5], [10, 11, 12, 13]]);
        let analysis = Analysis {
            provisional: vec![(0, trace.provisional.unwrap())],
            tube_size: 16,
            hexagons: 8,
            rims: vec![trace.rim],
            mesh_degrees: Vec::new(),
            outside: Vec::new(),
        };
        let report = analysis.edge_report(0).unwrap();
        assert!(!report.valid());
        assert_eq!(report.string, None);
        assert_eq!(report.atoms, AtomCounts::default());
        assert_eq!(report.klein, AtomCounts::default());
        assert_eq!(report.length(), 8);
        assert!(analysis.outer_edge_check(0).is_none());
        assert!(analysis.rim_atoms(0).is_none());
    }

    #[test]
    fn outer_sum_checks_the_word_against_the_mesh() {
        let mut analysis = Analysis {
            provisional: Vec::new(),
            tube_size: 8,
            hexagons: 4,
            rims: vec![Rim::Valid {
                edge: Edge::from_labels(&[0, 1, 0, 1]).unwrap(),
                runs: vec![3, 1, 3, 1],
                atoms: (1..=8).collect(),
            }],
            mesh_degrees: vec![3, 2, 2, 3, 3, 2, 2, 3, 0, 0],
            outside: vec![Neighbors::default(); 10],
        };
        let counts = analysis.outer_edge_check(0).unwrap();
        assert_eq!(counts.other_outer_atoms, 0);
        assert_eq!(counts.motif_sum(), 4);
        assert_eq!(counts.difference(), 0);
        assert!(analysis.outer_edge_check(1).is_none());
        // A direct carbon is reported only at the outer position.
        connect(&mut analysis.outside, 0, 8).unwrap();
        connect(&mut analysis.outside, 1, 9).unwrap();
        let sites = analysis.rim_atoms(0).unwrap();
        assert!(sites[0].attached_rows.is_empty());
        assert_eq!(sites[1].attached_rows, [10]);
        assert_eq!(sites[1].klein, Some(KleinType::Armchair));
        assert!(analysis.rim_atoms(1).is_none());
        // Simulate an inconsistent measurement while keeping the word fixed.
        analysis.mesh_degrees[1] = 3;
        assert!(analysis.rim_atoms(0).is_none());
        let changed = analysis.outer_edge_check(0).unwrap();
        assert_eq!(changed.outer_edge_atoms, 3);
        assert_eq!(changed.difference(), -1);
    }

    #[test]
    fn rejects_chords_and_shared_vertices_without_a_shared_bond() {
        let mut adj = vec![Neighbors::default(); 6];
        for (i, row) in adj.iter_mut().enumerate() {
            row.push((i + 5) % 6);
            row.push((i + 1) % 6);
        }
        assert_eq!(hexagons(&adj, None), [[0, 1, 2, 3, 4, 5]]);
        adj[0].push(3);
        adj[3].push(0);
        assert!(hexagons(&adj, None).is_empty());
        let faces = [[0, 1, 2, 3, 4, 5], [0, 6, 7, 8, 9, 10]];
        let mut graph = vec![Neighbors::default(); 11];
        for face in &faces {
            for i in 0..6 {
                connect(&mut graph, face[i], face[(i + 1) % 6]).unwrap();
            }
        }
        assert!(matches!(
            boundaries(&faces, &mut graph),
            Err("nonmanifold_hexagons")
        ));
    }

    #[test]
    fn local_search_matches_fresh_dfs_for_insertions_deletions_and_chords() {
        // Two disjoint six-rings. The edge 2--3 is as far from root 0
        // as a cycle edge can be. Vertex 12 is an external neighbor.
        let mut graph = vec![Neighbors::default(); 13];
        for base in [0, 6] {
            for i in 0..6 {
                connect(&mut graph, base + i, base + (i + 1) % 6).unwrap();
            }
        }
        let mut previous = None;
        for change in [
            None,
            Some((2, 3)),
            Some((2, 4)),
            Some((3, 12)),
            Some((7, 11)),
            None,
        ] {
            let mut adj = graph.clone();
            if let Some((a, b)) = change {
                if adj[a].contains(&b) {
                    for (u, v) in [(a, b), (b, a)] {
                        let old = adj[u];
                        adj[u] = Neighbors::default();
                        for &w in &old {
                            if w != v {
                                adj[u].push(w);
                            }
                        }
                    }
                } else {
                    connect(&mut adj, a, b).unwrap();
                }
            }
            let faces = hexagons(&adj, previous.as_ref());
            assert_eq!(faces, hexagons(&adj, None));
            let mut outside = adj.clone();
            let mesh = boundaries(&faces, &mut outside).unwrap();
            let tube_size = tube_size(&adj, &faces);
            previous = Some(Topology {
                bonds: adj,
                faces,
                tube_size,
                mesh,
                outside,
            });
        }
    }

    #[test]
    fn strict_cutoff_and_periodic_network() {
        let mut frame = Frame {
            timestep: None,
            cell: [Some(6.), None, None],
            atoms: (0..4)
                .map(|i| Atom {
                    species: "C".into(),
                    pos: [1.5 * f64::from(i), 0., 0.],
                })
                .collect(),
        };
        assert!(
            bonds(&frame, 1.5)
                .unwrap()
                .0
                .iter()
                .all(|row| row.is_empty())
        );
        assert_eq!(bonds(&frame, 1.6).unwrap_err(), "periodic_network");
        assert_eq!(bonds(&frame, 3.).unwrap_err(), "invalid_cutoff_or_cell");
        frame.cell = [None; 3];
        assert_eq!(&*bonds(&frame, 1.6).unwrap().0[0], &[1]);
    }

    #[test]
    #[ignore = "compares the computed graph with the c_coord column in dump.xyz"]
    fn check_coordination() {
        let input = || BufReader::new(File::open(common::asset("dump.xyz")).unwrap());
        // Read c_coord separately so detection has no access to the reference values.
        let mut lines = input().lines();
        let mut total = 0;
        for (i, frame) in Frames::new(input()).enumerate() {
            let frame = frame.unwrap();
            let (adj, _) = bonds(&frame, 1.85).unwrap();
            lines.next().unwrap().unwrap();
            let header = lines.next().unwrap().unwrap();
            assert!(header.contains(":c_coord:R:1 "));
            for (j, a) in frame.atoms.iter().enumerate() {
                let row = lines.next().unwrap().unwrap();
                if a.species == "C" {
                    let reference: f64 =
                        row.split_whitespace().next_back().unwrap().parse().unwrap();
                    assert_eq!(adj[j].len() as f64, reference, "frame {i}, row {}", j + 1);
                    total += 1;
                }
            }
        }
        assert_eq!(total, 3_050_305);
    }
}
