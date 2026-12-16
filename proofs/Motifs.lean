import AtomTypes

/-!
A motif is a maximal group of consecutive rim atoms with the same
mesh degree. Outer atoms have degree 2 and inner atoms have degree 3.
For grouping, cut the circuit wherever the mesh degree changes. Keep
each atom's original position to restore the order at the canonical cut.
-/

namespace SWCNT.Motifs

open Atoms

abbrev Atom := Nat × Nat -- (mesh degree, position in the rim circuit)

/-- The `ids` of a group are zero-based rim positions. The theorem
`motif_input_positions` maps these back to positions in the input frame. -/
structure Group where
  degree : Nat
  ids : List Nat
  deriving DecidableEq, Repr

def expand (g : Group) : List Atom := g.ids.map (g.degree, ·)

def prepend (a : Atom) : List Group → List Group
  | [] => [⟨a.1, [a.2]⟩]
  | g :: gs =>
    if a.1 = g.degree then ⟨a.1, a.2 :: g.ids⟩ :: gs
    else ⟨a.1, [a.2]⟩ :: g :: gs

def groups (xs : List Atom) : List Group := xs.foldr prepend []

/-- A cut between different mesh degrees preserves the entire motif at each end. -/
def Cut (xs : List Atom) : Prop :=
  (xs.map Prod.fst).head? ≠ (xs.map Prod.fst).getLast?

/-- All groups are nonempty and each differs in degree from its successor. -/
def Separated : List Group → Prop
  | [] => True
  | g :: gs => g.ids ≠ [] ∧ (gs.map Group.degree).head? ≠ some g.degree ∧ Separated gs

/-- Recover every degree and index, in order. -/
theorem coverage (xs : List Atom) : (groups xs).flatMap expand = xs := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    change (prepend a (groups xs)).flatMap expand = a :: xs
    cases he : groups xs with
    | nil => simp [he] at ih; simp [prepend, expand, ← ih]
    | cons g gs =>
      rw [he, List.flatMap_cons] at ih
      rw [← ih, prepend]
      split <;> simp_all [expand] <;> grind

theorem separated (xs : List Atom) : Separated (groups xs) := by
  induction xs with
  | nil => exact True.intro
  | cons a xs ih =>
    change Separated (prepend a (groups xs))
    cases he : groups xs with
    | nil => simp [prepend, Separated]
    | cons g gs =>
      rw [he] at ih
      rw [prepend]
      split <;> simp_all [Separated, ne_comm]

private theorem end_degrees (ys : List Atom) :
    ((groups ys).map Group.degree).head? = (ys.map Prod.fst).head? ∧
    ((groups ys).map Group.degree).getLast? = (ys.map Prod.fst).getLast? := by
  induction ys with
  | nil => exact ⟨rfl, rfl⟩
  | cons a ys ih =>
    unfold groups at *
    rw [List.foldr_cons]
    cases he : List.foldr prepend [] ys with
    | nil =>
      rw [he] at ih
      simp [prepend, List.getLast?_cons, ← ih.2]
    | cons g gs =>
      rw [he] at ih
      rw [prepend]
      split <;> simp [List.getLast?_cons, ← ih.2] <;> grind

/-- Neighboring groups differ across the cut too. -/
theorem seam (xs : List Atom) (hc : Cut xs) :
    ((groups xs).map Group.degree).head? ≠ ((groups xs).map Group.degree).getLast? := by
  rw [(end_degrees xs).1, (end_degrees xs).2]
  exact hc

/-- Each position in a group identifies an atom of that mesh degree. -/
theorem homogeneous {xs : List Atom} {g : Group} (hg : g ∈ groups xs)
    {i : Nat} (hi : i ∈ g.ids) : (g.degree, i) ∈ xs := by
  rw [← coverage xs]
  exact List.mem_flatMap.mpr ⟨g, hg, List.mem_map.mpr ⟨i, hi, rfl⟩⟩

/-- After any cyclic cut, the combined motif lists contain each rim
position exactly once and no other positions. -/
theorem every_once {ds : List Nat} {xs ys : List Atom} (cut : ds.zipIdx = xs ++ ys) (i : Nat) :
    ((groups (ys ++ xs)).flatMap Group.ids).count i = if i < ds.length then 1 else 0 := by
  have ids : (groups (ys ++ xs)).flatMap Group.ids = (ys ++ xs).map Prod.snd := by
    have := congrArg (List.map Prod.snd) (coverage (ys ++ xs))
    simpa [List.map_flatMap, expand, Function.comp_def] using this
  rw [ids, List.map_append, List.count_append, Nat.add_comm, ← List.count_append,
    ← List.map_append, ← cut, List.zipIdx_map_snd, ← List.range_eq_range']
  simp only [List.nodup_range.count, List.mem_range]

private theorem degree_change_exists (a : Atom) (xs : List Atom)
    (diff : ∃ b ∈ xs, a.1 ≠ b.1) :
    ∃ p u v q, a :: xs = p ++ u :: v :: q ∧ u.1 ≠ v.1 := by
  induction xs generalizing a with
  | nil => simp at diff
  | cons x xs ih =>
    by_cases h : a.1 = x.1
    · obtain ⟨b, hb, hd⟩ := diff
      have hb' : b ∈ xs := (List.mem_cons.mp hb).resolve_left (by rintro rfl; contradiction)
      obtain ⟨p, u, v, q, he, hu⟩ := ih x ⟨b, hb', h ▸ hd⟩
      exact ⟨a :: p, u, v, q, by rw [he]; rfl, hu⟩
    · exact ⟨[], a, x, xs, rfl, h⟩

theorem cut_exists (xs : List Atom) (h₂ : 2 ∈ xs.map Prod.fst) (h₃ : 3 ∈ xs.map Prod.fst) :
    ∃ p q, xs = p ++ q ∧ Cut (q ++ p) := by
  cases xs with
  | nil => simp at h₂
  | cons a xs =>
    have diff : ∃ b ∈ xs, a.1 ≠ b.1 := by
      simp only [List.map_cons, List.mem_cons, List.mem_map] at h₂ h₃
      by_cases h : a.1 = 2
      · obtain ⟨b, hb, e⟩ := h₃.resolve_left (by omega)
        exact ⟨b, hb, by omega⟩
      · obtain ⟨b, hb, e⟩ := h₂.resolve_left (by omega)
        exact ⟨b, hb, by omega⟩
    obtain ⟨p, u, v, q, he, hu⟩ := degree_change_exists a xs diff
    refine ⟨p ++ [u], v :: q, by simp [he], ?_⟩
    rw [← List.append_assoc, Cut, List.map_append, List.map_singleton, List.getLast?_concat]
    simp [Ne.symm hu]

/-- For a fixed degree, sum the lengths of its motifs. -/
def total (d : Nat) (gs : List Group) :=
  (gs.map fun g => if g.degree = d then g.ids.length else 0).sum

theorem accounting (xs : List Atom) (d : Nat) :
    total d (groups xs) = (xs.map Prod.fst).count d := by
  have h := congrArg (fun ys => (ys.map Prod.fst).count d) (coverage xs)
  simpa [List.map_flatMap, List.count_flatMap, expand, Function.comp_def,
    List.map_const', List.count_replicate, total] using h

/-- For every legal balanced rim with L lattice steps there are L outer
atoms and L inner atoms, independently of the cut. -/
theorem equal_totals (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys) :
    total 2 (groups (ys ++ xs)) = s.length ∧ total 3 (groups (ys ++ xs)) = s.length := by
  have ht (d : Nat) : total d (groups (ys ++ xs)) = (rimDegrees s).count d := by
    rw [accounting, List.map_append, List.count_append, Nat.add_comm, ← List.count_append,
      ← List.map_append, ← cut, List.zipIdx_map_fst]
  have h := (degree_counts _ hl ((Rim.balanced _).mp hb)).2
  rw [ht, ht]
  simpa [rimDegrees, decode_length] using h

theorem balanced_cut (s : Edge) (hn : 0 < s.length)
    (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0) :
    ∃ xs ys, (rimDegrees s).zipIdx = xs ++ ys ∧ Cut (ys ++ xs) := by
  have h := (degree_counts _ hl ((Rim.balanced _).mp hb)).2
  rw [decode_length] at h
  apply cut_exists
  all_goals rw [List.zipIdx_map_fst, rimDegrees, ← List.count_pos_iff]; omega

/-- Prepending more atoms can change the first group only. -/
private theorem prepend_preserves_tail {g : Group} {xs : List Atom} {gs : List Group}
    (h : groups xs = g :: gs) (pre : List Atom) :
    ∃ h rest, groups (pre ++ xs) = h :: (rest ++ gs) := by
  induction pre with
  | nil => exact ⟨g, [], h⟩
  | cons b pre ih =>
    obtain ⟨j, rest, hj⟩ := ih
    change ∃ h rest, prepend b (groups (pre ++ xs)) = h :: (rest ++ gs)
    rw [hj, prepend]
    split
    · exact ⟨_, rest, rfl⟩
    · exact ⟨_, j :: rest, rfl⟩

/-- Consecutive atoms of mesh degree d bounded on both sides by atoms
of a different mesh degree form one complete motif. -/
theorem whole (d e l r : Nat) (hne : d ≠ e) (ids : List Nat) (hp : ids ≠ [])
    (pre post : List Atom) :
    let g : Group := ⟨d, ids⟩
    g ∈ groups (pre ++ (e,l) :: (expand g ++ (e,r) :: post)) := by
  have head : ∃ js gs, groups ((e,r) :: post) = ⟨e,js⟩ :: gs := by
    change ∃ js gs, prepend (e,r) (groups post) = _
    cases groups post with
    | nil => exact ⟨[r], [], rfl⟩
    | cons h hs =>
      rw [prepend]
      split <;> exact ⟨_, _, rfl⟩
  obtain ⟨js, gs, hh⟩ := head
  have h : groups (expand ⟨d,ids⟩ ++ (e,r) :: post) =
      ⟨d,ids⟩ :: ⟨e,js⟩ :: gs := by
    induction ids with
    | nil => contradiction
    | cons i ids ih =>
      change prepend (d,i) (groups (expand ⟨d,ids⟩ ++ (e,r) :: post)) = _
      by_cases empty : ids = []
      · subst ids
        simp [expand, hh, prepend, hne]
      · rw [ih empty]; simp [prepend]
  have h' : groups ((e,l) :: (expand ⟨d,ids⟩ ++ (e,r) :: post)) =
      ⟨e,[l]⟩ :: ⟨d,ids⟩ :: ⟨e,js⟩ :: gs := by
    change prepend (e,l) (groups (expand ⟨d,ids⟩ ++ (e,r) :: post)) = _
    rw [h]; simp [prepend, Ne.symm hne]
  obtain ⟨_, _, he⟩ := prepend_preserves_tail h' pre
  simp [he]

/-- The constructors twofoldRun and threefoldRun classify longer outer
and inner motifs, respectively. Their sizes count atoms in the motif. -/
inductive Motif where
  | zigzagSite | armchairPair | protrudingHexagon | twofoldRun
  | antiZigzagSite | antiArmchairPair | recessedHexagon | threefoldRun
  deriving DecidableEq, Repr

open Motif

def forBlock : Nat → Nat → Option Motif
  | 2, 1 => some zigzagSite
  | 2, 2 => some armchairPair
  | 2, 3 => some protrudingHexagon
  | 2, _n+4 => some twofoldRun
  | 3, 1 => some antiZigzagSite
  | 3, 2 => some antiArmchairPair
  | 3, 3 => some recessedHexagon
  | 3, _n+4 => some threefoldRun
  | _, _ => none

/-- Count each occurrence of a motif once, regardless of its size. -/
def motifCount (m : Motif) (gs : List Group) : Nat :=
  (gs.map fun g => forBlock g.degree g.ids.length).count (some m)

/-- Count all atoms in outer motifs of size four or more. -/
def longOuterAtoms (gs : List Group) : Nat :=
  (gs.map fun g => if forBlock g.degree g.ids.length = some twofoldRun
                    then g.ids.length else 0).sum

private theorem outer_motif_weight (d n : Nat) :
    (if forBlock d n = some zigzagSite then 1 else 0) +
    2 * (if forBlock d n = some armchairPair then 1 else 0) +
    3 * (if forBlock d n = some protrudingHexagon then 1 else 0) +
    (if forBlock d n = some twofoldRun then n else 0) = (if d = 2 then n else 0) := by
  match d with
  | 0 | 1 | _+4 => simp [forBlock]
  | 2 | 3 =>
    match n with
    | 0 | 1 | 2 | 3 | _+4 => simp [forBlock]

/-- Each outer motif contributes its number of atoms. This identity
also applies to one motif with no balance assumption. -/
theorem weighted_outer (gs : List Group) :
    motifCount zigzagSite gs + 2 * motifCount armchairPair gs +
      3 * motifCount protrudingHexagon gs + longOuterAtoms gs = total 2 gs := by
  induction gs with
  | nil => rfl
  | cons g gs ih =>
    have := outer_motif_weight g.degree g.ids.length
    simp only [motifCount, longOuterAtoms, total, List.map_cons, List.count_cons,
      beq_iff_eq, List.sum_cons] at ih ⊢
    omega

theorem inner_contributes_zero (g : Group) (h : g.degree = 3) :
    motifCount zigzagSite [g] + 2 * motifCount armchairPair [g] +
      3 * motifCount protrudingHexagon [g] + longOuterAtoms [g] = 0 := by
  rw [weighted_outer]
  simp [total, h]

/-- For a balanced edge configuration with legal runs, the weighted sum
of outer motifs gives L outer atoms after any cut between motifs. -/
theorem weighted_outer_rim (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys) :
    let gs := groups (ys ++ xs)
    motifCount zigzagSite gs + 2 * motifCount armchairPair gs +
      3 * motifCount protrudingHexagon gs + longOuterAtoms gs = s.length :=
  (weighted_outer _).trans (equal_totals s hl hb cut).1

theorem long_outer_zero_iff (gs : List Group) :
    longOuterAtoms gs = 0 ↔ motifCount twofoldRun gs = 0 := by
  induction gs with
  | nil => rfl
  | cons g gs ih =>
    simp only [motifCount, longOuterAtoms, List.map_cons, List.count_cons,
      beq_iff_eq, List.sum_cons] at ih ⊢
    split
    · next h =>
      have hn : g.ids.length ≠ 0 := by
        intro hz
        rw [hz] at h
        unfold forBlock at h
        split at h <;> contradiction
      omega
    · omega

/-- The weighted Z, A and H counts give L precisely when no longer
outer motif occurs. Inner motif sizes are unrestricted. -/
theorem three_outer_iff (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys) :
    let gs := groups (ys ++ xs)
    motifCount zigzagSite gs + 2 * motifCount armchairPair gs +
      3 * motifCount protrudingHexagon gs = s.length ↔ motifCount twofoldRun gs = 0 := by
  dsimp only
  rw [← long_outer_zero_iff]
  have h := weighted_outer_rim s hl hb cut
  dsimp only at h
  omega

theorem three_outer_formula (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys)
    (short : motifCount twofoldRun (groups (ys ++ xs)) = 0) :
    let gs := groups (ys ++ xs)
    motifCount zigzagSite gs + 2 * motifCount armchairPair gs +
      3 * motifCount protrudingHexagon gs = s.length :=
  (three_outer_iff s hl hb cut).mpr short

/-- The final inner atom starts the next run. For k ≥ 2 the k−1 outer
atoms in between form one motif. Four exposed sides give a protruding
hexagon with three outer atoms and two bonds between them. -/
theorem twofold (k : Nat) (hk : 1 ≤ k ∧ k ≤ 5) :
    (forBlock 2 (k-1) = none ↔ k = 1) ∧
    (forBlock 2 (k-1) = some zigzagSite ↔ block k ++ [3] = [3,2,3]) ∧
    (forBlock 2 (k-1) = some armchairPair ↔ block k ++ [3] = [3,2,2,3]) ∧
    (forBlock 2 (k-1) = some protrudingHexagon ↔ block k ++ [3] = [3,2,2,2,3]) ∧
    (forBlock 2 (k-1) = some protrudingHexagon ↔ k = 4) ∧
    (forBlock 2 (k-1) = some twofoldRun ↔ k = 5) := by
  have : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 := by omega
  rcases this with rfl | rfl | rfl | rfl | rfl <;> decide

open Atoms.Kind

/-- Both inner and outer atoms have motifs. Only outer atoms receive labels. -/
def Motif.atomKind : Motif → Option Kind
  | zigzagSite => some zigzag
  | armchairPair => some armchair
  | protrudingHexagon => some hexagon
  | twofoldRun => some other
  | antiZigzagSite | antiArmchairPair | recessedHexagon | threefoldRun => none

theorem motif_labels (n : Nat) (hn : 0 < n) :
    (forBlock 2 n).map Motif.atomKind = some (classify 2 n) ∧
    (forBlock 3 n).map Motif.atomKind = some none := by
  match n with
  | 0 => omega
  | 1 | 2 | 3 | _+4 => exact ⟨rfl, rfl⟩

/-- Each tuple has the motif name, the optional atom labels and the
number of internal bonds. A recessed hexagon retains all three records. -/
def signature (d e n : Nat) :=
  (forBlock d n, List.replicate n (classify d n), pairsTo d e (List.replicate n d))

theorem short_motifs :
    signature 2 3 1 = (some zigzagSite, [some zigzag], 0) ∧
    signature 2 3 2 = (some armchairPair, [some armchair, some armchair], 1) ∧
    signature 2 3 3 = (some protrudingHexagon, [some hexagon, some hexagon, some hexagon], 2) ∧
    signature 3 2 1 = (some antiZigzagSite, [none], 0) ∧
    signature 3 2 2 = (some antiArmchairPair, [none, none], 1) ∧
    signature 3 2 3 = (some recessedHexagon, [none, none, none], 2) := by
  exact ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩

-- A cut after position 0 keeps the anti-armchair pair together.
example : groups [(2,1), (2,2), (3,3), (3,0)] =
    [⟨2,[1,2]⟩, ⟨3,[3,0]⟩] := by decide

/-- Preserve each atom's mesh degree and original position, including
inner atoms and atoms in motifs that cross the canonical cut. -/
structure Assignment where
  atom : Atom
  size : Nat
  kind : Option Kind
  deriving DecidableEq, Repr

def assignGroup (g : Group) : List Assignment :=
  g.ids.map fun i => ⟨(g.degree, i), g.ids.length, classify g.degree g.ids.length⟩

def assignments (xs : List Atom) := (groups xs).flatMap assignGroup

/-- Each rim atom receives a record. Its mesh degree and the complete
motif size determine its optional atom label. -/
theorem assigned_iff (xs : List Atom) (a : Assignment) :
    a ∈ assignments xs ↔ ∃ g ∈ groups xs, a.atom.2 ∈ g.ids ∧ a.atom.1 = g.degree ∧
      a.size = g.ids.length ∧ a.kind = classify g.degree g.ids.length := by
  simp only [assignments, List.mem_flatMap, assignGroup, List.mem_map]
  constructor
  · rintro ⟨g, hg, i, hi, rfl⟩
    exact ⟨g, hg, hi, rfl, rfl, rfl⟩
  · rintro ⟨g, hg, hi, hd, hn, hk⟩
    exact ⟨g, hg, _, hi, by rw [← hk, ← hd, ← hn]⟩

theorem assignment_coverage (xs : List Atom) :
    (assignments xs).map Assignment.atom = xs := by
  simp only [assignments, List.map_flatMap, assignGroup, List.map_map, Function.comp_def]
  exact coverage xs

theorem assignment_length (xs : List Atom) : (assignments xs).length = xs.length := by
  simpa using congrArg List.length (assignment_coverage xs)

theorem one_per_atom (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys) :
    (assignments (ys ++ xs)).length = 2 * s.length := by
  rw [assignment_length, List.length_append, Nat.add_comm, ← List.length_append, ← cut,
    List.length_zipIdx, (length_test s hl).mpr hb]

/-- At every cyclic cut the output positions permute the original range,
including the positions of all inner atoms. -/
theorem assignment_indices {ds : List Nat} {xs ys : List Atom} (cut : ds.zipIdx = xs ++ ys) :
    ((assignments (ys ++ xs)).map (fun a => a.atom.2)).Perm (List.range ds.length) := by
  have he (ts : List Atom) :
      (assignments ts).map (fun a => a.atom.2) = ts.map Prod.snd := by
    simpa [List.map_map, Function.comp_def] using
      congrArg (List.map Prod.snd) (assignment_coverage ts)
  rw [he, List.range_eq_range', ← List.zipIdx_map_snd, cut]
  exact List.perm_append_comm.map _

/-- The list `rows` gives the input position for each rim atom. Mapping
rim positions back to input positions gives a permutation of this list.
The range proof above ensures each lookup succeeds. -/
theorem motif_input_positions {ds rows : List Nat} {xs ys : List Atom} (cut : ds.zipIdx = xs ++ ys)
    (hlen : ds.length = rows.length) :
    ((assignments (ys ++ xs)).map (fun a => rows[a.atom.2]?.getD 0)).Perm rows := by
  have h := (assignment_indices cut).map (fun i => rows[i]?.getD 0)
  rw [hlen] at h
  have he : (List.range rows.length).map (fun i => rows[i]?.getD 0) = rows := by
    apply List.ext_getElem (by simp)
    intro i _ hi
    rw [List.getElem_map, List.getElem_range, List.getElem?_eq_getElem hi]
    rfl
  rw [he, List.map_map] at h
  exact h

/-- A boundary between unequal degrees prevents a merge across the join. -/
private theorem groups_append (xs ys : List Atom)
    (diff : (xs.map Prod.fst).getLast? ≠ (ys.map Prod.fst).head?) :
    groups (xs ++ ys) = groups xs ++ groups ys := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    change prepend a (groups (xs ++ ys)) = prepend a (groups xs) ++ groups ys
    cases xs with
    | nil =>
      rw [List.nil_append]
      rw [← (end_degrees ys).1] at diff
      cases he : groups ys with
      | nil => rfl
      | cons g gs =>
        rw [he] at diff
        simp at diff
        simp [show groups [] = [] by rfl, prepend, diff]
    | cons b bs =>
      have hd : ((b :: bs).map Prod.fst).getLast? ≠ (ys.map Prod.fst).head? := by
        rw [List.map_cons, List.getLast?_cons_of_ne_nil (by simp)] at diff
        exact diff
      rw [ih hd]
      cases he : groups (b :: bs) with
      | nil =>
        have := coverage (b :: bs)
        simp [he] at this
      | cons g gs =>
        simp only [List.cons_append, prepend]
        split <;> rfl

theorem assignments_append (xs ys : List Atom) (hc : Cut (ys ++ xs)) :
    assignments (xs ++ ys) = assignments xs ++ assignments ys := by
  cases xs with
  | nil => rfl
  | cons a xs =>
    cases ys with
    | nil => simp [show assignments [] = [] by rfl]
    | cons b ys =>
      have diff : ((a :: xs).map Prod.fst).getLast? ≠ ((b :: ys).map Prod.fst).head? := by
        rw [Cut, List.map_append, List.head?_append, List.getLast?_append] at hc
        simpa [List.getLast?_cons, ne_comm] using hc
      rw [assignments, groups_append _ _ diff, List.flatMap_append]
      rfl

/-- Two valid cuts differ only by a rotation of the complete assignments,
including atom identity, mesh degree, motif size and classification. -/
theorem recut (xs ys : List Atom) (h : Cut (xs ++ ys)) (h' : Cut (ys ++ xs)) :
    assignments (ys ++ xs) =
      (assignments (xs ++ ys)).drop xs.length ++ (assignments (xs ++ ys)).take xs.length := by
  rw [assignments_append _ _ h, assignments_append _ _ h', ← assignment_length xs,
    List.drop_left, List.take_left]

theorem relabel_assignments (s : Edge) (r : Label) (k : Nat) :
    let cutAt := fun ds : List Nat => ds.zipIdx.drop k ++ ds.zipIdx.take k
    assignments (cutAt (rimDegrees (relabel r s))) = assignments (cutAt (rimDegrees s)) := by
  rw [relabel_degrees]

/-- After grouping at a change of mesh degree, the analyzer rotates the
records back to the canonical cut by the number of skipped atoms. -/
def restored (xs ys : List Atom) : List Assignment :=
  let sites := assignments (ys ++ xs)
  let splitAt := sites.length - xs.length
  sites.drop splitAt ++ sites.take splitAt

theorem restore_order (xs ys : List Atom) :
    (restored xs ys).map Assignment.atom = xs ++ ys := by
  simp only [restored, assignment_length, List.length_append, Nat.add_sub_cancel,
    List.map_append, List.map_drop, List.map_take, assignment_coverage,
    List.drop_left, List.take_left]

theorem restored_perm (xs ys : List Atom) :
    (restored xs ys).Perm (assignments (ys ++ xs)) := by
  unfold restored
  dsimp only
  exact List.perm_append_comm.trans (by rw [List.take_append_drop])

/-- After labeling, each distinct input position on the rim appears
once. No atom outside the rim enters the list. -/
theorem input_position_once {ds rows : List Nat} {xs ys : List Atom} (cut : ds.zipIdx = xs ++ ys)
    (hlen : ds.length = rows.length) (distinct : rows.Nodup) (id : Nat) :
    ((restored xs ys).map (fun a => rows[a.atom.2]?.getD 0)).count id =
      if id ∈ rows then 1 else 0 := by
  have h := (restored_perm xs ys).map (fun a => rows[a.atom.2]?.getD 0)
  rw [h.count_eq, (motif_input_positions cut hlen).count_eq, distinct.count]

/-- The output record in position i holds the original degree and index
and the optional label associated with its sole complete motif. -/
theorem restored_site {ds : List Nat} {xs ys : List Atom} (cut : ds.zipIdx = xs ++ ys)
    {i : Nat} (hi : i < ds.length) (valid : ds[i] = 2 ∨ ds[i] = 3) :
    ∃ a, (restored xs ys)[i]? = some a ∧ a.atom = (ds[i], i) ∧
      ∃ g ∈ groups (ys ++ xs), i ∈ g.ids ∧ g.degree = ds[i] ∧ a.size = g.ids.length ∧
        (forBlock g.degree g.ids.length).map Motif.atomKind = some a.kind := by
  have he := restore_order xs ys
  rw [← cut] at he
  have hlen : i < (restored xs ys).length := by
    have := congrArg List.length he
    simp at this
    omega
  let a := (restored xs ys)[i]
  have hid : a.atom = (ds[i], i) := by
    have := congrArg (fun t => t[i]?) he
    simpa [List.getElem?_map, List.getElem?_eq_getElem hlen, List.getElem?_zipIdx,
      List.getElem?_eq_getElem hi, a] using this
  have ha : a ∈ assignments (ys ++ xs) :=
    (restored_perm xs ys).mem_iff.mp (List.getElem_mem hlen)
  obtain ⟨g, hg, hm, hd, hn, hk⟩ := (assigned_iff _ _).mp ha
  rw [hid] at hm hd
  refine ⟨a, List.getElem?_eq_getElem hlen, hid, g, hg, hm, hd.symm, hn, ?_⟩
  have labels := motif_labels _ (List.length_pos_of_mem hm)
  change ds[i] = g.degree at hd
  rw [hk, ← hd]
  rcases valid with h | h
  · rw [h]; exact labels.1
  · rw [h]; exact labels.2

/-- An atom label is present exactly for mesh degree 2. This includes
the diagnostic label other for longer outer motifs. -/
theorem restored_label {xs ys : List Atom} {a : Assignment} (ha : a ∈ restored xs ys) :
    a.kind.isSome ↔ a.atom.1 = 2 := by
  obtain ⟨g, _, hi, hd, _, hk⟩ :=
    (assigned_iff _ _).mp ((restored_perm xs ys).mem_iff.mp ha)
  rw [hk, hd]
  exact label_iff _ _ (List.length_pos_of_mem hi)

theorem no_threefold_label {xs ys : List Atom} {a : Assignment}
    (ha : a ∈ restored xs ys) (hd : a.atom.1 = 3) : a.kind = none := by
  have := restored_label ha
  cases h : a.kind <;> simp_all

/-- On a balanced legal rim with L lattice steps, all 2L records are
retained. L outer atoms have labels and L inner atoms have none. -/
theorem label_counts (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys) :
    (restored xs ys).countP (fun a => a.kind.isSome) = s.length ∧
    (restored xs ys).countP (fun a => a.kind.isNone) = s.length := by
  have hd : ((restored xs ys).map Assignment.atom).map Prod.fst = rimDegrees s := by
    rw [restore_order, ← cut, List.zipIdx_map_fst]
  have h₂ : (rimDegrees s).count 2 = s.length := by
    simpa [rimDegrees, decode_length] using (degree_counts _ hl ((Rim.balanced _).mp hb)).2.1
  have labeled : (restored xs ys).countP (fun a => a.kind.isSome) = s.length := by
    rw [← h₂, ← hd, List.count_eq_countP, List.countP_map, List.countP_map]
    apply List.countP_congr
    intro a ha
    simpa [Function.comp_def] using restored_label ha
  have len := (restored_perm xs ys).length_eq.trans (one_per_atom s hl hb cut)
  have both := List.length_eq_countP_add_countP (l := restored xs ys) (fun a => a.kind.isSome)
  have none_eq : (fun a : Assignment => decide (¬a.kind.isSome = true)) =
      (fun a => a.kind.isNone) := by
    funext a
    cases a.kind <;> rfl
  rw [none_eq, labeled, len] at both
  exact ⟨labeled, by omega⟩

-- Position zero belongs to the motif crossing the original cut.
example :
    (restored [(3,0)] [(2,1), (2,2), (2,3), (3,4), (3,5)]).map Assignment.kind =
      [none, some hexagon, some hexagon, some hexagon, none, none] := by decide
example :
    (restored [(3,0)] [(2,1), (2,2), (2,3), (2,4), (3,5)]).map Assignment.kind =
      [none, some other, some other, some other, some other, none] := by decide

-- Earlier names for the same statements about input positions.
run_cmd Lean.modifyEnv fun env =>
  env
    |> fun e => Lean.addAlias e `SWCNT.Motifs.assignment_rows ``motif_input_positions
    |> fun e => Lean.addAlias e `SWCNT.Motifs.row_once ``input_position_once

end SWCNT.Motifs
