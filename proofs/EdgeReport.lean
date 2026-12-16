import Klein

/-!
The edge report gives an edge configuration of lattice vector labels
and, for a valid rim, a motif string with one letter per outer motif.
The count columns measure atoms in those motifs. The proofs use X as a
diagnostic for a longer outer motif. The analyzer rejects a dangling
hexagon and reports zero edge length. The X markers in an unwrapped XYZ
file serve a separate purpose, marking ideal rim positions.
-/

namespace SWCNT.EdgeReport

open Motifs Motifs.Motif Atoms

/-! Zigzag sites, armchair pairs and protruding hexagons. Each outer
atom contributes to its base count, including atoms at Klein sites. -/

def motif : Klein.Kind → Motif
  | .zigzag => zigzagSite
  | .armchair => armchairPair
  | .protrudingHexagon => protrudingHexagon

def size : Klein.Kind → Nat
  | .zigzag => 1
  | .armchair => 2
  | .protrudingHexagon => 3

def atoms (k : Klein.Kind) (sites : List Assignment) :=
  (sites.map Assignment.kind).count (some (Klein.base k))

/-- Count Klein sites by outer motif. The list `rows` maps rim positions to
input positions, using the same numbering as the two neighbor lists. -/
def kleinSites (k : Klein.Kind) (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (sites : List Assignment) :=
  (sites.map fun a => Klein.classify carbon mesh (Klein.atomIndex rows a) a).count (some k)

private theorem one_motif_count (k : Klein.Kind) (g : Group) :
    atoms k (assignGroup g) =
      if forBlock g.degree g.ids.length = some (motif k) then size k else 0 := by
  simp only [atoms, assignGroup, List.map_map, Function.comp_def, List.map_const',
    List.count_replicate, beq_iff_eq]
  match g.degree with
  | 0 | 1 | _+4 => simp [classify, forBlock]
  | 2 | 3 =>
    match g.ids.length with
    | 0 | 1 | 2 | 3 | _+4 => cases k <;> rfl

/-- Count both atoms in an armchair pair and all three in a protruding
hexagon. Inner motifs contribute zero to these outer atom counts. -/
theorem atom_count (k : Klein.Kind) (xs ys : List Atom) :
    atoms k (restored xs ys) = size k * motifCount (motif k) (groups (ys ++ xs)) := by
  unfold atoms
  rw [((restored_perm xs ys).map Assignment.kind).count_eq, assignments]
  generalize groups (ys ++ xs) = gs
  induction gs with
  | nil => simp [motifCount]
  | cons g gs ih =>
    have h := one_motif_count k g
    simp only [atoms] at h
    rw [List.flatMap_cons, List.map_append, List.count_append, ih, h]
    simp only [motifCount, List.map_cons, List.count_cons, beq_iff_eq]
    split <;> simp [Nat.mul_add, Nat.add_comm]

def namedLength (sites : List Assignment) :=
  atoms .zigzag sites + atoms .armchair sites + atoms .protrudingHexagon sites

/-- The sum N_A + N_Z + N_H equals L exactly when all outer motifs are
Z, A or H. This places no restriction on inner motifs. -/
theorem named_length_iff (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys) :
    namedLength (restored xs ys) = s.length ↔
      motifCount twofoldRun (groups (ys ++ xs)) = 0 := by
  simp only [namedLength, atom_count, size, motif, Nat.one_mul]
  exact three_outer_iff s hl hb cut

/-- Klein sites form a subset of each outer atom class. A single carbon
bond outside the hexagon mesh suffices for the attachment test. -/
theorem klein_count (k : Klein.Kind) (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (xs ys : List Atom) :
    let sites := restored xs ys
    let attached := fun a => !(Klein.outside carbon mesh (Klein.atomIndex rows a)).isEmpty
    kleinSites k carbon mesh rows sites = atoms k (sites.filter attached) ∧
    kleinSites k carbon mesh rows sites ≤ atoms k sites := by
  dsimp only
  have eq : kleinSites k carbon mesh rows (restored xs ys) =
      atoms k ((restored xs ys).filter fun a =>
        !(Klein.outside carbon mesh (Klein.atomIndex rows a)).isEmpty) := by
    simp only [kleinSites, atoms, List.count_eq_countP, List.countP_map, List.countP_filter]
    apply List.countP_congr
    intro a ha
    simp only [Function.comp_def, beq_iff_eq, Klein.named_iff _ _ _ _ ha,
      Bool.and_eq_true, Bool.not_eq_true', List.isEmpty_eq_false_iff,
      Klein.attached_iff]
    exact ⟨fun h => h.2, fun h => ⟨(restored_label ha).mp (by simp [h.1]), h⟩⟩
  rw [eq]
  exact ⟨rfl, (List.filter_sublist.map Assignment.kind).count_le _⟩

def letter : Option Motif → Option Char
  | some zigzagSite => some 'Z'
  | some armchairPair => some 'A'
  | some protrudingHexagon => some 'H'
  | some twofoldRun => some 'X'
  | _ => none

def code : Klein.Kind → Char
  | .zigzag => 'Z'
  | .armchair => 'A'
  | .protrudingHexagon => 'H'

def motifString (gs : List Group) :=
  gs.filterMap fun g => letter (forBlock g.degree g.ids.length)

/-- Each named outer motif contributes one letter in rim order. -/
theorem letter_count (k : Klein.Kind) (gs : List Group) :
    (motifString gs).count (code k) = motifCount (motif k) gs := by
  rw [motifString, List.count_filterMap, motifCount, List.count_eq_countP, List.countP_map]
  apply List.countP_congr
  intro g _
  simp only [Function.comp_def, beq_iff_eq]
  cases forBlock g.degree g.ids.length with
  | none => cases k <;> decide
  | some m => cases m <;> cases k <;> decide

/-- Each A in the motif string accounts for two atoms and each H for three.
These counts include Klein sites. -/
theorem motif_atom_count (k : Klein.Kind) (xs ys : List Atom) :
    atoms k (restored xs ys) = size k * (motifString (groups (ys ++ xs))).count (code k) := by
  rw [letter_count, atom_count]

/-- Each longer outer motif gives one diagnostic X. -/
theorem other_count (gs : List Group) :
    (motifString gs).count 'X' = motifCount twofoldRun gs := by
  rw [motifString, List.count_filterMap, motifCount, List.count_eq_countP, List.countP_map]
  apply List.countP_congr
  intro g _
  simp only [Function.comp_def, beq_iff_eq]
  cases forBlock g.degree g.ids.length with
  | none => decide
  | some m => cases m <;> decide

/-- Counting every outer atom, including those in longer motifs, gives
the number L of lattice steps in the edge configuration. -/
theorem full_length (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys) :
    namedLength (restored xs ys) + longOuterAtoms (groups (ys ++ xs)) = s.length := by
  simp only [namedLength, atom_count, size, motif, Nat.one_mul]
  exact weighted_outer_rim s hl hb cut

/-- Build the motif string directly from the run lengths kⱼ. A run of
one exposed bond contains only an inner atom and contributes no letter. -/
def runMotifString (ks : List Nat) :=
  ks.filterMap fun k => letter (forBlock 2 (k-1))

private def startsWithInnerAtom (gs : List Group) : Prop :=
  gs = [] ∨ ∃ ids rest, gs = ⟨3,ids⟩ :: rest

private theorem prepend_run (k i : Nat) (hk : 1 ≤ k ∧ k ≤ 5) {gs : List Group}
    (hi : startsWithInnerAtom gs) :
    let more := ((block k).zipIdx i).foldr prepend gs
    startsWithInnerAtom more ∧ motifString more = runMotifString [k] ++ motifString gs := by
  have inner_no_letter (n : Nat) : letter (forBlock 3 n) = none := by
    match n with
    | 0 | 1 | 2 | 3 | _+4 => rfl
  have values : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 := by omega
  rcases hi with rfl | ⟨ids,rest,rfl⟩ <;>
    rcases values with rfl | rfl | rfl | rfl | rfl <;>
    simp [block, List.replicate_succ, prepend, startsWithInnerAtom, motifString,
      runMotifString, inner_no_letter, List.filterMap_cons] <;> rfl

/-- Each run starts at an inner atom. Only inner motifs can cross the
canonical cut. Scanning the runs therefore gives the same motif string
as grouping the rim atoms by mesh degree. -/
theorem run_order (ks : List Nat) (hl : Legal ks) :
    motifString (groups (degrees ks).zipIdx) = runMotifString ks := by
  have aux (i : Nat) :
      let gs := groups ((degrees ks).zipIdx i)
      startsWithInnerAtom gs ∧ motifString gs = runMotifString ks := by
    induction ks generalizing i with
    | nil => exact ⟨.inl rfl, rfl⟩
    | cons k ks ih =>
      obtain ⟨hk, ht⟩ := List.forall_mem_cons.mp hl
      have tail := ih ht (i + (block k).length)
      have step := prepend_run k i hk tail.1
      rw [show degrees (k :: ks) = block k ++ degrees ks from rfl, List.zipIdx_append]
      simp only [groups, List.foldr_append] at step ⊢
      refine ⟨step.1, step.2.trans ?_⟩
      change runMotifString [k] ++ motifString (groups ((degrees ks).zipIdx _)) = _
      rw [tail.2]
      exact (List.filterMap_append (l := [k]) (l' := ks)).symm
  exact (aux 0).2

/-- Recover the number of outer atoms from the motif string. The maximum
run length is five, so each diagnostic X stands for four outer atoms. -/
def width (text : List Char) :=
  text.count 'Z' + 2 * text.count 'A' + 3 * text.count 'H' + 4 * text.count 'X'

theorem motif_width (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0) :
    width (runMotifString (decode s)) = s.length := by
  have count (ks : List Nat) (legal : Legal ks) :
      width (runMotifString ks) + ks.length = ks.sum := by
    induction ks with
    | nil => rfl
    | cons k ks ih =>
      obtain ⟨hk, ht⟩ := List.forall_mem_cons.mp legal
      have one : width (runMotifString [k]) + 1 = k := by
        have values : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 := by omega
        rcases values with rfl | rfl | rfl | rfl | rfl <;> decide
      have tail := ih ht
      rw [show runMotifString (k :: ks) = runMotifString [k] ++ runMotifString ks from
        List.filterMap_append (l := [k]) (l' := ks)]
      simp only [width, List.count_append, List.length_cons, List.sum_cons] at one tail ⊢
      omega
  have := count _ hl
  have := (Rim.balanced _).mp hb
  have := decode_length s
  omega

/-! A dangling hexagon has five consecutive exposed sides. The analyzer
rejects this rim even when it can recover the edge configuration. -/

/-- The fifth exposed side completes a single motif of four outer atoms
bounded at both ends by inner atoms. -/
theorem dangling_hexagon_motif :
    block 5 ++ [3] = [3,2,2,2,2,3] ∧ forBlock 2 4 = some twofoldRun ∧
    classify 2 4 = some .other := by decide

/-- Sum the preceding run lengths to locate the inner atom at the start
of the dangling hexagon. The next four atoms are outer atoms. For the
final run, the trailing 3 represents the first inner atom in the circuit. -/
theorem dangling_hexagon_positions (pre post : List Nat) (hl : Legal pre) :
    ((degrees (pre ++ 5 :: post) ++ [3]).drop pre.sum).take 6 = [3,2,2,2,2,3] := by
  rw [← (degree_totals pre hl).1, show degrees (pre ++ 5 :: post) =
    degrees pre ++ (block 5 ++ degrees post) by simp [degrees],
    List.append_assoc, List.drop_left]
  cases post <;> rfl

/-- Each diagnostic X corresponds to one run of five exposed sides. -/
theorem dangling_hexagon_count (ks : List Nat) (hl : Legal ks) :
    (runMotifString ks).count 'X' = ks.count 5 := by
  rw [runMotifString, List.count_filterMap, List.count_eq_countP]
  apply List.countP_congr
  intro k hk
  have := hl k hk
  have : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 := by omega
  rcases this with rfl | rfl | rfl | rfl | rfl <;> decide

def Supported (ks : List Nat) := ∀ k ∈ ks, k ≤ 4

theorem supported_iff (ks : List Nat) (hl : Legal ks) : Supported ks ↔ 5 ∉ ks := by
  constructor
  · intro hs h
    have := hs 5 h
    omega
  · intro h k hk
    have := hl k hk
    have : k ≠ 5 := fun eq => h (eq ▸ hk)
    omega

/-- On a balanced rim each dangling hexagon leaves four outer atoms
outside the Z, A and H counts. Longer inner motifs have no effect. -/
theorem raw_accounting (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0) :
    namedLength (restored [] (rimDegrees s).zipIdx) + 4 * (decode s).count 5 = s.length := by
  have h := motif_width s hl hb
  rw [width, dangling_hexagon_count _ hl] at h
  simp only [namedLength, motif_atom_count, List.append_nil, rimDegrees, run_order _ hl, size, code,
    Nat.one_mul]
  exact h

theorem supported_length (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0) :
    namedLength (restored [] (rimDegrees s).zipIdx) = s.length ↔ Supported (decode s) := by
  rw [supported_iff _ hl, ← List.count_eq_zero]
  have := raw_accounting s hl hb
  omega

/-! An interface defect or dangling hexagon can invalidate a rim while
leaving a provisional edge configuration available. Row.edge holds the
configuration and Row.text holds the motif string. -/

structure Row where
  valid : Nat
  edge : Option Edge
  length : Nat
  text : Option (List Char)
  counts : Klein.Kind → Nat
  klein : Klein.Kind → Nat

def rejected (edge : Option Edge) : Row :=
  ⟨0, edge, 0, none, fun _ => 0, fun _ => 0⟩

def report (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (edge : Option Edge) (sites : Option (List Atom × List Atom)) : Row :=
  match edge, sites with
  | some s, some (xs, ys) =>
      if 5 ∈ decode s then rejected (some s)
      else
        ⟨1, some s, s.length, some (motifString (groups (ys ++ xs))), (atoms · (restored xs ys)),
          (kleinSites · carbon mesh rows (restored xs ys))⟩
  | _, _ => rejected edge

/-- A valid edge configuration starts with >. For a provisional result,
an asterisk precedes the configuration and follows the chiral indices.
A missing field prints as None. -/
def Row.fields (r : Row) (tubeSize tubeSizeClean : Nat) :
    Option (Char × Edge) × Option (Vec × Option Char) × Nat × Nat :=
  match r.edge with
  | none => (none, none, tubeSize, tubeSizeClean)
  | some s =>
    if r.valid = 1 then (some ('>', s), some (chiral s, none), tubeSize, tubeSizeClean)
    else (some ('*', s), some (chiral s, some '*'), tubeSize, tubeSizeClean)

/-- A rejected rim retains any available edge configuration and chiral
indices. The edge length is zero. The total and clean nanotube sizes
remain available even when the configuration is missing. -/
theorem reported_fields (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (edge : Option Edge) (sites : Option (List Atom × List Atom)) (tubeSize tubeSizeClean : Nat) :
    let r := report carbon mesh rows edge sites
    r.length = (if r.valid = 1 then (edge.map List.length).getD 0 else 0) ∧
    match edge with
    | none => r.fields tubeSize tubeSizeClean = (none, none, tubeSize, tubeSizeClean)
    | some s =>
      (r.valid = 1 → r.fields tubeSize tubeSizeClean =
        (some ('>',s), some (chiral s, none), tubeSize, tubeSizeClean)) ∧
      (r.valid = 0 → r.fields tubeSize tubeSizeClean =
        (some ('*',s), some (chiral s, some '*'), tubeSize, tubeSizeClean)) := by
  cases edge <;> cases sites <;> simp [report, rejected, Row.fields]
  split <;> simp

/-- For an accepted balanced rim, the edge length counts outer atoms
independently of the cyclic cut. A rejected rim contributes zero. -/
theorem reported_length (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys)
    (sites : Option (List Atom × List Atom)) :
    let r := report carbon mesh rows (some s) sites
    r.length = if r.valid = 1 then total 2 (groups (ys ++ xs)) else 0 := by
  rw [(equal_totals s hl hb cut).1]
  exact (reported_fields carbon mesh rows (some s) sites 0 0).1

theorem invalid_row (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (edge : Option Edge) (sites : Option (List Atom × List Atom))
    (unresolved : edge = none ∨ sites = none) :
    let r := report carbon mesh rows edge sites
    r.valid = 0 ∧ r.text = none ∧ r.length = 0 ∧
    ∀ k, r.counts k = 0 ∧ r.klein k = 0 := by
  cases edge <;> cases sites <;> simp_all [report, rejected]

/-- A dangling hexagon removes the motif string and sets edge length and
atom counts to zero. The provisional edge configuration survives. -/
theorem dangling_hexagon_rejected (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (s : Edge) (bad : 5 ∈ decode s) (sites : Option (List Atom × List Atom)) :
    let r := report carbon mesh rows (some s) sites
    r.valid = 0 ∧ r.edge = some s ∧ r.text = none ∧ r.length = 0 ∧
    ∀ k, r.counts k = 0 ∧ r.klein k = 0 := by
  cases sites <;> simp [report, rejected, bad]

/-- For a resolved rim with legal runs, this additional test checks
for dangling hexagons. Inner motif size does not affect the result. -/
theorem accepts_iff (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (s : Edge) (hl : Legal (decode s)) (xs ys : List Atom) :
    (report carbon mesh rows (some s) (some (xs,ys))).valid = 1 ↔ Supported (decode s) := by
  rw [supported_iff _ hl]
  dsimp only [report]
  split <;> simp_all [rejected]

theorem valid_row (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    (hs : Supported (decode s)) {xs ys : List Atom} (cut : (rimDegrees s).zipIdx = xs ++ ys) :
    let r := report carbon mesh rows (some s) (some (xs,ys))
    let text := motifString (groups (ys ++ xs))
    r.valid = 1 ∧ r.text = some text ∧
    (∀ k, r.counts k = size k * text.count (code k) ∧ r.klein k ≤ r.counts k) ∧
    (r.counts .zigzag + r.counts .armchair + r.counts .protrudingHexagon = r.length ↔
      text.count 'X' = 0) := by
  dsimp only [report]
  rw [ite_eq_right ((supported_iff _ hl).mp hs)]
  refine ⟨rfl, rfl, fun k => ⟨motif_atom_count k xs ys, (klein_count k carbon mesh rows xs ys).2⟩, ?_⟩
  rw [other_count]
  exact named_length_iff s hl hb cut

/-- A valid rim has only Z, A and H in its motif string. Their atom
counts sum to the reported edge length. -/
theorem valid_scan (carbon mesh : Klein.Neighbors) (rows : List Nat)
    (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0)
    (hs : Supported (decode s)) :
    let r := report carbon mesh rows (some s) (some ([], (rimDegrees s).zipIdx))
    let text := runMotifString (decode s)
    r.valid = 1 ∧ r.text = some text ∧ 'X' ∉ text ∧
    r.counts .zigzag + r.counts .armchair + r.counts .protrudingHexagon = r.length ∧
    ∀ k, r.counts k = size k * text.count (code k) ∧ r.klein k ≤ r.counts k := by
  have h := valid_row carbon mesh rows s hl hb hs (xs := []) (ys := (rimDegrees s).zipIdx) rfl
  simp only [List.append_nil, rimDegrees, run_order _ hl] at h
  have hx : (runMotifString (decode s)).count 'X' = 0 := by
    rw [dangling_hexagon_count _ hl, List.count_eq_zero, ← supported_iff _ hl]
    exact hs
  exact ⟨h.1, h.2.1, List.count_eq_zero.mp hx, h.2.2.2.mpr hx, h.2.2.1⟩

-- Frame 586 of the illustrated guide, starting at atom 185.
example :
    let s : Edge := [0,0,1,0,0,1,0,1,0,1,0,0,2,1,1,0,1]
    let text := runMotifString (decode s)
    chiral s = (8,8) ∧ (rimDegrees s).length = 34 ∧
      text = ['Z','A','Z','A','A','A','Z','H','Z','A'] ∧ width text = 17 := by decide

-- A motif of four inner atoms can coexist with a valid outer motif string.
example :
    let s : Edge := [0,5,4,3,5]
    let r := report (fun _ => []) (fun _ => []) (List.range 10) (some s)
      (some ([], (rimDegrees s).zipIdx))
    rimDegrees s = [3,3,3,3,2,2,2,3,2,2] ∧ r.valid = 1 ∧ r.text = some ['H','A'] := by decide

-- Keep the earlier declaration names available to importing proofs.
run_cmd Lean.modifyEnv fun env =>
  env
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.word ``motifString
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.runWord ``runMotifString
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.word_atoms ``motif_atom_count
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.word_length ``motif_width
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.decorated ``kleinSites
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.five_outer ``dangling_hexagon_motif
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.four_positions ``dangling_hexagon_positions
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.five_count ``dangling_hexagon_count
    |> fun e => Lean.addAlias e `SWCNT.EdgeReport.five_rejected ``dangling_hexagon_rejected

/-! The continuous clock tracks simulation steps. Its cadence updates
on every retained frame, including frames with no raw step. -/

def adjustTime (prev offset t cadence : Int) : Int × Int :=
  let next := if t + offset > prev then t + offset else prev + max 1 cadence
  (next, next - t)

/-- Advance the report step by at least one. Keep the existing offset
when the raw step advances. After a reset, map the new raw step to the
next report step using the last positive sampling interval. -/
theorem adjust_step (prev offset t cadence : Int) :
    let (next, shift) := adjustTime prev offset t cadence
    prev < next ∧ t + shift = next ∧
    (prev < t + offset → shift = offset) ∧
    (t + offset ≤ prev → next - prev = max 1 cadence) := by
  unfold adjustTime
  dsimp only
  split <;> omega

def tick (prev offset cadence : Int) : Option Int → Int × Int
  | none => (prev + max 1 cadence, offset)
  | some t => adjustTime prev offset t cadence

def following (prev offset cadence : Int) : List (Option Int) → List Int
  | [] => []
  | raw :: rest =>
    let (next, shift) := tick prev offset cadence raw
    next :: following next shift (next - prev) rest

/-- Report steps increase strictly for retained frames. The restart
section below also handles discarded copies. -/
theorem strictly_increasing (prev offset cadence : Int) (samples : List (Option Int)) :
    (prev :: following prev offset cadence samples).Pairwise (· < ·) := by
  induction samples generalizing prev offset cadence with
  | nil => simp [following]
  | cons raw rest ih =>
    let r := tick prev offset cadence raw
    have first : prev < r.1 := by
      cases raw with
      | none => simp only [r, tick]; omega
      | some t => exact (adjust_step prev offset t cadence).1
    have later := ih r.1 r.2 (r.1 - prev)
    rw [following, List.pairwise_cons]
    refine ⟨?_, later⟩
    intro x hx
    rcases List.mem_cons.mp hx with rfl | tail
    · exact first
    · exact Int.lt_trans first ((List.pairwise_cons.mp later).1 x tail)

/-! A restart can repeat the last physical snapshot. Compare adjacent
input records before assigning frame indices or applying a range. -/

namespace Restart

/-- Atom coordinates and periodic lengths use a common unit of exact
ticks. Compare declared IDs, species and positions with multiplicity,
allowing permutations of the atoms. The ID declaration remains observable
even when the atom list is empty. -/
structure Snapshot where
  stamp : Option Int
  fileStart : Bool
  hasIds : Bool
  atoms : List (Option Nat × String × Int × Int × Int)
  cell : Option Int × Option Int × Option Int

def boundary (a b : Snapshot) : Bool :=
  match a.stamp, b.stamp with
  | some t, some u => decide (u ≤ t)
  | _, _ => b.fileStart

def duplicate (a b : Snapshot) : Bool :=
  boundary a b && decide (a.hasIds = b.hasIds) && a.atoms.isPerm b.atoms && decide (a.cell = b.cell)

/-- A missing raw step permits duplicate removal only at a file boundary.
An advancing raw step or a change to any atom or the cell keeps the frame. -/
theorem duplicate_iff (a b : Snapshot) :
    duplicate a b = true ↔ a.hasIds = b.hasIds ∧ a.atoms.Perm b.atoms ∧ a.cell = b.cell ∧
      (match a.stamp, b.stamp with
       | some t, some u => u ≤ t
       | _, _ => b.fileStart = true) := by
  cases h : a.stamp <;> cases k : b.stamp <;>
    simp [duplicate, boundary, h, k, List.isPerm_iff, and_comm, and_left_comm, and_assoc]

/-- Comparing sorted atom lists is exactly the permutation test, even
with repeated entries. The comparison relation is any antisymmetric order. -/
theorem sorted_iff {α : Type} {le : α → α → Prop}
    (anti : ∀ x y, le x y → le y x → x = y) {a b sa sb : List α}
    (pa : a.Perm sa) (pb : b.Perm sb) (ha : sa.Pairwise le) (hb : sb.Pairwise le) :
    sa = sb ↔ a.Perm b := by
  constructor
  · rintro rfl
    exact pa.trans pb.symm
  · intro p
    exact List.Perm.eq_of_pairwise (fun x y _ _ => anti x y) ha hb
      (pa.symm.trans (p.trans pb))

/-- The serial reader can reuse the previous retained geometry after
skipping b, provided it compares the next raw step with b's raw step. -/
theorem cached_geometry (a b c : Snapshot) (same : duplicate a b) :
    duplicate { b with hasIds := a.hasIds, atoms := a.atoms, cell := a.cell } c = duplicate b c := by
  obtain ⟨ids,perm,cell,_⟩ := (duplicate_iff a b).mp same
  have equiv : a.atoms.Perm c.atoms ↔ b.atoms.Perm c.atoms :=
    ⟨fun h => perm.symm.trans h, fun h => perm.trans h⟩
  apply Bool.eq_iff_iff.mpr
  rw [duplicate_iff, duplicate_iff]
  simp only [ids, equiv, cell]

/-- The clock holds the report step, the offset from raw to report step,
the last sampling interval and the next retained frame index. -/
structure Clock where
  time : Int
  offset : Int
  cadence : Int
  next : Nat

def skip (c : Clock) : Option Int → Clock
  | some t => { c with offset := c.time - t }
  | none => c

def advance (c : Clock) (raw : Option Int) : Clock :=
  let (t, shift) := tick c.time c.offset c.cadence raw
  ⟨t, shift, t - c.time, c.next + 1⟩

theorem skip_clock (c : Clock) (raw : Option Int) :
    let d := skip c raw
    d.time = c.time ∧ d.next = c.next ∧ d.cadence = c.cadence ∧
    d.offset = (raw.map (c.time - ·)).getD c.offset := by
  cases raw <;> simp [skip]

/-- A skipped restart copy anchors the next increasing raw step to
the last report step, even if the sampling interval changes. -/
theorem positive_delta (c : Clock) (t u : Int) (later : t < u) :
    let d := advance (skip c (some t)) (some u)
    d.time = c.time + (u - t) ∧ d.cadence = u - t ∧ d.offset = c.time - t ∧
    d.next = c.next + 1 := by
  have h := adjust_step c.time (c.time - t) u c.cadence
  dsimp only [advance, skip, tick] at *
  omega

/-- Even a discarded record becomes the predecessor for the next
comparison. This keeps the test local through consecutive restarts. -/
def retain (prev : Snapshot) : List Snapshot → List Snapshot
  | [] => []
  | f :: rest =>
    if duplicate prev f then retain f rest else f :: retain f rest

/-- A changed cell, ID declaration, ID-species-position multiset,
or advancing raw step forces retention, even at a file boundary. -/
theorem keep_changed_or_later (a b : Snapshot) (rest : List Snapshot)
    (different : a.hasIds ≠ b.hasIds ∨ ¬a.atoms.Perm b.atoms ∨ a.cell ≠ b.cell ∨
      ∃ t u, a.stamp = some t ∧ b.stamp = some u ∧ t < u) :
    retain a (b :: rest) = b :: retain b rest := by
  have keep : ¬duplicate a b = true := by
    intro copy
    obtain ⟨ids,perm,cell,stamp⟩ := (duplicate_iff a b).mp copy
    rcases different with changed | atomsChanged | box | ⟨t,u,ht,hu,later⟩
    · exact changed ids
    · exact atomsChanged perm
    · exact box cell
    · rw [ht, hu] at stamp
      exact Int.not_le.mpr later stamp
  simp [retain, keep]

abbrev Entry := (Snapshot × Nat) × Int

def scan (c : Clock) (prev : Snapshot) : List Snapshot → List Entry
  | [] => []
  | f :: rest =>
    if duplicate prev f then scan (skip c f.stamp) f rest
    else
      let d := advance c f.stamp
      ((f,c.next),d.time) :: scan d f rest

private theorem scan_spec (c : Clock) (prev : Snapshot) (frames : List Snapshot) :
    let out := scan c prev frames
    out.map Prod.fst = (retain prev frames).zipIdx c.next ∧
    (c.time :: out.map Prod.snd).Pairwise (· < ·) := by
  induction frames generalizing prev c with
  | nil => simp [scan, retain]
  | cons f rest ih =>
    by_cases copy : duplicate prev f
    · have h := ih (skip c f.stamp) f
      have ⟨ht,hi,_⟩ := skip_clock c f.stamp
      simpa only [scan, retain, copy, ite_true, ht, hi] using h
    · let d := advance c f.stamp
      have first : c.time < d.time := by
        unfold d advance
        cases f.stamp with
        | none => dsimp only [tick]; omega
        | some t => exact (adjust_step c.time c.offset t c.cadence).1
      obtain ⟨indices,later⟩ := ih d f
      simp only [scan, retain, copy]
      refine ⟨congrArg (List.cons (f,c.next)) indices, List.pairwise_cons.mpr ⟨?_,later⟩⟩
      intro t ht
      rcases List.mem_cons.mp ht with rfl | tail
      · exact first
      · exact Int.lt_trans first ((List.pairwise_cons.mp later).1 _ tail)

def retained : List Snapshot → List Snapshot
  | [] => []
  | f :: rest => f :: retain f rest

def timeline : List Snapshot → List Entry
  | [] => []
  | f :: rest =>
    let t := f.stamp.getD 0
    ((f,0),t) :: scan ⟨t,0,0,1⟩ f rest

/-- Frame indices start at zero and advance once per retained snapshot.
Report steps increase strictly across any number of file joins. -/
theorem timeline_spec (frames : List Snapshot) :
    (timeline frames).map Prod.fst = (retained frames).zipIdx ∧
    ((timeline frames).map Prod.snd).Pairwise (· < ·) := by
  cases frames with
  | nil => simp [timeline, retained]
  | cons f rest =>
    obtain ⟨indices, times⟩ := scan_spec ⟨f.stamp.getD 0,0,0,1⟩ f rest
    exact ⟨congrArg (List.cons (f,0)) indices, times⟩

/-- Any predicate on frame indices (including a range or stride)
selects exactly what it would select after removing the duplicates. -/
theorem select (frames : List Snapshot) (want : Nat → Bool) :
    ((timeline frames).filter fun r => want r.1.2).map Prod.fst =
      (retained frames).zipIdx.filter fun r => want r.2 := by
  rw [← (timeline_spec frames).1, List.filter_map]
  rfl

/-- Each matching restart pair removes exactly one frame. Advancing
raw steps and mismatched geometries contribute zero removals. -/
theorem frame_count (frames : List Snapshot) :
    (timeline frames).length +
      (frames.zip frames.tail).countP (fun p => duplicate p.1 p.2) = frames.length := by
  have aux (prev : Snapshot) (xs : List Snapshot) :
      (retain prev xs).length +
        ((prev :: xs).zip xs).countP (fun p => duplicate p.1 p.2) = xs.length := by
    induction xs generalizing prev with
    | nil => rfl
    | cons f rest ih =>
      have := ih f
      cases h : duplicate prev f <;>
        simp [retain, h] <;> omega
  have len := congrArg List.length (timeline_spec frames).1
  simp only [List.length_map, List.length_zipIdx] at len
  rw [len]
  cases frames with
  | nil => rfl
  | cons f rest =>
    simp only [retained, List.length_cons, List.tail_cons]
    have := aux f rest
    omega

-- At the repeated geometry the raw clock resets to zero. The next
-- interval is seven, although the preceding interval was five.
example :
    let f : Int → Snapshot := fun t => ⟨some t, false, false, [(none,"C",1,2,3)], (none,none,none)⟩
    (timeline [f 10, f 15, f 0, f 7]).map (fun r => (r.1.2,r.2)) =
      [(0,10),(1,15),(2,22)] := by decide

end Restart

/-! The clean nanotube size counts atoms in the largest vertex-biconnected
block containing a detected hexagon. The total nanotube size counts the
entire connected carbon component containing that block. The decomposition
can also include two-vertex bridges. -/

namespace Tube

open Rim.Mesh

/-- After removing cut, side labels agree along every surviving edge
of the subgraph induced by B. -/
def NoCrossing (g : Adj) (B : List Nat) (cut : Nat) (side : Nat → Prop) : Prop :=
  ∀ u ∈ B, ∀ v ∈ B, v ∈ g u → u ≠ cut → v ≠ cut → (side u ↔ side v)

/-- Connectivity by cuts. After removing any one vertex, every partition
with no crossing edge has all surviving vertices on the same side. -/
def Robust (g : Adj) (B : List Nat) : Prop :=
  ∀ cut side, NoCrossing g B cut side →
    ∀ u ∈ B, u ≠ cut → ∀ v ∈ B, v ≠ cut → (side u ↔ side v)

structure Block (g : Adj) (B : List Nat) : Prop where
  distinct : B.Nodup
  connected : Robust g B
  maximal : ∀ C, B ⊆ C → Robust g C → C ⊆ B

/-- Two robust subgraphs sharing two distinct vertices have a robust
union, since at least one of the shared vertices survives any cut. -/
theorem join {g : Adj} {B C : List Nat} (hb : Robust g B) (hc : Robust g C)
    {u v : Nat} (ne : u ≠ v) (ub : u ∈ B) (vb : v ∈ B) (uc : u ∈ C) (vc : v ∈ C) :
    Robust g (B ++ C) := by
  intro cut side no
  obtain ⟨mid, mb, mc, alive⟩ : ∃ w, w ∈ B ∧ w ∈ C ∧ w ≠ cut := by
    by_cases h : u = cut
    · exact ⟨v, vb, vc, by omega⟩
    · exact ⟨u, ub, uc, h⟩
  have via : ∀ x ∈ B ++ C, x ≠ cut → (side x ↔ side mid) := by
    intro x hx live
    rcases List.mem_append.mp hx with hx | hx
    · have h : NoCrossing g B cut side := fun a ha b hb =>
        no a (List.mem_append_left _ ha) b (List.mem_append_left _ hb)
      exact hb cut side h x hx live mid mb alive
    · have h : NoCrossing g C cut side := fun a ha b hb =>
        no a (List.mem_append_right _ ha) b (List.mem_append_right _ hb)
      exact hc cut side h x hx live mid mc alive
  exact fun a ha la b hb lb => (via a ha la).trans (via b hb lb).symm

/-- Maximality forces the whole second subgraph into the block. -/
theorem absorb {g : Adj} {B C : List Nat} (hb : Block g B) (hc : Robust g C)
    {u v : Nat} (ne : u ≠ v) (ub : u ∈ B) (vb : v ∈ B) (uc : u ∈ C) (vc : v ∈ C) :
    C ⊆ B :=
  fun _ hx => hb.maximal (B ++ C) (fun _ h => List.mem_append_left _ h)
    (join hb.connected hc ne ub vb uc vc) (List.mem_append_right _ hx)

/-- Removing one vertex from a six-cycle leaves the other vertices
connected along the opposite path. -/
theorem hexagon_robust {g : Adj} {s a b c d e : Nat}
    (hex : inducedSix g s a b c d e) : Robust g [s,a,b,c,d,e] := by
  obtain ⟨diff, _, _, sa, ab, bc, cd, de, es, _⟩ := hex
  intro cut side no x hx lx y hy ly
  have := no _ (by simp) _ (by simp) sa
  have := no _ (by simp) _ (by simp) ab
  have := no _ (by simp) _ (by simp) bc
  have := no _ (by simp) _ (by simp) cd
  have := no _ (by simp) _ (by simp) de
  have := no _ (by simp) _ (by simp) es
  simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false] at diff hx hy
  grind

/-- A face's witness edge is the pair of its first two vertices. -/
def Marked (g : Adj) (B : List Nat) : Prop :=
  ∃ s a b c d e, inducedSix g s a b c d e ∧ s ∈ B ∧ a ∈ B

def HasFace (g : Adj) (B : List Nat) : Prop :=
  ∃ s a b c d e, inducedSix g s a b c d e ∧ [s,a,b,c,d,e] ⊆ B

theorem witness_edge {g : Adj} {B : List Nat} (hb : Block g B)
    {s a b c d e : Nat} (hex : inducedSix g s a b c d e) :
    s ∈ B ∧ a ∈ B ↔ [s,a,b,c,d,e] ⊆ B := by
  constructor
  · rintro ⟨hs,ha⟩
    exact absorb hb (hexagon_robust hex) (by have := hex.1; grind)
      hs ha (by simp) (by simp)
  · intro h
    exact ⟨h (by simp), h (by simp)⟩

theorem marked_iff {g : Adj} {B : List Nat} (hb : Block g B) :
    Marked g B ↔ HasFace g B := by
  constructor
  · rintro ⟨s,a,b,c,d,e,hex,h⟩
    exact ⟨s,a,b,c,d,e,hex,(witness_edge hb hex).mp h⟩
  · rintro ⟨s,a,b,c,d,e,hex,h⟩
    exact ⟨s,a,b,c,d,e,hex,(witness_edge hb hex).mpr h⟩

/-- We assume correct block decomposition. The traversal need only
cover components with hexagons, so coverage is stated for witness edges. -/
structure Decomposition (g : Adj) (blocks : List (List Nat)) : Prop where
  sound : ∀ B ∈ blocks, Block g B
  covers : ∀ s a b c d e, inducedSix g s a b c d e →
    ∃ B ∈ blocks, s ∈ B ∧ a ∈ B

/-- Each face belongs to one maximal block, up to vertex ordering. -/
theorem hexagon_block {g : Adj} {blocks : List (List Nat)} (dec : Decomposition g blocks)
    {s a b c d e : Nat} (hex : inducedSix g s a b c d e) :
    ∃ B ∈ blocks, [s,a,b,c,d,e] ⊆ B ∧
      ∀ C, Block g C → [s,a,b,c,d,e] ⊆ C → B.Perm C := by
  obtain ⟨B, mem, sb, ab⟩ := dec.covers _ _ _ _ _ _ hex
  have hb := dec.sound B mem
  refine ⟨B, mem, (witness_edge hb hex).mp ⟨sb,ab⟩, ?_⟩
  intro C hc sub
  obtain ⟨sc,ac⟩ := (witness_edge hc hex).mpr sub
  have ne : s ≠ a := by have := hex.1; grind
  have bc := absorb hc hb.connected ne sc ac sb ab
  have cb := absorb hb hc.connected ne sb ab sc ac
  exact (List.perm_ext_iff_of_nodup hb.distinct hc.distinct).mpr fun _ => ⟨fun h => bc h, fun h => cb h⟩

/-- Pendant vertices may have arbitrary internal bonds, including
cycles. If all their external bonds go to the same attachment atom,
no block containing another tube atom includes a pendant vertex. -/
theorem single_attachment {g : Adj} (sym : Symmetric g) {B : List Nat} (hb : Block g B)
    (pendant : Nat → Prop) (cut : Nat) (outside : ¬pendant cut)
    (only : ∀ u, pendant u → ∀ v ∈ g u, pendant v ∨ v = cut)
    {x : Nat} (hx : x ∈ B) (tube : ¬pendant x) (other : x ≠ cut) :
    ∀ y, pendant y → y ∉ B := by
  have no : NoCrossing g B cut pendant := by
    intro u _ v _ edge hu hv
    exact ⟨fun h => (only u h v edge).resolve_right hv,
      fun h => (only v h u ((sym u v).mp edge)).resolve_right hu⟩
  intro y hy mem
  have live : y ≠ cut := fun eq => outside (eq ▸ hy)
  exact tube ((hb.connected cut pendant no y mem live x hx other).mp hy)

/-! Follow all carbon bonds from the selected block to obtain the total
nanotube size. -/

/-- Follow any number of C–C bonds, including bonds outside the mesh. -/
inductive Reach (g : Adj) (seed : Nat) : Nat → Prop where
  | start : Reach g seed seed
  | step {u v} : Reach g seed u → v ∈ g u → Reach g seed v

theorem Reach.trans {g : Adj} {u v w : Nat} (a : Reach g u v) (b : Reach g v w) :
    Reach g u w := by
  induction b with
  | start => exact a
  | step _ edge ih => exact ih.step edge

/-- The reachable set cannot separate two vertices of a block. Choose
a cut different from both endpoints in the robustness criterion. -/
theorem block_reach {g : Adj} (sym : Symmetric g) {B : List Nat} (block : Block g B)
    {u v : Nat} (hu : u ∈ B) (hv : v ∈ B) : Reach g u v := by
  have no : NoCrossing g B (u+v+1) (Reach g u) := by
    intro a _ b _ edge _ _
    exact ⟨fun h => h.step edge, fun h => h.step ((sym a b).mp edge)⟩
  exact (block.connected _ _ no u hu (by omega) v hv (by omega)).mp .start

theorem seed_independent {g : Adj} (sym : Symmetric g) {B : List Nat} (block : Block g B)
    {u v : Nat} (hu : u ∈ B) (hv : v ∈ B) (x : Nat) : Reach g u x ↔ Reach g v x :=
  ⟨(block_reach sym block hv hu).trans, (block_reach sym block hu hv).trans⟩

/-- Certificate of discovery in reverse visit order. After the seed,
each newly visited atom is a fresh neighbor of a known atom. -/
inductive Visited (g : Adj) (seed : Nat) : List Nat → Prop where
  | start : Visited g seed [seed]
  | add {xs u v} : Visited g seed xs → u ∈ xs → v ∈ g u → v ∉ xs → Visited g seed (v :: xs)

theorem Visited.sound {g : Adj} {seed : Nat} {C : List Nat} (h : Visited g seed C) :
    C.Nodup ∧ seed ∈ C ∧ ∀ x ∈ C, Reach g seed x := by
  induction h with
  | start => exact ⟨by simp, by simp, fun x hx => (List.mem_singleton.mp hx).symm ▸ .start⟩
  | add _ known edge fresh ih =>
    refine ⟨List.nodup_cons.mpr ⟨fresh,ih.1⟩, List.mem_cons_of_mem _ ih.2.1, ?_⟩
    intro x hx
    rcases List.mem_cons.mp hx with rfl | old
    · exact (ih.2.2 _ known).step edge
    · exact ih.2.2 x old

/-- At completion every bond out of a visited atom has been followed. -/
structure Component (g : Adj) (B C : List Nat) : Prop where
  visited : ∃ seed ∈ B, Visited g seed C
  exhausted : ∀ u ∈ C, ∀ v ∈ g u, v ∈ C

/-- The traversal includes every reachable atom exactly once, regardless
of which atom of the clean block seeded the search. -/
theorem Component.exactly {g : Adj} (sym : Symmetric g) {B C : List Nat}
    (block : Block g B) (c : Component g B C) :
    C.Nodup ∧ ∀ u ∈ B, ∀ x, x ∈ C ↔ Reach g u x := by
  obtain ⟨seed,mem,h⟩ := c.visited
  obtain ⟨distinct,start,sound⟩ := h.sound
  refine ⟨distinct, fun u hu x => ?_⟩
  rw [seed_independent sym block hu mem]
  refine ⟨sound x, ?_⟩
  intro path
  induction path with
  | start => exact start
  | step _ edge ih => exact c.exhausted _ ih _ edge

theorem Component.perm {g : Adj} (sym : Symmetric g) {B B' C C' : List Nat}
    (hb : Block g B) (hb' : Block g B') (p : B.Perm B')
    (c : Component g B C) (c' : Component g B' C') : C.Perm C' := by
  obtain ⟨seed,h,_⟩ := c.visited
  obtain ⟨d,m⟩ := c.exactly sym hb
  obtain ⟨d',m'⟩ := c'.exactly sym hb'
  exact (List.perm_ext_iff_of_nodup d d').mpr
    (fun x => (m seed h x).trans (m' seed (p.subset h) x).symm)

/-- Total minus clean nanotube size counts attached carbons, including
every atom in a chain that extends from the clean block. -/
theorem Component.difference {g : Adj} (sym : Symmetric g) {B C : List Nat}
    (block : Block g B) (c : Component g B C) :
    B ⊆ C ∧ B.length ≤ C.length ∧
      C.length - B.length = (C.filter fun x => !B.contains x).length := by
  obtain ⟨distinct,mem⟩ := c.exactly sym block
  have sub : B ⊆ C := fun x hx => (mem x hx x).mpr .start
  have inside : (C.filter B.contains).Perm B := by
    apply (List.perm_ext_iff_of_nodup (distinct.sublist List.filter_sublist) block.distinct).mpr
    intro x
    simp only [List.mem_filter, List.contains_iff_mem]
    exact ⟨And.right, fun h => ⟨sub h,h⟩⟩
  have total := (List.filter_append_perm B.contains C).length_eq
  rw [List.length_append, inside.length_eq] at total
  exact ⟨sub, by omega, by omega⟩

def largest (blocks : List (List Nat)) :=
  blocks.foldl (fun n c => max n c.length) 0

/-- The scan is zero with no qualifying block. Otherwise the result
is the size of one of them, and no other one is larger. -/
private theorem largest_size (blocks : List (List Nat)) :
    (∀ c ∈ blocks, c.length ≤ largest blocks) ∧
    ((blocks = [] ∧ largest blocks = 0) ∨
      ∃ c ∈ blocks, largest blocks = c.length) := by
  rw [← List.reverse_reverse blocks]
  generalize blocks.reverse = rev
  induction rev with
  | nil => exact ⟨by simp, .inl ⟨rfl,rfl⟩⟩
  | cons c tail ih =>
    rw [List.reverse_cons]
    generalize tail.reverse = cs at ih ⊢
    have step : largest (cs ++ [c]) = max (largest cs) c.length := by
      simp [largest]
    rw [step]
    constructor
    · intro x hx
      rcases List.mem_append.mp hx with hx | hx
      · exact Nat.le_trans (ih.1 x hx) (Nat.le_max_left _ _)
      · rw [List.mem_singleton.mp hx]
        exact Nat.le_max_right _ _
    · right
      by_cases last : largest cs ≤ c.length
      · exact ⟨c, by simp, Nat.max_eq_right last⟩
      rcases ih.2 with ⟨_, zero⟩ | ⟨a, ha, he⟩
      · omega
      · exact ⟨a, by simp [ha], by omega⟩

private theorem covered_hexagon {g : Adj} {blocks : List (List Nat)} (dec : Decomposition g blocks)
    {flag : List Nat → Bool} (correct : ∀ B ∈ blocks, flag B = true ↔ Marked g B)
    {C : List Nat} (hc : Block g C) (face : HasFace g C) :
    ∃ B ∈ blocks.filter flag, B.Perm C := by
  obtain ⟨s,a,b,c,d,e,hex,sub⟩ := face
  obtain ⟨B,hb,inside,unique⟩ := hexagon_block dec hex
  have marked := (marked_iff (dec.sound B hb)).mpr ⟨s,a,b,c,d,e,hex,inside⟩
  exact ⟨B, List.mem_filter.mpr ⟨hb,(correct B hb).mpr marked⟩, unique C hc sub⟩

/-- With the block decomposition and its witness flags supplied, the
largest flagged size is attained by a block containing a hexagon and
bounds every such block. If none exists the size is zero. -/
theorem largest_block {g : Adj} {blocks : List (List Nat)} (dec : Decomposition g blocks)
    (flag : List Nat → Bool) (correct : ∀ B ∈ blocks, flag B = true ↔ Marked g B) :
    let n := largest (blocks.filter flag)
    (∀ C, Block g C → HasFace g C → C.length ≤ n) ∧
    ((n = 0 ∧ ¬∃ C, Block g C ∧ HasFace g C) ∨
      ∃ B ∈ blocks, Block g B ∧ HasFace g B ∧ n = B.length) := by
  have scan := largest_size (blocks.filter flag)
  constructor
  · intro C hc face
    obtain ⟨B,hb,order⟩ := covered_hexagon dec correct hc face
    exact order.length_eq ▸ scan.1 B hb
  · rcases scan.2 with ⟨empty,h⟩ | ⟨B,mem,h⟩
    · left
      refine ⟨h, ?_⟩
      rintro ⟨C,hc,face⟩
      obtain ⟨B,hb,_⟩ := covered_hexagon dec correct hc face
      simp [empty] at hb
    · obtain ⟨hb,mark⟩ := List.mem_filter.mp mem
      have block := dec.sound B hb
      exact .inr ⟨B,hb,block,(marked_iff block).mp ((correct B hb).mp mark),h⟩

/-- Return total and clean nanotube sizes in report order. Choose the
largest clean block first, breaking ties by total nanotube size. -/
def sizes (candidates : List (List Nat)) (component : List Nat → List Nat) : Nat × Nat :=
  let cleanSize := largest candidates
  let tied := candidates.filter fun B => B.length == cleanSize
  (largest (tied.map component), cleanSize)

/-- With no detected hexagon there is no seed for either count. -/
theorem no_hexagons {g : Adj} {blocks : List (List Nat)} {flag : List Nat → Bool}
    (correct : ∀ B ∈ blocks, flag B = true ↔ Marked g B)
    (none : ¬∃ s a b c d e, inducedSix g s a b c d e) (component : List Nat → List Nat) :
    sizes (blocks.filter flag) component = (0,0) := by
  have empty : blocks.filter flag = [] := by
    apply List.filter_eq_nil_iff.mpr
    intro B mem marked
    obtain ⟨s,a,b,c,d,e,hex,_⟩ := (correct B mem).mp marked
    exact none ⟨s,a,b,c,d,e,hex⟩
  rw [empty]
  rfl

/-- Given correct block and witness data and complete traversals, both
nanotube sizes come from the same block and component. Among blocks tied
for the largest clean size, the analyzer chooses one of maximum total size. -/
theorem sizes_spec {g : Adj} (sym : Symmetric g) {blocks : List (List Nat)}
    (dec : Decomposition g blocks) {flag : List Nat → Bool}
    (correct : ∀ B ∈ blocks, flag B = true ↔ Marked g B)
    (component : List Nat → List Nat)
    (traversed : ∀ B ∈ blocks.filter flag, B.length = largest (blocks.filter flag) →
      Component g B (component B)) :
    let (totalSize,cleanSize) := sizes (blocks.filter flag) component
    (∀ B C, Block g B → HasFace g B → Component g B C →
      B.length < cleanSize ∨ (B.length = cleanSize ∧ C.length ≤ totalSize)) ∧
    ((totalSize = 0 ∧ cleanSize = 0 ∧ ¬∃ B, Block g B ∧ HasFace g B) ∨
      ∃ B C, Block g B ∧ HasFace g B ∧ Component g B C ∧ cleanSize = B.length ∧ totalSize = C.length ∧
        B ⊆ C ∧ cleanSize ≤ totalSize ∧ totalSize - cleanSize = (C.filter fun x => !B.contains x).length) := by
  let candidates := blocks.filter flag
  let cleanSize := largest candidates
  let tied := candidates.filter fun B => B.length == cleanSize
  have best := largest_block dec flag correct
  have scan := largest_size (tied.map component)
  constructor
  · intro B C block face comp
    have le : B.length ≤ cleanSize := best.1 B block face
    rcases Nat.lt_or_eq_of_le le with smaller | equal
    · exact .inl smaller
    obtain ⟨D,mem,order⟩ := covered_hexagon dec correct block face
    have maxD := order.length_eq.trans equal
    have tiedD : D ∈ tied := List.mem_filter.mpr ⟨mem,beq_iff_eq.mpr maxD⟩
    have hd := dec.sound D (List.mem_filter.mp mem).1
    have same := (traversed D mem maxD).perm sym hd block order comp
    exact .inr ⟨equal, same.length_eq ▸ scan.1 _ (List.mem_map.mpr ⟨D,tiedD,rfl⟩)⟩
  · rcases scan.2 with ⟨empty,zero⟩ | ⟨C,mem,totalSize⟩
    · left
      rcases best.2 with none | ⟨B,_,block,face,equal⟩
      · exact ⟨zero,none⟩
      obtain ⟨D,mem,order⟩ := covered_hexagon dec correct block face
      have tiedD : D ∈ tied :=
        List.mem_filter.mpr ⟨mem,beq_iff_eq.mpr (order.length_eq.trans equal.symm)⟩
      have present : component D ∈ tied.map component := List.mem_map.mpr ⟨D,tiedD,rfl⟩
      simp [empty] at present
    · obtain ⟨B,h,rfl⟩ := List.mem_map.mp mem
      obtain ⟨mem,tie⟩ := List.mem_filter.mp h
      obtain ⟨hb,mark⟩ := List.mem_filter.mp mem
      have block := dec.sound B hb
      have face := (marked_iff block).mp ((correct B hb).mp mark)
      have equal : cleanSize = B.length := (beq_iff_eq.mp tie).symm
      have comp := traversed B mem equal.symm
      refine .inr ⟨B,component B,block,face,comp,equal,totalSize,?_⟩
      change B ⊆ component B ∧ cleanSize ≤ largest (tied.map component) ∧
        largest (tied.map component) - cleanSize = _
      rw [equal,totalSize]
      exact comp.difference sym block

end Tube

end SWCNT.EdgeReport
