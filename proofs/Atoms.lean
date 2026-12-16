import Rim
import Lean.Elab.Command

/-!
Recover the mesh degree at each rim atom from the edge configuration.
Each run starts at an inner atom. The cut is at the start of a run.
Mesh degree counts only bonds belonging to at least one hexagon.
-/

namespace SWCNT.Atoms

open SWCNT.Rim

/-- Each run has one to five exposed sides. The fifth side identifies
a dangling hexagon, which the edge report treats separately. -/
def Legal (ks : List Nat) : Prop := ∀ k ∈ ks, 1 ≤ k ∧ k ≤ 5

/-- Consecutive lattice vector labels give kⱼ = (sⱼ₊₁ − sⱼ + 2) mod 6. -/
def runLength (i j : Label) : Nat := (j.val + 8 - i.val) % 6

/-- Pair each lattice vector label with its successor, using z for the last. -/
def decodeTo (z : Label) : Edge → List Nat
  | [] => []
  | i :: s => runLength i (s.headD z) :: decodeTo z s

def decode (s : Edge) : List Nat := decodeTo (s.headD 0) s

/-- A run of k exposed bonds starts with one inner atom of mesh degree 3
followed by k−1 outer atoms of mesh degree 2. -/
def block (k : Nat) : List Nat := 3 :: List.replicate (k-1) 2

def degrees (ks : List Nat) : List Nat := ks.flatMap block

def rimDegrees (s : Edge) : List Nat := degrees (decode s)

theorem mem_degrees {ks : List Nat} {d : Nat} (h : d ∈ degrees ks) : d = 2 ∨ d = 3 := by
  obtain ⟨k, _, hd⟩ := List.mem_flatMap.mp h
  simp only [block, List.mem_cons, List.mem_replicate] at hd
  omega

/-- Each run of k sides contributes k atoms, counting the start but
leaving the terminal atom to the next run. Exactly the start has degree 3. -/
theorem degree_totals (ks : List Nat) (hl : Legal ks) :
    (degrees ks).length = ks.sum ∧ (degrees ks).count 2 + ks.length = ks.sum ∧
    (degrees ks).count 3 = ks.length := by
  induction ks with
  | nil => decide
  | cons k ks ih =>
    obtain ⟨hk, ht⟩ := List.forall_mem_cons.mp hl
    have := ih ht
    simp only [degrees, List.flatMap_cons, List.length_append, List.count_append,
      List.sum_cons, List.length_cons] at *
    have hlen : (block k).length = k := by simp [block]; omega
    have h2 : (block k).count 2 = k - 1 := by simp [block]
    have h3 : (block k).count 3 = 1 := by simp [block, List.count_replicate]
    omega

theorem degree_counts (ks : List Nat) (hl : Legal ks) (hb : ks.sum = 2 * ks.length) :
    (degrees ks).length = 2 * ks.length ∧ (degrees ks).count 2 = ks.length ∧
    (degrees ks).count 3 = ks.length := by
  have := degree_totals ks hl
  omega

/-- The analyzer recovers the run length by reversing the turn
between successive lattice vectors. -/
theorem runLength_advance (i : Label) (k : Nat) (hk : k ≤ 5) :
    runLength i (advance i k) = k := by
  simp only [runLength, advance, Fin.val_ofNat]
  omega

theorem advance_runLength : ∀ i j : Label, advance i (runLength i j) = j := by decide

private theorem first_incoming_label (i : Label) (ks : List Nat) :
    (walk i ks).headD (finish i ks) = i := by
  cases ks <;> rfl

theorem decodeTo_walk (i : Label) (ks : List Nat) (hl : Legal ks) :
    decodeTo (finish i ks) (walk i ks) = ks := by
  induction ks generalizing i with
  | nil => rfl
  | cons k ks ih =>
    obtain ⟨hk, ht⟩ := List.forall_mem_cons.mp hl
    rw [walk, finish, decodeTo, first_incoming_label, runLength_advance _ _ hk.2, ih _ ht]

/-- At the seam the next incoming label is the first incoming label,
because a balanced walk has no net turn. -/
theorem decode_walk (i : Label) (ks : List Nat) (hl : Legal ks)
    (hb : ks.sum = 2 * ks.length) : decode (walk i ks) = ks := by
  have h := decodeTo_walk i ks hl
  rw [circuit i ks hb] at h
  cases ks with
  | nil => rfl
  | cons k ks => exact h

theorem walk_decode (s : Edge) : walk (s.headD 0) (decode s) = s := by
  have aux (z : Label) (t : Edge) : walk (t.headD z) (decodeTo z t) = t := by
    induction t with
    | nil => rfl
    | cons i t ih =>
      rw [List.headD_cons, decodeTo, walk, advance_runLength, ih]
  cases s with
  | nil => rfl
  | cons i s => exact aux i (i :: s)

theorem runLength_relabel :
    ∀ i j r : Label, runLength (i+r) (j+r) = runLength i j := by decide

/-- Adding the same label offset everywhere does not change any turn. -/
theorem decode_relabel (r : Label) (s : Edge) : decode (relabel r s) = decode s := by
  have aux (z : Label) (t : Edge) : decodeTo (z+r) (relabel r t) = decodeTo z t := by
    induction t with
    | nil => rfl
    | cons i t ih =>
      have he : (relabel r t).headD (z+r) = t.headD z + r :=
        List.headD_map (f := (· + r))
      change decodeTo (z+r) ((i+r) :: relabel r t) = _
      rw [decodeTo, he, runLength_relabel, ih, decodeTo]
  cases s with
  | nil => rfl
  | cons i s => exact aux i (i :: s)

theorem rimDegrees_walk (i r : Label) (ks : List Nat) (hl : Legal ks)
    (hb : ks.sum = 2 * ks.length) :
    rimDegrees (relabel r (walk i ks)) = degrees ks := by
  rw [rimDegrees, decode_relabel, decode_walk i ks hl hb]

/-- Moving the cut past several runs moves their atoms to the end of
the circuit. The two cuts may use different initial lattice vector labels. -/
theorem cut_degrees (i j : Label) (xs ys : List Nat) (hl : Legal (xs ++ ys))
    (hb : (xs ++ ys).sum = 2 * (xs ++ ys).length) :
    rimDegrees (walk i (xs ++ ys)) = degrees xs ++ degrees ys ∧
    rimDegrees (walk j (ys ++ xs)) = degrees ys ++ degrees xs := by
  have hl' : Legal (ys ++ xs) := by
    intro k hk
    exact hl k (List.mem_append.mpr (List.mem_append.mp hk).symm)
  have hb' : (ys ++ xs).sum = 2 * (ys ++ xs).length := by
    simp only [List.sum_append, List.length_append] at hb ⊢
    omega
  simp only [rimDegrees, decode_walk i _ hl hb, decode_walk j _ hl' hb', degrees,
    List.flatMap_append, and_self]

/-- Two incident bonds are exposed. A possible third mesh bond must be
used by a face paired with one of them. The face counts left and right
are those of Rim.owner_change. -/
def meshDegree (left right : Nat) : Nat := 2 + if left + right = 0 then 0 else 1

theorem owner_degree (both left right : Nat)
    (h₁ : both + left = 1) (h₂ : both + right = 1) :
    meshDegree left right = if both = 0 then 3 else 2 := by
  rcases owner_change both left right h₁ h₂ with
    ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;> decide

/-- At offset zero the previous side belongs to the previous run. At
positive offsets both sides have one owner. This also applies at the
first atom, where the previous side is the circuit's last side. -/
theorem degree_at (xs ys : List Nat) (k offset : Nat)
    (hl : Legal xs) (ho : offset < k) (both left right : Nat)
    (h₁ : both + left = 1) (h₂ : both + right = 1)
    (switch : both = 0 ↔ offset = 0) :
    (degrees (xs ++ k :: ys))[xs.sum + offset]? = some (meshDegree left right) := by
  have hlen := (degree_totals xs hl).1
  have blockLen : (block k).length = k := by simp [block]; omega
  have he : degrees (xs ++ k :: ys) = degrees xs ++ (block k ++ degrees ys) :=
    by simp [degrees]
  simp only [owner_degree _ _ _ h₁ h₂, switch]
  rw [he, List.getElem?_append_right (by omega),
    show xs.sum + offset - (degrees xs).length = offset by omega,
    List.getElem?_append_left (by omega), List.getElem?_eq_getElem (by omega)]
  simp only [block, List.getElem_cons]
  split <;> simp_all only [List.getElem_replicate]

/-- Decoding gives a residue modulo six. Excluding zero leaves exactly
the possible run lengths 1 through 5. -/
theorem legal_decode (s : Edge) : Legal (decode s) ↔ 0 ∉ decode s := by
  have bound (z : Label) (t : Edge) : ∀ k ∈ decodeTo z t, k ≤ 5 := by
    induction t with
    | nil => simp [decodeTo]
    | cons i t ih =>
      rw [decodeTo, List.forall_mem_cons]
      exact ⟨by unfold runLength; omega, ih⟩
  constructor
  · intro h h0
    have := h 0 h0
    omega
  · intro h k hk
    have nz : k ≠ 0 := by rintro rfl; exact h hk
    exact ⟨by omega, bound _ _ k hk⟩

private theorem decodeTo_length (z : Label) (s : Edge) : (decodeTo z s).length = s.length := by
  induction s <;> simp_all [decodeTo]

theorem decode_length (s : Edge) : (decode s).length = s.length :=
  decodeTo_length _ _

/-- The list recursion agrees with indexing the next label modulo L. -/
theorem decode_index (s : Edge) (j : Nat) (hj : j < s.length) :
    (decode s)[j]? =
      some (runLength s[j] (s[(j+1) % s.length]'(Nat.mod_lt _ (by omega)))) := by
  have aux (z : Label) (t : Edge) (k : Nat) (hk : k < t.length) :
      (decodeTo z t)[k]? = some (runLength t[k] (t[k+1]?.getD z)) := by
    induction t generalizing k with
    | nil => simp at hk
    | cons i t ih =>
      cases k with
      | zero => simp [decodeTo, List.headD_eq_head?_getD, List.head?_eq_getElem?]
      | succ k =>
        simp only [decodeTo, List.getElem?_cons_succ, List.getElem_cons_succ]
        exact ih k (by simpa using hk)
  rw [decode, aux _ s j hj]
  by_cases hn : j+1 < s.length
  · simp [Nat.mod_eq_of_lt hn, List.getElem?_eq_getElem hn]
  · have seam : j+1 = s.length := by omega
    rw [List.getElem?_eq_none (by omega), seam]
    simp [List.headD_eq_head?_getD, List.head?_eq_getElem?,
      List.getElem?_eq_getElem (show 0 < s.length by omega)]

theorem length_test (s : Edge) (hl : Legal (decode s)) :
    (rimDegrees s).length = 2 * s.length ↔ netTurn (decode s) = 0 := by
  rw [rimDegrees, (degree_totals _ hl).1, balanced, decode_length]

private theorem decodeTo_append (z : Label) (a b : Edge) :
    decodeTo z (a ++ b) = decodeTo (b.headD z) a ++ decodeTo z b := by
  induction a with
  | nil => rfl
  | cons i a ih =>
    have head : (a ++ b).headD z = a.headD (b.headD z) := by cases a <;> rfl
    rw [List.cons_append, decodeTo, head, ih, decodeTo, List.cons_append]

/-- At each cut, the pairs spanning the cut must still be used. -/
theorem decode_rotate (s : Edge) (k : Nat) (hk : k ≤ s.length) :
    decode (rotate s k) = (decode s).drop k ++ (decode s).take k := by
  have cut (a b : Edge) : decode (b ++ a) =
      (decode (a ++ b)).drop a.length ++ (decode (a ++ b)).take a.length := by
    cases a with
    | nil => simp
    | cons i a =>
      cases b with
      | nil =>
        rw [List.nil_append, List.append_nil, ← decode_length (i :: a),
          List.drop_length, List.take_length, List.nil_append]
      | cons j b =>
        unfold decode
        rw [decodeTo_append, decodeTo_append _ (i :: a)]
        simp only [List.cons_append, List.headD_cons]
        rw [← decodeTo_length j (i :: a), List.drop_left, List.take_left]
  have h := cut (s.take k) (s.drop k)
  rw [List.take_append_drop, List.length_take, Nat.min_eq_left hk] at h
  exact h

theorem rimDegrees_rotate (s : Edge) (k : Nat) (hk : k ≤ s.length) (hl : Legal (decode s)) :
    let offset := ((decode s).take k).sum
    rimDegrees (rotate s k) = (rimDegrees s).drop offset ++ (rimDegrees s).take offset := by
  have legal : Legal ((decode s).take k) := fun i hi => hl i (List.mem_of_mem_take hi)
  have he : rimDegrees s = degrees ((decode s).take k) ++ degrees ((decode s).drop k) := by
    rw [rimDegrees, degrees, degrees, degrees, ← List.flatMap_append, List.take_append_drop]
  dsimp only
  rw [he, ← (degree_totals _ legal).1, List.drop_left, List.take_left, rimDegrees,
    decode_rotate s k hk]
  exact List.flatMap_append

/-- The analyzer shifts lattice vector labels and rim atoms together.
A canonical cut at step k moves k runs and the sum of their lengths in atoms. -/
theorem canonical_trace (i : Label) (ks : List Nat) (hl : Legal ks)
    (hb : ks.sum = 2 * ks.length) (hn : chiral (walk i ks) ≠ (0, 0)) :
    ∃ (r : Label) (k : Nat),
      let s := relabel r (walk i ks)
      sector (chiral (canonical s)) ∧ k < ks.length ∧ canonical s = rotate s k ∧
      decode (canonical s) = ks.drop k ++ ks.take k ∧
      rimDegrees (canonical s) =
        (degrees ks).drop (ks.take k).sum ++ (degrees ks).take (ks.take k).sum := by
  obtain ⟨r, hr, _⟩ := unique_normalization _ hn
  let s := relabel r (walk i ks)
  have len : s.length = ks.length := by simp [s, relabel, walk_length]
  have hd : decode s = ks := by simp only [s, decode_relabel, decode_walk _ _ hl hb]
  have hpos : 0 < ks.length := List.length_pos_iff.mpr (by rintro rfl; exact hn rfl)
  obtain ⟨k, hk, he⟩ := (shift_canonical s).exists_rotate (by omega)
  refine ⟨r, k, (shift_canonical s).chiral_eq ▸ hr, by omega, he, ?_, ?_⟩
  · rw [he, decode_rotate s k (Nat.le_of_lt hk), hd]
  · have h := rimDegrees_rotate s k (Nat.le_of_lt hk) (by rwa [hd])
    rw [he]
    simpa only [rimDegrees, hd] using h

/-- The run length and atom count tests characterize edge configurations
built from legal runs with zero total turn. A nanotube also requires
a nonzero chiral vector. Physical realizability is a separate question. -/
theorem valid_iff (s : Edge) :
    (0 ∉ decode s ∧ (rimDegrees s).length = 2 * s.length) ↔
      ∃ i ks, Legal ks ∧ ks.sum = 2 * ks.length ∧ walk i ks = s := by
  constructor
  · intro h
    have hl := (legal_decode s).mpr h.1
    have hb := (balanced _).mp ((length_test s hl).mp h.2)
    exact ⟨s.headD 0, decode s, hl, hb, walk_decode s⟩
  · rintro ⟨i, ks, hl, hb, rfl⟩
    rw [← legal_decode, rimDegrees, decode_walk i ks hl hb, walk_length]
    exact ⟨hl, (degree_counts ks hl hb).1⟩

-- Frame 0 of the guide, including the turn across the canonical cut.
example : decode [0,0,0,1,1,0,0,0,1,1,0,0,1,1,1,1] =
    [2,2,3,2,1,2,2,3,2,1,2,3,2,2,2,1] := by decide
example : rimDegrees [0,1,0,1] = [3,2,2,3,3,2,2,3] := by decide
example : rimDegrees [0,0,0] = [3,2,3,2,3,2] := by decide

-- Name aliases keep earlier rewrite and simplification proofs working.
run_cmd Lean.modifyEnv fun env =>
  env
    |> fun e => Lean.addAlias e `SWCNT.Atoms.wordDegrees ``rimDegrees
    |> fun e => Lean.addAlias e `SWCNT.Atoms.wordDegrees_walk ``rimDegrees_walk
    |> fun e => Lean.addAlias e `SWCNT.Atoms.wordDegrees_rotate ``rimDegrees_rotate

end SWCNT.Atoms
