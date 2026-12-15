import Atoms

/-!
Outer edge atoms (degree 2) receive labels from their maximal equal-degree
groups. Inner edge atoms (degree 3) retain their motif with no atom label.
Motifs.lean constructs the groups, including those crossing the first atom.
-/

namespace SWCNT.Atoms

open Rim

/-! At the start of side i we arrive from vertex i-1. If the owner
changes we continue on the next hexagon after its shared side i+3.
The common vertex is identified by Rim.shared_side. -/
def incoming (i : Label) := diff (vertex i) (vertex (i+5))

def outgoing (i : Label) (d : Nat) :=
  if d = 2 then diff (vertex (i+1)) (vertex i)
  else diff (add (neighbor i) (vertex (i+5))) (vertex i)

def det2 (a b : Vec) : Int := a.1*b.2 - a.2*b.1

/-- In the clockwise lattice basis, a positive determinant gives a
clockwise turn. Both bonds have squared length 3, and their sum has
squared length 9, so the turn has cosine 1/2 in either case. -/
theorem perimeter_turns : ∀ i : Label,
    let a := incoming i
    let b := outgoing i 2
    let c := outgoing i 3
    normSq a = 3 ∧ normSq b = 3 ∧ normSq c = 3 ∧
    normSq (add a b) = 9 ∧ normSq (add a c) = 9 ∧
    det2 a b = 3 ∧ det2 a c = -3 := by decide

inductive Kind where
  | zigzag | armchair | hexagon | other
  deriving DecidableEq, Repr

open Kind

/-- The nonempty twofold groups of sizes one, two and three give Z, A
and H respectively. Longer twofold groups receive the explicit label
other. A threefold atom has no label, regardless of group size. -/
def classify (degree n : Nat) : Option Kind :=
  if degree = 2 then
    match n with
    | 0 => none
    | 1 => some zigzag
    | 2 => some armchair
    | 3 => some hexagon
    | _+4 => some other
  else none

theorem classification (n : Nat) (hn : 0 < n) :
    (classify 2 n = some zigzag ↔ n = 1) ∧ (classify 2 n = some armchair ↔ n = 2) ∧
    (classify 2 n = some hexagon ↔ n = 3) ∧ (classify 2 n = some other ↔ 4 ≤ n) := by
  match n with
  | 0 => omega
  | 1 | 2 | 3 => decide
  | m+4 => simp [classify]

theorem threefold_unlabeled (n : Nat) : classify 3 n = none := rfl

theorem label_iff (d n : Nat) (hn : 0 < n) : (classify d n).isSome ↔ d = 2 := by
  match n with
  | 0 => omega
  | 1 | 2 | 3 | _+4 => simp [classify]

/-- The basis can rotate without changing the indexed degrees or groups. -/
theorem relabel_degrees (r : Label) (s : Edge) :
    wordDegrees (relabel r s) = wordDegrees s := by
  rw [wordDegrees, decode_relabel, wordDegrees]

/-- Count d--d bonds by their starting position, with z after the list.
The last run closes onto the first degree-3 vertex. -/
def pairsTo (d z : Nat) : List Nat → Nat
  | [] => 0
  | x :: xs => (if x = d ∧ xs.headD z = d then 1 else 0) + pairsTo d z xs

def pairs (d : Nat) (ds : List Nat) := pairsTo d (ds.headD 3) ds

private theorem pairs_append (d z : Nat) (xs ys : List Nat) :
    pairsTo d z (xs ++ ys) =
      pairsTo d (ys.headD z) xs + pairsTo d z ys := by
  induction xs with
  | nil => simp [pairsTo]
  | cons x xs ih =>
    have head : (xs ++ ys).headD z = xs.headD (ys.headD z) := by cases xs <;> rfl
    rw [List.cons_append, pairsTo, head, ih, pairsTo, Nat.add_assoc]

/-- Per run there are k-2 adjacent pairs of twos (saturating at zero).
A pair of threes occurs exactly when that run has a single side. -/
theorem block_pairs (k : Nat) (hk : 1 ≤ k ∧ k ≤ 5) :
    pairsTo 2 3 (block k) = k - 2 ∧
    pairsTo 3 3 (block k) = (if k = 1 then 1 else 0) := by
  have : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 := by omega
  rcases this with rfl | rfl | rfl | rfl | rfl <;> decide

theorem pair_formula (ks : List Nat) (hl : Legal ks) :
    pairs 2 (degrees ks) = (ks.map (· - 2)).sum ∧
    pairs 3 (degrees ks) = ks.count 1 ∧
    pairs 2 (degrees ks) + 2 * ks.length = pairs 3 (degrees ks) + ks.sum := by
  have head (xs : List Nat) : (degrees xs).headD 3 = 3 := by
    cases xs <;> rfl
  simp only [pairs, head]
  induction ks with
  | nil => decide
  | cons k ks ih =>
    obtain ⟨hk, ht⟩ := List.forall_mem_cons.mp hl
    have := ih ht
    have h := block_pairs k hk
    have he : degrees (k :: ks) = block k ++ degrees ks := by simp [degrees]
    rw [he, pairs_append, pairs_append 3, head]
    simp only [List.map_cons, List.sum_cons, List.count_cons, beq_iff_eq, List.length_cons]
    split <;> split at h <;> omega

/-- This equality counts 2--2 and 3--3 bonds. Two bonds can share an
endpoint within a single motif, so atom and motif totals can differ. -/
theorem equal_pairs (s : Edge) (hl : Legal (decode s)) (hb : Rim.netTurn (decode s) = 0) :
    pairs 2 (wordDegrees s) = pairs 3 (wordDegrees s) := by
  have h := (pair_formula (decode s) hl).2.2
  rw [(Rim.balanced _).mp hb] at h
  exact Nat.add_right_cancel h

end SWCNT.Atoms
