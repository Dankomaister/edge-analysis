import Lattice

/-!
A run follows consecutive exposed sides of one hexagon. At visit j,
kⱼ counts those sides and sⱼ labels the incoming lattice vector.
The analyzer uses the ideal honeycomb even when atoms are displaced.
Lengths use the lattice constant a as unit. Multiplying both lattice
coordinates by three makes the carbon vertices integral.
-/

namespace SWCNT.Rim

def add (p q : Vec) : Vec := (p.1 + q.1, p.2 + q.2)
def diff (p q : Vec) : Vec := (p.1 - q.1, p.2 - q.2)
def neighbor (i : Label) : Vec := (3 * (step i).1, 3 * (step i).2)
def vertex (i : Label) : Vec := add (step (i + 5)) (step i)

/-- The side from vertex i to i+1 has its midpoint halfway to
neighbor i. The adjacent hexagon traverses the same bond backwards
on its opposite side. The two endpoints determine the translation. -/
theorem shared_side : ∀ i : Label,
    add (vertex i) (vertex (i + 1)) = neighbor i ∧
    add (neighbor i) (vertex (i + 3)) = vertex (i + 1) ∧
    add (neighbor i) (vertex (i + 4)) = vertex i ∧
    diff (vertex (i + 1)) (vertex (i + 3)) = neighbor i := by decide

/-- All six vertices are equidistant from the center. All six sides
are bonds of the same length and the center spacing squared is three
times the bond length squared. The ordered basis is clockwise, so a
positive determinant puts the center on the right of a directed side. -/
theorem regular : ∀ i : Label,
    normSq (vertex i) = 3 ∧
    normSq (diff (vertex (i + 1)) (vertex i)) = 3 ∧
    normSq (neighbor i) = 3 * normSq (diff (vertex (i + 1)) (vertex i)) ∧
    (vertex i).1 * (vertex (i + 1)).2 - (vertex i).2 * (vertex (i + 1)).1 > 0 := by
  decide

/-- Sum of unrolled center-to-center displacements in scaled coordinates. -/
def displacement : Edge → Vec
  | [] => (0,0)
  | i :: s => add (neighbor i) (displacement s)

theorem displacement_eq (s : Edge) :
    displacement s = (3 * (chiral s).1, 3 * (chiral s).2) := by
  induction s with
  | nil => decide
  | cons i s ih => simp [displacement, add, neighbor, chiral, ih]; omega

/-- Moving through k exposed sides advances the side index k times. -/
def along (i : Label) : Nat → Label
  | 0 => i
  | k+1 => along i k + 1

/-- The analyzer computes sⱼ₊₁ = (sⱼ + kⱼ − 2) mod 6 by adding 4. -/
def advance (i : Label) (k : Nat) : Label := Fin.ofNat 6 (i.val + k + 4)

/-- Enter on the opposite side i+3, pass k exposed sides clockwise,
then leave through the next shared side. This changes direction by
k−2 in units of 60 degrees, modulo six. -/
theorem local_turn (i : Label) (k : Nat) :
    along (i+3) k + 1 = advance i k ∧
    ((advance i k).val : Int) = (i.val + (k : Int) - 2) % 6 := by
  have hv : (along (i+3) k).val = (i.val + 3 + k) % 6 := by
    induction k with
    | zero => simp [along, Fin.val_add]; rfl
    | succ k ih => simp only [along, Fin.val_add, ih]; omega
  constructor
  · apply Fin.ext
    simp only [Fin.val_add, hv, advance, Fin.val_ofNat]
    omega
  · simp only [advance, Fin.val_ofNat]
    omega

def netTurn : List Nat → Int
  | [] => 0
  | k :: ks => k - (2 : Int) + netTurn ks

theorem total_turn (ks : List Nat) :
    netTurn ks = ks.sum - 2 * (ks.length : Int) := by
  induction ks with
  | nil => decide
  | cons k ks ih => simp [netTurn, ih]; omega

/-- For B exposed bonds in L runs, zero total turn requires B = 2L.
An extra full turn would restore the starting label but fail this test. -/
theorem balanced (ks : List Nat) : netTurn ks = 0 ↔ ks.sum = 2 * ks.length := by
  rw [total_turn]
  omega

/-- Local boundary test. Of at most three incident bonds, two are
exposed. Count faces containing both, or either one and the third.
If the owner changes, the two owners share that third bond. -/
theorem owner_change (both left right : Nat)
    (h₁ : both + left = 1) (h₂ : both + right = 1) :
    (both = 1 ∧ left = 0 ∧ right = 0) ∨
    (both = 0 ∧ left = 1 ∧ right = 1) := by omega

/-- Run lengths are differences between successive positions where the
hexagon owner changes. Include the next copy of the starting position. -/
def gaps (a : Nat) : List Nat → List Nat
  | [] => []
  | b :: rest => (b - a) :: gaps b rest

theorem gaps_total (a z : Nat) (xs : List Nat)
    (h : (a :: (xs ++ [z])).Pairwise (· < ·)) :
    (gaps a (xs ++ [z])).length = xs.length + 1 ∧
    (gaps a (xs ++ [z])).sum + a = z := by
  induction xs generalizing a with
  | nil =>
    simp at h
    simp [gaps]
    omega
  | cons b xs ih =>
    rw [List.cons_append, List.pairwise_cons] at h
    have hab := h.1 b (by simp)
    obtain ⟨hl,hs⟩ := ih b h.2
    simp [gaps,hl]
    omega

theorem boundary_test (first n : Nat) (rest : List Nat)
    (h : (first :: (rest ++ [first+n])).Pairwise (· < ·)) :
    netTurn (gaps first (rest ++ [first+n])) = 0 ↔
      n = 2 * (first :: rest).length := by
  obtain ⟨hl,hs⟩ := gaps_total _ _ _ h
  rw [balanced, hl, List.length_cons]
  omega

def finish (i : Label) : List Nat → Label
  | [] => i
  | k :: ks => finish (advance i k) ks

/-- Record one incoming lattice vector label per run, starting with i. -/
def walk (i : Label) : List Nat → Edge
  | [] => []
  | k :: ks => i :: walk (advance i k) ks

theorem walk_length (i : Label) (ks : List Nat) : (walk i ks).length = ks.length := by
  induction ks generalizing i <;> simp_all [walk]

theorem finish_val (i : Label) (ks : List Nat) :
    ((finish i ks).val : Int) = (i.val + netTurn ks) % 6 := by
  induction ks generalizing i with
  | nil => simp only [finish, netTurn]; omega
  | cons k ks ih =>
    rw [finish, ih, (local_turn i k).2, netTurn, Int.emod_add_emod]
    omega

theorem circuit (i : Label) (ks : List Nat) (h : ks.sum = 2 * ks.length) :
    finish i ks = i := by
  have hf := finish_val i ks
  rw [(balanced ks).mpr h] at hf
  apply Fin.ext
  omega

/-- Start just after the entry side. Each new exposed side contributes
one directed C–C bond. Its endpoints are consecutive hexagon vertices. -/
def bonds (entry : Label) : Nat → Vec
  | 0 => (0,0)
  | k+1 =>
    let side := along entry k + 1
    add (bonds entry k) (diff (vertex (side+1)) (vertex side))

theorem bonds_span (entry : Label) (k : Nat) :
    bonds entry k = diff (vertex (along entry k + 1)) (vertex (entry + 1)) := by
  induction k with
  | zero => simp [bonds, along, diff]
  | succ k ih => simp [bonds, ih, along, add, diff]; omega

/-- Relative to the *previous* center, a run starts at vertex i and
ends at the exit vertex of the current face. -/
theorem one_run (i : Label) (k : Nat) :
    bonds (i+3) k = diff (add (neighbor i) (vertex (advance i k))) (vertex i) := by
  rw [bonds_span, (local_turn i k).1]
  have h := (shared_side i).2.2.1
  have he : ∀ i : Label, i + 3 + 1 = i + 4 := by decide
  rw [he]
  have hx := congrArg Prod.fst h
  have hy := congrArg Prod.snd h
  simp [add] at hx hy
  simp [diff,add]
  omega

def perimeter : Label → List Nat → Vec
  | _, [] => (0,0)
  | i, k :: ks => add (bonds (i+3) k) (perimeter (advance i k) ks)

theorem perimeter_span (i : Label) (ks : List Nat) :
    perimeter i ks =
      diff (add (displacement (walk i ks)) (vertex (finish i ks))) (vertex i) := by
  induction ks generalizing i with
  | nil => simp [perimeter, walk, displacement, finish, diff, add]
  | cons k ks ih =>
    rw [perimeter, one_run, ih, walk, displacement, finish]
    simp [add, diff]
    omega

/-- On a balanced rim the actual exposed-bond walk on the unrolled ideal
sheet has the same displacement as the lattice walk. The vertex offsets
at the cut cancel. Divide both coordinates by three to obtain (n,m). -/
theorem perimeter_chiral (i : Label) (ks : List Nat) (h : ks.sum = 2 * ks.length) :
    perimeter i ks = (3 * (chiral (walk i ks)).1, 3 * (chiral (walk i ks)).2) := by
  rw [perimeter_span, circuit i ks h, displacement_eq]
  simp [add,diff]

/-- Ideal rim marker at bond offset j within a run, relative to the
preceding hexagon center. In coordinates scaled by three, the offset
from the new center is the sum of two lattice vectors. -/
def marker (i : Label) (j : Nat) : Vec :=
  add (neighbor i) (add (step (Fin.ofNat 6 (i.val + 3 + j)))
                       (step (Fin.ofNat 6 (i.val + 4 + j))))

theorem marker_position (i : Label) (j : Nat) :
    marker i j = add (vertex i) (bonds (i+3) j) := by
  have prev : Fin.ofNat 6 (i.val + 3 + j) = advance i j + 5 := by
    apply Fin.ext
    simp only [advance, Fin.val_ofNat, Fin.val_add]
    omega
  rw [marker, prev, Nat.add_right_comm i.val 4 j, one_run]
  change add (neighbor i) (vertex (advance i j)) = _
  simp [add, diff]
  omega

/-- Each ideal marker lies on the path of exposed bonds from the first
vertex, after any number of runs and any offset within a run. -/
theorem marker_perimeter (i : Label) (ks : List Nat) (j : Nat) :
    add (displacement (walk i ks)) (marker (finish i ks) j) =
      add (vertex i) (add (perimeter i ks) (bonds (finish i ks + 3) j)) := by
  rw [marker_position, perimeter_span]
  simp [add, diff]
  omega

/-- Consecutive markers are one bond length apart. At the end of a run the
next face supplies the same endpoint, including at the cyclic seam. -/
theorem marker_bond (i : Label) (j : Nat) :
    normSq (diff (marker i (j+1)) (marker i j)) = 3 ∧
    marker i j = add (neighbor i) (marker (advance i j) 0) := by
  constructor
  · rw [marker_position, marker_position, bonds]
    have cancel (a b c : Vec) : diff (add a (add b c)) (add a b) = c := by
      apply Prod.ext <;> simp [add, diff] <;> omega
    rw [cancel]
    exact (regular _).2.1
  · rw [marker_position, marker_position, one_run]
    simp [bonds, add, diff]
    omega

theorem walk_append (i : Label) (xs ys : List Nat) :
    walk i (xs ++ ys) = walk i xs ++ walk (finish i xs) ys := by
  induction xs generalizing i <;> simp_all [walk,finish]

theorem finish_append (i : Label) (xs ys : List Nat) :
    finish i (xs ++ ys) = finish (finish i xs) ys := by
  induction xs generalizing i <;> simp_all [finish]

private theorem chiral_append (xs ys : Edge) :
    chiral (xs ++ ys) = add (chiral xs) (chiral ys) := by
  induction xs with
  | nil => simp [chiral, add]
  | cons i xs ih => simp [chiral, ih, add, Int.add_assoc]

/-- In a reflected traversal the incoming step of a run corresponds to
the old outgoing step. The endpoint corrections cancel on a circuit. -/
private theorem mirror_walk (i : Label) (ks : List Nat) :
    finish (1 - finish i ks) ks.reverse = 1 - i ∧
    add (chiral (walk (1 - finish i ks) ks.reverse)) (step (1-i)) =
      add (chiral (walk i ks)).swap (step (1 - finish i ks)) := by
  induction ks generalizing i with
  | nil => simp [finish, walk, chiral]
  | cons k ks ih =>
    have inv : advance (1 - advance i k) k = 1 - i := by
      apply Fin.ext
      simp only [advance, Fin.val_ofNat, Fin.val_sub]
      omega
    have swap : ∀ i : Label, step (1-i) = (step i).swap := by decide
    obtain ⟨hf, hs⟩ := ih (advance i k)
    rw [List.reverse_cons, finish, finish_append, walk_append, hf, finish, finish, inv]
    refine ⟨rfl, ?_⟩
    rw [chiral_append]
    simp only [add, Prod.mk.injEq, Prod.fst_swap, Prod.snd_swap, swap, walk, chiral] at hs ⊢
    omega

/-- Reflecting the physical rim reverses the order of the exposed runs.
The reflection i ↦ 1−i exchanges the basis vectors and the chiral indices.
Both (n,m) and (m,n) lie in the reporting sector when n and m are positive. -/
theorem mirror_chiral (i : Label) (ks : List Nat) (hb : ks.sum = 2 * ks.length) :
    chiral (walk (1-i) ks.reverse) = (chiral (walk i ks)).swap := by
  have h := (mirror_walk i ks).2
  rw [circuit i ks hb] at h
  simp [add] at h
  exact Prod.ext h.1 h.2

theorem walk_relabel (i d : Label) (ks : List Nat) :
    relabel d (walk i ks) = walk (i+d) ks := by
  induction ks generalizing i with
  | nil => rfl
  | cons k ks ih =>
    have he : advance i k + d = advance (i+d) k := by
      apply Fin.ext
      simp only [advance, Fin.val_ofNat, Fin.val_add]
      omega
    change (i+d) :: relabel d (walk (advance i k) ks) = (i+d) :: walk (advance (i+d) k) ks
    rw [ih,he]

/-- Changing the starting run on a balanced rim gives a cyclic shift
once the initial lattice vector labels agree. -/
theorem cut (i j : Label) (xs ys : List Nat)
    (h : (xs ++ ys).sum = 2 * (xs ++ ys).length) :
    ∃ d : Label, Shift (relabel d (walk i (xs ++ ys))) (walk j (ys ++ xs)) := by
  let a := finish j ys
  have hb : (ys ++ xs).sum = 2 * (ys ++ xs).length := by
    simp only [List.sum_append, List.length_append] at h ⊢
    omega
  have hf : finish a xs = j := by rw [show a = finish j ys from rfl, ← finish_append, circuit _ _ hb]
  have sub_add : ∀ i a : Label, i + (a - i) = a := by decide
  refine ⟨a-i, ?_⟩
  rw [walk_relabel, sub_add, walk_append, hf, walk_append j ys]
  exact ⟨walk a xs, walk j ys, rfl, rfl⟩

/-- The reported edge configuration is independent of the starting run. -/
theorem start_independent (i j r u : Label) (xs ys : List Nat)
    (h : (xs ++ ys).sum = 2 * (xs ++ ys).length)
    (h₁ : sector (chiral (relabel r (walk i (xs ++ ys)))))
    (h₂ : sector (chiral (relabel u (walk j (ys ++ xs))))) :
    canonical (relabel r (walk i (xs ++ ys))) =
    canonical (relabel u (walk j (ys ++ xs))) := by
  obtain ⟨_, hs⟩ := cut i j xs ys h
  exact normalized_eq hs h₁ h₂

/-! Coordinate system for an unrolled rim diagram. In scaled Cartesian
coordinates (x,y) represents (x,√3 y) on a screen with y pointing down.
The common divisor √(a²+3b²) is omitted in these exact identities. -/
def screen (c p : Vec) : Vec :=
  (p.1*c.1 + 3*p.2*c.2, p.2*c.1 - p.1*c.2)

def squared (p : Vec) : Int := p.1*p.1 + 3*p.2*p.2

theorem horizontal (c : Vec) : screen c c = (squared c, 0) := by
  simp [screen, squared]; grind

theorem screen_length (c p : Vec) :
    squared (screen c p) = squared c * squared p := by
  simp only [squared, screen]
  grind

theorem screen_add (c p q : Vec) :
    screen c (cart (add p q)) = add (screen c (cart p)) (screen c (cart q)) := by
  simp [screen, add, cart]
  grind

theorem unroll_scale (p : Vec) (h : p ≠ (0,0)) : 0 < squared (cart p) := by
  rcases p with ⟨x,y⟩
  have pos : ∀ a : Int, a ≠ 0 → 0 < a*a := by
    intro a ha
    rw [← Int.natAbs_mul_self' a]
    exact Int.mul_pos (by omega) (by omega)
  simp [squared,cart]
  by_cases hy : y = 0
  · have hx : 2*x ≠ 0 := by
      simp [hy] at h
      omega
    simpa [hy] using pos _ hx
  · have h₁ := pos _ hy
    have h₂ := Int.sq_nonneg (2*x+y)
    grind

-- Frame 0 of the guide, in the chosen basis and at the canonical cut.
example : walk 0 [2,2,3,2,1,2,2,3,2,1,2,3,2,2,2,1] =
    [0,0,0,1,1,0,0,0,1,1,0,0,1,1,1,1] := by decide

/-! Carbon adjacency and shared face sides. Atom indices are natural
numbers. Only accepted neighbor lists, with at most four entries, are
used to index face ownership. -/
namespace Mesh

abbrev Adj := Nat → List Nat

def key (a b : Nat) := (min a b, max a b)

theorem same_key (a b c d : Nat) :
    key a b = key c d ↔ (a = c ∧ b = d) ∨ (a = d ∧ b = c) := by
  simp only [key, Prod.mk.injEq]
  omega

/-- Add a carbon pair, used for distinct indices a and b. -/
def insert (g : Adj) (a b x : Nat) :=
  if x = a then g x ++ [b] else if x = b then g x ++ [a] else g x

/-- Updating both endpoints of a bond adds exactly the corresponding
unordered pair. All other entries retain their membership. -/
theorem insert_mem (g : Adj) (a b x y : Nat) :
    y ∈ insert g a b x ↔ y ∈ g x ∨ key x y = key a b := by
  rw [same_key, insert]
  grind

def Symmetric (g : Adj) := ∀ a b, b ∈ g a ↔ a ∈ g b

theorem insert_symmetric {g : Adj} (sym : Symmetric g) (a b : Nat) :
    Symmetric (insert g a b) := by
  intro x y
  rw [insert_mem, insert_mem, sym x y, same_key, same_key]
  grind

/-- Visiting a distinct pair once preserves simplicity of the graph. -/
theorem insert_simple {g : Adj} (sym : Symmetric g) (once : ∀ x, (g x).Nodup)
    (loops : ∀ x, x ∉ g x) {a b : Nat} (diff : a ≠ b) (fresh : b ∉ g a) (x : Nat) :
    (insert g a b x).Nodup ∧ x ∉ insert g a b x := by
  constructor
  · have : a ∉ g b := fun h => fresh ((sym a b).mpr h)
    unfold insert
    split <;> simp_all [List.nodup_append] <;> grind
  · rw [insert_mem, same_key]
    grind

/-- In a graph of bounded degree, the two local capacity checks
are necessary and sufficient to fit the additional bond. -/
theorem insert_fits (g : Adj) (a b : Nat) (bounded : ∀ x, (g x).length ≤ 4) :
    (∀ x, (insert g a b x).length ≤ 4) ↔ (g a).length < 4 ∧ (g b).length < 4 := by
  constructor
  · intro h
    have ha := h a
    have hb := h b
    simp [insert] at ha hb
    grind
  · rintro ⟨ha,hb⟩ x
    unfold insert
    split <;> simp_all <;> grind

/-- A side slot is the smaller endpoint paired with the position of
its larger neighbor in the fixed carbon adjacency list. -/
def slot (g : Adj) (a b : Nat) :=
  (min a b, (g (min a b)).idxOf (max a b))

private theorem larger_mem {g : Adj} (sym : Symmetric g) {a b : Nat} (h : b ∈ g a) :
    max a b ∈ g (min a b) := by
  by_cases hab : a ≤ b
  · simpa [Nat.min_eq_left hab, Nat.max_eq_right hab] using h
  · have hba := Nat.le_of_not_ge hab
    simpa [Nat.min_eq_right hba, Nat.max_eq_left hba] using (sym a b).mp h

theorem slot_bound {g : Adj} (sym : Symmetric g) (bounded : ∀ i, (g i).length ≤ 4)
    {a b : Nat} (h : b ∈ g a) : (slot g a b).2 < 4 :=
  Nat.lt_of_lt_of_le (List.idxOf_lt_length_of_mem (larger_mem sym h)) (bounded _)

theorem same_slot {g : Adj} (sym : Symmetric g) {a b c d : Nat}
    (hab : b ∈ g a) (hcd : d ∈ g c) :
    slot g a b = slot g c d ↔ key a b = key c d := by
  simp only [slot, key, Prod.mk.injEq]
  constructor
  · rintro ⟨hl, hi⟩
    have h₁ := List.getElem_idxOf (List.idxOf_lt_length_of_mem (larger_mem sym hab))
    have h₂ := List.getElem_idxOf (List.idxOf_lt_length_of_mem (larger_mem sym hcd))
    exact ⟨hl, (h₁.symm.trans (getElem_congr (congrArg g hl) hi _)).trans h₂⟩
  · rintro ⟨hl, hh⟩
    rw [hl, hh]
    simp

/-- When scanning in descending order, the current row is copied
before edits and every smaller row is still untouched. A direct index
in that copy or a lookup in a smaller row reads the original slot. -/
theorem descending_slot (g outside : Adj) (u v i : Nat)
    (ne : u ≠ v) (row : (g u).Nodup) (hi : i < (g u).length) (hv : (g u)[i] = v)
    (smaller : ∀ x, x < u → outside x = g x) :
    (if u < v then (u, i) else (v, (outside v).idxOf u)) = slot g u v := by
  unfold slot
  split
  · next h =>
      rw [Nat.min_eq_left (by omega), Nat.max_eq_right (by omega), ← hv,
        row.idxOf_getElem i hi]
  · next h =>
      rw [smaller _ (by omega), Nat.min_eq_right (by omega), Nat.max_eq_left (by omega)]

/-- The cache key includes every row, including empty rows, and the
order of each neighbor list. A cached topology can be substituted in
the analysis of the current frame. The coordinates used to orient the
rims are always the current ones. -/
theorem reuse_topology {Topology Coordinates Result : Type}
    (build : List (List Nat) → Topology) (orient : Topology → Coordinates → Result)
    (old current : List (List Nat)) (cached : Topology) (xyz : Coordinates)
    (valid : cached = build old) (size : old.length = current.length)
    (rows : ∀ i (h₁ : i < old.length) (h₂ : i < current.length), old[i] = current[i]) :
    orient cached xyz = orient (build current) xyz ∧ cached = build current := by
  rw [valid, List.ext_getElem size rows]
  exact ⟨rfl, rfl⟩

/-- A hexagonal face has six distinct vertices, all six perimeter bonds
and none of the nine other possible bonds. Canonicalize it by starting
at the smallest vertex and going to the smaller of its two neighbors. -/
def inducedSix (g : Adj) (s a b c d e : Nat) : Prop :=
  [s,a,b,c,d,e].Nodup ∧ (∀ x ∈ [a,b,c,d,e], s < x) ∧ a < e ∧
  a ∈ g s ∧ b ∈ g a ∧ c ∈ g b ∧ d ∈ g c ∧ e ∈ g d ∧ s ∈ g e ∧
  b ∉ g s ∧ c ∉ g s ∧ d ∉ g s ∧ c ∉ g a ∧ d ∉ g a ∧ e ∉ g a ∧
  d ∉ g b ∧ e ∉ g b ∧ e ∉ g c

/-- Vertices at graph distance at most two from the DFS root. -/
def near (g : Adj) (s x : Nat) : Prop :=
  x = s ∨ x ∈ g s ∨ ∃ a ∈ g s, x ∈ g a

/-- For each changed neighbor list, mark possible roots within two
bonds in the current undirected graph. -/
def dirty (current previous : Adj) (s : Nat) : Prop :=
  ∃ x, current x ≠ previous x ∧ near current x s

theorem clean_iff {g h : Adj} (sym : Symmetric g) {s : Nat} :
    ¬dirty g h s ↔ ∀ x, near g s x → g x = h x := by
  have rev (u v : Nat) : near g u v → near g v u := by
    rintro (eq | edge | ⟨a, edge, step⟩)
    · exact .inl eq.symm
    · exact .inr (.inl ((sym u v).mp edge))
    · exact .inr (.inr ⟨a, (sym a v).mp step, (sym u a).mp edge⟩)
  constructor
  · intro clean x hx
    exact Decidable.byContradiction fun changed => clean ⟨x, changed, rev s x hx⟩
  · rintro agree ⟨x, changed, hx⟩
    exact changed (agree x (rev x s hx))

/-- Checking the neighbor lists in one graph also catches changes
that would destroy a previously present hexagon. -/
theorem near_reverse {g h : Adj} {s : Nat}
    (agree : ∀ x, near g s x → g x = h x) :
    ∀ x, near h s x → h x = g x := by
  intro x hx
  apply Eq.symm
  apply agree
  have root := agree s (.inl rfl)
  unfold near at hx
  rw [← root] at hx
  rcases hx with eq | edge | ⟨a, edge, step⟩
  · exact .inl eq
  · exact .inr (.inl edge)
  · rw [← agree a (.inr (.inl edge))] at step
    exact .inr (.inr ⟨a, edge, step⟩)

private theorem preserve_hexagon {g h : Adj} (gs : Symmetric g) (hs : Symmetric h)
    {s a b c d e : Nat} (agree : ∀ x, near g s x → g x = h x) :
    inducedSix g s a b c d e → inducedSix h s a b c d e := by
  unfold inducedSix
  rw [gs c d, gs c e, hs c d, hs c e]
  intro ring
  have ⟨_, _, _, ha, hb, _, _, he, hz, _⟩ := ring
  have se := (gs e s).mp hz
  have ed := (gs d e).mp he
  rw [← agree s (.inl rfl), ← agree a (.inr (.inl ha)),
    ← agree b (.inr (.inr ⟨a, ha, hb⟩)), ← agree d (.inr (.inr ⟨e, se, ed⟩)),
    ← agree e (.inr (.inl se))]
  exact ring

/-- Only the opposite vertex c can lie outside the checked neighborhood.
All perimeter bonds and all possible chords are therefore determined,
including absences. This proves equality of the rooted cycle sets. -/
theorem reuse_root {g h : Adj} (gs : Symmetric g) (hs : Symmetric h)
    {s : Nat} (agree : ∀ x, near g s x → g x = h x) (a b c d e : Nat) :
    inducedSix g s a b c d e ↔ inducedSix h s a b c d e :=
  ⟨preserve_hexagon gs hs agree, preserve_hexagon hs gs (near_reverse agree)⟩

/-- A complete enumeration in the lexicographic order given by DFS
on strictly increasing neighbor lists. -/
def rootedFaces (g : Adj) (s : Nat) (faces : List (List Nat)) : Prop :=
  faces.Pairwise (· < ·) ∧ ∀ f, f ∈ faces ↔
    ∃ a b c d e, f = [s,a,b,c,d,e] ∧ inducedSix g s a b c d e

/-- Under this order, reuse also preserves the face indices. -/
theorem reuse_root_order {g h : Adj} (gs : Symmetric g) (hs : Symmetric h)
    {s : Nat} (clean : ¬dirty g h s)
    {fs ts : List (List Nat)} (hf : rootedFaces g s fs) (ht : rootedFaces h s ts) :
    fs = ts := by
  have uniq {xs : List (List Nat)} (hx : xs.Pairwise (· < ·)) : xs.Nodup :=
    hx.imp (S := (· ≠ ·)) (fun {a b} h eq => List.lt_irrefl b (eq ▸ h))
  refine List.Perm.eq_of_pairwise (fun _ _ _ _ x y => (List.lt_asymm x y).elim)
    hf.1 ht.1 ((List.perm_ext_iff_of_nodup (uniq hf.1) (uniq ht.1)).mpr ?_)
  intro f
  simp only [hf.2 f, ht.2 f, reuse_root gs hs ((clean_iff gs).mp clean)]

end Mesh
end SWCNT.Rim
