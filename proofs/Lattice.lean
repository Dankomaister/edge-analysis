import Std

/-!
Graphene lattice vectors and edge configurations in docs/edge-vectors.md.
Each label i selects one of the six shortest vectors aᵢ, numbered clockwise
from 0 to 5. An edge configuration s lists the incoming labels sⱼ in rim
order. A cyclic shift moves the cut between runs and preserves orientation.
-/

namespace SWCNT

abbrev Label := Fin 6
abbrev Edge := List Label
abbrev Vec := Int × Int

/-- Coordinates of aᵢ in the ordered basis (a₀, a₁). -/
def step : Label → Vec
  | 0 => (1, 0)
  | 1 => (0, 1)
  | 2 => (-1, 1)
  | 3 => (-1, 0)
  | 4 => (0, -1)
  | 5 => (1, -1)

/-- With lattice constant a = √3 ℓ_CC, the integer pair (x,y) represents
the Cartesian vector (a/2)·(x,−√3 y). -/
def cart (p : Vec) : Vec := (2*p.1 + p.2, p.2)

def normSq (p : Vec) : Int := p.1*p.1 + p.1*p.2 + p.2*p.2

theorem cart_norm (p : Vec) :
    (cart p).1 * (cart p).1 + 3 * (cart p).2 * (cart p).2 = 4 * normSq p := by
  unfold cart normSq
  grind

theorem table :
    ([0,1,2,3,4,5] : Edge).map (cart ∘ step) =
      [(2,0), (1,1), (-1,1), (-2,0), (-1,-1), (1,-1)] := by decide

theorem step_norm : ∀ i : Label, normSq (step i) = 1 := by decide

theorem opposite :
    ∀ i : Label, step (i + 3) = (-(step i).1, -(step i).2) := by decide

theorem a₂ : step 2 = ((step 1).1 - (step 0).1, (step 1).2 - (step 0).2) := by
  decide

private theorem small_square (x : Int) (h : x^2 ≤ 2) : -1 ≤ x ∧ x ≤ 1 := by
  have h' : x*x ≤ 2 := by grind
  have hm := Int.mul_self_le_mul_self (a := 2) (b := -x) (by decide)
  rw [Int.neg_mul_neg] at hm
  have hp := Int.mul_self_le_mul_self (a := 2) (b := x) (by decide)
  omega

/-- Twice the squared norm equals n² + m² + (n+m)². A lattice vector
of length at most a has n, m and n+m all in {−1, 0, 1}. -/
theorem shortest (p : Vec) :
    p ≠ (0, 0) ∧ normSq p ≤ 1 ↔ ∃ i : Label, p = step i := by
  constructor
  · rcases p with ⟨n, m⟩
    intro h
    have h' : n^2 + m^2 + (n+m)^2 ≤ 2 := by
      have he : n^2 + m^2 + (n+m)^2 = 2 * normSq (n, m) := by
        unfold normSq
        grind
      omega
    have hn₂ := Int.sq_nonneg n
    have hm₂ := Int.sq_nonneg m
    have hs₂ := Int.sq_nonneg (n+m)
    have hn := small_square n (by omega)
    have hm := small_square m (by omega)
    have hs := small_square (n+m) (by omega)
    have hn0 : n ≠ 0 ∨ m ≠ 0 := by
      exact Decidable.not_and_iff_or_not.mp (by simpa using h.1)
    have hd : (n, m) = step 0 ∨ (n, m) = step 1 ∨ (n, m) = step 2 ∨
              (n, m) = step 3 ∨ (n, m) = step 4 ∨ (n, m) = step 5 := by
      simp [step]
      omega
    rcases hd with h0 | h1 | h2 | h3 | h4 | h5 <;> exact ⟨_, by assumption⟩
  · rintro ⟨i, rfl⟩
    have h : ∀ i, step i ≠ (0, 0) := by decide
    exact ⟨h i, by simp [step_norm]⟩

/-- Sum the lattice vectors of one circuit. The result is the pair of
chiral indices (n,m) in the chiral vector Cₕ = n a₀ + m a₁. -/
def chiral : Edge → Vec
  | [] => (0, 0)
  | i :: s => ((step i).1 + (chiral s).1, (step i).2 + (chiral s).2)

/-- Summing the scaled Cartesian entries of the table gives exactly
the two arguments (after signs and scales) used for the chiral angle. -/
theorem sum_cart (s : Edge) : cart (chiral s) =
    ((s.map fun i => (cart (step i)).1).sum, (s.map fun i => (cart (step i)).2).sum) := by
  induction s with
  | nil => decide
  | cons i s ih =>
    simp [cart, chiral] at ih ⊢
    omega

/-- The circumference satisfies C²/ℓ_CC² = 3(n² + nm + m²).
The factor 3 is a²/ℓ_CC². Multiplying by 4 clears the denominators. -/
theorem circumference_sq (p : Vec) :
    3 * ((cart p).1 ^ 2 + 3 * (cart p).2 ^ 2) = 4 * (3 * normSq p) := by
  have := cart_norm p
  grind

/-- In the conventional sector, the clockwise slope √3·y/x lies
between 0 and 1/√3. Express both inequalities without division. -/
theorem angle_bounds (p : Vec) (hn : 0 < p.1) (hm : 0 ≤ p.2) (hle : p.2 ≤ p.1) :
    0 < (cart p).1 ∧ 0 ≤ (cart p).2 ∧ 3*(cart p).2 ≤ (cart p).1 ∧
    ((cart p).2 = 0 ↔ p.2 = 0) ∧ (3*(cart p).2 = (cart p).1 ↔ p.1 = p.2) := by
  simp [cart]
  omega

/-- Multiplicity nᵢ of label i in s. Use integers for the differences
in the chiral indices. The total number of lattice steps is L = ∑ nᵢ. -/
def count (s : Edge) (i : Label) : Int := s.count i

theorem label_cases : ∀ i : Label, i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 ∨ i = 4 ∨ i = 5 := by
  decide

theorem counts (s : Edge) :
    s.length = count s 0 + count s 1 + count s 2 + count s 3 + count s 4 + count s 5 ∧
    (chiral s).1 = count s 0 - count s 2 - count s 3 + count s 5 ∧
    (chiral s).2 = count s 1 + count s 2 - count s 4 - count s 5 := by
  induction s with
  | nil => decide
  | cons i s ih =>
    unfold count at *
    rcases label_cases i with rfl | rfl | rfl | rfl | rfl | rfl <;>
      simp [chiral, step] <;> omega

theorem excess (s : Edge) :
    s.length - ((chiral s).1 + (chiral s).2) =
      count s 2 + 2 * count s 3 + 2 * count s 4 + count s 5 := by
  have := counts s
  omega

theorem length_lower_bound (s : Edge) : (chiral s).1 + (chiral s).2 ≤ s.length := by
  have h := excess s
  unfold count at h
  omega

theorem length_eq_iff (s : Edge) :
    s.length = (chiral s).1 + (chiral s).2 ↔ ∀ i ∈ s, i = 0 ∨ i = 1 := by
  have h := excess s
  unfold count at h
  have h' : s.length = (chiral s).1 + (chiral s).2 ↔
      s.count 2 = 0 ∧ s.count 3 = 0 ∧ s.count 4 = 0 ∧ s.count 5 = 0 := by omega
  rw [h']
  simp only [List.count_eq_zero]
  constructor
  · intro hn i hi
    rcases label_cases i with rfl | rfl | rfl | rfl | rfl | rfl <;> simp_all
  · intro hmem
    refine ⟨?_, ?_, ?_, ?_⟩ <;> intro hi <;> have := hmem _ hi <;> simp at this

/-- A single cut followed by a swap of the two pieces. -/
def Shift (s t : Edge) : Prop := ∃ a b : Edge, s = a ++ b ∧ t = b ++ a

theorem Shift.refl (s : Edge) : Shift s s := ⟨[], s, by simp, by simp⟩

theorem Shift.symm {s t : Edge} (h : Shift s t) : Shift t s := by
  obtain ⟨a, b, hs, ht⟩ := h
  exact ⟨b, a, ht, hs⟩

theorem Shift.trans {s t u : Edge} (h : Shift s t) (g : Shift t u) : Shift s u := by
  obtain ⟨a, b, rfl, rfl⟩ := h
  obtain ⟨c, d, he, rfl⟩ := g
  rcases List.append_eq_append_iff.mp he with ⟨x, rfl, rfl⟩ | ⟨x, rfl, rfl⟩
  · exact ⟨x, d ++ b, by simp, by simp⟩
  · exact ⟨a ++ c, x, by simp, by simp⟩

theorem Shift.length {s t : Edge} (h : Shift s t) : s.length = t.length := by
  obtain ⟨a, b, rfl, rfl⟩ := h
  simp [Nat.add_comm]

theorem Shift.count_eq {s t : Edge} (h : Shift s t) (i : Label) : count s i = count t i := by
  obtain ⟨a, b, rfl, rfl⟩ := h
  simp [count, Nat.add_comm]

theorem Shift.chiral_eq {s t : Edge} (h : Shift s t) : chiral s = chiral t := by
  apply Prod.ext <;> simp only [(counts s).2.1, (counts t).2.1, (counts s).2.2,
    (counts t).2.2, h.count_eq]

def rotate (s : Edge) (k : Nat) : Edge := s.drop k ++ s.take k

theorem shift_rotate (s : Edge) (k : Nat) : Shift s (rotate s k) :=
  ⟨s.take k, s.drop k, (List.take_append_drop k s).symm, rfl⟩

/-- Include the endpoint k = length for a total definition on the empty list.
On nonempty lists this only duplicates k = 0. -/
def rotations (s : Edge) : List Edge := (List.range (s.length+1)).map (rotate s)

theorem mem_rotations {s t : Edge} : t ∈ rotations s ↔ Shift s t := by
  simp only [rotations, List.mem_map, List.mem_range]
  constructor
  · rintro ⟨k, _, rfl⟩
    exact shift_rotate s k
  · rintro ⟨a, b, rfl, rfl⟩
    exact ⟨a.length, by simp; omega, by simp [rotate]⟩

theorem rotations_ne_nil (s : Edge) : rotations s ≠ [] :=
  List.ne_nil_of_mem (mem_rotations.mpr (Shift.refl s))

/-- A cut at step k sends position j to the original position (j+k) mod L. -/
theorem rotate_index (s : Edge) {k j : Nat} (hk : k < s.length) (hj : j < s.length) :
    (rotate s k)[j]'(by rw [← (shift_rotate s k).length]; exact hj) =
      s[(j + k) % s.length]'(Nat.mod_lt _ (by omega)) := by
  unfold rotate
  rw [List.getElem_append]
  split
  · next h =>
      rw [List.getElem_drop]
      rw [List.length_drop] at h
      exact getElem_congr rfl (by rw [Nat.mod_eq_of_lt (by omega), Nat.add_comm]) _
  · next h =>
      rw [List.getElem_take]
      rw [List.length_drop] at h
      exact getElem_congr rfl (by
        rw [List.length_drop, Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
        omega) _

/-- The analyzer finds every cyclic shift of a nonempty edge configuration
by testing the L cuts at offsets 0 through L−1. -/
theorem Shift.exists_rotate {s t : Edge} (h : Shift s t) (hs : 0 < s.length) :
    ∃ k < s.length, t = rotate s k := by
  have hm := mem_rotations.mpr h
  simp only [rotations, List.mem_map, List.mem_range] at hm
  obtain ⟨k, hk, rfl⟩ := hm
  by_cases hlt : k < s.length
  · exact ⟨k, hlt, rfl⟩
  · have : k = s.length := by omega
    exact ⟨0, hs, by simp [this, rotate]⟩

theorem shift_iff_index (s t : Edge) (hs : 0 < s.length) :
    Shift s t ↔ s.length = t.length ∧ ∃ k < s.length, ∀ j, (hj : j < t.length) →
      t[j] = s[(j+k) % s.length]'(Nat.mod_lt _ hs) := by
  constructor
  · intro h
    refine ⟨h.length, ?_⟩
    obtain ⟨k, hk, rfl⟩ := h.exists_rotate hs
    exact ⟨k, hk, fun _ hj => rotate_index s hk (by rw [h.length]; exact hj)⟩
  · rintro ⟨hl, k, hk, hi⟩
    have he : t = rotate s k := by
      apply List.ext_getElem (hl.symm.trans (shift_rotate s k).length)
      intro j hj _
      exact (hi j hj).trans (rotate_index s hk (by omega)).symm
    rw [he]
    exact shift_rotate s k

/-- The canonical cut gives the lexicographically smallest cyclic shift. -/
def canonical (s : Edge) : Edge := (rotations s).min (rotations_ne_nil s)

theorem shift_canonical (s : Edge) : Shift s (canonical s) :=
  mem_rotations.mp (List.min_mem (rotations_ne_nil s))

theorem Shift.canonical_le {s t : Edge} (h : Shift s t) : canonical s ≤ t :=
  List.min_le_of_mem (mem_rotations.mpr h)

theorem canonical_eq_iff (s t : Edge) : canonical s = canonical t ↔ Shift s t := by
  constructor
  · intro he
    have hs := shift_canonical s
    rw [he] at hs
    exact hs.trans (shift_canonical t).symm
  · intro h
    exact Std.le_antisymm (h.trans (shift_canonical t)).canonical_le
      (h.symm.trans (shift_canonical s)).canonical_le

/-- Adding one to every lattice vector label rotates the sum by 60° clockwise. -/
def turn (p : Vec) : Vec := (-p.2, p.1 + p.2)

/-- The six rotations, listed explicitly so sector tests reduce to linear arithmetic. -/
def turnBy (r : Label) (p : Vec) : Vec :=
  match r with
  | 0 => p
  | 1 => turn p
  | 2 => (-p.1 - p.2, p.1)
  | 3 => (-p.1, -p.2)
  | 4 => (p.2, -p.1 - p.2)
  | 5 => (p.1 + p.2, -p.1)

theorem step_turn : ∀ i r : Label, step (i + r) = turnBy r (step i) := by
  decide

theorem turn_norm (p : Vec) : normSq (turn p) = normSq p := by
  unfold normSq turn
  grind

theorem turnBy_norm (r : Label) (p : Vec) : normSq (turnBy r p) = normSq p := by
  rcases label_cases r with rfl | rfl | rfl | rfl | rfl | rfl <;>
    simp [normSq, turnBy, turn] <;> grind

def relabel (r : Label) (s : Edge) : Edge := s.map (· + r)

theorem chiral_relabel (r : Label) (s : Edge) :
    chiral (relabel r s) = turnBy r (chiral s) := by
  induction s with
  | nil =>
    rcases label_cases r with rfl | rfl | rfl | rfl | rfl | rfl <;> decide
  | cons i s ih =>
    change chiral ((i + r) :: relabel r s) = _
    rw [chiral, step_turn, ih, chiral]
    rcases label_cases r with rfl | rfl | rfl | rfl | rfl | rfl <;>
      simp [turnBy, turn] <;> omega

theorem chiral_turn (s : Edge) :
    chiral (relabel 1 s) = (-(chiral s).2, (chiral s).1 + (chiral s).2) := by
  rw [chiral_relabel]
  rfl

def sector (p : Vec) : Prop := 0 < p.1 ∧ 0 ≤ p.2

/-- The reporting sector permits clockwise angles up to, but excluding,
60 degrees. The slope √3·y/x exceeds tan(30°) precisely when m > n. -/
theorem sector_slope (p : Vec) (h : sector p) :
    0 ≤ (cart p).2 ∧ (cart p).2 < (cart p).1 ∧
      ((cart p).1 < 3 * (cart p).2 ↔ p.1 < p.2) := by
  simp [sector, cart] at h ⊢
  omega

theorem sector_exists (p : Vec) (h : p ≠ (0, 0)) : ∃ r : Label, sector (turnBy r p) := by
  apply Classical.byContradiction
  intro hn
  apply h
  have hn' (r : Label) : ¬sector (turnBy r p) := fun hp => hn ⟨r, hp⟩
  have h0 := hn' 0
  have h1 := hn' 1
  have h2 := hn' 2
  have h3 := hn' 3
  have h4 := hn' 4
  have h5 := hn' 5
  simp [sector, turnBy, turn] at h0 h1 h2 h3 h4 h5
  apply Prod.ext <;> simp <;> omega

theorem sector_unique {p : Vec} {r t : Label}
    (hr : sector (turnBy r p)) (ht : sector (turnBy t p)) : r = t := by
  rcases label_cases r with rfl | rfl | rfl | rfl | rfl | rfl <;>
    rcases label_cases t with rfl | rfl | rfl | rfl | rfl | rfl <;>
      simp [sector, turnBy, turn] at hr ht ⊢ <;> omega

theorem unique_normalization (s : Edge) (h : chiral s ≠ (0, 0)) :
    ∃ r : Label, sector (chiral (relabel r s)) ∧
      ∀ t : Label, sector (chiral (relabel t s)) → t = r := by
  simp only [chiral_relabel]
  obtain ⟨r, hr⟩ := sector_exists _ h
  exact ⟨r, hr, fun _ ht => sector_unique ht hr⟩

/-- Each basis rotation preserves oriented area, hence no reflection is used. -/
theorem signed_area (r : Label) (p q : Vec) :
    (turnBy r p).1 * (turnBy r q).2 - (turnBy r p).2 * (turnBy r q).1 =
      p.1*q.2 - p.2*q.1 := by
  rcases label_cases r with rfl | rfl | rfl | rfl | rfl | rfl <;>
    simp [turnBy, turn] <;> grind

/-- The choice of basis and canonical cut gives the same edge configuration
for any starting run and initial lattice vector label. -/
theorem normalized_eq {s t : Edge} {d r u : Label}
    (h : Shift (relabel d s) t)
    (hs : sector (chiral (relabel r s))) (ht : sector (chiral (relabel u t))) :
    canonical (relabel r s) = canonical (relabel u t) := by
  have hh : Shift (relabel (d + u) s) (relabel u t) := by
    have assoc : ∀ i d u : Label, (i + d) + u = i + (d + u) := by decide
    have he : relabel (d + u) s = relabel u (relabel d s) := by
      simp [relabel, List.map_map, Function.comp_def, assoc]
    rw [he]
    obtain ⟨a, b, hab, hba⟩ := h
    rw [hab, hba]
    exact ⟨relabel u a, relabel u b, by simp [relabel], by simp [relabel]⟩
  rw [← hh.chiral_eq, chiral_relabel] at ht
  rw [chiral_relabel] at hs
  rw [sector_unique hs ht]
  exact (canonical_eq_iff _ _).mpr hh

/-! Distinct edge configurations can have the same chiral indices. -/

example : canonical [0,0,1,0,1] = canonical [1,0,1,0,0] := by decide
example : canonical [1,0,1,0] = [0,1,0,1] := by decide
example : canonical [0,1,0,1,0,1,0,1,0,1,0] ≠ canonical [0,0,1,1,0,0,1,0,0,1,1] := by
  decide
example : chiral [0,1,0,1,0,1,0,1,0,1,0] = (6, 5) := by decide
example : chiral [0,0,1,1,0,0,1,0,0,1,1] = (6, 5) := by decide
example : chiral [0,0,0,0,1,2,1,0,0,0,1,1] = (6, 5) := by decide
example : chiral [0,0,1,1,0,5,1,1,3,2,0,1,1,0,1,0,4,5] = (6, 5) := by decide
example : normSq (6, 5) = 91 := by decide

end SWCNT
