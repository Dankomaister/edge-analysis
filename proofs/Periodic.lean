import Std

/-!
Minimum-image carbon bond test in an orthorhombic cell. The displacement
d, periodic length L and cutoff r represent Δ_α, D_α and r_c in the guide.
They use a common unit of length. On an open axis, L = 0. The half-cell
bound permits either nearest image in a tie.
-/

namespace SWCNT.Periodic

def Image (d L u : Int) : Prop := ∃ k : Int, u = d - L*k

def Nearest (d L u : Int) : Prop :=
  Image d L u ∧ (L = 0 ∨ (-L ≤ 2*u ∧ 2*u ≤ L))

/-! Orthogonal LAMMPS bounds on one axis. A scaled coordinate s/q uses
a positive common denominator q. In units q times finer than the box
bounds, lo + (s/q)·(hi−lo) is the integer below. The cutoff must use
the same finer units, as in scale_cutoff. -/
def unscale (lo hi q s : Int) : Int := q*lo + s*(hi-lo)

/-- Fractions 0 and 1 map to the bounds. Shifting by any number of
whole boxes adds exactly that many periods of length hi−lo. -/
theorem scaled_box (lo hi q s k : Int) :
    unscale lo hi q 0 = q*lo ∧ unscale lo hi q q = q*hi ∧
    unscale lo hi q (s + k*q) = unscale lo hi q s + k*(q*(hi-lo)) := by
  unfold unscale
  grind

/-- Translating the box changes each coordinate by the same amount.
The original offset cancels in every displacement. -/
theorem scaled_origin (lo hi q a b t : Int) :
    unscale (lo+t) (hi+t) q a = unscale lo hi q a + q*t ∧
    unscale lo hi q b - unscale lo hi q a = (hi-lo)*(b-a) := by
  unfold unscale
  grind

/-- Taking the nearest image on the fractional axis and then converting
to physical units gives the same displacement as unscaling both atoms
first. Use period q on a periodic axis, or 0 on an open axis. -/
theorem scaled_nearest (lo hi q a b u period : Int) (bounds : lo < hi) :
    Nearest (unscale lo hi q b - unscale lo hi q a) (period*(hi-lo)) ((hi-lo)*u) ↔
      Nearest (b-a) period u := by
  rw [(scaled_origin lo hi q a b 0).2, Int.mul_comm period]
  let L := hi-lo
  change Nearest (L*(b-a)) (L*period) (L*u) ↔ Nearest (b-a) period u
  have hp : 0 < L := by unfold L; omega
  have cancel (x y : Int) : L*x = L*y ↔ x = y :=
    ⟨Int.eq_of_mul_eq_mul_left (by omega), congrArg (L * ·)⟩
  have hz : L*period = 0 ↔ period = 0 := by simpa using cancel period 0
  have images : Image (L*(b-a)) (L*period) (L*u) ↔ Image (b-a) period u := by
    simp only [Image, Int.mul_assoc, ← Int.mul_sub, cancel]
  simp only [Nearest, images, hz, ← Int.mul_neg, show 2*(L*u) = L*(2*u) by grind,
    Int.mul_le_mul_left hp]

theorem nearest_exists (d L : Int) (hL : 0 ≤ L) : ∃ u, Nearest d L u := by
  by_cases h : L = 0
  · exact ⟨d, ⟨0, by simp⟩, .inl h⟩
  have := Int.emod_nonneg d h
  have := Int.emod_lt_of_pos d (show 0 < L by omega)
  by_cases low : 2*(d%L) ≤ L
  · exact ⟨d%L, ⟨d/L, Int.emod_def d L⟩, .inr (by omega)⟩
  · refine ⟨d%L-L, ⟨d/L+1, ?_⟩, .inr (by omega)⟩
    rw [Int.emod_def, Int.mul_add, Int.mul_one]
    omega

/-- Distinct image displacements are at least one period apart. -/
theorem gap {d L u v : Int} (hu : Image d L u) (hv : Image d L v) (hL : 0 ≤ L) :
    u = v ∨ (0 < L ∧ (u + L ≤ v ∨ v + L ≤ u)) := by
  obtain ⟨i, rfl⟩ := hu
  obtain ⟨j, rfl⟩ := hv
  by_cases h : L = 0
  · simp [h]
  have step (a b : Int) (hab : a < b) : L*a + L ≤ L*b := by
    have := Int.mul_le_mul_of_nonneg_left (show a + 1 ≤ b by omega) hL
    rwa [Int.mul_add, Int.mul_one] at this
  rcases Int.lt_trichotomy i j with hij | hij | hij
  · have := step i j hij
    omega
  · simp [hij]
  · have := step j i hij
    omega

theorem axis_minimum {d L u v : Int} (hu : Nearest d L u) (hv : Image d L v) :
    u*u ≤ v*v := by
  obtain ⟨im, half⟩ := hu
  have := gap im hv (by omega)
  rw [← Int.natAbs_mul_self' u, ← Int.natAbs_mul_self' v]
  exact Int.mul_self_le_mul_self (by omega) (by omega)

abbrev Point := Fin 3 → Int

def sq (p : Point) : Int := p 0 * p 0 + p 1 * p 1 + p 2 * p 2

theorem scale_cutoff (p : Point) (r s : Int) (hs : 0 < s) :
    sq (fun i => s * p i) < (s*r)*(s*r) ↔ sq p < r*r := by
  have scaled : sq (fun i => s * p i) = s*s*sq p := by unfold sq; grind
  rw [scaled, show (s*r)*(s*r) = s*s*(r*r) by grind]
  exact Int.mul_lt_mul_left (Int.mul_pos hs hs)

theorem minimum {d L u v : Point} (hu : ∀ i, Nearest (d i) (L i) (u i))
    (hv : ∀ i, Image (d i) (L i) (v i)) : sq u ≤ sq v := by
  have axis (i) := axis_minimum (hu i) (hv i)
  unfold sq
  exact Int.add_le_add (Int.add_le_add (axis 0) (axis 1)) (axis 2)

/-- A bond requires a distance strictly below the cutoff. The nearest
image test succeeds exactly when some periodic image meets that cutoff. -/
theorem bond_iff {d L u : Point} (hu : ∀ i, Nearest (d i) (L i) (u i)) (r : Int) :
    sq u < r*r ↔ ∃ v : Point, (∀ i, Image (d i) (L i) (v i)) ∧ sq v < r*r := by
  constructor
  · exact fun h => ⟨u, fun i => (hu i).1, h⟩
  · rintro ⟨v, hv, h⟩
    exact Int.lt_of_le_of_lt (minimum hu hv) h

theorem component_bound {p : Point} {r : Int} (hr : 0 < r) (h : sq p < r*r) (i : Fin 3) :
    -r < p i ∧ p i < r := by
  have nonneg (x : Int) : 0 ≤ x*x := by rw [← Int.natAbs_mul_self]; omega
  have comp : p i*p i < r*r := by
    have := nonneg (p 0)
    have := nonneg (p 1)
    have := nonneg (p 2)
    unfold sq at h
    have : i = 0 ∨ i = 1 ∨ i = 2 := by omega
    rcases this with rfl | rfl | rfl <;> omega
  rw [← Int.natAbs_mul_self'] at comp
  by_cases h' : r ≤ ((p i).natAbs : Int)
  · have := Int.mul_self_le_mul_self (by omega) h'
    omega
  · omega

/-- When every periodic length exceeds twice the cutoff, at most one
image displacement satisfies the bond test. -/
theorem bond_unique {d L u v : Point} {r : Int} (hr : 0 < r)
    (cell : ∀ i, L i = 0 ∨ 2*r < L i)
    (hu : ∀ i, Image (d i) (L i) (u i)) (hv : ∀ i, Image (d i) (L i) (v i))
    (su : sq u < r*r) (sv : sq v < r*r) : u = v := by
  funext i
  have := cell i
  have := gap (hu i) (hv i) (by omega)
  have := component_bound hr su i
  have := component_bound hr sv i
  omega

/-! During the component walk either endpoint may already have been
translated by a whole number of periods. -/

theorem lift_nearest {a b x y L u : Int} (hx : Image a L x) (hy : Image b L y) :
    Nearest (y-x) L u ↔ Nearest (b-a) L u := by
  obtain ⟨i,rfl⟩ := hx
  obtain ⟨j,rfl⟩ := hy
  unfold Nearest
  apply and_congr_left
  intro _
  constructor
  · rintro ⟨k,rfl⟩
    exact ⟨k+j-i, by grind⟩
  · rintro ⟨k,rfl⟩
    exact ⟨k-j+i, by grind⟩

/-- Assigning x + u to an unseen neighbor preserves its image class. -/
theorem lift_image {x y L u : Int} (hu : Nearest (y-x) L u) : Image y L (x+u) := by
  obtain ⟨k,hk⟩ := hu.1
  exact ⟨k,by omega⟩

/-- For a previously visited neighbor, the componentwise tolerance
in periodic_bonds accepts exactly when the two stored positions already
realize the bond. Distinct images differ by more than the tolerance. -/
theorem lift_check {x y L u : Point} {r : Int} (hr : 0 < r)
    (cell : ∀ i, L i = 0 ∨ 2*r < L i)
    (nearest : ∀ i, Nearest (y i - x i) (L i) (u i)) (bond : sq u < r*r) :
    (∀ i, -r ≤ x i + u i - y i ∧ x i + u i - y i ≤ r) ↔
      sq (fun i => y i - x i) < r*r := by
  have raw (z l : Int) : Image z l z := ⟨0, by simp⟩
  constructor
  · intro close
    have same : u = fun i => y i - x i := by
      funext i
      have := cell i
      have := close i
      have := gap (lift_image (nearest i)) (raw _ _) (by omega)
      omega
    rwa [← same]
  · intro within i
    have eq := bond_unique (d := fun i => y i - x i) hr cell
      (fun i => (nearest i).1) (fun _ => raw _ _) bond within
    simp [eq]
    omega

/-! Compact carbon coordinates. The bounds here are coordinate extrema
of carbon atoms, independently of the bounds of the simulation box. -/

/-- A strict half-box span rules out even a tie between images. -/
theorem compact_image {lo hi a b L u : Int}
    (ha : lo ≤ a ∧ a ≤ hi) (hb : lo ≤ b ∧ b ≤ hi)
    (span : L = 0 ∨ 2*(hi-lo) < L) :
    Nearest (b-a) L u ↔ u = b-a := by
  have raw : Image (b-a) L (b-a) := ⟨0, by simp⟩
  constructor
  · rintro ⟨im, half⟩
    have := gap im raw (by omega)
    omega
  · rintro rfl
    exact ⟨raw, by omega⟩

def Compact (lo hi L : Point) : Prop := ∀ i, L i = 0 ∨ 2*(hi i-lo i) < L i

def InBounds (lo hi p : Point) : Prop := ∀ i, lo i ≤ p i ∧ p i ≤ hi i

/-- The direct squared-distance test gives the full periodic bond test. -/
theorem compact_bond {lo hi a b L : Point} (span : Compact lo hi L)
    (ha : InBounds lo hi a) (hb : InBounds lo hi b) (r : Int) :
    sq (fun i => b i-a i) < r*r ↔
      ∃ v : Point, (∀ i, Image (b i-a i) (L i) (v i)) ∧ sq v < r*r :=
  bond_iff (d := fun i => b i-a i) (L := L)
    (fun i => (compact_image (ha i) (hb i) (span i)).mpr rfl) r

/-- Lifting a neighbor by its nearest displacement leaves every
coordinate unchanged. This holds at every step of a component walk. -/
theorem compact_lift {lo hi a b L u : Point} (span : Compact lo hi L)
    (ha : InBounds lo hi a) (hb : InBounds lo hi b)
    (hu : ∀ i, Nearest (b i-a i) (L i) (u i)) :
    (fun i => a i + u i) = b := by
  funext i
  rw [(compact_image (ha i) (hb i) (span i)).mp (hu i)]
  omega

/-- The additional signed-coordinate guard supplies the factor-of-two
hypothesis for Sterbenz subtraction. This proves the magnitude bounds
in exact ticks, without modeling floating-point instructions. -/
theorem sterbenz_range {lo hi a b : Point} {r : Int} (hr : 0 < r)
    (ha : InBounds lo hi a) (hb : InBounds lo hi b)
    (guard : ∀ i, r ≤ lo i ∨ hi i ≤ -r)
    (bond : sq (fun i => b i-a i) < r*r) (i : Fin 3) :
    (0 < a i ∧ 0 < b i ∨ a i < 0 ∧ b i < 0) ∧
    (a i).natAbs ≤ 2*(b i).natAbs ∧ (b i).natAbs ≤ 2*(a i).natAbs := by
  have := component_bound hr bond i
  have := ha i
  have := hb i
  have := guard i
  omega

/-- The compact search visits the unique block/lane of every earlier
carbon position, before the end of the last (possibly partial) block. -/
theorem compact_lane {j p : Nat} (earlier : j < p) :
    j / 8 < (p + 7) / 8 ∧ j % 8 < 8 ∧ (j / 8) * 8 + j % 8 = j ∧
    ∀ q lane : Nat, lane < 8 → q * 8 + lane = j → q = j / 8 ∧ lane = j % 8 := by
  refine ⟨by omega, by omega, by omega, ?_⟩
  intro q lane h e
  omega

/-- A successful comparison sets just its own lane. -/
theorem compact_hit (m : BitVec 8) (hit : Bool) (i j : Fin 8) :
    (m ||| ((if hit then (1:BitVec 8) else 0) <<< i.val)).getLsbD j =
    (m.getLsbD j || (hit && decide (j = i))) := by
  rw [BitVec.getLsbD_or]
  congr 1
  revert hit i j
  decide +kernel

/-- For every possible nonzero eight-lane comparison mask, trailing
zeros selects its lowest set bit. Clearing it preserves precisely the
other hits. Thus the first out-of-range hit ends the current block. -/
theorem compact_mask :
    ∀ m : BitVec 8, m ≠ 0 →
      m.ctz.toNat < 8 ∧ m.getLsbD m.ctz.toNat = true ∧
      ∀ i : Fin 8,
        (m.getLsbD i = true → m.ctz.toNat ≤ i.val) ∧
        ((m &&& (m - 1)).getLsbD i = true ↔ m.getLsbD i = true ∧ m.ctz.toNat < i.val) := by
  decide +kernel

/-! Decimal coordinate parsing. The digits here have already passed the
ASCII digit checks. Appending k digits to the whole part produces the
numerator over 10^k. No floating-point evaluation is used in this model. -/
def appendDigits (whole : Nat) (ds : List Nat) : Nat :=
  ds.foldl (fun x d => 10*x+d) whole

theorem decimal_value (whole : Nat) (ds : List Nat) :
    appendDigits whole ds = whole * 10^ds.length + appendDigits 0 ds := by
  induction ds generalizing whole with
  | nil => simp [appendDigits]
  | cons d ds ih =>
    change appendDigits (10*whole+d) ds =
      whole * 10^(ds.length+1) + appendDigits (10*0+d) ds
    rw [ih, ih (10*0+d), Nat.pow_succ]
    grind

theorem decimal_bound (ds : List Nat) (digits : ∀ d ∈ ds, d < 10) :
    appendDigits 0 ds < 10^ds.length := by
  induction ds with
  | nil => decide
  | cons d ds ih =>
    obtain ⟨hd,hs⟩ := List.forall_mem_cons.mp digits
    have := ih hs
    have := Nat.mul_le_mul_right (10^ds.length) (show d ≤ 9 by omega)
    change appendDigits (10*0+d) ds < 10^(ds.length+1)
    rw [show 10*0+d = d by omega]
    rw [decimal_value, Nat.pow_succ]
    omega

/-- Two whole digits and at most eight fractional digits put both
integer operands strictly below the 53-bit binary64 significand bound. -/
theorem decimal_operands (whole : Nat) (ds : List Nat) (hw : whole < 100)
    (hd : ∀ d ∈ ds, d < 10) (hk : ds.length ≤ 8) :
    appendDigits whole ds < 10^10 ∧ 10^10 < (2:Nat)^53 ∧
    0 < (10:Nat)^ds.length ∧ (10:Nat)^ds.length ≤ 10^8 := by
  have := decimal_bound ds hd
  have := Nat.pow_le_pow_right (n := 10) (by decide) hk
  have := Nat.mul_le_mul_right (10^ds.length) (show whole ≤ 99 by omega)
  rw [decimal_value]
  omega

end SWCNT.Periodic
