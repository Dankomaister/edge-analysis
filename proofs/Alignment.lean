import Orientation

/-! Remove the remaining spin around the fitted tube axis. The wall
atom matches are fixed. The sign d chooses the direction of the axis,
and c and s give the cosine and sine of the rotation about z. -/

namespace SWCNT.Alignment

open Orientation
open Lean.Grind Std

variable {R : Type} [CommRing R]

/-- Reference (u,v) and current (x,y) coordinates in the transverse plane. -/
structure Pair (R : Type) where
  u : R
  v : R
  x : R
  y : R

/-- Rotation.apply reverses y and z together for a negative axial sign.
For either sign its determinant is one, so the orientation score is preserved. -/
theorem spin_proper (c s d : R) (unit : c^2 + s^2 = 1) (sign : d^2 = 1) :
    det ⟨c,-s*d,0⟩ ⟨s,c*d,0⟩ ⟨0,0,d⟩ = 1 := by
  unfold det
  grind

def residual (d c s : R) (p : Pair R) :=
  (c*p.x - s*d*p.y - p.u)^2 + (s*p.x + c*d*p.y - p.v)^2

def loss (ps : List (Pair R)) (d c s : R) := (ps.map (residual d c s)).sum

def cosSum (ps : List (Pair R)) (d : R) :=
  (ps.map fun p => p.x*p.u + d*p.y*p.v).sum

def sinSum (ps : List (Pair R)) (d : R) :=
  (ps.map fun p => p.x*p.v - d*p.y*p.u).sum

/-- For each axis sign the two sums give the coefficients of cos and sin.
The constant term is independent of the chosen axis sign. -/
theorem expand (ps : List (Pair R)) (d c s : R) (unit : c^2 + s^2 = 1) (sign : d^2 = 1) :
    loss ps d c s =
      (ps.map fun p => p.x^2 + p.y^2 + p.u^2 + p.v^2).sum -
        2 * (c * cosSum ps d + s * sinSum ps d) := by
  induction ps with
  | nil => simp [loss, cosSum, sinSum]; grind
  | cons p ps ih =>
    simp only [loss, cosSum, sinSum, List.map_cons, List.sum_cons, residual] at ih ⊢
    grind

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- Normalizing the resultant minimizes the sum of squared distances
between matched atoms in the transverse plane. The comparison of resultant
lengths chooses the axis sign before any outlier rejection. -/
theorem least_squares (ps : List (Pair R)) (d c s r e a b : R)
    (sign : d^2 = 1) (unit : c^2 + s^2 = 1)
    (hc : cosSum ps d = r*c) (hs : sinSum ps d = r*s) (positive : 0 < r)
    (otherSign : e^2 = 1) (otherUnit : a^2 + b^2 = 1)
    (best : (cosSum ps e)^2 + (sinSum ps e)^2 ≤ r^2) :
    loss ps d c s ≤ loss ps e a b := by
  rw [expand ps d c s unit sign, expand ps e a b otherUnit otherSign, hc, hs]
  have opt : c * (r*c) + s * (r*s) = r := by grind
  rw [opt]
  have h₁ := OrderedRing.sq_nonneg (a := cosSum ps e - r*a)
  have h₂ := OrderedRing.sq_nonneg (a := sinSum ps e - r*b)
  have sq : (cosSum ps e - r*a)^2 + (sinSum ps e - r*b)^2 =
      (cosSum ps e)^2 + (sinSum ps e)^2 + r*r - 2 * (r * (a * cosSum ps e + b * sinSum ps e)) := by grind
  have sumNonneg : 0 ≤ (cosSum ps e - r*a)^2 + (sinSum ps e - r*b)^2 := by grind
  rw [sq] at sumNonneg
  rw [Semiring.pow_two (a := r)] at best
  have bound : a * cosSum ps e + b * sinSum ps e ≤ r := by
    apply Classical.byContradiction
    intro h
    have strict : r < a * cosSum ps e + b * sinSum ps e := by grind
    have := OrderedRing.mul_lt_mul_of_pos_left strict positive
    grind
  grind

end SWCNT.Alignment
