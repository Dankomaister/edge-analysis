import Std

/-!
For each directed boundary bond A → B, H is the center of the owning
hexagon and O is the centroid of the loop atoms. The analyzer follows
the loop with the wall on the right when viewed from outside.
The identities take A, B, H and O as inputs and use exact arithmetic
over a commutative ring. On an arbitrary surface the sum can vanish.
-/

namespace SWCNT.Orientation

variable {R : Type} [Lean.Grind.CommRing R]

structure V (R : Type) where
  x : R
  y : R
  z : R

structure Segment (R : Type) where
  a : V R
  b : V R
  h : V R

def sub (u v : V R) : V R := ⟨u.x - v.x, u.y - v.y, u.z - v.z⟩
def add (u v : V R) : V R := ⟨u.x + v.x, u.y + v.y, u.z + v.z⟩
def dot (u v : V R) : R := u.x*v.x + u.y*v.y + u.z*v.z
def det (u v w : V R) : R :=
  (u.y*v.z - u.z*v.y)*w.x + (u.z*v.x - u.x*v.z)*w.y + (u.x*v.y - u.y*v.x)*w.z

/-- Orientation contribution t_AB = [(B−A) × (H−A)] · (A−O). -/
def score (o : V R) (s : Segment R) : R :=
  det (sub s.b s.a) (sub s.h s.a) (sub s.a o)

def flip (s : Segment R) : Segment R := ⟨s.b, s.a, s.h⟩
def move (f : V R → V R) (s : Segment R) : Segment R := ⟨f s.a, f s.b, f s.h⟩

theorem flip_score (o : V R) (s : Segment R) : score o (flip s) = -score o s := by
  simp only [score, det, sub, flip]
  grind

theorem translate (o t : V R) (s : Segment R) :
    score (add t o) (move (add t) s) = score o s := by
  have invariant (x y : V R) : sub (add t x) (add t y) = sub x y := by
    unfold sub add
    congr 1 <;> grind
  simp [score, move, invariant]

/-- Linear map with rows i, j, k. -/
def transform (i j k v : V R) : V R := ⟨dot i v, dot j v, dot k v⟩

theorem det_transform (i j k x y z : V R) :
    det (transform i j k x) (transform i j k y) (transform i j k z)
      = det i j k * det x y z := by
  simp only [det, transform, dot]
  grind

theorem score_transform (o i j k : V R) (s : Segment R) :
    score (transform i j k o) (move (transform i j k) s) = det i j k * score o s := by
  have linear (x y : V R) : sub (transform i j k x) (transform i j k y)
      = transform i j k (sub x y) := by
    unfold sub transform dot
    congr 1 <;> grind
  simp only [score, move, linear, det_transform]

/-- Includes all proper rotations. -/
theorem proper (o i j k : V R) (s : Segment R) (h : det i j k = 1) :
    score (transform i j k o) (move (transform i j k) s) = score o s := by
  rw [score_transform, h]
  grind

/-- Orientation score T is the sum of t_AB over the boundary bonds. -/
def total (o : V R) (ss : List (Segment R)) : R := (ss.map (score o)).sum

theorem transform_total (o i j k t : V R) (ss : List (Segment R)) :
    let f := add t ∘ transform i j k
    total (f o) (ss.map (move f)) = det i j k * total o ss := by
  intro f
  have single (s : Segment R) : score (f o) (move f s) = det i j k * score o s :=
    (translate _ _ (move (transform i j k) s)).trans (score_transform _ _ _ _ _)
  induction ss <;> simp only [total, List.map_cons, List.map_nil, List.sum_nil,
    List.sum_cons, single] at * <;> grind

theorem rigid_total (o i j k t : V R) (ss : List (Segment R)) (h : det i j k = 1) :
    let f := add t ∘ transform i j k
    total (f o) (ss.map (move f)) = total o ss := by
  dsimp only
  rw [transform_total, h]
  grind

/-- A reflection changes the sign, so the orientation rule reverses
the traversal of an unambiguous rim. -/
theorem mirror_total (o i j k t : V R) (ss : List (Segment R)) (h : det i j k = -1) :
    let f := add t ∘ transform i j k
    total (f o) (ss.map (move f)) = -total o ss := by
  dsimp only
  rw [transform_total, h]
  grind

theorem append_total (o : V R) (xs ys : List (Segment R)) :
    total o (xs ++ ys) = total o xs + total o ys := by
  unfold total
  induction xs <;> simp only [List.nil_append, List.cons_append, List.map_cons,
    List.map_nil, List.sum_cons, List.sum_nil] <;> grind

theorem shift_total (o : V R) (xs ys : List (Segment R)) :
    total o (xs ++ ys) = total o (ys ++ xs) := by
  rw [append_total, append_total]
  grind

theorem reverse_total (o : V R) (ss : List (Segment R)) :
    total o (ss.reverse.map flip) = -total o ss := by
  induction ss with
  | nil => simp [total]; grind
  | cons s ss ih =>
    rw [List.reverse_cons, List.map_append, append_total, ih]
    simp only [total, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, flip_score]
    grind

end SWCNT.Orientation
