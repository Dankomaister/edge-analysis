import Std

/-!
To test for an interface defect, keep the current boundary loop and all
carbon bonds with no hexagon owner. Set aside the tested bond and find
a shortest return path in this graph. Distances count bonds in the path.
Chordlessness refers to this same graph.
-/

namespace SWCNT.Interface

structure Graph (V : Type) where
  adj : V → V → Prop
  symm : ∀ {a b}, adj a b → adj b a
  loopless : ∀ a, ¬ adj a a

variable {V : Type} {G : Graph V} {u v : V} {p : Nat → V} {n : Nat}

/-- Delete the tested bond in both directions. -/
def without (G : Graph V) (u v : V) : Graph V where
  adj a b := G.adj a b ∧ ¬(a = u ∧ b = v) ∧ ¬(a = v ∧ b = u)
  symm := by
    rintro a b ⟨h, hf, hr⟩
    exact ⟨G.symm h, fun h => hr h.symm, fun h => hf h.symm⟩
  loopless := fun a h => G.loopless a h.1

/-- Only indices 0 through n are used. Length counts bonds. -/
def Walk (G : Graph V) (u v : V) (p : Nat → V) (n : Nat) : Prop :=
  p 0 = u ∧ p n = v ∧ ∀ i < n, G.adj (p i) (p (i+1))

def Shortest (G : Graph V) (u v : V) (p : Nat → V) (n : Nat) : Prop :=
  Walk G u v p n ∧ ∀ q m, Walk G u v q m → n ≤ m

def Simple (p : Nat → V) (n : Nat) : Prop :=
  ∀ i j, i < j → j ≤ n → p i ≠ p j

theorem shortest_exists (h : Walk G u v p n) : ∃ q m, Shortest G u v q m := by
  induction n using Nat.strongRecOn generalizing p with
  | ind n ih =>
    by_cases shorter : ∃ q m, m < n ∧ Walk G u v q m
    · obtain ⟨q, m, hm, hw⟩ := shorter
      exact ih m hm hw
    · exact ⟨p, n, h, fun q m hw => Nat.le_of_not_gt fun hm => shorter ⟨q, m, hm, hw⟩⟩

/-- If the suffix after k can already be joined to vertex i, then on a
shortest walk this cannot skip any bonds. The suffix may be empty. -/
private theorem Shortest.splice (h : Shortest G u v p n) {i k : Nat}
    (hik : i ≤ k) (hkn : k ≤ n)
    (join : k < n → G.adj (p i) (p (k+1))) (last : k = n → p i = p n) :
    i = k := by
  let q (t : Nat) := if t ≤ i then p t else p (t + (k-i))
  have hw : Walk G u v q (n - (k-i)) := by
    refine ⟨by simpa [q] using h.1.1, ?_, ?_⟩
    · unfold q
      split
      · rw [show n - (k-i) = i by omega, last (by omega), h.1.2.1]
      · rw [show n - (k-i) + (k-i) = n by omega, h.1.2.1]
    · intro t ht
      unfold q
      by_cases before : t < i
      · rw [ite_eq_left (by omega), ite_eq_left (by omega)]
        exact h.1.2.2 _ (by omega)
      by_cases here : t = i
      · subst t
        rw [ite_eq_left (by omega), ite_eq_right (by omega), show i + 1 + (k-i) = k+1 by omega]
        exact join (by omega)
      · rw [ite_eq_right (by omega), ite_eq_right (by omega), show t+1+(k-i) = t+(k-i)+1 by omega]
        exact h.1.2.2 _ (by omega)
  have := h.2 _ _ hw
  omega

theorem Shortest.simple (h : Shortest G u v p n) : Simple p n := by
  intro i j hij hj he
  have := h.splice (Nat.le_of_lt hij) hj (fun hlt => he.symm ▸ h.1.2.2 j hlt)
    (fun hlast => hlast ▸ he)
  omega

theorem Shortest.no_shortcut (h : Shortest G u v p n) {i j : Nat}
    (hij : i < j) (hj : j ≤ n) (ha : G.adj (p i) (p j)) : j = i+1 := by
  have := h.splice (k := j-1) (i := i) (by omega) (by omega)
    (fun _ => by rwa [show j-1+1 = j by omega]) (fun he => by omega)
  omega

theorem Simple.inj (h : Simple p n) {i j : Nat}
    (hi : i ≤ n) (hj : j ≤ n) (he : p i = p j) : i = j := by
  rcases Nat.lt_trichotomy i j with lt | eq | gt
  · exact False.elim (h i j lt hj he)
  · exact eq
  · exact False.elim (h j i gt hi he.symm)

/-- In the original graph, p lists the distinct vertices of the cycle,
starting at u and ending at v. The edge from v back to u closes it. -/
structure Cycle (G : Graph V) (u v : V) (p : Nat → V) (n : Nat) : Prop where
  closing : G.adj v u
  path : Walk G u v p n
  simple : Simple p n
  size : 2 ≤ n

def Chordless (G : Graph V) (p : Nat → V) (n : Nat) : Prop :=
  ∀ i j, i < j → j ≤ n → G.adj (p i) (p j) → j = i+1 ∨ (i = 0 ∧ j = n)

theorem Cycle.avoids (c : Cycle G u v p n) : Walk (without G u v) u v p n := by
  refine ⟨c.path.1, c.path.2.1, ?_⟩
  intro i hi
  refine ⟨c.path.2.2 i hi, ?_, ?_⟩
  · rintro ⟨a, b⟩
    have := c.simple.inj (by omega) (by omega) (a.trans c.path.1.symm)
    have := c.simple.inj (by omega) (by omega) (b.trans c.path.2.1.symm)
    have := c.size
    omega
  · rintro ⟨a, _⟩
    have := c.simple.inj (by omega) (by omega) (a.trans c.path.2.1.symm)
    omega

theorem shortest_cycle (e : G.adj u v) (h : Shortest (without G u v) u v p n) :
    Cycle G u v p n ∧ Chordless G p n := by
  obtain ⟨start, stop, steps⟩ := h.1
  constructor
  · refine ⟨G.symm e, ⟨start, stop, fun i hi => (steps i hi).1⟩, h.simple, ?_⟩
    by_cases hz : n = 0
    · have eq : u = v := start.symm.trans (hz ▸ stop)
      exact False.elim (G.loopless _ (eq ▸ e))
    by_cases ho : n = 1
    · subst n
      exact False.elim ((steps 0 (by decide)).2.1 ⟨start, stop⟩)
    omega
  · intro i j hij hj ha
    by_cases edge : p i = u ∧ p j = v
    · exact .inr ⟨h.simple.inj (by omega) (by omega) (edge.1.trans start.symm),
                    h.simple.inj hj (by omega) (edge.2.trans stop.symm)⟩
    refine .inl (h.no_shortcut hij hj ⟨ha, edge, ?_⟩)
    rintro ⟨a, _⟩
    have := h.simple.inj (by omega) (by omega) (a.trans stop.symm)
    omega

theorem cycle_iff (e : G.adj u v) :
    (∃ p n, Cycle G u v p n) ↔ (∃ p n, Walk (without G u v) u v p n) := by
  constructor
  · rintro ⟨p, n, c⟩
    exact ⟨p, n, c.avoids⟩
  · rintro ⟨_, _, h⟩
    obtain ⟨p, n, hs⟩ := shortest_exists h
    exact ⟨p, n, (shortest_cycle e hs).1⟩

/-- A return path of d bonds gives a ring of size d+1 on restoring the bond. -/
def ringSize (distance : Nat) := distance + 1

/-- The tested bond identifies an interface defect if the shortest
ring containing it in the original graph has size different from six. -/
def Nonhex (G : Graph V) (u v : V) : Prop :=
  ∃ p n, Cycle G u v p n ∧ ringSize n ≠ 6 ∧
    ∀ q m, Cycle G u v q m → ringSize n ≤ ringSize m

theorem Cycle.reverse (c : Cycle G u v p n) :
    Cycle G v u (fun i => p (n-i)) n := by
  refine ⟨G.symm c.closing, ⟨c.path.2.1, by simp [c.path.1], ?_⟩, ?_, c.size⟩
  · intro i hi
    change G.adj (p (n-i)) (p (n-(i+1)))
    rw [show n-i = n-(i+1)+1 by omega]
    exact G.symm (c.path.2.2 _ (by omega))
  · intro i j hij hj
    exact Ne.symm (c.simple _ _ (by omega) (by omega))

/-- A bond with both endpoints on the rim needs only one search, even
when the two directions could select different tied shortest cycles. -/
theorem nonhex_symm (h : Nonhex G u v) : Nonhex G v u := by
  obtain ⟨p,n,c,flag,least⟩ := h
  exact ⟨_, n, c.reverse, flag, fun _ _ d => least _ _ d.reverse⟩

theorem shortest_size (h : Shortest (without G u v) u v p n) {q m}
    (c : Cycle G u v q m) : ringSize n ≤ ringSize m :=
  Nat.add_le_add_right (h.2 q m c.avoids) 1

/-- Specification for the optional distance returned by a search after
the bond has been removed. No path is reported for a bridge. -/
def Search (G : Graph V) (u v : V) : Option Nat → Prop
  | none => ¬ ∃ p n, Walk (without G u v) u v p n
  | some n => ∃ p, Shortest (without G u v) u v p n

/-- A breadth-first search from v can certify a successful search via
its layers, assigning all unvisited vertices layer n when u is found.
No bond can take a path down more than one layer. -/
theorem search_by_layers (path : Walk (without G u v) u v p n)
    (layer : V → Nat) (hu : layer u = n) (hv : layer v = 0)
    (step : ∀ a b, (without G u v).adj a b → layer a ≤ layer b + 1) :
    Search G u v (some n) := by
  refine ⟨p, path, ?_⟩
  intro q m walk
  have bound (i : Nat) (hi : i ≤ m) : n ≤ layer (q i) + i := by
    induction i with
    | zero => simp [walk.1, hu]
    | succ i ih =>
      have := ih (by omega)
      have := step _ _ (walk.2.2 i hi)
      omega
  simpa [walk.2.1, hv] using bound m (Nat.le_refl _)

/-- Exhausting the queue certifies failure if the visited set contains
the source, is closed under adjacency, and misses the target. -/
theorem search_by_cut (seen : V → Prop) (hu : ¬seen u) (hv : seen v)
    (closed : ∀ a b, seen a → (without G u v).adj a b → seen b) :
    Search G u v none := by
  rintro ⟨p, n, walk⟩
  have reach (i : Nat) (hi : i ≤ n) : ¬seen (p i) := by
    induction i with
    | zero => simpa [walk.1] using hu
    | succ i ih =>
      exact fun h => ih (by omega) (closed _ _ h ((without G u v).symm (walk.2.2 i hi)))
  exact reach n (Nat.le_refl _) (by rwa [walk.2.1])

def flag : Option Nat → Bool
  | none => false
  | some n => ringSize n != 6

theorem flag_iff {d : Option Nat} (e : G.adj u v) (hd : Search G u v d) :
    flag d = true ↔ Nonhex G u v := by
  cases d with
  | none =>
    constructor
    · intro h
      contradiction
    · rintro ⟨p, n, c, _⟩
      exact False.elim (hd ⟨p, n, c.avoids⟩)
  | some n =>
    obtain ⟨p, h⟩ := hd
    have hc := (shortest_cycle e h).1
    simp only [flag, bne_iff_ne]
    constructor
    · exact fun hn => ⟨p, n, hc, hn, fun _ _ c => shortest_size h c⟩
    · rintro ⟨q, m, c, hm, least⟩
      exact (Nat.le_antisymm (shortest_size h c) (least p n hc)).symm ▸ hm

/-- Test the bonds touching a candidate rim that have no hexagon owner.
An interface defect excludes the rim from valid assignments. The edge
report can still include a provisional edge configuration. -/
def output {α : Type} (tested : List (V × V)) (distance : V × V → Option Nat)
    (edge : α) : Option α :=
  if tested.any (fun b => flag (distance b)) then none else some edge

theorem excluded_iff {α : Type} (tested : List (V × V)) (distance : V × V → Option Nat)
    (edge : α) (correct : ∀ b ∈ tested, G.adj b.1 b.2 ∧ Search G b.1 b.2 (distance b)) :
    output tested distance edge = none ↔ ∃ b ∈ tested, Nonhex G b.1 b.2 := by
  have he : output tested distance edge = none ↔
      tested.any (fun b => flag (distance b)) = true := by
    unfold output
    split <;> simp_all
  rw [he, List.any_eq_true]
  constructor
  · rintro ⟨b, hb, hf⟩
    exact ⟨b, hb, (flag_iff (correct b hb).1 (correct b hb).2).mp hf⟩
  · rintro ⟨b, hb, hf⟩
    exact ⟨b, hb, (flag_iff (correct b hb).1 (correct b hb).2).mpr hf⟩

end SWCNT.Interface
