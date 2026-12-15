import Motifs

/-!
Klein classification is per rim atom. Carbon and mesh are neighbor lists
indexed by XYZ row in a single frame. A mesh bond is one that belongs to
a hexagonal face. Keep the rim and its base assignments fixed when comparing
different attachments.
-/

namespace SWCNT.Klein

open Motifs

abbrev Neighbors := Nat → List Nat

def outside (carbon mesh : Neighbors) (u : Nat) : List Nat :=
  (carbon u).filter fun v => !(mesh u).contains v

def Attached (carbon mesh : Neighbors) (u : Nat) : Prop :=
  ∃ v, v ∈ carbon u ∧ v ∉ mesh u

theorem attached_iff (carbon mesh : Neighbors) (u : Nat) :
    Attached carbon mesh u ↔ outside carbon mesh u ≠ [] := by
  have he (v : Nat) : v ∈ outside carbon mesh u ↔ v ∈ carbon u ∧ v ∉ mesh u := by
    simp [outside]
  constructor
  · rintro ⟨v, h⟩
    exact List.ne_nil_of_mem ((he v).mpr h)
  · intro hn
    obtain ⟨v, hv⟩ := List.exists_mem_of_ne_nil _ hn
    exact ⟨v, (he v).mp hv⟩

inductive Kind where
  | zigzag | armchair | protrudingHexagon
  deriving DecidableEq, Repr

def base : Kind → Atoms.Kind
  | .zigzag => .zigzag
  | .armchair => .armchair
  | .protrudingHexagon => .hexagon

def name : Option Atoms.Kind → Option Kind
  | some .zigzag => some .zigzag
  | some .armchair => some .armchair
  | some .hexagon => some .protrudingHexagon
  | some .other | none => none

def classify (carbon mesh : Neighbors) (u : Nat) (a : Assignment) : Option Kind :=
  if outside carbon mesh u = [] then none else name a.kind

private theorem name_iff (x : Option Atoms.Kind) (k : Kind) :
    name x = some k ↔ x = some (base k) := by
  match x with
  | none | some .zigzag | some .armchair | some .hexagon | some .other =>
    cases k <;> decide

/-- Each named class corresponds exactly to the indicated outer atom
with at least one incident carbon bond outside the hexagon mesh. -/
theorem named_iff (carbon mesh : Neighbors) (u : Nat) (k : Kind)
    {xs ys : List Atom} {a : Assignment} (ha : a ∈ restored xs ys) :
    classify carbon mesh u a = some k ↔
      a.atom.1 = 2 ∧ a.kind = some (base k) ∧ Attached carbon mesh u := by
  rw [classify, attached_iff]
  split
  · next h => simp [h]
  · next h =>
      rw [name_iff]
      exact ⟨fun hk => ⟨(restored_label ha).mp (by simp [hk]), hk, h⟩, fun hh => hh.2.1⟩

theorem inner_or_other (carbon mesh : Neighbors) (u : Nat)
    {xs ys : List Atom} {a : Assignment} (ha : a ∈ restored xs ys)
    (h : a.atom.1 = 3 ∨ a.kind = some .other) : classify carbon mesh u a = none := by
  unfold classify
  rcases h with hi | ho
  · simp [no_threefold_label ha hi, name]
  · simp [ho, name]

/-- Adding more neighbors or changing the length of an attached chain
has no effect as long as the presence of a direct attachment is unchanged. -/
theorem local_rule (c m c' m' : Neighbors) (u : Nat) (a : Assignment)
    (h : Attached c m u ↔ Attached c' m' u) :
    classify c m u a = classify c' m' u a := by
  rw [attached_iff, attached_iff] at h
  unfold classify
  split <;> split <;> grind

/-- Original atom index to XYZ row, with the same lookup as Motifs.row_once. -/
def row (rows : List Nat) (a : Assignment) : Nat := rows[a.atom.2]?.getD 0

def namedRows (carbon mesh : Neighbors) (rows : List Nat) (sites : List Assignment) :=
  (sites.filter fun a => (classify carbon mesh (row rows a) a).isSome).map (row rows)

/-- A site contributes once if it qualifies, regardless of how many
neighbors witness the attachment. The supplied rim rows are distinct. -/
theorem site_once (carbon mesh : Neighbors) {ds rows : List Nat} {xs ys : List Atom}
    (cut : ds.zipIdx = xs ++ ys) (hlen : ds.length = rows.length)
    (distinct : rows.Nodup) (u : Nat) :
    let sites := restored xs ys
    let n := (namedRows carbon mesh rows sites).count u
    n ≤ 1 ∧ (n = 1 ↔ ∃ a ∈ sites, row rows a = u ∧ a.atom.1 = 2 ∧
        (∃ k, a.kind = some (base k)) ∧ Attached carbon mesh u) := by
  dsimp only
  have all : ((restored xs ys).map (row rows)).Nodup := by
    apply List.nodup_iff_count.mpr
    intro i
    unfold row
    rw [row_once cut hlen distinct]
    split <;> decide
  have unique : (namedRows carbon mesh rows (restored xs ys)).Nodup :=
    (List.filter_sublist.map (row rows)).nodup all
  refine ⟨List.nodup_iff_count.mp unique u, ?_⟩
  have one {n : Nat} (h : n ≤ 1) : n = 1 ↔ 0 < n := by omega
  rw [one (List.nodup_iff_count.mp unique u), List.count_pos_iff]
  simp only [namedRows, List.mem_map, List.mem_filter, Option.isSome_iff_exists]
  constructor
  · rintro ⟨a, ⟨ha, k, hk⟩, rfl⟩
    obtain ⟨hd, hb, h⟩ := (named_iff _ _ _ _ ha).mp hk
    exact ⟨a, ha, rfl, hd, ⟨k, hb⟩, h⟩
  · rintro ⟨a, ha, rfl, hd, ⟨k, hb⟩, h⟩
    exact ⟨a, ⟨ha, k, (named_iff _ _ _ _ ha).mpr ⟨hd, hb, h⟩⟩, rfl⟩

end SWCNT.Klein
