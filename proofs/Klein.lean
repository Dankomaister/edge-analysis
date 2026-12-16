import Motifs

/-!
An outer atom with a Z, A or H label is a Klein site when it has a
carbon bond outside the hexagon mesh. The carbon and mesh neighbor lists
use the same input positions within one frame. Keep the rim and atom
labels fixed when comparing attachments.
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

/-- A Klein site retains its original outer atom label and has at least
one direct carbon attachment. -/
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

/-- Look up the input position at a zero-based rim position. As in
`Motifs.input_position_once`, the numbering in `rows` is arbitrary. The
analyzer exposes one-based input positions and uses zero-based indices
internally. Explicit atom IDs are unnecessary for this lookup. -/
def atomIndex (rows : List Nat) (a : Assignment) : Nat := rows[a.atom.2]?.getD 0

def siteIndices (carbon mesh : Neighbors) (rows : List Nat) (sites : List Assignment) :=
  (sites.filter fun a => (classify carbon mesh (atomIndex rows a) a).isSome).map (atomIndex rows)

/-- Each Klein site counts once regardless of how many attachments
it carries. The rim atoms have distinct input indices. -/
theorem site_once (carbon mesh : Neighbors) {ds rows : List Nat} {xs ys : List Atom}
    (cut : ds.zipIdx = xs ++ ys) (hlen : ds.length = rows.length)
    (distinct : rows.Nodup) (u : Nat) :
    let sites := restored xs ys
    let n := (siteIndices carbon mesh rows sites).count u
    n ≤ 1 ∧ (n = 1 ↔ ∃ a ∈ sites, atomIndex rows a = u ∧ a.atom.1 = 2 ∧
        (∃ k, a.kind = some (base k)) ∧ Attached carbon mesh u) := by
  dsimp only
  have all : ((restored xs ys).map (atomIndex rows)).Nodup := by
    apply List.nodup_iff_count.mpr
    intro i
    unfold atomIndex
    rw [input_position_once cut hlen distinct]
    split <;> decide
  have unique : (siteIndices carbon mesh rows (restored xs ys)).Nodup :=
    (List.filter_sublist.map (atomIndex rows)).nodup all
  refine ⟨List.nodup_iff_count.mp unique u, ?_⟩
  have one {n : Nat} (h : n ≤ 1) : n = 1 ↔ 0 < n := by omega
  rw [one (List.nodup_iff_count.mp unique u), List.count_pos_iff]
  simp only [siteIndices, List.mem_map, List.mem_filter, Option.isSome_iff_exists]
  constructor
  · rintro ⟨a, ⟨ha, k, hk⟩, rfl⟩
    obtain ⟨hd, hb, h⟩ := (named_iff _ _ _ _ ha).mp hk
    exact ⟨a, ha, rfl, hd, ⟨k, hb⟩, h⟩
  · rintro ⟨a, ha, rfl, hd, ⟨k, hb⟩, h⟩
    exact ⟨a, ⟨ha, k, (named_iff _ _ _ _ ha).mpr ⟨hd, hb, h⟩⟩, rfl⟩

-- Earlier names used the input file's row numbering.
run_cmd Lean.modifyEnv fun env =>
  env
    |> fun e => Lean.addAlias e `SWCNT.Klein.row ``atomIndex
    |> fun e => Lean.addAlias e `SWCNT.Klein.namedRows ``siteIndices

end SWCNT.Klein
