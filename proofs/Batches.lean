import Std

/-! Select frames by retained frame index across the input files.
Here step is the selection stride. A simulation restart can reset the raw
step while frame indices continue to increase. -/
namespace SWCNT.Batches

/-- Number of leading snapshots to skip to align with the global stride. -/
def offset (first step : Nat) : Nat := (step - first % step) % step

theorem aligned (first step : Nat) (positive : 0 < step) :
    (first + offset first step) % step = 0 := by
  have bound := Nat.mod_lt first positive
  unfold offset
  rw [Nat.add_mod, Nat.mod_mod, Nat.add_mod_mod, Nat.add_sub_of_le (Nat.le_of_lt bound), Nat.mod_self]

theorem minimal (first step n : Nat) (positive : 0 < step)
    (earlier : n < offset first step) : (first + n) % step ≠ 0 := by
  unfold offset at earlier
  have bound := Nat.mod_lt first positive
  by_cases zero : first % step = 0
  · simp [zero] at earlier
  have := Nat.mod_le (step - first % step) step
  rw [Nat.add_mod, Nat.mod_eq_of_lt (show n < step by omega),
    Nat.mod_eq_of_lt (show first % step + n < step by omega)]
  omega

/-- Selected frame indices stay on the global stride across batch boundaries. -/
theorem selected (first step k : Nat) (positive : 0 < step) :
    (first + offset first step + k * step) % step = 0 := by
  simp [Nat.add_mod, aligned first step positive]

/-! A range is relative to start on the concatenated frame timeline.
The range stop is inclusive. Each batch uses its exclusive end index. -/

def rangeOffset (first start step : Nat) :=
  if first ≤ start then start - first else offset (first - start) step

def OnStride (start step i : Nat) : Prop := start ≤ i ∧ (i - start) % step = 0

/-- The parallel scanner can stop immediately after this retained frame,
even when the inclusive upper bound itself is off the stride. -/
def lastSelected (start stop step : Nat) :=
  stop - (stop - start) % step

theorem last_selected (start stop step : Nat) (bounds : start ≤ stop) :
    OnStride start step (lastSelected start stop step) ∧
    lastSelected start stop step ≤ stop ∧
    ∀ i, OnStride start step i → i ≤ stop → i ≤ lastSelected start stop step := by
  have split := Nat.mod_add_div (stop - start) step
  have eq : lastSelected start stop step = start + step * ((stop - start) / step) := by
    unfold lastSelected
    omega
  rw [eq]
  refine ⟨⟨by omega, by simp⟩, by omega, ?_⟩
  rintro i ⟨lo, hi⟩ le
  have := Nat.mul_le_mul_left step
    (Nat.div_le_div_right (Nat.sub_le_sub_right le start) (c := step))
  have := Nat.mod_add_div (i - start) step
  omega

/-- At k = 0 this gives the first selected index at or after the batch
start. Each iteration advances by one selection stride. -/
theorem range_selected (first start step k : Nat) (positive : 0 < step) :
    OnStride start step (first + rangeOffset first start step + k * step) := by
  unfold rangeOffset OnStride
  split
  · next le => rw [Nat.add_sub_of_le le]; simp
  · refine ⟨by omega, ?_⟩
    rw [show first + offset (first - start) step + k * step - start =
        first - start + offset (first - start) step + k * step by omega]
    exact selected _ _ _ positive

theorem range_minimal (first start step n : Nat) (positive : 0 < step)
    (earlier : n < rangeOffset first start step) : ¬ OnStride start step (first + n) := by
  unfold rangeOffset at earlier
  rintro ⟨_,alignedIndex⟩
  split at earlier
  · omega
  · rw [show first + n - start = first - start + n by omega] at alignedIndex
    exact minimal _ _ _ positive earlier alignedIndex

/-- At k = 0 this models the initial lookup. The comparison uses the
exact sum, so there is no need to evaluate stop + 1 in machine arithmetic. -/
def candidate (start stop step first k : Nat) : Option Nat :=
  let i := first + rangeOffset first start step + k * step
  if i ≤ stop then some i else none

/-- If stop fits, an overflow at either addition is already past stop.
The same reasoning applies to multiplication by the nonnegative stride. -/
theorem overflow_none (start stop step first k limit : Nat) (fits : stop ≤ limit)
    (overflow : limit < first + rangeOffset first start step + k * step) :
    candidate start stop step first k = none := by
  simp [candidate, show ¬ first + rangeOffset first start step + k * step ≤ stop by omega]

theorem candidate_eq (start stop step first k i : Nat) :
    candidate start stop step first k = some i ↔
      i = first + rangeOffset first start step + k * step ∧ i ≤ stop := by
  unfold candidate
  dsimp only
  split <;> grind

def Emitted (start stop step first last i : Nat) : Prop :=
  ∃ k, candidate start stop step first k = some i ∧ i < last

/-- Clipping the progression selects exactly the global range indices
in this batch, including when a bound cuts through a batch or file. -/
theorem clipped_iff (start stop step first last i : Nat) (positive : 0 < step) :
    Emitted start stop step first last i ↔
      first ≤ i ∧ i < last ∧ i ≤ stop ∧ OnStride start step i := by
  simp only [Emitted, candidate_eq]
  constructor
  · rintro ⟨k, ⟨rfl, bound⟩, hi⟩
    exact ⟨by omega, by omega, by omega, range_selected _ _ _ _ positive⟩
  · rintro ⟨lo, hi, bound, alignedIndex⟩
    let base := first + rangeOffset first start step
    have le : base ≤ i := by
      by_cases h : i - first < rangeOffset first start step
      · exact absurd (by rwa [Nat.add_sub_of_le lo]) (range_minimal _ _ _ _ positive h)
      · unfold base; omega
    have alignedBase : OnStride start step base := by
      simpa [base] using range_selected first start step 0 positive
    have diff : step ∣ i - base := by
      rw [show i - base = (i - start) - (base - start) by have := alignedBase.1; omega]
      exact Nat.dvd_sub (Nat.dvd_of_mod_eq_zero alignedIndex.2)
        (Nat.dvd_of_mod_eq_zero alignedBase.2)
    obtain ⟨k, hk⟩ := diff
    exact ⟨k, ⟨by rw [Nat.mul_comm k, ← hk, Nat.add_sub_of_le le], bound⟩, hi⟩

/-- No first candidate means no index from this point onwards qualifies. -/
theorem no_candidate_iff (start stop step first : Nat) (positive : 0 < step) :
    candidate start stop step first 0 = none ↔
      ¬∃ i, first ≤ i ∧ i ≤ stop ∧ OnStride start step i := by
  simp only [candidate, Nat.zero_mul, Nat.add_zero, ite_eq_right_iff, reduceCtorEq, imp_false]
  constructor
  · rintro missing ⟨i,lo,hi,alignedIndex⟩
    have h := (clipped_iff start stop step first (i+1) i positive).mpr
      ⟨lo, by omega, hi, alignedIndex⟩
    obtain ⟨k,hk,_⟩ := h
    rw [candidate_eq] at hk
    omega
  · intro missing fits
    exact missing ⟨_, by omega, fits, by simpa using range_selected first start step 0 positive⟩

/-- Splitting at any batch or file boundary loses no eligible index and
never assigns a snapshot to both sides. -/
theorem split_range (start stop step first mid last i : Nat) (positive : 0 < step)
    (lo : first ≤ mid) (hi : mid ≤ last) :
    let localBatch := Emitted start stop step
    (localBatch first last i ↔ localBatch first mid i ∨ localBatch mid last i) ∧
      ¬(localBatch first mid i ∧ localBatch mid last i) := by
  simp only [clipped_iff _ _ _ _ _ _ positive]
  grind

/-- Equal bounds select the one frame in the batch containing it. -/
theorem singleton_range (start step first last i : Nat) (positive : 0 < step) :
    Emitted start start step first last i ↔ first ≤ start ∧ start < last ∧ i = start := by
  rw [clipped_iff _ _ _ _ _ _ positive]
  unfold OnStride
  constructor
  · omega
  · rintro ⟨lo,hi,rfl⟩
    simp [lo, hi]

example : (List.range 7).filterMap (candidate 0 10 2 0) = [0,2,4,6,8,10] := by decide

/-- Emitting a batch's complete rows in submission order preserves serial
output, including frames that produce no rows or multiple rows. -/
theorem ordered {Frame Row : Type} (batches : List (List Frame))
    (report : Frame → List Row) :
    batches.flatMap (fun batch => batch.flatMap report) =
      batches.flatten.flatMap report := by
  induction batches <;> simp_all

end SWCNT.Batches
