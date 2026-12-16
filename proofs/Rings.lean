import Std

/-!
The analyzer tracks exposed hexagons and interface defects by their sets
of atom IDs. Each selected frame supplies a sighting (true) or a miss
(false) for each ring. The same confirmation rule applies to closure and
opening. A ring closed at either selection boundary after confirmation
has an incomplete history, so the report excludes all its closed periods.
-/

namespace SWCNT.Rings

/-- Atom IDs in ascending order, independent of the order of traversal. -/
def key (ids : List Nat) : List Nat := ids.mergeSort (· ≤ ·)

theorem key_size (ids : List Nat) : (key ids).length = ids.length := by
  simp [key]

theorem key_perm {a b : List Nat} (h : a.Perm b) : key a = key b := by
  have sorted (xs : List Nat) : (key xs).Pairwise (· ≤ ·) := by
    have order := List.pairwise_mergeSort (le := fun x y : Nat => decide (x ≤ y))
      (by simp; omega) (by simp; omega) xs
    simpa [key] using order
  exact List.Perm.eq_of_pairwise (fun _ _ _ _ => Nat.le_antisymm) (sorted a) (sorted b)
    ((List.mergeSort_perm a _).trans (h.trans (List.mergeSort_perm b _).symm))

theorem key_eq_iff {a b : List Nat} (ha : a.Nodup) (hb : b.Nodup) :
    key a = key b ↔ ∀ id, id ∈ a ↔ id ∈ b := by
  constructor
  · intro h id
    simpa [key] using (show id ∈ key a ↔ id ∈ key b by rw [h])
  · exact fun h => key_perm ((List.perm_ext_iff_of_nodup ha hb).mpr h)

/-- A simple cycle with distinct atom IDs satisfies key_eq_iff.
Without explicit IDs, the analyzer numbers atoms from one in input order. -/
theorem mapped_ids {rows : List Nat} (simple : rows.Nodup) (ids : Nat → Nat)
    (distinct : ∀ a b, ids a = ids b → a = b) : (rows.map ids).Nodup := by
  unfold List.Nodup
  rw [List.pairwise_map]
  exact List.Pairwise.imp (fun h eq => h (distinct _ _ eq)) simple

def present (target : List Nat) (rings : List (List Nat)) : Bool :=
  rings.any fun ids => key target == key ids

/-- Multiple detections of the same key in a frame give a single observation. -/
theorem present_iff {target : List Nat} {rings : List (List Nat)}
    (ht : target.Nodup) (hr : ∀ ring ∈ rings, ring.Nodup) :
    present target rings ↔ ∃ ring ∈ rings, ∀ id, id ∈ target ↔ id ∈ ring := by
  simp only [present, List.any_eq_true, beq_iff_eq]
  exact ⟨fun ⟨r, h, eq⟩ => ⟨r, h, (key_eq_iff ht (hr r h)).mp eq⟩,
         fun ⟨r, h, eq⟩ => ⟨r, h, (key_eq_iff ht (hr r h)).mpr eq⟩⟩

/-- Keep one owner per run of consecutive exposed sides. The same
owner may appear in several runs or on both sides of the cut. -/
theorem owner_mem (face : Nat) (sides : List Nat) :
    face ∈ sides.eraseReps ↔ face ∈ sides := by
  have loop (xs : List Nat) (a : Nat) (acc : List Nat) :
      face ∈ List.eraseRepsBy.loop (· == ·) a xs acc ↔
      face = a ∨ face ∈ xs ∨ face ∈ acc := by
    induction xs generalizing a acc with
    | nil => simp [List.eraseRepsBy.loop, or_comm]
    | cons x xs ih =>
      by_cases h : a = x
      · subst x
        simp [List.eraseRepsBy.loop, ih, or_assoc]
      · simp [List.eraseRepsBy.loop, show (a == x) = false by simp [h], ih]
        grind
  cases sides <;> simp [List.eraseReps, List.eraseRepsBy, loop]

/-- A candidate rim contributes its exposed hexagons and detected
interface defects. Both inputs use the current frame's atom IDs. -/
theorem observed_keys_iff (target sides : List Nat) (face : Nat → List Nat)
    (defects : List (List Nat)) :
    key target ∈ (((sides.eraseReps.map face) ++ defects).map key).eraseDups ↔
      (∃ o ∈ sides, key (face o) = key target) ∨
      (∃ d ∈ defects, key d = key target) := by
  simp [List.map_append, List.mem_map, owner_mem, Function.comp_def]

/-- Ring numbers start at one and follow first detection order, even
for rings whose histories the filter later excludes. -/
def serial (keys : List (List Nat)) (a : List Nat) := keys.idxOf a + 1

theorem serial_new {keys : List (List Nat)} {a : List Nat} (fresh : a ∉ keys) :
    serial (keys ++ [a]) a = keys.length + 1 := by
  simp [serial, List.idxOf_append, fresh]

theorem serial_stable {keys : List (List Nat)} {a : List Nat} (known : a ∈ keys)
    (later : List (List Nat)) : serial (keys ++ later) a = serial keys a := by
  simp [serial, List.idxOf_append, known]

theorem serial_eq_iff {keys : List (List Nat)} {a b : List Nat}
    (ha : a ∈ keys) (hb : b ∈ keys) : serial keys a = serial keys b ↔ a = b := by
  constructor
  · intro eq
    have ia := List.idxOf_lt_length_of_mem ha
    have ib := List.idxOf_lt_length_of_mem hb
    have h := congrArg (fun i => keys[i]?) (Nat.succ.inj eq)
    simpa [List.getElem?_eq_getElem ia, List.getElem?_eq_getElem ib,
      List.getElem_idxOf] using h
  · rintro rfl; rfl

/-! Indices count *selected* frames. The first e observations are at
indices 0 through e−1, even if the global frame stride exceeds one.
`Run` denotes a maximal streak of selected frames satisfying a predicate.
Here k is the confirmation threshold N of `--min-ring-samples`. -/

variable (seen : Nat → Bool)

/-- Running sample count after processing a prefix of the trajectory. -/
def samples : Nat → Nat
  | 0 => 0
  | e+1 => if seen e then samples e + 1 else 0

theorem samples_le (e : Nat) : samples seen e ≤ e := by
  induction e with
  | zero => simp [samples]
  | succ e ih => rw [samples]; split <;> omega

/-- The suffix [s,e) contains only detections and cannot extend to the left. -/
def Suffix (s e : Nat) : Prop :=
  s ≤ e ∧ (0 < s → seen (s-1) = false) ∧ ∀ i, s ≤ i → i < e → seen i

theorem suffix_iff (s e : Nat) : Suffix seen s e ↔ s + samples seen e = e := by
  induction e with
  | zero => simp [Suffix, samples]; grind
  | succ e ih =>
    rw [samples]
    split
    · next yes =>
      rw [← Nat.add_assoc, Nat.add_right_cancel_iff, ← ih]
      constructor
      · rintro ⟨le, before, all⟩
        have h : s ≠ e+1 := by
          rintro rfl
          simpa [yes] using before (by omega)
        exact ⟨by omega, before, fun i lo hi => all i lo (by omega)⟩
      · rintro ⟨le, before, all⟩
        refine ⟨by omega, before, fun i lo hi => ?_⟩
        by_cases last : i = e
        · exact last.symm ▸ yes
        · exact all i lo (by omega)
    · next no =>
      constructor
      · rintro ⟨le, _, all⟩
        have := mt (fun lo => all e lo (by omega)) no
        omega
      · intro h
        rw [show s = e+1 by omega]
        exact ⟨Nat.le_refl _, fun _ => by simpa using no, fun i lo hi => by omega⟩

/-- At e < n the current predicate has become false. At e = n no more
observations are available. Both cases finish a nonempty streak. -/
def Closes (n e : Nat) : Prop :=
  0 < samples seen e ∧ e ≤ n ∧ (e < n → seen e = false)

structure Run (n s e : Nat) : Prop where
  nonempty : s < e
  suffix : Suffix seen s e
  bound : e ≤ n
  after : e < n → seen e = false

variable {seen} {s e i n : Nat}

/-- Recover the start of every maximal streak from the sample count,
independently of the report steps. This includes streaks ending at EOF. -/
theorem run_iff : Run seen n s e ↔ Closes seen n e ∧ s = e - samples seen e := by
  have := samples_le seen e
  constructor
  · intro run
    have := (suffix_iff seen s e).mp run.suffix
    have := run.nonempty
    exact ⟨⟨by omega, run.bound, run.after⟩, by omega⟩
  · rintro ⟨⟨pos, bound, after⟩, start⟩
    exact ⟨by omega, (suffix_iff seen s e).mpr (by omega), bound, after⟩

/-- Every detection is eventually accounted for, including at the last frame. -/
theorem covered {i : Nat} (hi : i < n) (yes : seen i) :
    ∃ s e, Run seen n s e ∧ s ≤ i ∧ i < e := by
  by_cases next : i+1 < n ∧ seen (i+1)
  · obtain ⟨s,e,run,lo,lt⟩ := covered next.1 next.2
    have h : s ≠ i+1 := by
      rintro rfl
      simpa [yes] using run.suffix.2.1 (by omega)
    exact ⟨s,e,run,by omega,by omega⟩
  · have count : 0 < samples seen (i+1) := by simp [samples, yes]
    have close : Closes seen n (i+1) :=
      ⟨count, hi, fun h => Bool.eq_false_iff.mpr (fun yes => next ⟨h, yes⟩)⟩
    exact ⟨_,i+1,run_iff.mpr ⟨close, rfl⟩, by omega, by omega⟩
termination_by n-i

/-- Two different maximal streaks of the same predicate cannot share a frame. -/
theorem unique {s' e' : Nat} (a : Run seen n s e) (b : Run seen n s' e')
    (lo : s ≤ i) (hi : i < e) (lo' : s' ≤ i) (hi' : i < e') :
    s = s' ∧ e = e' := by
  have := a.bound
  have := b.bound
  rcases Nat.lt_trichotomy e e' with lt | eq | gt
  · have := b.suffix.2.2 e (by omega) lt
    rw [a.after (by omega)] at this
    contradiction
  · subst e'
    exact ⟨(run_iff.mp a).2.trans (run_iff.mp b).2.symm, rfl⟩
  · have := a.suffix.2.2 e' (by omega) gt
    rw [b.after (by omega)] at this
    contradiction

/-- The first and last samples within a nonempty half-open streak. -/
theorem Run.endpoints (r : Run seen n s e) : seen s ∧ seen (e-1) := by
  have := r.nonempty
  exact ⟨r.suffix.2.2 s (Nat.le_refl _) r.nonempty, r.suffix.2.2 (e-1) (by omega) (by omega)⟩

/-- A raw streak qualifies exactly when it contains k consecutive matches.
The test works for irregular times as well as uniform sampling. -/
theorem Run.sampled_iff (r : Run seen n s e) (k : Nat) :
    k ≤ samples seen e ↔ ∃ j, s ≤ j ∧ j + k ≤ e ∧ ∀ d < k, seen (j+d) := by
  have := (suffix_iff seen s e).mp r.suffix
  constructor
  · intro le
    exact ⟨s, Nat.le_refl _, by omega, fun d hd => r.suffix.2.2 _ (by omega) (by omega)⟩
  · rintro ⟨j,lo,hi,_⟩
    omega

/-- At threshold two, the first and last matching frames must differ. -/
theorem Run.two_samples (r : Run seen n s e) :
    2 ≤ samples seen e ↔ s < e-1 := by
  have := (suffix_iff seen s e).mp r.suffix
  omega

/-- On a uniform grid the count test is a bound on the time between
first and last matching frames. This is a persistence criterion for sampled
events. It makes no claim of reconstructing unsampled events. -/
theorem Run.uniform (r : Run seen n s e) (time : Nat → Int)
    {k : Nat} (positive : 0 < k) {step : Int} (dt : 0 < step)
    (grid : ∀ i, s ≤ i → i < e → time i = time s + ((i-s : Nat) : Int) * step) :
    k ≤ samples seen e ↔ ((k-1 : Nat) : Int) * step ≤ time (e-1) - time s := by
  have := r.nonempty
  have := (suffix_iff seen s e).mp r.suffix
  rw [grid (e-1) (by omega) (by omega), Int.add_comm (time s), Int.add_sub_cancel,
    Int.mul_le_mul_right dt]
  omega

/-- Without assumptions on the underlying process, even a uniform grid
can miss a whole event. An isolated detection at step one and permanent
absence agree at every sampled step when the stride exceeds one. -/
theorem missed_event (stride : Nat) (gap : 1 < stride) :
    ∃ a b : Nat → Bool, (∀ j, a (j * stride) = b (j * stride)) ∧ a 1 ≠ b 1 := by
  refine ⟨fun _ => false, fun t => decide (t = 1), ?_, by decide⟩
  intro j
  have : j * stride ≠ 1 := by
    cases j with
    | zero => simp
    | succ j => rw [Nat.succ_mul]; omega
  simp [this]

/-! Symmetric confirmation. A raw streak consists of consecutive
sightings or consecutive misses. A complete closed period is a maximal
interval [s,e) of the confirmed closed state with selected open frames
on both sides. A ring can have several such periods in its lifespan. -/

variable {b : Bool} {k : Nat}

def matchesState (seen : Nat → Bool) (b : Bool) (i : Nat) := seen i == b

/-- After reading all n selected frames, test a window starting at i.
No confirmation uses frames past the end of the trajectory. -/
def window (seen : Nat → Bool) (n k i : Nat) : Bool :=
  decide (i + k ≤ n) && (List.range k).all fun d => seen (i+d) == seen i

/-- Confirmed state immediately before i. The ring starts open. The
window test dates a change to the first of the k matching frames. -/
def prior (seen : Nat → Bool) (n k : Nat) : Nat → Bool
  | 0 => false
  | i+1 => if window seen n k i then seen i else prior seen n k i

def confirmed (seen : Nat → Bool) (n k i : Nat) := prior seen n k (i+1)

theorem one_sample (hi : i < n) : confirmed seen n 1 i = seen i := by
  simp [confirmed, prior, window, show i + 1 ≤ n by omega, List.range_succ]

theorem Run.observation (r : Run (matchesState seen b) n s e) (lo : s ≤ i) (lt : i < e) :
    seen i = b := by
  simpa [matchesState] using r.suffix.2.2 i lo lt

/-- A window inside a maximal streak succeeds precisely when it fits
before the streak ends. This includes a streak truncated by EOF. -/
theorem Run.window_iff (r : Run (matchesState seen b) n s e) (lo : s ≤ i) (lt : i < e) :
    window seen n k i ↔ i + k ≤ e := by
  have := r.bound
  simp only [window, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true,
    List.mem_range, beq_iff_eq, r.observation lo lt]
  constructor
  · rintro ⟨bound, all⟩
    by_cases ok : i + k ≤ e
    · exact ok
    have last := all (e-i) (by omega)
    rw [Nat.add_sub_of_le (by omega)] at last
    simpa [matchesState, last] using r.after (by omega)
  · intro fits
    exact ⟨by omega, fun d hd => r.observation (by omega) (by omega)⟩

/-- Every sample of a long streak takes its raw value, starting at s.
A short streak inherits the previous confirmed state throughout. -/
theorem Run.confirmed_eq (r : Run (matchesState seen b) n s e) (lo : s ≤ i) (lt : i < e) :
    confirmed seen n k i = if k ≤ e-s then b else prior seen n k s := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le lo
  clear lo
  induction d with
  | zero =>
    rw [Nat.add_zero, confirmed, prior, r.observation (Nat.le_refl _) lt]
    simp only [r.window_iff (Nat.le_refl _) lt, show s + k ≤ e ↔ k ≤ e-s by omega]
  | succ d ih =>
    rw [Nat.add_succ] at lt
    rw [Nat.add_succ, confirmed, prior, r.observation (by omega) lt]
    split
    · next yes =>
      have := (r.window_iff (by omega) lt).mp yes
      rw [ite_eq_left (by omega)]
    · exact ih (by omega)

/-- For positive k the first point with enough consecutive matches is
s+k-1. Confirmation assigns the new state all the way back to s. -/
theorem Run.confirmation_date (r : Run (matchesState seen b) n s e)
    (positive : 0 < k) (long : k ≤ e-s) :
    confirmed seen n k s = b ∧ s ≤ s+k-1 ∧ s+k-1 < e ∧
      ∀ t, s ≤ t → t < e → (k ≤ samples (matchesState seen b) (t+1) ↔ s+k-1 ≤ t) := by
  have := r.nonempty
  refine ⟨by rw [r.confirmed_eq (Nat.le_refl _) r.nonempty, ite_eq_left long],
    by omega, by omega, fun t lo hi => ?_⟩
  have h : Suffix (matchesState seen b) s (t+1) :=
    ⟨by omega, r.suffix.2.1, fun j a z => r.suffix.2.2 j a (by omega)⟩
  have := (suffix_iff _ _ _).mp h
  omega

/-- There is a transition exactly at the start of a qualifying streak
opposite to the previous state. Applies to closure and opening alike. -/
theorem Run.change_iff (r : Run (matchesState seen b) n s e) (lo : s ≤ i) (lt : i < e) :
    prior seen n k i ≠ confirmed seen n k i ↔
      i = s ∧ k ≤ e-s ∧ prior seen n k s ≠ b := by
  rw [r.confirmed_eq lo lt]
  by_cases first : i = s
  · subst i; by_cases eligible : k ≤ e-s <;> simp [eligible]
  · have prev : prior seen n k i = confirmed seen n k (i-1) := by
      rw [confirmed, Nat.sub_add_cancel (by omega)]
    rw [prev, r.confirmed_eq (by omega) (by omega)]
    simp [first]

/-- Necessary and sufficient evidence for either kind of transition. -/
theorem transition_iff (hi : i < n) :
    (prior seen n k i ≠ b ∧ confirmed seen n k i = b) ↔
      prior seen n k i ≠ b ∧ ∃ e, Run (matchesState seen b) n i e ∧ k ≤ e-i := by
  constructor
  · rintro ⟨diff, now⟩
    obtain ⟨s,e,r,lo,lt⟩ := covered (seen := matchesState seen (seen i)) hi
      (by simp [matchesState])
    obtain ⟨rfl, fits, _⟩ := (r.change_iff lo lt).mp (by rwa [now])
    rw [r.confirmed_eq (Nat.le_refl _) lt, ite_eq_left fits] at now
    subst b
    exact ⟨diff, e, r, fits⟩
  · rintro ⟨diff,e,r,fits⟩
    exact ⟨diff, by rw [r.confirmed_eq (Nat.le_refl _) r.nonempty, ite_eq_left fits]⟩

/-- For a closed period [s,e), date each boundary to the first
matching observation. EOF supplies no evidence for opening. -/
theorem boundaries (life : Run (confirmed seen n k) n s e) :
    (∃ t, Run (matchesState seen true) n s t ∧ k ≤ t-s) ∧
    (e < n → ∃ t, Run (matchesState seen false) n e t ∧ k ≤ t-e) := by
  have start : prior seen n k s = false := by
    cases s with
    | zero => rfl
    | succ s => exact life.suffix.2.1 (by omega)
  have := life.nonempty
  have := life.bound
  constructor
  · exact ((transition_iff (by omega : s < n)).mp
      ⟨by simp [start], life.endpoints.1⟩).2
  · intro lt
    have last : prior seen n k e = true := by
      have h := life.endpoints.2
      rwa [confirmed, Nat.sub_add_cancel (by omega)] at h
    exact ((transition_iff lt).mp ⟨by simp [last], life.after lt⟩).2

/-- Completeness of an individual closed period [s,e) requires observed
transitions at both ends. Eligibility for the report is decided separately
for the whole ID. -/
structure Complete (seen : Nat → Bool) (n k s e : Nat) : Prop where
  closed : Run (confirmed seen n k) n s e
  observed : 0 < s
  reopened : e < n

/-- A complete period must start after the first selection and end at a
qualifying absence streak. EOF supplies no misses. -/
theorem complete_iff (life : Run (confirmed seen n k) n s e) :
    Complete seen n k s e ↔ 0 < s ∧ ∃ t, Run (matchesState seen false) n e t ∧ k ≤ t-e := by
  constructor
  · exact fun h => ⟨h.observed, (boundaries life).2 h.reopened⟩
  · rintro ⟨pos,t,off,_⟩
    exact ⟨life, pos, Nat.lt_of_lt_of_le off.nonempty off.bound⟩

/-- Immediately before a complete period the raw observation and the
confirmed state both show an open ring. -/
theorem Complete.previous (life : Complete seen n k s e) :
    seen (s-1) = false ∧ confirmed seen n k (s-1) = false := by
  obtain ⟨_,on,_⟩ := (boundaries life.closed).1
  exact ⟨by simpa [matchesState] using on.suffix.2.1 life.observed,
    life.closed.suffix.2.1 life.observed⟩

/-- The raw streak that confirms closure must finish before the opening. -/
theorem Complete.streaks (life : Complete seen n k s e) :
    ∃ a z, Run (matchesState seen true) n s a ∧ k ≤ a-s ∧ a ≤ e ∧
      Run (matchesState seen false) n e z ∧ k ≤ z-e := by
  obtain ⟨a,on,long⟩ := (boundaries life.closed).1
  obtain ⟨_,z,off,misses⟩ := (complete_iff life.closed).mp life
  refine ⟨a,z,on,long,?_,off,misses⟩
  apply Nat.le_of_not_gt
  intro overlaps
  have yes := on.observation (Nat.le_of_lt life.closed.nonempty) overlaps
  have no := off.observation (Nat.le_refl _) off.nonempty
  simp [yes] at no

/-- For an individual complete period starting at s, the previous
selected frame must be open in the confirmed state. A qualifying
presence streak must begin at s and a qualifying absence must follow. -/
theorem period_exists_iff :
    (∃ e, Complete seen n k s e) ↔
      0 < s ∧ confirmed seen n k (s-1) = false ∧
      ∃ a e z, Run (matchesState seen true) n s a ∧ k ≤ a-s ∧ a ≤ e ∧
        Run (matchesState seen false) n e z ∧ k ≤ z-e := by
  constructor
  · rintro ⟨e,life⟩
    obtain ⟨a,z,h⟩ := life.streaks
    exact ⟨life.observed,life.previous.2,a,e,z,h⟩
  · rintro ⟨pos,prev,a,e,z,on,long,order,off,misses⟩
    have yes : confirmed seen n k s := by
      rw [on.confirmed_eq (Nat.le_refl _) on.nonempty, ite_eq_left long]
    have no : confirmed seen n k e = false := by
      rw [off.confirmed_eq (Nat.le_refl _) off.nonempty, ite_eq_left misses]
    obtain ⟨i,j,life,lo,hi⟩ := covered (Nat.lt_of_lt_of_le on.nonempty on.bound) yes
    have eq : i = s := by
      by_cases same : i = s
      · exact same
      rw [life.suffix.2.2 (s-1) (by omega) (by omega)] at prev
      contradiction
    subst i
    have before : j ≤ e := by
      apply Nat.le_of_not_gt
      intro lt
      have := on.nonempty
      rw [life.suffix.2.2 e (by omega) lt] at no
      contradiction
    exact ⟨j,life,pos,Nat.lt_of_le_of_lt before (Nat.lt_of_lt_of_le off.nonempty off.bound)⟩

/-- The state starts open. A single initial miss supplies the prior
open frame for a qualifying streak starting at selection 1, for any k. -/
theorem initial_miss (missing : seen 0 = false) :
    confirmed seen n k 0 = false := by
  simp [confirmed, prior, missing]

/-- A short initial sighting streak, even a singleton, leaves the state
open through the following gap. A later closure has its own start. -/
theorem short_initial {t : Nat} (on : Run (matchesState seen true) n 0 t)
    (short : t < k) (off : Run (matchesState seen false) n t s) :
    confirmed seen n k (s-1) = false := by
  have := on.nonempty
  have := off.nonempty
  have openBefore : prior seen n k t = false := by
    have h := on.confirmed_eq (k := k) (i := t-1) (by omega) (by omega)
    rw [confirmed, Nat.sub_add_cancel (by omega), ite_eq_right (by omega)] at h
    exact h
  rw [off.confirmed_eq (by omega) (by omega), openBefore]
  simp

/-- The initial censored run, including any bridged gaps, precedes
every complete period of that ID. Even these later complete periods
are excluded from the report. -/
theorem left_censored {t : Nat} (initial : Run (confirmed seen n k) n 0 t)
    (later : Complete seen n k s e) : t < s := by
  have := later.observed
  by_cases lt : t < s
  · exact lt
  have prev := later.previous.2
  rw [initial.suffix.2.2 (s-1) (by omega) (by omega)] at prev
  contradiction

/-- In each complete period the first and last included frames are
sightings. The end frame is the first of at least k misses. -/
theorem Complete.evidence (life : Complete seen n k s e) :
    seen s ∧ seen (e-1) ∧ seen e = false ∧ s+k ≤ e ∧ e+k ≤ n := by
  obtain ⟨a,z,on,long,order,off,misses⟩ := life.streaks
  have := on.nonempty
  have := off.nonempty
  have := off.bound
  refine ⟨on.observation (Nat.le_refl _) on.nonempty, ?_,
    off.observation (Nat.le_refl _) off.nonempty, by omega, by omega⟩
  simpa [matchesState] using off.suffix.2.1 (by omega)

/-- The first confirmed miss is strictly later than the final sighting,
so the difference of the period's two timestamps is positive. -/
theorem Complete.times (life : Complete seen n k s e) (time : Nat → Int)
    (increasing : ∀ i j, i < j → j < n → time i < time j) :
    time s ≤ time (e-1) ∧ time (e-1) < time e ∧ 0 < time e - time s := by
  have := life.closed.nonempty
  have := life.reopened
  have := increasing (e-1) e (by omega) life.reopened
  by_cases earlier : s < e-1
  · have := increasing s (e-1) earlier (by omega)
    omega
  · rw [show s = e-1 by omega]
    omega

/-- On a uniform grid, duration includes all e-s intervals from closure
to opening, including any brief gaps bridged by the confirmation rule. -/
theorem Complete.duration (life : Complete seen n k s e) (time : Nat → Int)
    {step : Int} (dt : 0 < step)
    (grid : ∀ i, s ≤ i → i ≤ e → time i = time s + ((i-s : Nat) : Int) * step) :
    time e - time s = ((e-s : Nat) : Int) * step ∧ (k : Int) * step ≤ time e - time s := by
  have := life.evidence.2.2.2.1
  rw [grid e (by omega) (Nat.le_refl _), Int.add_comm (time s), Int.add_sub_cancel,
    Int.mul_le_mul_right dt]
  omega

/-- Chronological maximal raw streaks, each storing its value and length. -/
inductive Streaks (seen : Nat → Bool) (n : Nat) : Nat → List (Bool × Nat) → Prop where
  | done : Streaks seen n n []
  | cons {s e b rest} : Run (matchesState seen b) n s e → Streaks seen n e rest →
      Streaks seen n s ((b, e-s) :: rest)

/-- All finite traces admit such a partition, starting at frame zero
or at any boundary between opposite raw values. -/
theorem decompose {s : Nat} (bound : s ≤ n)
    (edge : 0 < s → s < n → seen (s-1) ≠ seen s) : ∃ runs, Streaks seen n s runs := by
  by_cases done : s = n
  · subst s; exact ⟨[], .done⟩
  obtain ⟨t,e,r,lo,lt⟩ := covered (seen := matchesState seen (seen s)) (by omega : s < n)
    (by simp [matchesState])
  have first : t = s := by
    by_cases eq : t = s
    · exact eq
    exact False.elim (edge (by omega) (by omega) (r.observation (by omega) (by omega)))
  subst t
  have next : 0 < e → e < n → seen (e-1) ≠ seen e := by
    intro _ hi
    rw [r.observation (by omega : s ≤ e-1) (by omega)]
    simpa [matchesState, ne_comm] using r.after hi
  obtain ⟨rest,h⟩ := decompose r.bound next
  exact ⟨_, .cons r h⟩
termination_by n-s

def step (k : Nat) (state : Bool) (streak : Bool × Nat) : Bool :=
  if k ≤ streak.2 then streak.1 else state

theorem Run.step_eq (r : Run (matchesState seen b) n s e) :
    step k (prior seen n k s) (b, e-s) = prior seen n k e := by
  have := r.nonempty
  have eq := r.confirmed_eq (k := k) (i := e-1) (by omega) (by omega)
  rw [confirmed, Nat.sub_add_cancel (by omega)] at eq
  exact eq.symm

/-- Processing each streak just once agrees with the frame-by-frame
window rule, including the final state after all samples. -/
theorem Streaks.scan {runs} (h : Streaks seen n s runs) :
    runs.foldl (step k) (prior seen n k s) = prior seen n k n := by
  induction h with
  | done => rfl
  | cons r _ ih => rw [List.foldl_cons, r.step_eq, ih]

/-- Starting open, fold over exactly the selected trajectory. -/
theorem scan_all (seen : Nat → Bool) (n k : Nat) :
    ∃ runs, Streaks seen n 0 runs ∧ runs.foldl (step k) false = prior seen n k n := by
  obtain ⟨runs,h⟩ := decompose (seen := seen) (Nat.zero_le n) (by omega)
  exact ⟨runs,h,h.scan⟩

/-- Any number of brief reversals leaves the state unchanged. A streak
agreeing with the current state may be arbitrarily long. -/
theorem persist (runs : List (Bool × Nat)) (state : Bool)
    (small : ∀ r ∈ runs, r.1 ≠ state → r.2 < k) : runs.foldl (step k) state = state := by
  induction runs with
  | nil => rfl
  | cons r runs ih =>
    have same : step k state r = state := by
      unfold step
      split
      · have := small r (by simp)
        grind
      · rfl
    rw [List.foldl_cons, same, ih (fun x hx => small x (by simp [hx]))]

/-- Between a sighting streak and the next sighting (or EOF), the raw
gap is an absence streak. Its length is the difference of selected-frame
ordinals used by the tracker. -/
theorem gap {j : Nat} (r : Run seen n s e) (lt : e < j) (bound : j ≤ n)
    (missing : ∀ i, e ≤ i → i < j → seen i = false) (next : j < n → seen j) :
    Run (matchesState seen false) n e j ∧ j - (s + samples seen e) = j-e := by
  refine ⟨⟨lt, ⟨by omega, ?_, ?_⟩, bound, ?_⟩, by rw [(suffix_iff seen s e).mp r.suffix]⟩
  · intro _
    simp [matchesState, r.endpoints.2]
  · intro i lo hi
    simp [matchesState, missing i lo hi]
  · intro hi
    simp [matchesState, next hi]

/-- Raw detection total in a prefix of the selected trajectory. -/
def detections (seen : Nat → Bool) : Nat → Nat
  | 0 => 0
  | i+1 => detections seen i + if seen i then 1 else 0

/-- Sum actual sightings in a closed period by adding the lengths of its
presence streaks. Bridged gaps contribute zero. -/
theorem Run.detections_eq (r : Run (matchesState seen b) n s e) :
    detections seen e = detections seen s + if b then e-s else 0 := by
  have count (d : Nat) (fits : s+d ≤ e) :
      detections seen (s+d) = detections seen s + if b then d else 0 := by
    induction d with
    | zero => simp
    | succ d ih =>
      rw [Nat.add_succ, detections, ih (by omega), r.observation (by omega) (by omega)]
      cases b <;> simp [Nat.add_assoc]
  simpa [Nat.add_sub_of_le r.suffix.1] using count (e-s) (by have := r.nonempty; omega)

/-- Process a sighting streak followed by its gap. Short sightings can
maintain closure. Only k consecutive misses reset the state to open. -/
theorem pair_step (state : Bool) (hits missed : Nat) :
    step k (step k state (true, hits)) (false, missed) ↔
      (state ∨ k ≤ hits) ∧ missed < k := by
  unfold step
  simp only
  grind

/-- If fewer than k frames remain after a confirmed closed frame i,
even an uninterrupted absence cannot complete this period. This
includes a sighting on the last selected frame, with zero misses. -/
theorem short_tail (life : Run (confirmed seen n k) n s e)
    (last : i < e) (short : n - (i+1) < k) :
    e = n ∧ ¬Complete seen n k s e := by
  have censored : ¬e < n := by
    intro lt
    obtain ⟨t,off,misses⟩ := (boundaries life).2 lt
    have := off.bound
    omega
  exact ⟨Nat.le_antisymm life.bound (Nat.le_of_not_gt censored), fun h => censored h.reopened⟩

theorem no_closure : ¬Complete seen n k 0 e := fun h => Nat.lt_irrefl 0 h.observed

theorem no_opening : ¬Complete seen n k s n := fun h => Nat.lt_irrefl n h.reopened

/-! Eligibility belongs to the whole ring ID. The first and last
indices refer to the selected trajectory, after symmetric confirmation. -/

def uncensored (seen : Nat → Bool) (n k : Nat) : Bool :=
  !(confirmed seen n k 0 || confirmed seen n k (n-1))

/-- For nonempty selections, checking the two confirmed boundary states
is equivalent to requiring every closed period of the ID to be complete. -/
theorem uncensored_iff (positive : 0 < n) :
    uncensored seen n k ↔ ∀ s e, Run (confirmed seen n k) n s e → Complete seen n k s e := by
  simp only [uncensored, Bool.not_eq_true', Bool.or_eq_false_iff]
  constructor
  · rintro ⟨first,last⟩ s e run
    refine ⟨run, ?_, ?_⟩
    · by_cases eq : s = 0
      · subst s; rw [run.endpoints.1] at first; contradiction
      · omega
    · have := run.bound
      by_cases eq : e = n
      · subst e; rw [run.endpoints.2] at last; contradiction
      · omega
  · intro all
    constructor
    · apply Bool.eq_false_iff.mpr
      intro yes
      obtain ⟨s,e,r,lo,_⟩ := covered positive yes
      have := (all s e r).observed
      omega
    · apply Bool.eq_false_iff.mpr
      intro yes
      obtain ⟨s,e,r,_,hi⟩ := covered (by omega : n-1 < n) yes
      have := (all s e r).reopened
      omega

/-- The left boundary is closed exactly when a qualifying raw presence
streak starts at zero. A short initial sighting cannot censor the ID. -/
theorem initial_closure_iff (positive : 0 < n) :
    confirmed seen n k 0 ↔ ∃ e, Run seen n 0 e ∧ k ≤ e := by
  have yes : matchesState seen true = seen := by funext i; simp [matchesState]
  simpa [prior, yes] using (transition_iff (seen := seen) (k := k) (b := true) positive)

/-- The last short streak preserves the incoming state. A short sighting
while open leaves the ring open. A short absence while closed leaves it
closed and therefore censors the ID. -/
theorem short_final (r : Run (matchesState seen b) n s n) (short : n-s < k) :
    confirmed seen n k (n-1) = prior seen n k s := by
  have := r.nonempty
  rw [r.confirmed_eq (by omega) (by omega), ite_eq_right (by omega)]

/-- A ring's lifespan includes the closed periods and the intervening
open intervals. Each pair gives the report steps of closure and opening. -/
def elapsed (start stop : Int) : List (Int × Int) → Int
  | [] => stop - start
  | (next,finish) :: rest => (stop - start) + (next - stop) + elapsed next finish rest

/-- For chronological periods the sum of those durations telescopes to
the final opening step minus the first closure step. The algebraic
identity also holds for arbitrary signed differences. -/
theorem lifespan (start stop : Int) (rest : List (Int × Int)) :
    elapsed start stop rest = (((start,stop) :: rest).getLast (by simp)).2 - start := by
  induction rest generalizing start stop with
  | nil => simp [elapsed]
  | cons p rest ih =>
    obtain ⟨next,finish⟩ := p
    rw [elapsed, ih, List.getLast_cons_cons]
    omega

/-- One closed period before filtering by ring ID. The list ids gives
the atom IDs and number is the assigned ring number. -/
structure Record where
  ids : List Nat
  first : Nat
  stop : Nat
  number : Nat

/-- The tracker skips a left-censored ID before collecting any rows.
For right censoring it truncates to the previous length after processing
the ID. Both leave earlier IDs intact and retain no rows of this ID. -/
theorem append_id (earlier rows : List Record) {runs : List (Bool × Nat)}
    (positive : 0 < n) (h : Streaks seen n 0 runs) :
    (if confirmed seen n k 0 then earlier
     else if runs.foldl (step k) false then (earlier ++ rows).take earlier.length
     else earlier ++ rows) =
      earlier ++ (if uncensored seen n k then rows else []) := by
  have last : runs.foldl (step k) false = confirmed seen n k (n-1) := by
    rw [confirmed, Nat.sub_add_cancel (by omega)]
    exact h.scan
  rw [last, List.take_left]
  unfold uncensored
  cases confirmed seen n k 0 <;> cases confirmed seen n k (n-1) <;> simp

def before (a b : Record) : Bool :=
  decide (a.ids.length < b.ids.length ∨ (a.ids.length = b.ids.length ∧
    (a.first < b.first ∨ (a.first = b.first ∧ a.number ≤ b.number))))

/-- All records of a ring number use the same raw observation stream. -/
def report (records : List Record) (raw : Nat → Nat → Bool) (n k : Nat) :=
  (records.filter fun r => uncensored (raw r.number) n k).mergeSort before

variable {raw : Nat → Nat → Bool} {records : List Record}

theorem report_perm :
    (report records raw n k).Perm (records.filter fun r => uncensored (raw r.number) n k) :=
  List.mergeSort_perm _ before

theorem report_iff {r : Record} (candidate : r ∈ records) (positive : 0 < n) :
    r ∈ report records raw n k ↔
      ∀ s e, Run (confirmed (raw r.number) n k) n s e → Complete (raw r.number) n k s e := by
  simp [report, candidate, uncensored_iff positive]

/-- Every ID contributes its entire collection of periods, up to ordering,
or the empty list. This preserves the multiplicity of repeated closures. -/
theorem report_id (id : Nat) :
    ((report records raw n k).filter fun r => r.number == id).Perm
      (if uncensored (raw id) n k then records.filter (fun r => r.number == id) else []) := by
  have h := (report_perm (records := records) (raw := raw) (n := n) (k := k)).filter
    (fun r => r.number == id)
  have byId : (fun r : Record => r.number == id && uncensored (raw r.number) n k) =
      (fun r => r.number == id && uncensored (raw id) n k) := by
    funext r
    by_cases same : r.number = id
    · rw [same]
    · rw [beq_eq_false_iff_ne.mpr same, Bool.false_and, Bool.false_and]
  rw [List.filter_filter, byId] at h
  have empty : records.filter (fun _ => false) = [] := by simp
  cases ok : uncensored (raw id) n k
  · rw [ite_eq_right (by decide)]
    simpa only [ok, Bool.and_false, empty] using h
  · rw [ite_eq_left rfl]
    simpa only [ok, Bool.and_true] using h

/-- A closure at either boundary removes even the interior periods of this
ring, regardless of how many of their transitions were observed. -/
theorem exclude_id {id : Nat} (censored :
    confirmed (raw id) n k 0 ∨ confirmed (raw id) n k (n-1)) :
    ((report records raw n k).filter fun r => r.number == id) = [] := by
  have drop : uncensored (raw id) n k = false := by
    rcases censored with h | h <;> simp [uncensored, h]
  have h := report_id (records := records) (raw := raw) (n := n) (k := k) id
  rw [ite_eq_right (by simp [drop])] at h
  exact h.eq_nil

/-- Every period of an ID open at both boundaries survives filtering. -/
theorem retain_id {id : Nat} (first : confirmed (raw id) n k 0 = false)
    (last : confirmed (raw id) n k (n-1) = false) :
    ((report records raw n k).filter fun r => r.number == id).Perm
      (records.filter fun r => r.number == id) := by
  simpa [uncensored, first, last] using
    (report_id (records := records) (raw := raw) (n := n) (k := k) id)

/-- Group by size, then by appearance, breaking ties by serial number. -/
theorem report_order :
    (report records raw n k).Pairwise fun a b => before a b := by
  have trans : ∀ a b c, before a b → before b c → before a c := by
    simp [before]; intros; omega
  have total : ∀ a b, before a b || before b a := by
    simp [before]; intros; omega
  exact List.pairwise_mergeSort trans total _

end SWCNT.Rings
