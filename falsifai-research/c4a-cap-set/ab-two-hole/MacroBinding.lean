import Std

namespace Cap4aMacro

def rank (p : Nat) : Nat :=
  if p = 2 then 0 else if p = 1 then 2 else 1

def diagonal (p : Nat) : Prop := p = 0 ∨ p = 3

-- A row triple is locally compatible. same means all three rows agree.
-- blocked means at least one is the blocking row.
-- lo and hi are the sums of the three respective test scores.
structure Step (a b : Nat) (same blocked : Bool) (lo hi : Int) : Prop where
  bounded_a : a ≤ 3
  bounded_b : b ≤ 3
  monotone : rank a ≤ rank b
  diag : rank a = rank b → diagonal a → diagonal b ∧ same = true
  mixed : rank a = rank b → ¬ diagonal a →
    a = b ∧ blocked = false ∧ (a = 1 → lo ≤ 0) ∧ (a = 2 → hi ≤ 0)

inductive Trace : Nat → Nat → List Bool → Bool → Int → Int → Prop where
  | nil (a : Nat) : Trace a a [] false 0 0
  | cons {a b c : Nat} {same blocked tailBlocked : Bool}
      {flags : List Bool} {lo hi tailLo tailHi : Int}
      (step : Step a b same blocked lo hi)
      (tail : Trace b c flags tailBlocked tailLo tailHi) :
      Trace a c (same :: flags) (blocked || tailBlocked) (lo + tailLo) (hi + tailHi)

theorem trace_rank {a b : Nat} {flags : List Bool} {blocked : Bool} {lo hi : Int}
    (h : Trace a b flags blocked lo hi) : rank a ≤ rank b := by
  induction h with
  | nil => omega
  | cons step tail ih => exact Nat.le_trans step.monotone ih

theorem trace_diagonal {a b : Nat} {flags : List Bool} {blocked : Bool} {lo hi : Int}
    (h : Trace a b flags blocked lo hi) :
    rank a = rank b → diagonal a → ∀ x ∈ flags, x = true := by
  induction h with
  | nil => simp
  | @cons a b c same blocked tailBlocked flags lo hi tailLo tailHi step tail ih =>
      intro hr hd
      have h1 := step.monotone
      have h2 := trace_rank tail
      have he : rank a = rank b := by omega
      obtain ⟨hd', hs⟩ := step.diag he hd
      have hr' : rank b = rank c := by omega
      intro x hx
      simp only [List.mem_cons] at hx
      rcases hx with hx | hx
      · exact hx.trans hs
      · exact ih hr' hd' x hx

theorem trace_mixed {a b : Nat} {flags : List Bool} {blocked : Bool} {lo hi : Int}
    (h : Trace a b flags blocked lo hi) :
    rank a = rank b → (a = 1 ∨ a = 2) →
    blocked = false ∧ (a = 1 → lo ≤ 0) ∧ (a = 2 → hi ≤ 0) := by
  induction h with
  | nil =>
      intro _ _
      exact ⟨rfl, fun _ => by omega, fun _ => by omega⟩
  | @cons a b c same blocked tailBlocked flags lo hi tailLo tailHi step tail ih =>
      intro hr hm
      have h1 := step.monotone
      have h2 := trace_rank tail
      have he : rank a = rank b := by omega
      have he' : rank b = rank c := by omega
      have hnd : ¬ diagonal a := by
        unfold diagonal
        omega
      obtain ⟨hab, hb, hlo, hhi⟩ := step.mixed he hnd
      have hm' : b = 1 ∨ b = 2 := by omega
      obtain ⟨htb, htlo, hthi⟩ := ih he' hm'
      refine ⟨by simp [hb, htb], ?_, ?_⟩
      · intro ha
        have hba : b = 1 := by omega
        have h3 := hlo ha
        have h4 := htlo hba
        omega
      · intro ha
        have hba : b = 2 := by omega
        have h3 := hhi ha
        have h4 := hthi hba
        omega

-- Aggregate admission: if no individual walk blocks, each individual
-- test total is positive. Their sums are therefore positive as well.
-- The actual head-specific thresholds are not needed in this theorem.
theorem closed_macro {a : Nat} {flags : List Bool} {blocked : Bool} {lo hi : Int}
    (h : Trace a a flags blocked lo hi) (ha : a ≤ 3)
    (admit : blocked = false → 0 < lo ∧ 0 < hi) :
    ∀ x ∈ flags, x = true := by
  by_cases hd : diagonal a
  · exact trace_diagonal h rfl hd
  · have hm : a = 1 ∨ a = 2 := by
      unfold diagonal at hd
      omega
    obtain ⟨hb, hlo, hhi⟩ := trace_mixed h rfl hm
    obtain ⟨hl, hh⟩ := admit hb
    rcases hm with h1 | h2
    · have := hlo h1
      omega
    · have := hhi h2
      omega

-- Concrete finite row binding. Each layout shares the six real bits.
def rows : Array Nat := #[209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78]
abbrev R := Fin 27
def mask (r : R) : Nat := rows[r.val]!
def bit (r : R) (k : Nat) : Nat := (mask r / 2^k) % 2
def src (l : Bool) (r : R) : Nat := bit r (if l then 1 else 0)
def dst (l : Bool) (r : R) : Nat := 1 - bit r (if l then 0 else 1)
def pop (i j k : R) (b : Nat) : Nat := bit i b + bit j b + bit k b
def compatible (i j k : R) : Prop :=
  pop i j k 2 ≠ 2 ∧ pop i j k 3 ≠ 2 ∧ pop i j k 4 ≠ 2 ∧
  pop i j k 5 ≠ 2 ∧ pop i j k 6 ≠ 2 ∧ pop i j k 7 ≠ 2
instance (i j k : R) : Decidable (compatible i j k) := by
  unfold compatible
  infer_instance
instance (a : Nat) : Decidable (diagonal a) := by
  unfold diagonal
  infer_instance
def aPop (l : Bool) (i j k : R) := src l i + src l j + src l k
def bPop (l : Bool) (i j k : R) := dst l i + dst l j + dst l k
def sameRows (i j k : R) : Bool := decide (i = j ∧ j = k)
def anyBlock (i j k : R) : Bool := decide (mask i = 236 ∨ mask j = 236 ∨ mask k = 236)
def score (l hi : Bool) (r : R) : Int :=
  let i : Int := Int.ofNat (bit r 0)
  let j : Int := 1 - Int.ofNat (bit r 1)
  let h : Int := 1 - Int.ofNat (bit r 4)
  let P := 3*(i+j)-2
  let Q := Int.ofNat (i-j).natAbs - 2*h*(i+j-1)
  let D := i-j
  if hi then (if l then 4*P else 3*Q-4*D)
  else (if l then 3*Q else 4*P-2*D)
def total (l hi : Bool) (i j k : R) := score l hi i + score l hi j + score l hi k

def Local (l : Bool) (i j k : R) : Prop :=
  let a := aPop l i j k
  let b := bPop l i j k
  let same := sameRows i j k
  let blocked := anyBlock i j k
  let lo := total l false i j k
  let hi := total l true i j k
  compatible i j k →
    a ≤ 3 ∧ b ≤ 3 ∧ rank a ≤ rank b ∧
    (rank a = rank b → diagonal a → diagonal b ∧ same = true) ∧
    (rank a = rank b → ¬ diagonal a →
      a = b ∧ blocked = false ∧ (a = 1 → lo ≤ 0) ∧ (a = 2 → hi ≤ 0))
instance (l : Bool) (i j k : R) : Decidable (Local l i j k) := by
  unfold Local
  infer_instance

-- Exact kernel decision, staged, not executed. May require sharding if
-- the admitted resource ceiling is exceeded. No native_decide shortcut.
set_option maxRecDepth 200000 in
set_option maxHeartbeats 20000000 in
theorem localA : ∀ i j k : R, Local false i j k := by decide
set_option maxRecDepth 200000 in
set_option maxHeartbeats 20000000 in
theorem localB : ∀ i j k : R, Local true i j k := by decide

theorem concrete_step (l : Bool) (i j k : R) (hc : compatible i j k) :
    Step (aPop l i j k) (bPop l i j k) (sameRows i j k)
      (anyBlock i j k) (total l false i j k) (total l true i j k) := by
  have hh : Local l i j k := by
    cases l
    · exact localA i j k
    · exact localB i j k
  obtain ⟨ha,hb,hr,hd,hm⟩ := hh hc
  exact ⟨ha,hb,hr,hd,hm⟩

-- This inductive type is an actual sequence of compatible concrete row
-- triples, with the source and target populations matched at every step.
-- A triple of valid closed walks induces such a sequence by construction.
inductive RowTrace : Nat → Nat → List Bool → Bool → Int → Int → Prop where
  | nil (a : Nat) : RowTrace a a [] false 0 0
  | cons (l : Bool) (i j k : R) {c : Nat}
      {flags : List Bool} {tailBlocked : Bool} {tailLo tailHi : Int}
      (hc : compatible i j k)
      (tail : RowTrace (bPop l i j k) c flags tailBlocked tailLo tailHi) :
      RowTrace (aPop l i j k) c (sameRows i j k :: flags)
        (anyBlock i j k || tailBlocked)
        (total l false i j k + tailLo) (total l true i j k + tailHi)

theorem rowTrace_to_trace {a b : Nat} {flags : List Bool}
    {blocked : Bool} {lo hi : Int} (h : RowTrace a b flags blocked lo hi) :
    Trace a b flags blocked lo hi := by
  induction h with
  | nil a => exact Trace.nil a
  | cons l i j k hc tail ih => exact Trace.cons (concrete_step l i j k hc) ih

theorem concrete_closed_macro {a : Nat} {flags : List Bool}
    {blocked : Bool} {lo hi : Int} (h : RowTrace a a flags blocked lo hi)
    (ha : a ≤ 3) (admit : blocked = false → 0 < lo ∧ 0 < hi) :
    ∀ x ∈ flags, x = true :=
  closed_macro (rowTrace_to_trace h) ha admit

end Cap4aMacro
