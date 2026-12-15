import Std
import SyncSignature

/-
  Draft source for Lean 4.36.0, no Mathlib dependency.
  The actual local finite theorem is sourceLocalLaw in the pinned
  SyncSignature generator. This file has not been compiled.
-/
namespace Tao4aPairCompletion

abbrev Word := Nat → Nat

def inCount (l a b c : Nat) : Nat := inlet l a + inlet l b + inlet l c

def outCount (l a b c : Nat) : Nat := outlet l a + outlet l b + outlet l c

def isDiagonal (i : Nat) : Prop := i = 0 ∨ i = 3

/-- Pull the actual finite row theorem through its four list quantifiers. -/
theorem actualLocalGood {l a b c : Nat} (hl : l = 0 ∨ l = 1)
    (ha : a ∈ rows) (hb : b ∈ rows) (hc : c ∈ rows) :
    localGood l a b c = true := by
  have hm : l ∈ ([0,1] : List Nat) := by
    rcases hl with rfl | rfl <;> simp
  have h := sourceLocalLaw
  unfold allGood at h
  exact List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp
    (List.all_eq_true.mp h l hm) a ha) b hb) c hc

/-- The propositional form consumed by the universal macro proof. -/
structure StepLaw (l a b c : Nat) : Prop where
  monotone : rank (inCount l a b c) ≤ rank (outCount l a b c)
  diagonal : rank (inCount l a b c) = rank (outCount l a b c) →
    isDiagonal (inCount l a b c) → a = b ∧ b = c
  offDiagonal : rank (inCount l a b c) = rank (outCount l a b c) →
    ¬ isDiagonal (inCount l a b c) →
    inCount l a b c = outCount l a b c ∧
    a ≠ 236 ∧ b ≠ 236 ∧ c ≠ 236 ∧
    score l (inCount l a b c) a + score l (inCount l a b c) b +
      score l (inCount l a b c) c ≤ 0

/-- Unpack the actual Boolean local law, not a second copy of the row table. -/
theorem actualStepLaw {l a b c : Nat} (hl : l = 0 ∨ l = 1)
    (ha : a ∈ rows) (hb : b ∈ rows) (hc : c ∈ rows)
    (hcompat : compatible a b c = true) : StepLaw l a b c := by
  let i := inCount l a b c
  let o := outCount l a b c
  have h := actualLocalGood hl ha hb hc
  have hraw : (decide (rank i ≤ rank o) &&
      (if rank i == rank o then
        if i == 0 || i == 3 then a == b && b == c
        else i == o && a != 236 && b != 236 && c != 236 &&
          decide (score l i a + score l i b + score l i c ≤ 0)
      else true)) = true := by
    simpa [localGood, hcompat, i, o, inCount, outCount] using h
  have hparts := Bool.and_eq_true_iff.mp hraw
  refine ⟨of_decide_eq_true hparts.1, ?_, ?_⟩
  · intro hr hd
    have hre : (rank i == rank o) = true := by simp [hr]
    have hde : (i == 0 || i == 3) = true := by
      change i = 0 ∨ i = 3 at hd
      rcases hd with hh | hh <;> simp [hh]
    have hh := hparts.2
    rw [hre, hde] at hh
    simpa using hh
  · intro hr hd
    have hre : (rank i == rank o) = true := by simp [hr]
    have hi0 : i ≠ 0 := fun he => hd (Or.inl he)
    have hi3 : i ≠ 3 := fun he => hd (Or.inr he)
    have hde : (i == 0 || i == 3) = false := by simp [hi0, hi3]
    have hh := hparts.2
    rw [hre, hde] at hh
    -- The conjunction in localGood is left-associated, whereas StepLaw's
    -- proposition is right-associated. simp/and_assoc normalizes it.
    simpa [i, o, and_assoc] using hh

/-- A finite nondecreasing chain: no iteration over the number of paths. -/
theorem chainMono (q : Nat → Nat) (n : Nat)
    (hs : ∀ t < n, q t ≤ q (t+1)) :
    ∀ i j, i ≤ j → j ≤ n → q i ≤ q j := by
  intro i j
  induction j with
  | zero =>
    intro hij hjn
    have hi : i = 0 := by omega
    subst i
    exact Nat.le_refl _
  | succ j ih =>
    intro hij hjn
    by_cases he : i = j+1
    · simpa [he]
    · exact Nat.le_trans (ih (by omega) (by omega)) (hs j (by omega))

theorem closedChainConstant (q : Nat → Nat) (n : Nat)
    (hs : ∀ t < n, q t ≤ q (t+1)) (hc : q n = q 0) :
    ∀ t ≤ n, q t = q 0 := by
  intro t ht
  have hl := chainMono q n hs 0 t (Nat.zero_le t) ht
  have hu := chainMono q n hs t n ht (Nat.le_refl n)
  omega

/-- Rank 1 consists precisely of counts 0 and 3 in the actual count range. -/
theorem rankDiagonal (i : Nat) (hi : i ≤ 3) : rank i = 1 ↔ isDiagonal i := by
  have h : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by omega
  rcases h with rfl | rfl | rfl | rfl <;> simp [rank, isDiagonal]

/-- Counts 1 and 2 are singleton rank classes. -/
theorem rankSingleton (i j : Nat) (hi : i ≤ 3) (hj : j ≤ 3)
    (hnd : ¬ isDiagonal j) (he : rank i = rank j) : i = j := by
  have hi' : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by omega
  have hj' : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
  rcases hi' with rfl | rfl | rfl | rfl <;>
    rcases hj' with rfl | rfl | rfl | rfl <;>
    simp_all [rank, isDiagonal]

/-- The actual aggregate score prefix, with one fixed score index k. -/
def scorePrefix (lay : Nat → Nat) (r : Word) (k : Nat) : Nat → Int
  | 0 => 0
  | t+1 => scorePrefix lay r k t + score (lay t) k (r t)

/-- Summing nonpositive row triples gives a nonpositive macro score. -/
theorem tripleScoreNonpos (lay : Nat → Nat) (a b c : Word) (k n : Nat)
    (h : ∀ t < n, score (lay t) k (a t) + score (lay t) k (b t) +
      score (lay t) k (c t) ≤ 0) :
    scorePrefix lay a k n + scorePrefix lay b k n + scorePrefix lay c k n ≤ 0 := by
  induction n with
  | zero => simp [scorePrefix]
  | succ n ih =>
    have hh := ih (fun t ht => h t (by omega))
    have hs := h n (by omega)
    simp only [scorePrefix]
    omega

/-- This weak admission is implied by the source's positive thresholds.
    It deliberately does not assume the numeric coefficient recurrence. -/
def weakAdmission (lay : Nat → Nat) (r : Word) (n : Nat) : Prop :=
  (∃ t < n, r t = 236) ∨
  (0 < scorePrefix lay r 1 n ∧ 0 < scorePrefix lay r 2 n)

/-- General closed-macro recovery from the actual rank law and positive scores.
    It holds for any length, including zero. -/
theorem closedMacroRecovery (n : Nat) (lay port : Nat → Nat) (a b c : Word)
    (hcount : ∀ t ≤ n, port t ≤ 3)
    (hclosed : port n = port 0)
    (hport : ∀ t < n, port t = inCount (lay t) (a t) (b t) (c t) ∧
       port (t+1) = outCount (lay t) (a t) (b t) (c t))
    (hstep : ∀ t < n, StepLaw (lay t) (a t) (b t) (c t))
    (ha : weakAdmission lay a n) (hb : weakAdmission lay b n)
    (hc : weakAdmission lay c n) :
    ∀ t < n, a t = b t ∧ b t = c t := by
  have hmono : ∀ t < n, rank (port t) ≤ rank (port (t+1)) := by
    intro t ht
    rw [(hport t ht).1, (hport t ht).2]
    exact (hstep t ht).monotone
  have hconst := closedChainConstant (fun t => rank (port t)) n hmono
    (congrArg rank hclosed)
  have hlocalEq : ∀ t < n,
      rank (inCount (lay t) (a t) (b t) (c t)) =
      rank (outCount (lay t) (a t) (b t) (c t)) := by
    intro t ht
    rw [← (hport t ht).1, ← (hport t ht).2]
    exact (hconst t (by omega)).trans (hconst (t+1) (by omega)).symm
  by_cases hd : isDiagonal (port 0)
  · intro t ht
    have hroot : rank (port 0) = 1 := (rankDiagonal _ (hcount 0 (Nat.zero_le n))).2 hd
    have hthis : isDiagonal (port t) :=
      (rankDiagonal _ (hcount t (by omega))).1 ((hconst t (by omega)).trans hroot)
    rw [(hport t ht).1] at hthis
    exact (hstep t ht).diagonal (hlocalEq t ht) hthis
  · have hsame : ∀ t ≤ n, port t = port 0 := by
      intro t ht
      exact rankSingleton _ _ (hcount t ht) (hcount 0 (Nat.zero_le n)) hd (hconst t ht)
    have hoff : ∀ t < n,
        inCount (lay t) (a t) (b t) (c t) = outCount (lay t) (a t) (b t) (c t) ∧
        a t ≠ 236 ∧ b t ≠ 236 ∧ c t ≠ 236 ∧
        score (lay t) (port 0) (a t) + score (lay t) (port 0) (b t) +
          score (lay t) (port 0) (c t) ≤ 0 := by
      intro t ht
      have he : inCount (lay t) (a t) (b t) (c t) = port 0 :=
        (hport t ht).1.symm.trans (hsame t (by omega))
      have hnd : ¬ isDiagonal (inCount (lay t) (a t) (b t) (c t)) := by
        simpa [he] using hd
      have h := (hstep t ht).offDiagonal (hlocalEq t ht) hnd
      -- Rewriting only the score index would preserve the original count
      -- equality; rewriting both goal and hypothesis has the same effect.
      simpa [he] using h
    have hna : ∀ t < n, a t ≠ 236 := fun t ht => (hoff t ht).2.1
    have hnb : ∀ t < n, b t ≠ 236 := fun t ht => (hoff t ht).2.2.1
    have hnc : ∀ t < n, c t ≠ 236 := fun t ht => (hoff t ht).2.2.2.1
    have pa : 0 < scorePrefix lay a 1 n ∧ 0 < scorePrefix lay a 2 n := by
      rcases ha with ⟨t, ht, he⟩ | h
      · exact False.elim (hna t ht he)
      · exact h
    have pb : 0 < scorePrefix lay b 1 n ∧ 0 < scorePrefix lay b 2 n := by
      rcases hb with ⟨t, ht, he⟩ | h
      · exact False.elim (hnb t ht he)
      · exact h
    have pc : 0 < scorePrefix lay c 1 n ∧ 0 < scorePrefix lay c 2 n := by
      rcases hc with ⟨t, ht, he⟩ | h
      · exact False.elim (hnc t ht he)
      · exact h
    have hsum := tripleScoreNonpos lay a b c (port 0) n
      (fun t ht => (hoff t ht).2.2.2.2)
    have hroot : port 0 = 1 ∨ port 0 = 2 := by
      have hr := hcount 0 (Nat.zero_le n)
      have h0 : port 0 ≠ 0 := fun h => hd (Or.inl h)
      have h3 : port 0 ≠ 3 := fun h => hd (Or.inr h)
      omega
    exfalso
    rcases hroot with h1 | h2
    · rw [h1] at hsum
      omega
    · rw [h2] at hsum
      omega

/-- Source adapter: actual rows, actual layout, actual compatible triples. -/
theorem actualClosedMacroRecovery (n : Nat) (lay port : Nat → Nat) (a b c : Word)
    (hcount : ∀ t ≤ n, port t ≤ 3)
    (hclosed : port n = port 0)
    (hport : ∀ t < n, port t = inCount (lay t) (a t) (b t) (c t) ∧
       port (t+1) = outCount (lay t) (a t) (b t) (c t))
    (hrows : ∀ t < n, (lay t = 0 ∨ lay t = 1) ∧
      a t ∈ rows ∧ b t ∈ rows ∧ c t ∈ rows)
    (hcompat : ∀ t < n, compatible (a t) (b t) (c t) = true)
    (ha : weakAdmission lay a n) (hb : weakAdmission lay b n)
    (hc : weakAdmission lay c n) :
    ∀ t < n, a t = b t ∧ b t = c t := by
  apply closedMacroRecovery n lay port a b c hcount hclosed hport _ ha hb hc
  intro t ht
  obtain ⟨hl, h1, h2, h3⟩ := hrows t ht
  exact actualStepLaw hl h1 h2 h3 (hcompat t ht)

/-- The key propagation fact: right-hole count 2 forces the next one to
    be 2, because the next left-hole count is 1 and equality is impossible. -/
theorem propagateRight (N : Nat) (L R : Nat → Nat) (E : Nat → Prop)
    (hlink : ∀ t < N, L (t+1) + R t = 3)
    (hlocal : ∀ t ≤ N, L t ≠ 2 → R t ≠ 2 → E t)
    (hEqL : ∀ t ≤ N, E t → L t ≠ 1)
    (j : Nat) (hj : j ≤ N) (hr : R j = 2) : R N = 2 := by
  have hp : ∀ k, j+k ≤ N → R (j+k) = 2 := by
    intro k
    induction k with
    | zero => intro hk; simpa using hr
    | succ k ih =>
      intro hk
      have hprev := ih (by omega)
      have hlink' := hlink (j+k) (by omega)
      have hl : L (j+k+1) = 1 := by omega
      by_cases hh : R (j+k+1) = 2
      · simpa [Nat.add_assoc] using hh
      · have he := hlocal (j+k+1) (by omega) (by omega) hh
        exact False.elim ((hEqL (j+k+1) (by omega) he) hl)
  have h := hp (N-j) (by omega)
  have he : j+(N-j) = N := by omega
  rwa [he] at h

/-- Universal two-hole recovery for a nonempty path of N+1 macros.
    Empty paths have no positions, so that case is vacuous. -/
theorem punctureRecovery (N : Nat) (L R : Nat → Nat) (E : Nat → Prop)
    (hlink : ∀ t < N, L (t+1) + R t = 3)
    (hlocal : ∀ t ≤ N, L t ≠ 2 → R t ≠ 2 → E t)
    (hEqL : ∀ t ≤ N, E t → L t ≠ 1)
    (hEqR : ∀ t ≤ N, E t → R t ≠ 1)
    (hleft : L 0 ≠ 2) (hright : R N ≠ 2) :
    ∀ t ≤ N, E t := by
  have hR : ∀ t ≤ N, R t ≠ 2 := by
    intro t ht he
    exact hright (propagateRight N L R E hlink hlocal hEqL t ht he)
  intro t
  induction t with
  | zero => intro ht; exact hlocal 0 ht hleft (hR 0 ht)
  | succ t ih =>
    intro ht
    have hprev := ih (by omega)
    have hlink' := hlink t (by omega)
    have hprevR := hEqR t (by omega) hprev
    exact hlocal (t+1) ht (by omega) (hR (t+1) ht)

/-- Exact source layout: 14 forward and 14 reversed rows. -/
def actualLayout (t : Nat) : Nat := if t < 14 then 0 else 1

theorem bitLeOne (r k : Nat) : bit r k ≤ 1 := by
  unfold bit
  have h := Nat.mod_lt (r / 2^k) (by decide : 0 < 2)
  omega

theorem inCountLeThree (l a b c : Nat) : inCount l a b c ≤ 3 := by
  unfold inCount inlet
  have h1 := bitLeOne a l
  have h2 := bitLeOne b l
  have h3 := bitLeOne c l
  omega

/-- The actual source's 28-step closed row walk. -/
def cppClosed (r : Word) : Prop :=
  (∀ j < 28, r j ∈ rows) ∧
  (∀ j < 27, outlet (actualLayout j) (r j) =
     inlet (actualLayout (j+1)) (r (j+1))) ∧
  outlet (actualLayout 27) (r 27) = inlet (actualLayout 0) (r 0)

/-- The actual C++ blocker or two score thresholds. The internal root is
    the first forward-layout inlet, not the external left hole. -/
def cppAdmission (r : Word) : Prop :=
  (∃ j < 28, r j = 236) ∨
  (Int.ofNat (1 + inlet 0 (r 0)) ≤ scorePrefix actualLayout r 1 28 ∧
   Int.ofNat (2 - inlet 0 (r 0)) ≤ scorePrefix actualLayout r 2 28)

theorem cppAdmissionWeak (r : Word) (h : cppAdmission r) :
    weakAdmission actualLayout r 28 := by
  rcases h with hblock | hscore
  · exact Or.inl hblock
  · have hr : inlet 0 (r 0) ≤ 1 := bitLeOne (r 0) 0
    have h1 := hscore.1
    have h2 := hscore.2
    exact Or.inr ⟨by omega, by omega⟩

/-- Bind the abstract count path to three actual closed source walks. -/
theorem cppMacroRecovery (a b c : Word)
    (ha : cppClosed a) (hb : cppClosed b) (hc : cppClosed c)
    (aa : cppAdmission a) (ab : cppAdmission b) (ac : cppAdmission c)
    (hcompat : ∀ j < 28, compatible (a j) (b j) (c j) = true) :
    ∀ j < 28, a j = b j ∧ b j = c j := by
  let p : Nat → Nat := fun t => if t < 28 then
    inCount (actualLayout t) (a t) (b t) (c t)
    else inCount (actualLayout 0) (a 0) (b 0) (c 0)
  have hpcount : ∀ t ≤ 28, p t ≤ 3 := by
    intro t ht
    by_cases hh : t < 28
    · simpa [p, hh] using inCountLeThree (actualLayout t) (a t) (b t) (c t)
    · simpa [p, hh] using inCountLeThree (actualLayout 0) (a 0) (b 0) (c 0)
  have hpclosed : p 28 = p 0 := by simp [p]
  have hp : ∀ t < 28,
      p t = inCount (actualLayout t) (a t) (b t) (c t) ∧
      p (t+1) = outCount (actualLayout t) (a t) (b t) (c t) := by
    intro t ht
    refine ⟨by simp [p, ht], ?_⟩
    by_cases hnext : t+1 < 28
    · simp only [p, if_pos hnext, inCount, outCount]
      rw [ha.2.1 t (by omega), hb.2.1 t (by omega), hc.2.1 t (by omega)]
    · have he : t = 27 := by omega
      subst t
      simp only [p, show ¬ (27+1 < 28) by decide, if_false, inCount, outCount]
      rw [ha.2.2, hb.2.2, hc.2.2]
  have hrows : ∀ t < 28,
      (actualLayout t = 0 ∨ actualLayout t = 1) ∧
      a t ∈ rows ∧ b t ∈ rows ∧ c t ∈ rows := by
    intro t ht
    refine ⟨?_, ha.1 t ht, hb.1 t ht, hc.1 t ht⟩
    by_cases hh : t < 14 <;> simp [actualLayout, hh]
  exact actualClosedMacroRecovery 28 actualLayout p a b c hpcount hpclosed hp
    hrows hcompat (cppAdmissionWeak a aa) (cppAdmissionWeak b ab) (cppAdmissionWeak c ac)

def markedCount (a b c k : Nat) : Nat := bit a k + bit b k + bit c k

def leftCount (A B C : Nat → Word) (t : Nat) : Nat :=
  markedCount (A t 14) (B t 14) (C t 14) 2

def rightCount (A B C : Nat → Word) (t : Nat) : Nat :=
  markedCount (A t 27) (B t 27) (C t 27) 5

def sameMacro (A B C : Nat → Word) (t : Nat) : Prop :=
  ∀ j < 28, A t j = B t j ∧ B t j = C t j

theorem equalMarkedNotOne {a b c k : Nat} (h1 : a = b) (h2 : b = c) :
    markedCount a b c k ≠ 1 := by
  unfold markedCount
  rw [h1, h2]
  omega

/-- The retained-site condition, excluding precisely the two actual holes. -/
def retainedCompatible (a b c : Word) : Prop :=
  ∀ j < 28, ∀ k ∈ ([2,3,4,5,6,7] : List Nat),
    ¬ (j = 14 ∧ k = 2) → ¬ (j = 27 ∧ k = 5) →
    markedCount (a j) (b j) (c j) k ≠ 2

theorem restoreCompatibility (a b c : Word)
    (hret : retainedCompatible a b c)
    (hleft : markedCount (a 14) (b 14) (c 14) 2 ≠ 2)
    (hright : markedCount (a 27) (b 27) (c 27) 5 ≠ 2) :
    ∀ j < 28, compatible (a j) (b j) (c j) = true := by
  intro j hj
  unfold compatible
  apply List.all_eq_true.mpr
  intro k hk
  have h : markedCount (a j) (b j) (c j) k ≠ 2 := by
    by_cases hL : j = 14 ∧ k = 2
    · obtain ⟨rfl,rfl⟩ := hL
      exact hleft
    · by_cases hR : j = 27 ∧ k = 5
      · obtain ⟨rfl,rfl⟩ := hR
        exact hright
      · exact hret j hj k hk hL hR
  simpa [markedCount] using h

/-- The actual next-left / complemented previous-right port link. -/
def cppLink (A : Nat → Word) (t : Nat) : Prop :=
  bit (A (t+1) 14) 2 = 1 - bit (A t 27) 5

/-- Universal actual 28-row two-hole path recovery, with exact source
    row table, admission, layout and holes. No physical filling premise. -/
theorem cppPathRecovery (N : Nat) (A B C : Nat → Word)
    (ha : ∀ t ≤ N, cppClosed (A t) ∧ cppAdmission (A t))
    (hb : ∀ t ≤ N, cppClosed (B t) ∧ cppAdmission (B t))
    (hc : ∀ t ≤ N, cppClosed (C t) ∧ cppAdmission (C t))
    (hret : ∀ t ≤ N, retainedCompatible (A t) (B t) (C t))
    (hlink : ∀ t < N, cppLink A t ∧ cppLink B t ∧ cppLink C t)
    (hleft : leftCount A B C 0 ≠ 2)
    (hright : rightCount A B C N ≠ 2) :
    ∀ t ≤ N, sameMacro A B C t := by
  apply punctureRecovery N (leftCount A B C) (rightCount A B C)
    (sameMacro A B C) _ _ _ _ hleft hright
  · intro t ht
    obtain ⟨h1,h2,h3⟩ := hlink t ht
    unfold cppLink at h1 h2 h3
    unfold leftCount rightCount markedCount
    rw [h1,h2,h3]
    have b1 := bitLeOne (A t 27) 5
    have b2 := bitLeOne (B t 27) 5
    have b3 := bitLeOne (C t 27) 5
    omega
  · intro t ht hL hR
    exact cppMacroRecovery (A t) (B t) (C t)
      (ha t ht).1 (hb t ht).1 (hc t ht).1
      (ha t ht).2 (hb t ht).2 (hc t ht).2
      (restoreCompatibility (A t) (B t) (C t) (hret t ht) hL hR)
  · intro t ht hE
    obtain ⟨h1,h2⟩ := hE 14 (by decide)
    exact equalMarkedNotOne h1 h2
  · intro t ht hE
    obtain ⟨h1,h2⟩ := hE 27 (by decide)
    exact equalMarkedNotOne h1 h2

#print axioms cppAdmissionWeak
#print axioms cppMacroRecovery
#print axioms restoreCompatibility
#print axioms cppPathRecovery
#print axioms actualLocalGood
#print axioms actualStepLaw
#print axioms closedMacroRecovery
#print axioms actualClosedMacroRecovery
#print axioms propagateRight
#print axioms punctureRecovery

end Tao4aPairCompletion
