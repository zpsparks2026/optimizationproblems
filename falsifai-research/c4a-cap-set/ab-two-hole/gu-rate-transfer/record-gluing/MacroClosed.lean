/- Actual finite row law and closed macro composition. Staged; not compiled.
   The general path theorem does not depend on the 28-step length. -/
import Std
namespace CapSetMacroClosed

def masks : List Nat := [209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78]
def bit (r k : Nat) : Nat := (r / 2^k) % 2
def inPort (l : Bool) (r : Nat) : Nat := bit r (if l then 1 else 0)
def outPort (l : Bool) (r : Nat) : Nat := 1 - bit r (if l then 0 else 1)
def score (l : Bool) (r : Nat) : Int × Int :=
  let i : Int := Int.ofNat (inPort false r)
  let j : Int := Int.ofNat (outPort false r)
  let h : Int := Int.ofNat (1 - bit r 4)
  let p := 3*(i+j)-2
  let q := (if i ≥ j then i-j else j-i) - 2*h*(i+j-1)
  let d := i-j
  if l then (3*q,4*p) else (4*p-2*d,3*q-4*d)

def compatible (r s t : Nat) : Bool :=
  ([2,3,4,5,6,7] : List Nat).all fun k => bit r k + bit s k + bit t k != 2

structure Edge where
  i : Nat
  o : Nat
  different : Bool
  blocker : Bool
  s1 : Int
  s2 : Int

def actualEdge (l : Bool) (r s t : Nat) : Edge :=
  ⟨inPort l r + inPort l s + inPort l t,
    outPort l r + outPort l s + outPort l t,
    !(r == s && s == t), r == 236 || s == 236 || t == 236,
    (score l r).1 + (score l s).1 + (score l t).1,
    (score l r).2 + (score l s).2 + (score l t).2⟩

def rank (a : Nat) : Nat := if a = 2 then 0 else if a = 1 then 2 else 1
def Diagonal (a : Nat) : Prop := a = 0 ∨ a = 3

def Good (e : Edge) : Prop :=
  rank e.i ≤ rank e.o ∧
  (rank e.i = rank e.o →
    (Diagonal e.i → Diagonal e.o ∧ e.different = false) ∧
    (e.i = 1 → e.o = 1 ∧ e.blocker = false ∧ e.s1 ≤ 0) ∧
    (e.i = 2 → e.o = 2 ∧ e.blocker = false ∧ e.s2 ≤ 0))

instance (e : Edge) : Decidable (Good e) := by
  unfold Good Diagonal
  infer_instance

def checkTriple (l : Bool) (r s t : Nat) : Bool :=
  !compatible r s t || decide (Good (actualEdge l r s t))
def checkSlice (l : Bool) (r : Nat) : Bool :=
  masks.all fun s => masks.all fun t => checkTriple l r s t

-- Separate 729-case shards; only kernel reduction via decide is requested.
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_0 : checkSlice false 209 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_1 : checkSlice false 57 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_2 : checkSlice false 85 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_3 : checkSlice false 177 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_4 : checkSlice false 29 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_5 : checkSlice false 109 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_6 : checkSlice false 205 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_7 : checkSlice false 229 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_8 : checkSlice false 233 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_9 : checkSlice false 173 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_10 : checkSlice false 99 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_11 : checkSlice false 139 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_12 : checkSlice false 39 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_13 : checkSlice false 120 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_14 : checkSlice false 75 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_15 : checkSlice false 135 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_16 : checkSlice false 180 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_17 : checkSlice false 216 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_18 : checkSlice false 116 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_19 : checkSlice false 236 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_20 : checkSlice false 226 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_21 : checkSlice false 18 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_22 : checkSlice false 156 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_23 : checkSlice false 198 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_24 : checkSlice false 170 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_25 : checkSlice false 46 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_false_26 : checkSlice false 78 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_0 : checkSlice true 209 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_1 : checkSlice true 57 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_2 : checkSlice true 85 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_3 : checkSlice true 177 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_4 : checkSlice true 29 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_5 : checkSlice true 109 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_6 : checkSlice true 205 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_7 : checkSlice true 229 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_8 : checkSlice true 233 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_9 : checkSlice true 173 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_10 : checkSlice true 99 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_11 : checkSlice true 139 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_12 : checkSlice true 39 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_13 : checkSlice true 120 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_14 : checkSlice true 75 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_15 : checkSlice true 135 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_16 : checkSlice true 180 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_17 : checkSlice true 216 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_18 : checkSlice true 116 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_19 : checkSlice true 236 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_20 : checkSlice true 226 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_21 : checkSlice true 18 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_22 : checkSlice true 156 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_23 : checkSlice true 198 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_24 : checkSlice true 170 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_25 : checkSlice true 46 = true := by decide
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem checked_true_26 : checkSlice true 78 = true := by decide

private theorem allSlices (l : Bool) : masks.all (checkSlice l) = true := by
  cases l
  · simp [masks, List.all, checked_false_0, checked_false_1, checked_false_2, checked_false_3, checked_false_4, checked_false_5, checked_false_6, checked_false_7, checked_false_8, checked_false_9, checked_false_10, checked_false_11, checked_false_12, checked_false_13, checked_false_14, checked_false_15, checked_false_16, checked_false_17, checked_false_18, checked_false_19, checked_false_20, checked_false_21, checked_false_22, checked_false_23, checked_false_24, checked_false_25, checked_false_26]
  · simp [masks, List.all, checked_true_0, checked_true_1, checked_true_2, checked_true_3, checked_true_4, checked_true_5, checked_true_6, checked_true_7, checked_true_8, checked_true_9, checked_true_10, checked_true_11, checked_true_12, checked_true_13, checked_true_14, checked_true_15, checked_true_16, checked_true_17, checked_true_18, checked_true_19, checked_true_20, checked_true_21, checked_true_22, checked_true_23, checked_true_24, checked_true_25, checked_true_26]

/-- Actual source row law, with repetitions allowed. -/
theorem actual_good (l : Bool) (r s t : Nat)
    (hr : r ∈ masks) (hs : s ∈ masks) (ht : t ∈ masks)
    (hc : compatible r s t = true) : Good (actualEdge l r s t) := by
  have h1 := (List.all_eq_true.mp (allSlices l)) r hr
  change masks.all (fun s => masks.all (fun t => checkTriple l r s t)) = true at h1
  have h2 := (List.all_eq_true.mp h1) s hs
  have h3 := (List.all_eq_true.mp h2) t ht
  unfold checkTriple at h3
  rw [hc] at h3
  have h4 : decide (Good (actualEdge l r s t)) = true := by simpa using h3
  exact of_decide_eq_true h4

/-- Count-level trail. The actual ordered port match implies this weaker match. -/
def Trail (a : Nat) (es : List Edge) (b : Nat) : Prop :=
  match es with
  | [] => a = b
  | e :: rest => e.i = a ∧ Good e ∧ Trail e.o rest b

def anyDifferent : List Edge → Bool
  | [] => false
  | e :: es => e.different || anyDifferent es

def anyBlocker : List Edge → Bool
  | [] => false
  | e :: es => e.blocker || anyBlocker es

def sum1 : List Edge → Int
  | [] => 0
  | e :: es => e.s1 + sum1 es

def sum2 : List Edge → Int
  | [] => 0
  | e :: es => e.s2 + sum2 es

theorem trail_rank {es : List Edge} {a b : Nat} (h : Trail a es b) : rank a ≤ rank b := by
  induction es generalizing a with
  | nil =>
    change a = b at h
    subst a
    exact Nat.le_refl _
  | cons e es ih =>
    change e.i = a ∧ Good e ∧ Trail e.o es b at h
    rcases h with ⟨he, hg, ht⟩
    rw [← he]
    exact Nat.le_trans hg.1 (ih ht)

/-- Arbitrary path with equal endpoint ranks: diagonal triples coincide; mixed
    triples have no blocker and nonpositive aggregate selected score. -/
theorem trail_summary {es : List Edge} {a b : Nat} (h : Trail a es b)
    (heq : rank a = rank b) :
    (Diagonal a → anyDifferent es = false) ∧
    (a = 1 → anyBlocker es = false ∧ sum1 es ≤ 0) ∧
    (a = 2 → anyBlocker es = false ∧ sum2 es ≤ 0) := by
  induction es generalizing a with
  | nil => simp [anyDifferent, anyBlocker, sum1, sum2]
  | cons e es ih =>
    change e.i = a ∧ Good e ∧ Trail e.o es b at h
    rcases h with ⟨hi, hg, ht⟩
    subst a
    have htail := trail_rank ht
    have hmono := hg.1
    have hr : rank e.i = rank e.o := by omega
    have hre : rank e.o = rank b := by omega
    have he := hg.2 hr
    have hs := ih ht hre
    refine ⟨?_, ?_, ?_⟩
    · intro hd
      have hd0 := he.1 hd
      have hd1 := hs.1 hd0.1
      simp [anyDifferent, hd0.2, hd1]
    · intro h1
      have h0 := he.2.1 h1
      have hrest := hs.2.1 h0.1
      constructor
      · simp [anyBlocker, h0.2.1, hrest.1]
      · have hleft := h0.2.2
        have hright := hrest.2
        simp only [sum1]
        omega
    · intro h2
      have h0 := he.2.2 h2
      have hrest := hs.2.2 h0.1
      constructor
      · simp [anyBlocker, h0.2.1, hrest.1]
      · have hleft := h0.2.2
        have hright := hrest.2
        simp only [sum2]
        omega

/-- Admission of all three actual macros gives positive combined scores when
    none contains row 236. This abstract conclusion uses that exact premise. -/
theorem closed_macro {es : List Edge} {a : Nat} (h : Trail a es a)
    (ha : a = 0 ∨ a = 1 ∨ a = 2 ∨ a = 3)
    (hadmit : anyBlocker es = false → 0 < sum1 es ∧ 0 < sum2 es) :
    anyDifferent es = false := by
  have hs := trail_summary h rfl
  rcases ha with h0 | h1 | h2 | h3
  · exact hs.1 (Or.inl h0)
  · have hm := hs.2.1 h1
    have hp := (hadmit hm.1).1
    omega
  · have hm := hs.2.2 h2
    have hp := (hadmit hm.1).2
    omega
  · exact hs.1 (Or.inr h3)

#print axioms actual_good
#print axioms trail_rank
#print axioms trail_summary
#print axioms closed_macro
end CapSetMacroClosed
