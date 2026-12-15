/- Staged, not compiled. Actual ordered triple rows and admission -> the
   previously staged count-level closed-macro and two-hole Valid interface. -/
import MacroClosed
import PathSync
namespace CapSetMacroSourceBinding
open CapSetMacroClosed

structure Step where
  position : Nat
  layout : Bool
  r1 : Nat
  r2 : Nat
  r3 : Nat

abbrev Port := Nat × Nat × Nat

def Step.enter (s : Step) : Port := (inPort s.layout s.r1, inPort s.layout s.r2, inPort s.layout s.r3)
def Step.leave (s : Step) : Port := (outPort s.layout s.r1, outPort s.layout s.r2, outPort s.layout s.r3)
def Step.edge (s : Step) : Edge := actualEdge s.layout s.r1 s.r2 s.r3
def Step.rowsOK (s : Step) : Prop := s.r1 ∈ masks ∧ s.r2 ∈ masks ∧ s.r3 ∈ masks
def Step.count (s : Step) (k : Nat) : Nat := bit s.r1 k + bit s.r2 k + bit s.r3 k

def portCount (p : Port) : Nat := p.1 + p.2.1 + p.2.2
def BinaryPort (p : Port) : Prop := p.1 ≤ 1 ∧ p.2.1 ≤ 1 ∧ p.2.2 ≤ 1

def OrderedTrail (a : Port) (ss : List Step) (b : Port) : Prop :=
  match ss with
  | [] => a = b
  | s :: rest => s.enter = a ∧ OrderedTrail s.leave rest b

def Step.row (s : Step) (j : Nat) : Nat := if j = 0 then s.r1 else if j = 1 then s.r2 else s.r3

def blocks (j : Nat) : List Step → Bool
  | [] => false
  | s :: ss => (s.row j == 236) || blocks j ss

def individual1 (j : Nat) : List Step → Int
  | [] => 0
  | s :: ss => (score s.layout (s.row j)).1 + individual1 j ss

def individual2 (j : Nat) : List Step → Int
  | [] => 0
  | s :: ss => (score s.layout (s.row j)).2 + individual2 j ss

/-- Both original thresholds are positive, so actual admission implies this. -/
def Admitted (j : Nat) (ss : List Step) : Prop :=
  blocks j ss = true ∨ (0 < individual1 j ss ∧ 0 < individual2 j ss)

theorem or_false (a b : Bool) (h : (a || b) = false) : a = false ∧ b = false := by
  cases a <;> cases b <;> simp_all

theorem trail_of_ordered {ss : List Step} {a b : Port}
    (hm : OrderedTrail a ss b)
    (hr : ∀ s ∈ ss, s.rowsOK)
    (hc : ∀ s ∈ ss, compatible s.r1 s.r2 s.r3 = true) :
    Trail (portCount a) (ss.map Step.edge) (portCount b) := by
  induction ss generalizing a with
  | nil =>
    change a = b at hm
    subst a
    rfl
  | cons s ss ih =>
    change s.enter = a ∧ OrderedTrail s.leave ss b at hm
    rcases hm with ⟨he, ht⟩
    have hs := hr s (by simp)
    have hsC := hc s (by simp)
    have hg := actual_good s.layout s.r1 s.r2 s.r3 hs.1 hs.2.1 hs.2.2 hsC
    change s.edge.i = portCount a ∧ Good s.edge ∧ Trail s.edge.o (ss.map Step.edge) (portCount b)
    refine ⟨?_, hg, ?_⟩
    · rw [← he]
      rfl
    · change Trail (portCount s.leave) (ss.map Step.edge) (portCount b)
      exact ih ht (fun t h => hr t (by simp [h])) (fun t h => hc t (by simp [h]))

theorem aggregate1 (ss : List Step) :
    sum1 (ss.map Step.edge) = individual1 0 ss + individual1 1 ss + individual1 2 ss := by
  induction ss with
  | nil => rfl
  | cons s ss ih =>
    simp only [List.map_cons, sum1, individual1]
    rw [ih]
    simp [Step.edge, actualEdge, Step.row]
    <;> omega

theorem aggregate2 (ss : List Step) :
    sum2 (ss.map Step.edge) = individual2 0 ss + individual2 1 ss + individual2 2 ss := by
  induction ss with
  | nil => rfl
  | cons s ss ih =>
    simp only [List.map_cons, sum2, individual2]
    rw [ih]
    simp [Step.edge, actualEdge, Step.row]
    <;> omega

theorem head_blockers (s : Step) (h : s.edge.blocker = false) :
    (s.r1 == 236) = false ∧ (s.r2 == 236) = false ∧ (s.r3 == 236) = false := by
  change ((s.r1 == 236) || (s.r2 == 236) || (s.r3 == 236)) = false at h
  cases h1 : (s.r1 == 236) <;> cases h2 : (s.r2 == 236) <;> cases h3 : (s.r3 == 236) <;> simp_all

theorem no_blocks (ss : List Step) (h : anyBlocker (ss.map Step.edge) = false) :
    blocks 0 ss = false ∧ blocks 1 ss = false ∧ blocks 2 ss = false := by
  induction ss with
  | nil => simp [blocks]
  | cons s ss ih =>
    change (s.edge.blocker || anyBlocker (ss.map Step.edge)) = false at h
    have hp := or_false _ _ h
    have hhead := head_blockers s hp.1
    have htail := ih hp.2
    simp [blocks, Step.row, hhead.1, hhead.2.1, hhead.2.2, htail.1, htail.2.1, htail.2.2]

theorem admitted_scores {ss : List Step} {j : Nat} (ha : Admitted j ss)
    (hb : blocks j ss = false) : 0 < individual1 j ss ∧ 0 < individual2 j ss := by
  rcases ha with h | h
  · simp [hb] at h
  · exact h

/-- The actual ordered closed triples, not an assumed macro witness law. -/
theorem compatible_closed_equal {ss : List Step} {a : Port}
    (hm : OrderedTrail a ss a) (hb : BinaryPort a)
    (hr : ∀ s ∈ ss, s.rowsOK)
    (hc : ∀ s ∈ ss, compatible s.r1 s.r2 s.r3 = true)
    (ha0 : Admitted 0 ss) (ha1 : Admitted 1 ss) (ha2 : Admitted 2 ss) :
    anyDifferent (ss.map Step.edge) = false := by
  have ht := trail_of_ordered hm hr hc
  have hcount : portCount a = 0 ∨ portCount a = 1 ∨ portCount a = 2 ∨ portCount a = 3 := by
    unfold BinaryPort at hb
    unfold portCount
    omega
  apply closed_macro ht hcount
  intro hn
  have hz := no_blocks ss hn
  have h0 := admitted_scores ha0 hz.1
  have h1 := admitted_scores ha1 hz.2.1
  have h2 := admitted_scores ha2 hz.2.2
  rw [aggregate1, aggregate2]
  constructor <;> omega

theorem head_equal (s : Step) (h : s.edge.different = false) : s.r1 = s.r2 ∧ s.r2 = s.r3 := by
  change (!(s.r1 == s.r2 && s.r2 == s.r3)) = false at h
  simpa using h

theorem all_steps_equal (ss : List Step) (h : anyDifferent (ss.map Step.edge) = false) :
    ∀ s ∈ ss, s.r1 = s.r2 ∧ s.r2 = s.r3 := by
  induction ss with
  | nil => simp
  | cons s ss ih =>
    change (s.edge.different || anyDifferent (ss.map Step.edge)) = false at h
    have hp := or_false _ _ h
    intro t ht
    rcases List.mem_cons.mp ht with he | ht
    · subst t
      exact head_equal s hp.1
    · exact ih hp.2 t ht

theorem diagonal_count (s : Step) (k : Nat) (h : s.r1 = s.r2 ∧ s.r2 = s.r3) :
    CapSetPathSync.Diagonal (s.count k) := by
  have h12 := h.1
  have h23 := h.2
  unfold Step.count
  rw [h12, h23]
  have hb : bit s.r3 k < 2 := by
    unfold bit
    exact Nat.mod_lt _ (by decide)
  unfold CapSetPathSync.Diagonal
  omega

/-- The actual erased steps are supplied as labelled positions in ss. All
    remaining real sites are compatible; only those two hole sites can witness.
    This theorem produces the precise Valid interface of PathSync. -/
theorem valid_of_two_holes {ss : List Step} {a : Port} {inlet outlet : Step}
    (hm : OrderedTrail a ss a) (hb : BinaryPort a)
    (hr : ∀ s ∈ ss, s.rowsOK)
    (ha0 : Admitted 0 ss) (ha1 : Admitted 1 ss) (ha2 : Admitted 2 ss)
    (hi : inlet ∈ ss) (ho : outlet ∈ ss)
    (hret : ∀ s ∈ ss, ∀ k ∈ ([2,3,4,5,6,7] : List Nat), s.count k = 2 →
      (s = inlet ∧ k = 2) ∨ (s = outlet ∧ k = 5)) :
    CapSetPathSync.Valid (inlet.count 2) (outlet.count 5) (anyDifferent (ss.map Step.edge)) := by
  constructor
  · intro hd
    have h := all_steps_equal ss hd
    exact ⟨diagonal_count inlet 2 (h inlet hi), diagonal_count outlet 5 (h outlet ho)⟩
  · intro hd
    by_cases h0 : inlet.count 2 = 2
    · exact Or.inl h0
    by_cases h1 : outlet.count 5 = 2
    · exact Or.inr h1
    have hc : ∀ s ∈ ss, compatible s.r1 s.r2 s.r3 = true := by
      intro s hs
      unfold compatible
      apply List.all_eq_true.mpr
      intro k hk
      have hn : s.count k ≠ 2 := by
        intro he
        rcases hret s hs k hk he with hh | hh
        · rcases hh with ⟨hs0,hk0⟩
          rw [hs0,hk0] at he
          exact h0 he
        · rcases hh with ⟨hs0,hk0⟩
          rw [hs0,hk0] at he
          exact h1 he
      change (s.count k != 2) = true
      simp [hn]
    have hf := compatible_closed_equal hm hb hr hc ha0 ha1 ha2
    simp [hf] at hd

#print axioms trail_of_ordered
#print axioms aggregate1
#print axioms aggregate2
#print axioms compatible_closed_equal
#print axioms all_steps_equal
#print axioms valid_of_two_holes
end CapSetMacroSourceBinding
