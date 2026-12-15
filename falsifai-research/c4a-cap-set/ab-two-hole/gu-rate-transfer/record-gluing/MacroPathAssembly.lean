/- Actual labelled 28-step macro triples assembled into a complete chain.
   Staged, not compiled. This module binds the two erased sites by position. -/
import MacroSourceBinding
namespace CapSetMacroPathAssembly
open CapSetMacroClosed CapSetMacroSourceBinding

structure NumberedMacro where
  steps : List Step
  start : Port
  inlet : Step
  outlet : Step
  length28 : steps.length = 28
  numbered : ∀ s ∈ steps, s.position < 28 ∧ s.layout = decide (14 ≤ s.position)
  uniquePosition : ∀ s ∈ steps, ∀ t ∈ steps, s.position = t.position → s = t
  inlet_mem : inlet ∈ steps
  outlet_mem : outlet ∈ steps
  inlet_pos : inlet.position = 14
  outlet_pos : outlet.position = 27
  trail : OrderedTrail start steps start
  start_binary : BinaryPort start
  rows_ok : ∀ s ∈ steps, s.rowsOK
  admitted0 : Admitted 0 steps
  admitted1 : Admitted 1 steps
  admitted2 : Admitted 2 steps
  retained : ∀ s ∈ steps, ∀ k ∈ ([2,3,4,5,6,7] : List Nat), s.count k = 2 →
    (s.position = 14 ∧ k = 2) ∨ (s.position = 27 ∧ k = 5)

def NumberedMacro.inputCount (m : NumberedMacro) : Nat := m.inlet.count 2
def NumberedMacro.outputCount (m : NumberedMacro) : Nat := m.outlet.count 5
def NumberedMacro.flag (m : NumberedMacro) : Bool := anyDifferent (m.steps.map Step.edge)

theorem numbered_valid (m : NumberedMacro) :
    CapSetPathSync.Valid m.inputCount m.outputCount m.flag := by
  apply valid_of_two_holes m.trail m.start_binary m.rows_ok
    m.admitted0 m.admitted1 m.admitted2 m.inlet_mem m.outlet_mem
  intro s hs k hk hcount
  rcases m.retained s hs k hk hcount with ⟨hpos,hk0⟩ | ⟨hpos,hk0⟩
  · exact Or.inl ⟨m.uniquePosition s hs m.inlet m.inlet_mem (hpos.trans m.inlet_pos.symm), hk0⟩
  · exact Or.inr ⟨m.uniquePosition s hs m.outlet m.outlet_mem (hpos.trans m.outlet_pos.symm), hk0⟩

/-- The terminal state is the complemented final raw outlet. -/
def Chain : Nat → List NumberedMacro → Prop
  | k, [] => CapSetPathSync.Diagonal k
  | k, m :: ms => k = m.inputCount ∧ ∃ j, m.outputCount + j = 3 ∧ Chain j ms

theorem chain_flags {k : Nat} {ds : List Bool} {ms : List NumberedMacro}
    (hp : CapSetPathSync.Path k ds) (hc : Chain k ms) :
    (∀ d ∈ ds, d = false) ∧ (∀ m ∈ ms, m.flag = false) := by
  induction ms generalizing k ds with
  | nil =>
    exact ⟨CapSetPathSync.path_sync hp hc, by simp⟩
  | cons m ms ih =>
    change k = m.inputCount ∧ ∃ j, m.outputCount+j=3 ∧ Chain j ms at hc
    rcases hc with ⟨he,j,hj,ht⟩
    subst k
    have hp' : CapSetPathSync.Path j (m.flag :: ds) :=
      CapSetPathSync.Path.next hp (numbered_valid m) hj
    have h := ih hp' ht
    constructor
    · intro d hd
      exact h.1 d (List.mem_cons_of_mem _ hd)
    · intro a ha
      rcases List.mem_cons.mp ha with he | he
      · subst a
        exact h.1 m.flag (by simp)
      · exact h.2 a he

/-- For any number of actual macros, all 28 numbered rows of each agree. -/
theorem assembled_rows_equal {k : Nat} {ms : List NumberedMacro}
    (hstart : CapSetPathSync.Diagonal k) (hc : Chain k ms) :
    ∀ m ∈ ms, ∀ s ∈ m.steps, s.r1 = s.r2 ∧ s.r2 = s.r3 := by
  have hp : CapSetPathSync.Path k [] := by
    rcases hstart with he | he
    · subst k; exact CapSetPathSync.Path.start0
    · subst k; exact CapSetPathSync.Path.start3
  have h := (chain_flags hp hc).2
  intro m hm s hs
  exact all_steps_equal m.steps (h m hm) s hs

#print axioms numbered_valid
#print axioms chain_flags
#print axioms assembled_rows_equal
end CapSetMacroPathAssembly
