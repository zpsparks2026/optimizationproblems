/- Universal record gluing and finite slot certificate interface.
   Core/Std draft; not compiled. No new source data. -/
import Std
namespace CapSetSlotRecordLaw

structure SlotData where
  points : List Nat
  contains : Nat → Bool
  marked : Nat → Bool
  tag : Nat → Nat
  third : Nat → Nat → Nat

def bitCount (a b c : Bool) : Nat :=
  (if a then 1 else 0) + (if b then 1 else 0) + (if c then 1 else 0)

def Conclusion (d : SlotData) (a b c : Nat) : Prop :=
  bitCount (d.marked a) (d.marked b) (d.marked c) ≠ 2 ∧
  ((d.marked a = d.marked b ∧ d.marked b = d.marked c) →
    d.tag a = d.tag b ∧ d.tag b = d.tag c)

instance (d : SlotData) (a b c : Nat) : Decidable (Conclusion d a b c) := by
  unfold Conclusion
  infer_instance

def checkPair (d : SlotData) (a b : Nat) : Bool :=
  let c := d.third a b
  if d.contains c then decide (Conclusion d a b c) else true

def checkSlice (d : SlotData) (a : Nat) : Bool :=
  d.points.all fun b => checkPair d a b

def checkContains (d : SlotData) : Bool := d.points.all d.contains

def checkDiagonal (d : SlotData) : Bool :=
  d.points.all fun a => decide (d.third a a = a)

structure Certified (d : SlotData) : Prop where
  pairs : ∀ a b c, a ∈ d.points → b ∈ d.points → c ∈ d.points →
    d.third a b = c → Conclusion d a b c
  diagonal : ∀ a ∈ d.points, d.third a a = a

theorem certified_of_checks {d : SlotData}
    (hc : checkContains d = true) (hd : checkDiagonal d = true)
    (hs : ∀ a ∈ d.points, checkSlice d a = true) : Certified d := by
  constructor
  · intro a b c ha hb hc_mem hthird
    have hcontains : d.contains c = true :=
      (List.all_eq_true.mp hc) c hc_mem
    have hpair : checkPair d a b = true :=
      (List.all_eq_true.mp (hs a ha)) b hb
    have hdec : decide (Conclusion d a b c) = true := by
      simpa [checkPair, hthird, hcontains] using hpair
    exact of_decide_eq_true hdec
  · intro a ha
    exact of_decide_eq_true ((List.all_eq_true.mp hd) a ha)

variable {I R : Type}

def ZeroSum (D : I → SlotData) (x y z : I → Nat) : Prop :=
  ∀ i, (D i).third (x i) (y i) = z i

def Cap (D : I → SlotData) (C : (I → Nat) → Prop) : Prop :=
  ∀ x y z, C x → C y → C z → ZeroSum D x y z → x = y ∧ y = z

def Binds (D : I → SlotData) (layout : R → I → Bool) (tag : R → I → Nat)
    (r : R) (x : I → Nat) : Prop :=
  ∀ i, x i ∈ (D i).points ∧
    (D i).marked (x i) = layout r i ∧ (D i).tag (x i) = tag r i

def Synchronizing (layout : R → I → Bool) : Prop :=
  ∀ r s t, (∀ i, bitCount (layout r i) (layout s i) (layout t i) ≠ 2) →
    layout r = layout s ∧ layout s = layout t

def RecordExt (layout : R → I → Bool) (tag : R → I → Nat) : Prop :=
  ∀ r s, layout r = layout s → tag r = tag s → r = s

/-- The record identifiers, not just the physical words, are recovered. -/
theorem recover_records {D : I → SlotData} {layout : R → I → Bool}
    {tag : R → I → Nat} (laws : ∀ i, Certified (D i))
    (sync : Synchronizing layout) (ext : RecordExt layout tag)
    {r s t : R} {x y z : I → Nat}
    (hx : Binds D layout tag r x) (hy : Binds D layout tag s y)
    (hz : Binds D layout tag t z) (hzero : ZeroSum D x y z) :
    r = s ∧ s = t := by
  have localLaw (i : I) := (laws i).pairs (x i) (y i) (z i)
    (hx i).1 (hy i).1 (hz i).1 (hzero i)
  have compatible : ∀ i, bitCount (layout r i) (layout s i) (layout t i) ≠ 2 := by
    intro i
    simpa only [(hx i).2.1, (hy i).2.1, (hz i).2.1] using (localLaw i).1
  have hl := sync r s t compatible
  have ht (i : I) : tag r i = tag s i ∧ tag s i = tag t i := by
    have h1 : (D i).marked (x i) = (D i).marked (y i) := by
      rw [(hx i).2.1, (hy i).2.1]
      exact congrFun hl.1 i
    have h2 : (D i).marked (y i) = (D i).marked (z i) := by
      rw [(hy i).2.1, (hz i).2.1]
      exact congrFun hl.2 i
    simpa only [(hx i).2.2, (hy i).2.2, (hz i).2.2] using (localLaw i).2 ⟨h1,h2⟩
  exact ⟨ext r s hl.1 (funext fun i => (ht i).1),
    ext s t hl.2 (funext fun i => (ht i).2)⟩

/-- Each record may choose its own filling cap, even with different layer counts. -/
theorem union_cap {D : I → SlotData} {layout : R → I → Bool}
    {tag : R → I → Nat} {C : R → (I → Nat) → Prop}
    (laws : ∀ i, Certified (D i)) (sync : Synchronizing layout)
    (ext : RecordExt layout tag)
    (bind : ∀ r x, C r x → Binds D layout tag r x)
    (caps : ∀ r, Cap D (C r)) : Cap D (fun x => ∃ r, C r x) := by
  intro x y z hx hy hz hzero
  rcases hx with ⟨r,hr⟩
  rcases hy with ⟨s,hs⟩
  rcases hz with ⟨t,ht⟩
  rcases recover_records laws sync ext (bind r x hr) (bind s y hs) (bind t z ht) hzero with ⟨hrs,hst⟩
  subst s
  subst t
  exact caps r x y z hr hs ht hzero

/-- Repeated triples are essential: the record caps are pairwise disjoint. -/
theorem record_unique {D : I → SlotData} {layout : R → I → Bool}
    {tag : R → I → Nat} {C : R → (I → Nat) → Prop}
    (laws : ∀ i, Certified (D i)) (sync : Synchronizing layout)
    (ext : RecordExt layout tag)
    (bind : ∀ r x, C r x → Binds D layout tag r x)
    {r s : R} {x : I → Nat} (hr : C r x) (hs : C s x) : r = s := by
  have hzero : ZeroSum D x x x := fun i =>
    (laws i).diagonal (x i) ((bind r x hr) i).1
  exact (recover_records laws sync ext (bind r x hr) (bind s x hs) (bind s x hs) hzero).1

#print axioms certified_of_checks
#print axioms recover_records
#print axioms union_cap
#print axioms record_unique
end CapSetSlotRecordLaw
