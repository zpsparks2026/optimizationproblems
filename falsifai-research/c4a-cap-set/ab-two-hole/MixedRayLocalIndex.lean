import Mathlib

/- Actual local mixed-ray leaf ownership.  This is a draft for the pinned
   Lean 4.36 / Mathlib profile, not a compiled certificate. -/
namespace Cap4a.MixedRay

abbrev MarkedSlots := Fin 3 × Fin 3
abbrev OrdinarySlots := (Fin 3 × Fin 180) ⊕ Fin 178

def markedIndex (p : MarkedSlots) : Fin 9 :=
  ⟨3*p.1.val + p.2.val, by
    have h := p.1.isLt
    have j := p.2.isLt
    omega⟩

def ordinaryIndex : OrdinarySlots → Fin 718
  | .inl (h,j) => ⟨180*h.val+j.val, by
      have hh := h.isLt
      have hj := j.isLt
      omega⟩
  | .inr j => ⟨540+j.val, by
      have hj := j.isLt
      omega⟩

theorem markedIndex_injective : Function.Injective markedIndex := by
  intro a b hab
  have he := congrArg Fin.val hab
  change 3*a.1.val+a.2.val=3*b.1.val+b.2.val at he
  have ha1 := a.1.isLt
  have ha2 := a.2.isLt
  have hb1 := b.1.isLt
  have hb2 := b.2.isLt
  apply Prod.ext
  · apply Fin.ext
    omega
  · apply Fin.ext
    omega

theorem ordinaryIndex_injective : Function.Injective ordinaryIndex := by
  intro a b hab
  have he := congrArg Fin.val hab
  rcases a with ⟨a1,a2⟩ | a
  · rcases b with ⟨b1,b2⟩ | b
    · change 180*a1.val+a2.val=180*b1.val+b2.val at he
      have ha1 := a1.isLt
      have ha2 := a2.isLt
      have hb1 := b1.isLt
      have hb2 := b2.isLt
      have hh : a1=b1 := Fin.ext (by omega)
      have hj : a2=b2 := Fin.ext (by omega)
      rw [hh,hj]
    · change 180*a1.val+a2.val=540+b.val at he
      have ha1 := a1.isLt
      have ha2 := a2.isLt
      omega
  · rcases b with ⟨b1,b2⟩ | b
    · change 540+a.val=180*b1.val+b2.val at he
      have hb1 := b1.isLt
      have hb2 := b2.isLt
      omega
    · change 540+a.val=540+b.val at he
      have hh : a=b := Fin.ext (by omega)
      rw [hh]

theorem markedIndex_surjective : Function.Surjective markedIndex := by
  intro i
  have hi := i.isLt
  refine ⟨(⟨i.val / 3, by omega⟩,⟨i.val % 3, by omega⟩), ?_⟩
  apply Fin.ext
  change 3*(i.val/3)+i.val%3=i.val
  omega

theorem ordinaryIndex_surjective : Function.Surjective ordinaryIndex := by
  intro i
  have hi := i.isLt
  by_cases h : i.val < 540
  · refine ⟨.inl (⟨i.val/180, by omega⟩,⟨i.val%180, by omega⟩), ?_⟩
    apply Fin.ext
    change 180*(i.val/180)+i.val%180=i.val
    omega
  · refine ⟨.inr ⟨i.val-540, by omega⟩, ?_⟩
    apply Fin.ext
    change 540+(i.val-540)=i.val
    omega

noncomputable def markedEquiv : MarkedSlots ≃ Fin 9 :=
  Equiv.ofBijective markedIndex ⟨markedIndex_injective, markedIndex_surjective⟩

noncomputable def ordinaryEquiv : OrdinarySlots ≃ Fin 718 :=
  Equiv.ofBijective ordinaryIndex ⟨ordinaryIndex_injective, ordinaryIndex_surjective⟩

abbrev Type1Inputs := Fin 137 ⊕ (Fin 6 ⊕ Unit)
abbrev Type2ChildInputs := Fin 3 ⊕ Fin 180
abbrev Type2RootInputs := Fin 3 ⊕ (Fin 178 ⊕ Unit)

theorem type1_arity : Fintype.card Type1Inputs = 144 := by
  simp [Type1Inputs]
theorem child_arity : Fintype.card Type2ChildInputs = 183 := by
  simp [Type2ChildInputs]
theorem root_arity : Fintype.card Type2RootInputs = 182 := by
  simp [Type2RootInputs]

#print axioms markedIndex_injective
#print axioms ordinaryIndex_injective
#print axioms markedIndex_surjective
#print axioms ordinaryIndex_surjective
#print axioms type1_arity
#print axioms child_arity
#print axioms root_arity
end Cap4a.MixedRay
