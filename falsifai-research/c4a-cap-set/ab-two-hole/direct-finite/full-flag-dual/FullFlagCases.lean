import Mathlib

namespace Falsifai.CapSet.FullFlagCases

-- Abstract, explicitly scoped proof shard. The full-space profile lemmas
-- establish the premises in PROOF.md; this file does not assert them for free.
theorem noThreeOfTwo {A : Type*} [AddCommGroup A] (u v w : A)
    (ht : ∀ x : A, x + x = 0) (hu : u ≠ 0) (hv : v ≠ 0) (hw : w ≠ 0)
    (hz : u + v + w = 0) (hdup : u = v ∨ v = w ∨ w = u) : False := by
  rcases hdup with huv | hvw | hwu
  · subst v
    apply hw
    simpa only [ht u, zero_add] using hz
  · subst w
    apply hu
    simpa only [add_assoc, ht v, add_zero] using hz
  · subst w
    apply hv
    calc
      v = (u + u) + v := by rw [ht u, zero_add]
      _ = (u + v) + u := by ac_rfl
      _ = 0 := hz

-- One repeated type, with the distinct type following it in cyclic order.
theorem noTwoEqual {T : Type*} (a b c : T) (lead : T → Nat)
    (Win : Nat → Prop) (Small : Prop) (G : T → T → Prop)
    (ab bc ca : Nat) (hab : a = b)
    (wbc : Win bc) (wca : Win ca)
    (dbc : bc = lead c) (dca : ca = lead a)
    (later : lead a < ab) (row : ab = bc)
    (gate : Win (lead a) → Win (lead b) → Win (lead c) → Small)
    (gbc : Small → Win (lead b) → Win (lead c) → G b c)
    (gca : Small → Win (lead c) → Win (lead a) → G c a)
    (mutual : ∀ x y, G x y → G y x → lead x = lead y) : False := by
  have wa : Win (lead a) := dca ▸ wca
  have wb : Win (lead b) := hab ▸ wa
  have wc : Win (lead c) := dbc ▸ wbc
  have sm := gate wa wb wc
  have gcb : G c b := hab ▸ (gca sm wc wa)
  have m := mutual b c (gbc sm wb wc) gcb
  have same : lead a = lead b := congrArg lead hab
  omega

-- Full-flag lifting leaves a single local graph test, conditional only on
-- the established rank gate. Outside-window leading types are permitted
-- in the all-equal case, so no separate prefix-rank case is needed.
theorem noConfinedTriangle {T A : Type*} [AddCommGroup A]
    (a b c : T) (lead : T → Nat) (Win : Nat → Prop) (Small : Prop)
    (G : T → T → Prop) (ab bc ca : Nat) (u v w : A)
    (ht : ∀ x : A, x + x = 0)
    (wab : Win ab) (wbc : Win bc) (wca : Win ca)
    (dab : a ≠ b → ab = lead b) (dbc : b ≠ c → bc = lead c)
    (dca : c ≠ a → ca = lead a)
    (lab : a = b → lead a < ab) (lbc : b = c → lead b < bc)
    (lca : c = a → lead c < ca)
    (rab : a = b → ab = bc) (rbc : b = c → bc = ca)
    (rca : c = a → ca = ab)
    (gate : Win (lead a) → Win (lead b) → Win (lead c) → Small)
    (gab : a ≠ b → Small → Win (lead a) → Win (lead b) → G a b)
    (gbc : b ≠ c → Small → Win (lead b) → Win (lead c) → G b c)
    (gca : c ≠ a → Small → Win (lead c) → Win (lead a) → G c a)
    (mutual : ∀ x y, G x y → G y x → lead x = lead y)
    (no3 : a ≠ b → b ≠ c → c ≠ a → G a b → G b c → G c a → False)
    (sameDirs : a = b → b = c → u ≠ 0 ∧ v ≠ 0 ∧ w ≠ 0 ∧
      u + v + w = 0 ∧ (u = v ∨ v = w ∨ w = u)) : False := by
  by_cases hab : a = b
  · by_cases hbc : b = c
    · obtain ⟨hu,hv,hw,hz,hd⟩ := sameDirs hab hbc
      exact noThreeOfTwo u v w ht hu hv hw hz hd
    · have hca : c ≠ a := fun h => hbc (hab.symm.trans h.symm)
      exact noTwoEqual a b c lead Win Small G ab bc ca hab wbc wca
        (dbc hbc) (dca hca) (lab hab) (rab hab) gate
        (gbc hbc) (gca hca) mutual
  · by_cases hbc : b = c
    · have hca : c ≠ a := fun h => hab (h.symm.trans hbc.symm)
      exact noTwoEqual b c a lead Win Small G bc ca ab hbc wca wab
        (dca hca) (dab hab) (lbc hbc) (rbc hbc)
        (fun wb wc wa => gate wa wb wc) (gca hca) (gab hab) mutual
    · by_cases hca : c = a
      · exact noTwoEqual c a b lead Win Small G ca ab bc hca wab wbc
          (dab hab) (dbc hbc) (lca hca) (rca hca)
          (fun wc wa wb => gate wa wb wc) (gab hab) (gbc hbc) mutual
      · have wa : Win (lead a) := (dca hca) ▸ wca
        have wb : Win (lead b) := (dab hab) ▸ wab
        have wc : Win (lead c) := (dbc hbc) ▸ wbc
        have sm := gate wa wb wc
        exact no3 hab hbc hca (gab hab sm wa wb) (gbc hbc sm wb wc) (gca hca sm wc wa)

#print axioms noThreeOfTwo
#print axioms noTwoEqual
#print axioms noConfinedTriangle
end Falsifai.CapSet.FullFlagCases
