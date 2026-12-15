/-!
Core-Lean interface for the finite node-law lift. This file is staged, not compiled.
No assertion of physical/capacity closure: the actual source node law and
zero-sum preservation of the selected block-sum map are explicit hypotheses.
  Zach Sparks / falsIF.ai, GPT-6.2 assistance.
-/
namespace Tao4aBlockRecovery

abbrev Word (b : Nat) := Fin b → Fin 3
abbrev Blocks (b l : Nat) := Fin l → Word b

def ZeroTriple {b : Nat} (x y z : Word b) : Prop :=
  ∀ i, x i + y i + z i = 0

def Cap {b : Nat} (P : Word b → Prop) : Prop :=
  ∀ x y z, P x → P y → P z → ZeroTriple x y z → x = y ∧ y = z

def SigmaSound {b : Nat} (sigma : Word b → Fin 3) : Prop :=
  ∀ x y z, ZeroTriple x y z → sigma x + sigma y + sigma z = 0

def NodeSound {b : Nat} (sigma : Word b → Fin 3)
    (A : Word b → Option (Fin 3)) : Prop :=
  ∀ x y z a c d, A x = some a → A y = some c → A z = some d →
    ZeroTriple x y z → sigma x = sigma y → sigma y = sigma z →
    a + c + d = 0 ∧ (a = c → c = d → x = y ∧ y = z)

def Accepted {b l : Nat} (sigma : Fin l → Word b → Fin 3)
    (A : Fin l → Word b → Option (Fin 3)) (D K : Word l → Prop)
    (x : Blocks b l) : Prop :=
  D (fun i => sigma i (x i)) ∧
    ∃ col : Word l, K col ∧ ∀ i, A i (x i) = some (col i)

/-- The admitted block words form a cap, for every fixed choice of sound
    partial maps, with the same sum function used in both hypotheses. -/
theorem block_recovery {b l : Nat}
    (sigma : Fin l → Word b → Fin 3)
    (A : Fin l → Word b → Option (Fin 3)) (D K : Word l → Prop)
    (hSigma : ∀ i, SigmaSound (sigma i))
    (hNode : ∀ i, NodeSound (sigma i) (A i))
    (hD : Cap D) (hK : Cap K)
    (x y z : Blocks b l)
    (hx : Accepted sigma A D K x)
    (hy : Accepted sigma A D K y)
    (hz : Accepted sigma A D K z)
    (h0 : ∀ i, ZeroTriple (x i) (y i) (z i)) :
    x = y ∧ y = z := by
  obtain ⟨hxD, cx, hxK, hxA⟩ := hx
  obtain ⟨hyD, cy, hyK, hyA⟩ := hy
  obtain ⟨hzD, cz, hzK, hzA⟩ := hz
  have hS := hD _ _ _ hxD hyD hzD (fun i => hSigma i _ _ _ (h0 i))
  have nodeFacts : ∀ i, cx i + cy i + cz i = 0 ∧
      (cx i = cy i → cy i = cz i → x i = y i ∧ y i = z i) := by
    intro i
    exact hNode i _ _ _ _ _ _ (hxA i) (hyA i) (hzA i) (h0 i)
      (congrFun hS.1 i) (congrFun hS.2 i)
  have hC := hK _ _ _ hxK hyK hzK (fun i => (nodeFacts i).1)
  have heq : ∀ i, x i = y i ∧ y i = z i := by
    intro i
    exact (nodeFacts i).2 (congrFun hC.1 i) (congrFun hC.2 i)
  exact ⟨funext (fun i => (heq i).1), funext (fun i => (heq i).2)⟩

end Tao4aBlockRecovery

#print axioms Tao4aBlockRecovery.block_recovery
