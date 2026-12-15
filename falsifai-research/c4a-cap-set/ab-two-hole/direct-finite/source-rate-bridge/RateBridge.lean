import Std

/- Scoped arithmetic bridge only. The source-bound geometric bijection is
   in SOURCE_RATE_BRIDGE.md; this module does not claim the full cap theorem.
   Draft: not yet compiled or independently admitted. -/
namespace Cap4aRateBridge

def quotientChoices : List Nat → Nat
  | [] => 0
  | d :: ds => (2^d - 1) * 2^ds.sum + quotientChoices ds

theorem powTwoPos (d : Nat) : 1 ≤ 2^d := by
  induction d with
  | zero => decide
  | succ d ih =>
    rw [Nat.pow_succ]
    omega

-- Exact disjoint partition of nonzero complement tuples by first nonzero block.
theorem quotientChoicesPlusOne (ds : List Nat) :
    quotientChoices ds + 1 = 2^ds.sum := by
  induction ds with
  | nil => rfl
  | cons d ds ih =>
    calc
      quotientChoices (d :: ds) + 1 =
          (2^d - 1) * 2^ds.sum + (quotientChoices ds + 1) := by
            simp [quotientChoices, Nat.add_assoc]
      _ = (2^d - 1) * 2^ds.sum + 2^ds.sum := by rw [ih]
      _ = ((2^d - 1) + 1) * 2^ds.sum := by
            rw [Nat.add_mul, Nat.one_mul]
      _ = 2^d * 2^ds.sum := by rw [Nat.sub_add_cancel (powTwoPos d)]
      _ = 2^(d :: ds).sum := by simp [List.sum_cons, Nat.pow_add]

def hist : List (Nat × Nat × Nat) :=
  [(0,6,1),(1,6,1),(1,7,3),(1,8,3),(1,9,2),(1,11,2),
   (2,6,3),(2,7,5),(2,8,7),(2,9,6),(2,10,3),(2,11,7),(2,12,4),(2,13,2),(2,15,2),
   (3,4,1),(3,5,4),(3,6,1),(3,7,8),(3,8,5),(3,9,7),(3,10,9),(3,11,8),(3,12,3),
   (3,13,9),(3,14,4),(3,15,2),(3,17,2)]

def surj (r : Nat) : Nat := [1,7,42,168].getD r 0

def histCount : Nat := (hist.map fun (_,_,n) => n).sum

def histMass : Nat := (hist.map fun (r,e,n) => n * 2^e * surj r).sum

theorem selectedEdges : histCount = 114 := by decide +kernel
theorem selectedMass : histMass = 90979456 := by decide +kernel
theorem rawMatrixPartition : 252111637 + 16323819 = 2^28 := by decide +kernel

def shifts : List Nat := [0,4,6,8,8,8,8,8,8,8,8,10,12,16]

theorem shiftFactor : (shifts.map fun e => 2^(16-e)).sum = 72785 := by decide +kernel
theorem etaExact : 15 * histMass * 33554432 = 16 * 2^28 * 10661655 := by decide +kernel
theorem finiteCutoffSlack : 224073 * 2^135 > 10^12 := by decide +kernel

#print axioms quotientChoicesPlusOne
#print axioms selectedEdges
#print axioms selectedMass
#print axioms rawMatrixPartition
#print axioms shiftFactor
#print axioms etaExact
#print axioms finiteCutoffSlack
end Cap4aRateBridge
