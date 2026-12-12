import FrozenMixedRealization
import FrozenFixedSample

/-! Uncompiled adapter. The source assumptions below must be proved
for the same actual indexed Lu flag family; a structure is not a receipt. -/
namespace Tao4aSourceLaw
open Tao4aForest Tao4aActualForestRecovery Tao4aFixedSample
  Tao4aNodeMass Tao4aJointFlags Tao4aFrozenMass Tao4aFrozenWire

def MapRecovery {n : Nat} (f : Word n → Option (Fin 3)) : Prop :=
  ∀ u v w a b c, f u=some a → f v=some b → f w=some c →
    Zero u v w → coordSum u=coordSum v → coordSum v=coordSum w →
    (a+b+c=0) ∧ ((a=b ∧ b=c) → u=v ∧ v=w)

/-- Fixed common maps, with actual domain membership, imply the exact
Local predicate used by the corrected physical recovery proof. -/
theorem local_of_usesMap {N S A : Type} {G : GroupGraph N S}
    (R : Run G A)
    (f : (n : N) → Word (G.arity n) → Option (Fin 3))
    (hf : UsesMap R f) (hr : ∀ n, MapRecovery (f n)) :
    Local R := by
  intro n x y z hz hxy hyz
  exact hr n _ _ _ _ _ _ (hf x n) (hf y n) (hf z n) hz hxy hyz

/-- Exact source contract for the SAME finite indexed partial maps.
The numerical hypotheses are the integer cross-multiplied rates of
Lu Lemma 5.1 after partitioning sign masks; no source proof is supplied. -/
structure IndexedSource (n bn en den : Nat) where
  chi : FlagColor
  count : Nat
  positive : 0<count
  recovery : ∀ i, i<count → MapRecovery (fun w : Word n => chi n w i)
  zero : ∀ w : List (Fin 3), w.length=n → listZeros w=0 →
    bn*count*maskSum w.length (asWord w) (fun _ => 1) ≤
      den*maskSum w.length (asWord w) (flagCount chi count true)
  one : ∀ w : List (Fin 3), w.length=n → listZeros w=1 →
    en*count*maskSum w.length (asWord w) (fun _ => 1) ≤
      den*maskSum w.length (asWord w) (flagCount chi count false)

def mixedLaw (r : Ray) (src : IndexedSource (ar r) (B r) eta scale) :
    Tao4aFrozenRealization.Law r :=
  ⟨src.chi, src.count, src.positive, src.zero, src.one⟩

/-- No different distribution may be selected to get recovery: use
exactly the chi/count pair used in the mass calculation. -/
theorem mixed_map_recovery (r : Ray)
    (src : IndexedSource (ar r) (B r) eta scale)
    (i : Nat) (hi : i<(mixedLaw r src).q) :
    MapRecovery (fun w : Word (ar r) => (mixedLaw r src).chi (ar r) w i) :=
  src.recovery i hi

/-- Source rates at the two pure arities; literal table values. -/
abbrev Pure252 := IndexedSource 252 327984670844 eta scale
abbrev Pure641 := IndexedSource 641 327904358794 eta scale

#print axioms local_of_usesMap
#print axioms mixed_map_recovery
end Tao4aSourceLaw
