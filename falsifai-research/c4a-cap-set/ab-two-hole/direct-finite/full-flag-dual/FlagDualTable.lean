import FlagTable

namespace C4aCapSet.Flag.DualTable
open C4aCapSet.Flag.Table
set_option maxHeartbeats 1500000
set_option maxRecDepth 4096

-- Source-matched draft; no local Lean compiler available. Every finite
-- certificate here is an ordinary decidable proposition, not native_decide.
def allEdges : List (Nat × Nat) :=
  (List.range 200).flatMap fun p => (selected p).map fun d => (p, d)

def incoming (q : Nat) : List (Nat × Nat) :=
  allEdges.filter fun e => rise e.1 e.2 == q

def goodIncoming (q : Nat) : Bool :=
  let es := incoming q
  es.length <= 2 && es.all (fun e => es.all (fun f => block e.2 == block f.2))

theorem incoming_ok : (List.range 200).all goodIncoming = true := by decide +kernel

def dual2 (d : Nat) : Nat := if d == 0 then 4 else if d == 4 then 0 else d

-- Reversed block widths (1,1,2,2,1), mixed radix (1,2,4,20,100).
-- In a plane, orthogonal complement followed by row reversal fixes each line.
def dualProfile (p : Nat) : Nat :=
  (1 - idx p 4) + 2 * (1 - idx p 3) + 4 * dual2 (idx p 2) +
    20 * dual2 (idx p 1) + 100 * (1 - idx p 0)

def undualProfile (q : Nat) : Nat :=
  (1 - q / 100 % 2) + 2 * dual2 (q / 20 % 5) + 10 * dual2 (q / 4 % 5) +
    50 * (1 - q / 2 % 2) + 100 * (1 - q % 2)

def inverseOnSource (p : Nat) : Bool :=
  dualProfile p < 200 && undualProfile (dualProfile p) == p

def inverseOnDual (q : Nat) : Bool :=
  undualProfile q < 200 && dualProfile (undualProfile q) == q

theorem dual_inverse_ok : (List.range 200).all inverseOnSource = true := by decide +kernel
theorem undual_inverse_ok : (List.range 200).all inverseOnDual = true := by decide +kernel

def didx (q i : Nat) : Nat := match i with
  | 0 => q % 2
  | 1 => q / 2 % 2
  | 2 => q / 4 % 5
  | 3 => q / 20 % 5
  | _ => q / 100 % 2

def ddim (q i : Nat) : Nat := match didx q i with
  | 0 => 0
  | 4 => 2
  | _ => 1

def goodDualEdge (e : Nat × Nat) : Bool :=
  let x := dualProfile (rise e.1 e.2)
  let y := dualProfile e.1
  let j := 4 - block e.2
  ddim y j == ddim x j + 1 && (List.range 5).all (fun i => i == j || didx x i == didx y i)

theorem dual_edges_ok : allEdges.all goodDualEdge = true := by decide +kernel

#print axioms incoming_ok
#print axioms dual_inverse_ok
#print axioms undual_inverse_ok
#print axioms dual_edges_ok
end C4aCapSet.Flag.DualTable
