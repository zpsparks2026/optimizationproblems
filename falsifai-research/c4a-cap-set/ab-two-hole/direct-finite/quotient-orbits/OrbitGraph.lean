/- Source-bound finite check only. Lean 4.36.0 staging; not compiled.
   Obtain FlagTable.lean and its imports from the original pinned source.
   Does not claim the abstract graph-isomorphism theorem is formalized. -/
import FlagTable

namespace FalsIF.CapSet.OrbitGraph
open C4aCapSet.Flag.Table

set_option maxRecDepth 100000
set_option maxHeartbeats 10000000

def start (i : Nat) : Nat := #[0,1,3,5,6].getD i 0
def radix (i : Nat) : Nat := #[1,2,10,50,100].getD i 0
def windowPart (x i : Nat) : Nat := (x / 2^(start i)) % 2^(width i)
def digitSet (i d : Nat) : List Nat :=
  if width i == 1 then (if d == 0 then [0] else [0,1])
  else match d with
  | 0 => [0]
  | 1 => [0,1]
  | 2 => [0,2]
  | 3 => [0,3]
  | _ => [0,1,2,3]
def splitSpace (p : Nat) : List Nat :=
  (List.range 128).filter fun x => (List.range 5).all fun i =>
    (digitSet i (idx p i)).contains (windowPart x i)
def localImage (H : List Nat) (i : Nat) : List Nat :=
  (List.range (2^(width i))).filter fun u => H.any fun x =>
    x % 2^(start i) == 0 && windowPart x i == u
def localDigit (H : List Nat) (i : Nat) : Nat :=
  let L := localImage H i
  if L == [0] then 0 else if L == [0,1] then 1
  else if L == [0,2] then 2 else if L == [0,3] then 3
  else if L == [0,1,2,3] then 4 else 200
def profile (H : List Nat) : Nat :=
  ((List.range 5).map fun i => radix i * localDigit H i).sum
def extend (H : List Nat) (x : Nat) : List Nat := H ++ H.map (Nat.xor x)
def reps (H : List Nat) : Array Nat :=
  ((List.range 128).filter fun x => x != 0 && H.all fun h => x <= Nat.xor x h).toArray
def selectedEdge (p q : Nat) : Bool :=
  directions.any fun d => valid p d && hit p d && rise p d == q
def lowerProfiles (H : List Nat) (R : Array Nat) : Array Nat :=
  R.map fun x => profile (extend H x)
def adjacency (H : List Nat) (R : Array Nat) : Array (Array Bool) :=
  let low := lowerProfiles H R
  (List.range R.size).toArray.map fun i =>
    (List.range R.size).toArray.map fun j =>
      i != j && selectedEdge (low.getD i 200)
        (profile (extend (extend H (R.getD i 0)) (R.getD j 0)))
def bitRow (A : Array (Array Bool)) (i : Nat) (transpose : Bool) : Nat :=
  ((List.range A.size).map fun j =>
    let a := if transpose then j else i
    let b := if transpose then i else j
    if (A.getD a #[]).getD b false then 2^j else 0).sum
def graphOK (p : Nat) : Bool :=
  let H := splitSpace p
  let R := reps H
  let A := adjacency H R
  let rows := (List.range A.size).toArray.map fun i => bitRow A i false
  let cols := (List.range A.size).toArray.map fun i => bitRow A i true
  profile H == p && H.length == 2^(rank p) && R.size + 1 == 128 / H.length &&
  (List.range A.size).all fun i => (List.range A.size).all fun j =>
    !((A.getD i #[]).getD j false) || Nat.land (rows.getD j 0) (cols.getD i 0) == 0

theorem graph_000 : graphOK 0 = true := by decide +kernel
theorem graph_001 : graphOK 1 = true := by decide +kernel
theorem graph_002 : graphOK 2 = true := by decide +kernel
theorem graph_003 : graphOK 3 = true := by decide +kernel
theorem graph_004 : graphOK 4 = true := by decide +kernel
theorem graph_005 : graphOK 5 = true := by decide +kernel
theorem graph_006 : graphOK 6 = true := by decide +kernel
theorem graph_007 : graphOK 7 = true := by decide +kernel
theorem graph_008 : graphOK 8 = true := by decide +kernel
theorem graph_010 : graphOK 10 = true := by decide +kernel
theorem graph_011 : graphOK 11 = true := by decide +kernel
theorem graph_012 : graphOK 12 = true := by decide +kernel
theorem graph_014 : graphOK 14 = true := by decide +kernel
theorem graph_016 : graphOK 16 = true := by decide +kernel
theorem graph_020 : graphOK 20 = true := by decide +kernel
theorem graph_021 : graphOK 21 = true := by decide +kernel
theorem graph_022 : graphOK 22 = true := by decide +kernel
theorem graph_024 : graphOK 24 = true := by decide +kernel
theorem graph_026 : graphOK 26 = true := by decide +kernel
theorem graph_030 : graphOK 30 = true := by decide +kernel
theorem graph_031 : graphOK 31 = true := by decide +kernel
theorem graph_032 : graphOK 32 = true := by decide +kernel
theorem graph_034 : graphOK 34 = true := by decide +kernel
theorem graph_036 : graphOK 36 = true := by decide +kernel
theorem graph_040 : graphOK 40 = true := by decide +kernel
theorem graph_050 : graphOK 50 = true := by decide +kernel
theorem graph_051 : graphOK 51 = true := by decide +kernel
theorem graph_052 : graphOK 52 = true := by decide +kernel
theorem graph_054 : graphOK 54 = true := by decide +kernel
theorem graph_056 : graphOK 56 = true := by decide +kernel
theorem graph_060 : graphOK 60 = true := by decide +kernel
theorem graph_070 : graphOK 70 = true := by decide +kernel
theorem graph_080 : graphOK 80 = true := by decide +kernel
theorem graph_100 : graphOK 100 = true := by decide +kernel
theorem graph_101 : graphOK 101 = true := by decide +kernel
theorem graph_102 : graphOK 102 = true := by decide +kernel
theorem graph_104 : graphOK 104 = true := by decide +kernel
theorem graph_106 : graphOK 106 = true := by decide +kernel
theorem graph_110 : graphOK 110 = true := by decide +kernel
theorem graph_120 : graphOK 120 = true := by decide +kernel
theorem graph_130 : graphOK 130 = true := by decide +kernel
theorem graph_150 : graphOK 150 = true := by decide +kernel

#print axioms graph_000
#print axioms graph_001
#print axioms graph_002
#print axioms graph_003
#print axioms graph_004
#print axioms graph_005
#print axioms graph_006
#print axioms graph_007
#print axioms graph_008
#print axioms graph_010
#print axioms graph_011
#print axioms graph_012
#print axioms graph_014
#print axioms graph_016
#print axioms graph_020
#print axioms graph_021
#print axioms graph_022
#print axioms graph_024
#print axioms graph_026
#print axioms graph_030
#print axioms graph_031
#print axioms graph_032
#print axioms graph_034
#print axioms graph_036
#print axioms graph_040
#print axioms graph_050
#print axioms graph_051
#print axioms graph_052
#print axioms graph_054
#print axioms graph_056
#print axioms graph_060
#print axioms graph_070
#print axioms graph_080
#print axioms graph_100
#print axioms graph_101
#print axioms graph_102
#print axioms graph_104
#print axioms graph_106
#print axioms graph_110
#print axioms graph_120
#print axioms graph_130
#print axioms graph_150
end FalsIF.CapSet.OrbitGraph
