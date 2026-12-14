module
public import FlagQuotientAudit
@[expose] public section
/- Core-only finite certificate draft. No third-party table is embedded.
   Run after the pinned generator. Not yet compiled or admitted. -/
namespace C4aCapSet.Flag.WindowMass
open C4aCapSet.Flag.QuotientAudit
set_option maxHeartbeats 8000000
set_option maxRecDepth 4096

def freeBits (p i : Nat) : Nat := width i - dimDigit (digit p i)
def afterBits (p i : Nat) : Nat :=
  (blocks.map fun j => if i < j then freeBits p j else 0).sum
def shearBits (p : Nat) : Nat :=
  (blocks.map fun i => dimDigit (digit p i) * afterBits p i).sum
def rankCount (r : Nat) : Nat :=
  ((profiles.filter fun p => rank p == r).map fun p => 2 ^ shearBits p).sum
def surjections (r : Nat) : Nat :=
  (List.range r).foldl (fun acc j => acc * (8 - 2^j)) 1
def edgeMass (p k : Nat) : Nat :=
  2^(shearBits p + afterBits p (block k) + rank p) * surjections (rank p)
def windowMass : Nat :=
  (profiles.map fun p => ((selectedSlots p).map (edgeMass p)).sum).sum

def points (m : Nat) : List Nat := (List.range 8).filter fun x => m.testBit x
def oddBit (xs : List Nat) (k : Nat) : Bool :=
  xs.foldl (fun a x => a != x.testBit k) false
def planeOK (m : Nat) : Bool :=
  let xs := points m
  xs.length == 4 && (List.range 3).all (fun k => !(oddBit xs k))
def planes : List Nat := (List.range 256).filter planeOK
def planeNumerator : Nat := (planes.map fun m => 2^(16-((points m).sum-6))).sum

def chooseSmall (n k : Nat) : Nat :=
  ((List.range k).foldl (fun p j => p * (n-j)) 1) /
  ((List.range k).foldl (fun p j => p * (j+1)) 1)
def signTail : Nat := ((List.range 5).map (chooseSmall 131)).sum
def rankProduct : Nat := (List.range 32).foldl (fun p j => p * (2^(j+1)-1)) 1
def nozeroNum : Nat := rankProduct * (2^32-1) * planeNumerator * (2^131-2*signTail)

theorem selected_rank_le_three : profiles.all (fun p => (selectedSlots p).isEmpty || decide (rank p <= 3)) = true := by decide +kernel
theorem all_space_counts : (List.range 8).map rankCount = [1,127,2667,11811,11811,2667,127,1] := by decide +kernel
theorem actual_window_mass : windowMass = 90979456 := by decide +kernel
theorem eta_exact : windowMass * 15 * 33554432 = 10661655 * 16 * 2^28 := by decide +kernel
theorem affine_plane_count : planes.length = 14 := by decide +kernel
theorem affine_plane_mass : planeNumerator = 72785 := by decide +kernel
theorem sign_tail_count : signTail = 12091432 := by decide +kernel
theorem nozero_margin : nozeroNum * 10^12 > 320731224073 * 2^707 := by decide +kernel
theorem eta_cutoff_slack : 10661655 * 16 > 33554432 := by decide +kernel
#print axioms selected_rank_le_three
#print axioms all_space_counts
#print axioms actual_window_mass
#print axioms eta_exact
#print axioms affine_plane_count
#print axioms affine_plane_mass
#print axioms sign_tail_count
#print axioms nozero_margin
#print axioms eta_cutoff_slack
end C4aCapSet.Flag.WindowMass
