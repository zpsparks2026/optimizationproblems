/- Universal two-hole path abstraction. Does not certify the finite local gadget.
   Staged, NOT compiled. No native_decide, sorry or admit. -/
import Std
namespace CapSetPathSync

def Diagonal (k : Nat) : Prop := k = 0 ∨ k = 3

def Valid (i o : Nat) (different : Bool) : Prop :=
  (different = false → Diagonal i ∧ Diagonal o) ∧
  (different = true → i = 2 ∨ o = 2)

def Safe (k : Nat) (seen : Bool) : Prop :=
  (Diagonal k ∧ seen = false) ∨ (k = 1 ∧ seen = true)

/-- The next inlet is the complement of the current raw outlet. -/
theorem step_safe {i o m : Nat} {seen different : Bool}
    (h : Safe i seen) (hv : Valid i o different) (hm : o + m = 3) :
    Safe m (different || seen) := by
  rcases h with ⟨hc, hs⟩ | ⟨hi, hs⟩
  · subst seen
    cases different with
    | false =>
      have ho := (hv.1 rfl).2
      left
      constructor
      · unfold Diagonal at ho ⊢
        rcases ho with ho | ho
        · right; omega
        · left; omega
      · rfl
    | true =>
      have hw := hv.2 rfl
      unfold Diagonal at hc
      right
      constructor
      · omega
      · rfl
  · subst seen
    cases different with
    | false =>
      have hc := (hv.1 rfl).1
      unfold Diagonal at hc
      omega
    | true =>
      have hw := hv.2 rfl
      right
      constructor
      · omega
      · rfl

/-- Path flags are stored newest first. All endpoint counts refer to triples. -/
inductive Path : Nat → List Bool → Prop where
  | start0 : Path 0 []
  | start3 : Path 3 []
  | next {i o m : Nat} {ds : List Bool} {different : Bool} :
      Path i ds → Valid i o different → o + m = 3 → Path m (different :: ds)

def seenDifferent : List Bool → Bool
  | [] => false
  | d :: ds => d || seenDifferent ds

theorem path_safe {i : Nat} {ds : List Bool} (h : Path i ds) :
    Safe i (seenDifferent ds) := by
  induction h with
  | start0 => exact Or.inl ⟨Or.inl rfl, rfl⟩
  | start3 => exact Or.inl ⟨Or.inr rfl, rfl⟩
  | next _ hv hm ih => exact step_safe ih hv hm

theorem all_false_of_seen_false (ds : List Bool) (h : seenDifferent ds = false) :
    ∀ d ∈ ds, d = false := by
  induction ds with
  | nil => simp
  | cons a ds ih =>
    cases a with
    | false =>
      have ht : seenDifferent ds = false := by simpa [seenDifferent] using h
      intro d hd
      simp only [List.mem_cons] at hd
      rcases hd with hd | hd
      · exact hd
      · exact ih ht d hd
    | true => simp [seenDifferent] at h

theorem path_sync {i : Nat} {ds : List Bool} (h : Path i ds)
    (hend : Diagonal i) : ∀ d ∈ ds, d = false := by
  have hs : seenDifferent ds = false := by
    rcases path_safe h with hgood | hbad
    · exact hgood.2
    · unfold Diagonal at hend
      have hi := hbad.1
      omega
  exact all_false_of_seen_false ds hs

#print axioms step_safe
#print axioms path_safe
#print axioms all_false_of_seen_false
#print axioms path_sync
end CapSetPathSync
