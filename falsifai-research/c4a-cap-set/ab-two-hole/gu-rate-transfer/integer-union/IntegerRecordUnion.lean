/- Core/Std finite cardinality bridge, staged (not compiled).
   Compile after the exact pinned SlotRecordLaw.lean. -/
import SlotRecordLaw
namespace CapSetIntegerRecordUnion
open CapSetSlotRecordLaw

variable {R W : Type}

inductive NoRepeats {T : Type} : List T → Prop where
  | nil : NoRepeats []
  | cons {a : T} {tail : List T} : a ∉ tail → NoRepeats tail → NoRepeats (a :: tail)

def flatten (fill : R → List W) : List R → List W
  | [] => []
  | r :: rs => fill r ++ flatten fill rs

def weightSum (w : R → Nat) : List R → Nat
  | [] => 0
  | r :: rs => w r + weightSum w rs

theorem mem_flatten (fill : R → List W) (rs : List R) (x : W) :
    x ∈ flatten fill rs ↔ ∃ r, r ∈ rs ∧ x ∈ fill r := by
  induction rs with
  | nil => simp [flatten]
  | cons r rs ih =>
    change x ∈ fill r ++ flatten fill rs ↔ ∃ s, s ∈ r :: rs ∧ x ∈ fill s
    constructor
    · intro h
      rcases List.mem_append.mp h with h | h
      · exact ⟨r, by simp, h⟩
      · rcases ih.mp h with ⟨s, hs, hx⟩
        exact ⟨s, by simp [hs], hx⟩
    · rintro ⟨s, hs, hx⟩
      rcases List.mem_cons.mp hs with hs | hs
      · subst s
        exact List.mem_append.mpr (Or.inl hx)
      · exact List.mem_append.mpr (Or.inr (ih.mpr ⟨s, hs, hx⟩))

theorem noRepeats_append {xs ys : List W}
    (hx : NoRepeats xs) (hy : NoRepeats ys)
    (hd : ∀ x, x ∈ xs → x ∉ ys) : NoRepeats (xs ++ ys) := by
  induction xs with
  | nil => simpa using hy
  | cons a tail ih =>
    cases hx with
    | cons ha ht =>
      change NoRepeats (a :: (tail ++ ys))
      apply NoRepeats.cons
      · intro hm
        rcases List.mem_append.mp hm with h | h
        · exact ha h
        · exact hd a (by simp) h
      · exact ih ht (fun x h => hd x (by simp [h]))

theorem noRepeats_flatten (fill : R → List W) (rs : List R)
    (hr : NoRepeats rs) (hf : ∀ r, NoRepeats (fill r))
    (hs : ∀ r s x, x ∈ fill r → x ∈ fill s → r = s) :
    NoRepeats (flatten fill rs) := by
  induction rs with
  | nil => exact NoRepeats.nil
  | cons r rs ih =>
    cases hr with
    | cons hn ht =>
      change NoRepeats (fill r ++ flatten fill rs)
      apply noRepeats_append (hf r) (ih ht)
      intro x hx hy
      rcases (mem_flatten fill rs x).mp hy with ⟨s, hs_mem, hs_fill⟩
      have heq := hs r s x hx hs_fill
      subst s
      exact hn hs_mem

theorem scaled_sum (fill : R → List W) (w : R → Nat) (D : Nat)
    (rs : List R) (h : ∀ r, r ∈ rs → w r ≤ D * (fill r).length) :
    weightSum w rs ≤ D * (flatten fill rs).length := by
  induction rs with
  | nil => simp [weightSum, flatten]
  | cons r rs ih =>
    have hhead := h r (by simp)
    have htail := ih (fun s hs => h s (by simp [hs]))
    calc
      weightSum w (r :: rs) = w r + weightSum w rs := rfl
      _ ≤ D * (fill r).length + D * (flatten fill rs).length :=
        Nat.add_le_add hhead htail
      _ = D * (flatten fill (r :: rs)).length := by simp [flatten, Nat.mul_add]

def commonWeight (L U V N A B : Nat) : Nat :=
  U^A * V^B * L^(N-A-B)

theorem commonWeight_identity (L U V N A B : Nat) (hab : A+B ≤ N) :
    commonWeight L U V N A B * L^(A+B) = U^A * V^B * L^N := by
  have h : N-A-B+(A+B) = N := by omega
  calc
    commonWeight L U V N A B * L^(A+B) =
        U^A * V^B * (L^(N-A-B) * L^(A+B)) := by simp [commonWeight, Nat.mul_assoc]
    _ = U^A * V^B * L^N := by rw [← Nat.pow_add, h]

theorem strict_cross (Z D card tn td dim : Nat)
    (h : Z ≤ D * card) (gap : D * tn^dim < Z * td^dim) :
    tn^dim < card * td^dim := by
  by_cases hh : tn^dim < card * td^dim
  · exact hh
  · have hn : card * td^dim ≤ tn^dim := Nat.le_of_not_gt hh
    have h1 := Nat.mul_le_mul_right (td^dim) h
    have h2 := Nat.mul_le_mul_left D hn
    have h3 : Z * td^dim ≤ D * tn^dim := calc
      Z * td^dim ≤ (D * card) * td^dim := h1
      _ = D * (card * td^dim) := Nat.mul_assoc _ _ _
      _ ≤ D * tn^dim := h2
    omega

variable {I : Type}

/-- One list of concrete filling caps gives a duplicate-free cap and a strict
    integer cardinality witness. The source-specific count/filling premises
    are intentionally explicit; this is not the final instantiated theorem. -/
theorem union_certificate {data : I → SlotData} {layout : R → I → Bool}
    {tag : R → I → Nat} (laws : ∀ i, Certified (data i))
    (sync : Synchronizing layout) (ext : RecordExt layout tag)
    (fill : R → List (I → Nat)) (records : List R)
    (hr : NoRepeats records) (hf : ∀ r, NoRepeats (fill r))
    (bind : ∀ r x, x ∈ fill r → Binds data layout tag r x)
    (caps : ∀ r, Cap data (fun x => x ∈ fill r))
    (w : R → Nat) (D tn td dim : Nat)
    (hweight : ∀ r, r ∈ records → w r ≤ D * (fill r).length)
    (gap : D * tn^dim < weightSum w records * td^dim) :
    NoRepeats (flatten fill records) ∧
    Cap data (fun x => x ∈ flatten fill records) ∧
    tn^dim < (flatten fill records).length * td^dim := by
  have sep (r s : R) (x : I → Nat) (hx : x ∈ fill r) (hy : x ∈ fill s) : r = s :=
    record_unique (C := fun r x => x ∈ fill r) laws sync ext bind hx hy
  have hc : Cap data (fun x => ∃ r, x ∈ fill r) := union_cap laws sync ext bind caps
  refine ⟨noRepeats_flatten fill records hr hf sep, ?_,
    strict_cross _ _ _ _ _ _ (scaled_sum fill w D records hweight) gap⟩
  intro x y z hx hy hz hzero
  rcases (mem_flatten fill records x).mp hx with ⟨r, _, hx⟩
  rcases (mem_flatten fill records y).mp hy with ⟨s, _, hy⟩
  rcases (mem_flatten fill records z).mp hz with ⟨t, _, hz⟩
  exact hc x y z ⟨r, hx⟩ ⟨s, hy⟩ ⟨t, hz⟩ hzero

#print axioms mem_flatten
#print axioms noRepeats_append
#print axioms noRepeats_flatten
#print axioms scaled_sum
#print axioms commonWeight_identity
#print axioms strict_cross
#print axioms union_certificate
end CapSetIntegerRecordUnion
