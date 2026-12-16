import PlanI

/-! Staged core-Lean interface for the direct two-hole construction.
`PlanI.lean` must be the exact first-case solution from Claude C008 Plan I.
No claim of compilation or a discharged physical witness. All physical premises
are explicit. The three small certificates bind the actual frozen direct matrices.
-/
set_option maxHeartbeats 4000000
namespace Tao4aDirectBridge
open Tao4aC007 Tao4aC008 Tao4aC008Cap

macro "direct_ring" : tactic => `(tactic| first
  | grind
  | (simp only [Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm, Nat.add_assoc, Nat.add_comm, Nat.add_left_comm, Nat.mul_one, Nat.one_mul]; done)
  | (simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]; ac_rfl))

abbrev VectorCert (a b c d r u v : Nat) : Prop :=
  0 < u ∧ r*u ≤ a*u+b*v ∧ r*v ≤ c*u+d*v ∧
  r*u ≤ 2*u*a ∧ r*v ≤ 2*u*c

private theorem direct_column_aux (a b c d r u v : Nat)
    (hc : VectorCert a b c d r u v) : ∀ n : Nat,
    r^(n+1)*u ≤ 2*u*(col a b c d (n+1)).1 ∧
    r^(n+1)*v ≤ 2*u*(col a b c d (n+1)).2
  | 0 => by
    simpa only [Nat.zero_add, Nat.pow_succ, Nat.pow_zero, Nat.one_mul,
      col_succ1, col_succ2, col_zero1, col_zero2, Nat.mul_one, Nat.mul_zero,
      Nat.add_zero] using And.intro hc.2.2.2.1 hc.2.2.2.2
  | n+1 => by
    have ih := direct_column_aux a b c d r u v hc n
    rw [Nat.pow_succ r (n+1), col_succ1 a b c d (n+1), col_succ2 a b c d (n+1)]
    exact lower_step a b c d r u v (2*u) (r^(n+1)) _ _ hc.2.1 hc.2.2.1 ih.1 ih.2

/-- Integer lower bound with no division or real spectral radius. -/
theorem direct_column_lower (a b c d r u v n : Nat)
    (hc : VectorCert a b c d r u v) (hn : 0 < n) :
    r^n ≤ 2*(col a b c d n).1 := by
  cases n with
  | zero => omega
  | succ n =>
    have h := (direct_column_aux a b c d r u v hc n).1
    have el : r^(n+1)*u = u*r^(n+1) := Nat.mul_comm _ _
    have er : 2*u*(col a b c d (n+1)).1 = u*(2*(col a b c d (n+1)).1) := by direct_ring
    rw [el, er] at h
    exact le_of_mul_le_left' hc.1 h

/-- A single extra Bernoulli block makes the inequality strict even at h=1. -/
theorem direct_gap (h k E : Nat) (hh : 0 < h) (hk : 0 < k) :
    2^(E+1)*(k*h)^(h*(E+2)) < (k*(h+1))^(h*(E+2)) := by
  have B := bern2 h hh
  have M := Nat.mul_le_mul (Nat.le_refl (k^h)) B
  have e1 : k^h*(h^h*2) = 2*(k*h)^h := by
    rw [Nat.mul_pow]
    direct_ring
  have e2 : k^h*(h+1)^h = (k*(h+1))^h := by rw [Nat.mul_pow]
  rw [e1, e2] at M
  have P := Nat.pow_le_pow_left M (E+2)
  rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul] at P
  have hp : 1 ≤ 2^(E+1) := pow_pos' (by decide) _
  have hd : 2^(E+2) = 2^(E+1)*2 := by rw [Nat.pow_succ]
  have ht : 2^(E+1) < 2^(E+2) := by omega
  have hkh : 1 ≤ k*h := by
    have hh' : 1 ≤ h := by omega
    have hk' : 1 ≤ k := by omega
    have z := Nat.mul_le_mul hk' hh'
    omega
  have hgp : 0 < (k*h)^(h*(E+2)) := by
    have t := pow_pos' hkh (h*(E+2))
    omega
  exact Nat.lt_of_lt_of_le (mul_lt_mul_right' hgp ht) P

/-- Positive matrices preserve coordinatewise domination, including n=0. -/
theorem column_mono (a b c d A B C D : Nat)
    (ha : a≤A) (hb : b≤B) (hc : c≤C) (hd : d≤D) : ∀ n : Nat,
    (col a b c d n).1 ≤ (col A B C D n).1 ∧
    (col a b c d n).2 ≤ (col A B C D n).2
  | 0 => by simp [col]
  | n+1 => by
    have ih := column_mono a b c d A B C D ha hb hc hd n
    rw [col_succ1 a b c d n, col_succ2 a b c d n,
      col_succ1 A B C D n, col_succ2 A B C D n]
    exact ⟨Nat.add_le_add (Nat.mul_le_mul ha ih.1) (Nat.mul_le_mul hb ih.2),
      Nat.add_le_add (Nat.mul_le_mul hc ih.1) (Nat.mul_le_mul hd ih.2)⟩

-- Exact source-weight matrix A/T, with positive common denominator T.
abbrev FloorCert (a b c d A B C D T p q s G : Nat) : Prop :=
  p^s*T*a ≤ G*q^s*A ∧ p^s*T*b ≤ G*q^s*B ∧
  p^s*T*c ≤ G*q^s*C ∧ p^s*T*d ≤ G*q^s*D

abbrev CountAt (A B C D T s n E : Nat) : Prop :=
  ∃ N : Nat, Achv (s*n) N ∧ (col A B C D n).1 ≤ 2^E*T^n*N

abbrev PhysicalAt (a b c d p q s n E G : Nat) : Prop :=
  ∃ N : Nat, Achv (s*n) N ∧ p^(s*n)*(col a b c d n).1 ≤ 2^E*G^n*(q^(s*n)*N)

/-- The finite count and entrywise floor certificates imply the integer physical premise.
No trace enumeration, rational powers, or additional tail matrices are introduced. -/
theorem floor_transfer (a b c d A B C D T p q s n E G : Nat)
    (hT : 0<T) (hf : FloorCert a b c d A B C D T p q s G)
    (hcount : CountAt A B C D T s n E) : PhysicalAt a b c d p q s n E G := by
  obtain ⟨N, hcap, hcount⟩ := hcount
  have hm := (column_mono (p^s*T*a) (p^s*T*b) (p^s*T*c) (p^s*T*d)
    (G*q^s*A) (G*q^s*B) (G*q^s*C) (G*q^s*D) hf.1 hf.2.1 hf.2.2.1 hf.2.2.2 n).1
  rw [(col_scale (p^s*T) a b c d n).1, (col_scale (G*q^s) A B C D n).1] at hm
  have el : (p^s*T)^n*(col a b c d n).1 = T^n*(p^(s*n)*(col a b c d n).1) := by
    rw [Nat.mul_pow, pow_mul'' p s n]
    direct_ring
  have er : (G*q^s)^n*(col A B C D n).1 = (G^n*q^(s*n))*(col A B C D n).1 := by
    rw [Nat.mul_pow, pow_mul'' q s n]
  rw [el, er] at hm
  have hm2 := Nat.mul_le_mul (Nat.le_refl (G^n*q^(s*n))) hcount
  have hm3 := Nat.le_trans hm hm2
  have e : (G^n*q^(s*n))*(2^E*T^n*N) = T^n*(2^E*G^n*(q^(s*n)*N)) := by direct_ring
  rw [e] at hm3
  have hTp : 0<T^n := by
    have hh := pow_pos' (show 1≤T by omega) n
    omega
  exact ⟨N, hcap, le_of_mul_le_left' hTp hm3⟩

/-- Exact finite extraction from the one specified physical width. -/
theorem direct_extract_at (a b c d r u v p q s n E G : Nat)
    (hc : VectorCert a b c d r u v) (hn : 0<n) (hp : 0<p)
    (hgap : 2^(E+1)*G^n < r^n)
    (hphys : PhysicalAt a b c d p q s n E G) :
    ∃ N : Nat, Achv (s*n) N ∧ p^(s*n) < q^(s*n)*N := by
  obtain ⟨N, hcap, hphys⟩ := hphys
  have hc0 := direct_column_lower a b c d r u v n hc hn
  have e : 2^(E+1)*G^n = 2*(2^E*G^n) := by
    rw [Nat.pow_succ]
    direct_ring
  rw [e] at hgap
  have hsmall : 2^E*G^n < (col a b c d n).1 := by omega
  have hpw : 0<p^(s*n) := by
    have t := pow_pos' (show 1≤p by omega) (s*n)
    omega
  have hm := mul_lt_mul_right' hpw hsmall
  have er : (col a b c d n).1*p^(s*n) = p^(s*n)*(col a b c d n).1 := Nat.mul_comm _ _
  rw [er] at hm
  exact ⟨N, hcap, lt_of_mul_lt_mul_left'' (Nat.lt_of_lt_of_le hm hphys)⟩

abbrev DirectN (E : Nat) : Nat := 100000*(E+2)
abbrev DirectLoss (m : Nat) : Nat := m*(2592*131^6+1)

/-- Direct route, fixed grid and width. Only one physical witness is required. -/
theorem direct_round (a b c d u v p q E : Nat)
    (hp : 0<p) (hc : VectorCert a b c d 1000010000000 u v)
    (hphys : PhysicalAt a b c d p q 994 (DirectN E) E 1000000000000) :
    ∃ N : Nat, Achv (994*DirectN E) N ∧ p^(994*DirectN E) < q^(994*DirectN E)*N := by
  have hn : 0<DirectN E := by unfold DirectN; omega
  have hg := direct_gap 100000 10000000 E (by decide) (by decide)
  exact direct_extract_at a b c d 1000010000000 u v p q 994 (DirectN E) E
    1000000000000 hc hn hp hg hphys

-- Exact small actual matrix certificates; no evaluation of the huge final powers.
theorem direct_row1_cert : VectorCert 612492839736 380011523885 916254825643 568695263478
    1000010000000 380011523885 387517160264 := by decide +kernel

theorem direct_short_cert : VectorCert 518686534612 321898529998 775477272549 481448960372
    1000010000000 321898529998 481323465388 := by decide +kernel

theorem direct_primary_cert : VectorCert 518760312771 321944576194 775586250432 481517004765
    1000010000000 321944576194 481249687229 := by decide +kernel

/-- Actual first bootstrap stage, conditional on source-bound physical cardinality. -/
theorem direct_first (m : Nat)
    (hphys : PhysicalAt 612492839736 380011523885 916254825643 568695263478
      2229 1000 994 (DirectN (DirectLoss m)) (DirectLoss m) 1000000000000) :
    ∃ N : Nat, Achv (994*DirectN (DirectLoss m)) N ∧
      2229^(994*DirectN (DirectLoss m)) < 1000^(994*DirectN (DirectLoss m))*N := by
  exact direct_round _ _ _ _ _ _ _ _ _ (by decide) direct_row1_cert hphys

/-- Actual frozen short endpoint, conditional on source-bound physical cardinality. -/
theorem direct_short (m : Nat)
    (hphys : PhysicalAt 518686534612 321898529998 775477272549 481448960372
      4459437 2000000 994 (DirectN (DirectLoss m)) (DirectLoss m) 1000000000000) :
    ∃ N : Nat, Achv (994*DirectN (DirectLoss m)) N ∧
      4459437^(994*DirectN (DirectLoss m)) < 2000000^(994*DirectN (DirectLoss m))*N := by
  exact direct_round _ _ _ _ _ _ _ _ _ (by decide) direct_short_cert hphys

/-- Actual frozen primary endpoint, conditional on source-bound physical cardinality. -/
theorem direct_primary (m : Nat)
    (hphys : PhysicalAt 518760312771 321944576194 775586250432 481517004765
      2787149 1250000 994 (DirectN (DirectLoss m)) (DirectLoss m) 1000000000000) :
    ∃ N : Nat, Achv (994*DirectN (DirectLoss m)) N ∧
      2787149^(994*DirectN (DirectLoss m)) < 1250000^(994*DirectN (DirectLoss m))*N := by
  exact direct_round _ _ _ _ _ _ _ _ _ (by decide) direct_primary_cert hphys

end Tao4aDirectBridge
