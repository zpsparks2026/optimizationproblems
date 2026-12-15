import Mathlib

/-! Draft, not yet compiled. This file proves the arithmetic/length interface
of the direct finite scalar construction conditional on the actual finite
weighted-cap recursion. It does not certify that source-law premise. -/
namespace Falsifai.Cap4a.Direct

private theorem powMono (x y : ℚ) (hx : 0 ≤ x) (hxy : x ≤ y) (n : ℕ) :
    x^n ≤ y^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    simp only [pow_succ]
    exact mul_le_mul ih hxy hx (pow_nonneg (le_trans hx hxy) _)

private theorem powStrictSucc (x y : ℚ) (hx : 0 < x) (hxy : x < y) (n : ℕ) :
    x^(n+1) < y^(n+1) := by
  induction n with
  | zero => simpa using hxy
  | succ n ih =>
    have hy : 0 ≤ y := le_of_lt (lt_trans hx hxy)
    calc
      x^(n+1+1) = x^(n+1)*x := pow_succ _ _
      _ < y^(n+1)*x := mul_lt_mul_of_pos_right ih hx
      _ ≤ y^(n+1)*y := mul_le_mul_of_nonneg_left hxy.le (pow_nonneg hy _)
      _ = y^(n+1+1) := (pow_succ _ _).symm

private theorem powStrict (x y : ℚ) (hx : 0 < x) (hxy : x < y)
    (m : ℕ) (hm : 0 < m) : x^m < y^m := by
  cases m with
  | zero => omega
  | succ n => exact powStrictSucc x y hx hxy n

/-- Geometric exponent ledger, without division or giant powers. -/
def geom (q : ℕ) : ℕ → ℕ
  | 0 => 0
  | h+1 => geom q h + q^h

theorem geom_identity (e H : ℕ) : e * geom (e+1) H + 1 = (e+1)^H := by
  induction H with
  | zero => simp [geom]
  | succ h ih =>
    calc
      e * geom (e+1) (h+1) + 1 = (e * geom (e+1) h + 1) + e*(e+1)^h := by
        simp only [geom]
        ring
      _ = (e+1)^(h+1) := by rw [ih, pow_succ]; ring

theorem bernoulli (P : ℚ) (hP : 1 ≤ P) (n : ℕ) :
    1 + (n:ℚ)*(P-1) ≤ P^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hn : 0 ≤ (n:ℚ) := by positivity
    have hp0 : 0 ≤ P-1 := sub_nonneg.mpr hP
    have hsq : 0 ≤ (n:ℚ)*(P-1)*(P-1) := mul_nonneg (mul_nonneg hn hp0) hp0
    calc
      1 + ((n+1:ℕ):ℚ)*(P-1) ≤ (1+(n:ℚ)*(P-1))*P := by
        push_cast
        nlinarith only [hsq]
      _ ≤ P^n*P := mul_le_mul_of_nonneg_right ih (by linarith)
      _ = P^(n+1) := (pow_succ _ _).symm

/-- A two-block step on genuine seed-multiple lengths. -/
theorem twoCycle (W : ℕ → ℚ → ℚ) (m c l : ℕ) (a w y y' : ℚ)
    (hw : 0 ≤ w) (hl : m ∣ l)
    (h1 : ∀ k, m ∣ k → w^k * W k y' ≤ W (c*k) y)
    (h2 : ∀ k, m ∣ k → a^k * W k y ≤ W (c*k) y') :
    (a*w^c)^l * W l y ≤ W (c*c*l) y := by
  have hd : m ∣ c*l := by
    obtain ⟨d, hd⟩ := hl
    exact ⟨c*d, by rw [hd]; ring⟩
  calc
    (a*w^c)^l * W l y = w^(c*l) * (a^l * W l y) := by
      rw [mul_pow, pow_mul]
      ring
    _ ≤ w^(c*l)*W (c*l) y' := mul_le_mul_of_nonneg_left (h2 l hl) (pow_nonneg hw _)
    _ ≤ W (c*(c*l)) y := h1 (c*l) hd
    _ = W (c*c*l) y := by rw [Nat.mul_assoc]

theorem cycleGrowth (F : ℕ → ℚ) (L : ℚ) (m q H : ℕ)
    (hL : 0 ≤ L) (hbase : 1 ≤ F 0)
    (hstep : ∀ h, L^(m*q^h) * F h ≤ F (h+1)) :
    L^(m*geom q H) ≤ F H := by
  induction H with
  | zero => simpa [geom] using hbase
  | succ h ih =>
    calc
      L^(m*geom q (h+1)) = L^(m*q^h)*L^(m*geom q h) := by
        simp [geom, Nat.mul_add, pow_add, mul_comm]
      _ ≤ L^(m*q^h)*F h := mul_le_mul_of_nonneg_left ih (pow_nonneg hL _)
      _ ≤ F (h+1) := hstep h

/-- Strict finite-height test. The ratio P is passed by an exact equality,
so no hidden division-by-zero or rational rounding assumption is needed. -/
theorem finiteHeight (e H : ℕ) (L r P : ℚ)
    (hr : 0 < r) (hP : 1 ≤ P) (hL : L = r^e*P)
    (hstrict : r < 1 + (geom (e+1) H:ℚ)*(P-1)) :
    r^((e+1)^H) < L^(geom (e+1) H) := by
  have hbound := lt_of_lt_of_le hstrict (bernoulli P hP (geom (e+1) H))
  calc
    r^((e+1)^H) = r^(e*geom (e+1) H+1) := by rw [geom_identity]
    _ = r^(e*geom (e+1) H)*r := pow_succ _ _
    _ < r^(e*geom (e+1) H)*P^(geom (e+1) H) :=
      mul_lt_mul_of_pos_left hbound (pow_pos hr _)
    _ = L^(geom (e+1) H) := by rw [hL, mul_pow, pow_mul]

/-- Bind the integer clearing test to the rational Bernoulli inequality. -/
theorem clearedBernoulli (u Q p n S : ℚ) (hQ : 0 < Q) (hn : 0 < n)
    (h : (u-Q)*n < (p-n)*S*Q) : u/Q < 1+S*(p/n-1) := by
  have heq : (u/Q - (1+S*(p/n-1)))*(Q*n) = (u-Q)*n - (p-n)*S*Q := by
    field_simp [ne_of_gt hQ, ne_of_gt hn] <;> ring
  have hneg : (u/Q - (1+S*(p/n-1)))*(Q*n) < 0 := by
    rw [heq]
    exact sub_neg.mpr h
  by_contra! hnot
  exact (not_lt_of_ge (mul_nonneg (sub_nonneg.mpr hnot) (mul_nonneg hQ.le hn.le))) hneg

/-- The cleared integer numerator/denominator define exactly the ratio P. -/
theorem ratioBinding (Q u N D : ℚ) (e : ℕ) (hQ : 0 < Q) (hu : 0 < u) (hD : 0 < D) :
    N/D = (u/Q)^e * ((Q^e*N)/(u^e*D)) := by
  rw [div_pow]
  field_simp [ne_of_gt hQ, ne_of_gt hu, ne_of_gt hD] <;> ring

/-- General finite scalar transfer. W is still supplied by the physical
weighted-cap law, and all three displayed recursions are explicit premises.
This is an arithmetic implication, not an unconditional capacity theorem. -/
theorem finiteScalarTransfer (W : ℕ → ℚ → ℚ) (m b c e H : ℕ)
    (x y y' a w R r P : ℚ) (hm : 0 < m) (he : e+1 = c*c)
    (ha : 0 < a) (hw : 0 < w) (hr : 0 < r) (hR0 : 0 ≤ R)
    (hbase : 1 ≤ W m y)
    (h1 : ∀ k, m ∣ k → w^k * W k y' ≤ W (c*k) y)
    (h2 : ∀ k, m ∣ k → a^k * W k y ≤ W (c*k) y')
    (hout : ∀ k, m ∣ k → a^k * W k y ≤ W (b*k) x)
    (hL : a*w^c = r^e*P) (hP : 1 ≤ P)
    (hstrict : r < 1+(geom (e+1) H:ℚ)*(P-1))
    (hR : R^b ≤ a*r) :
    R^(b*(m*(e+1)^H)) < W (b*(m*(e+1)^H)) x := by
  have hpos : 0 < a*w^c := mul_pos ha (pow_pos hw _)
  have hstep : ∀ h, (a*w^c)^(m*(e+1)^h) * W (m*(e+1)^h) y ≤
      W (m*(e+1)^(h+1)) y := by
    intro h
    have hd : m ∣ m*(e+1)^h := ⟨(e+1)^h, rfl⟩
    have ht := twoCycle W m c (m*(e+1)^h) a w y y' hw.le hd h1 h2
    have hlen : c*c*(m*(e+1)^h) = m*(e+1)^(h+1) := by
      rw [pow_succ, ← he]
      ring
    rw [hlen] at ht
    exact ht
  have hg := cycleGrowth (fun h => W (m*(e+1)^h) y) (a*w^c) m (e+1) H
    hpos.le (by simpa using hbase) hstep
  have hf := finiteHeight e H (a*w^c) r P hr hP hL hstrict
  have hmultip := powStrict _ _ (pow_pos hr _) hf m hm
  have hpower : r^(m*(e+1)^H) < (a*w^c)^(m*geom (e+1) H) := by
    simpa only [← pow_mul, Nat.mul_comm] using hmultip
  have hd : m ∣ m*(e+1)^H := ⟨(e+1)^H, rfl⟩
  calc
    R^(b*(m*(e+1)^H)) = (R^b)^(m*(e+1)^H) := pow_mul _ _ _
    _ ≤ (a*r)^(m*(e+1)^H) := powMono _ _ (pow_nonneg hR0 _) hR _
    _ = a^(m*(e+1)^H)*r^(m*(e+1)^H) := mul_pow _ _ _
    _ < a^(m*(e+1)^H)*(a*w^c)^(m*geom (e+1) H) :=
      mul_lt_mul_of_pos_left hpower (pow_pos ha _)
    _ ≤ a^(m*(e+1)^H)*W (m*(e+1)^H) y :=
      mul_le_mul_of_nonneg_left hg (pow_nonneg ha.le _)
    _ ≤ W (b*(m*(e+1)^H)) x := hout _ hd

/-- General padding inequality. B=1 for the weighted nonzero cap;
B=2 for the ordinary binary seed remainder. The constant is 2^L in
both cases, with no dependence on the requested number of coordinates. -/
theorem paddingMass (R B M : ℚ) (L k : ℕ) (hL : 0 < L)
    (hR : 0 ≤ R) (hB : 0 ≤ B) (hRB : R ≤ 2*B) (hM : R^L ≤ M) :
    R^k ≤ 2^L * (M^(k/L)*B^(k%L)) := by
  let q := k/L
  let s := k%L
  have hs : s < L := Nat.mod_lt k hL
  have heq : k = L*q+s := (Nat.div_add_mod k L).symm
  have hsL : s ≤ L := hs.le
  have ht : L = s+(L-s) := by omega
  have h1 : (1:ℚ) ≤ 2^(L-s) := by
    simpa using powMono 1 2 (by norm_num) (by norm_num) (L-s)
  have htwo : (2:ℚ)^s ≤ 2^L := by
    calc
      (2:ℚ)^s = 2^s*1 := by ring
      _ ≤ 2^s*2^(L-s) := mul_le_mul_of_nonneg_left h1 (by positivity)
      _ = 2^L := by rw [← pow_add, ← ht]
  have hM0 : 0 ≤ M := le_trans (pow_nonneg hR _) hM
  have hq := powMono _ _ (pow_nonneg hR L) hM q
  have hp := powMono _ _ hR hRB s
  calc
    R^k = R^(L*q+s) := congrArg (fun n : ℕ => R^n) heq
    _ = (R^L)^q*R^s := by rw [pow_add, pow_mul]
    _ ≤ M^q*(2*B)^s := mul_le_mul hq hp (pow_nonneg hR _) (pow_nonneg hM0 _)
    _ = 2^s*(M^q*B^s) := by rw [mul_pow]; ring
    _ ≤ 2^L*(M^q*B^s) :=
      mul_le_mul_of_nonneg_right htwo (mul_nonneg (pow_nonneg hM0 _) (pow_nonneg hB _))

#print axioms geom_identity
#print axioms bernoulli
#print axioms twoCycle
#print axioms cycleGrowth
#print axioms finiteHeight
#print axioms clearedBernoulli
#print axioms ratioBinding
#print axioms finiteScalarTransfer
#print axioms paddingMass
end Falsifai.Cap4a.Direct
