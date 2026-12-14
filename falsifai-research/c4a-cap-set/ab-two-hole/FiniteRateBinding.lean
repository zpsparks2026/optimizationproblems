import Mathlib

/-!
Draft: denominator-free finite-chain source-rate binding.
No claim of compilation or native admission. The common source node law
and actual physical cap filling are not supplied by this module.
-/
namespace CapSetFiniteRateBinding

@[ext] structure Step where
  a : ℚ
  b : ℚ
  c : ℚ

def Nonneg (m : Step) : Prop := 0 ≤ m.a ∧ 0 ≤ m.b ∧ 0 ≤ m.c

def Le (m M : Step) : Prop := m.a ≤ M.a ∧ m.b ≤ M.b ∧ m.c ≤ M.c

def runStep (m : Step) (v : ℚ × ℚ) : ℚ × ℚ :=
  (m.a * v.1 + m.b * v.2, m.c * v.1)

def iterate (m : Step) : ℕ → ℚ × ℚ
  | 0 => (1, 0)
  | n + 1 => runStep m (iterate m n)

theorem iterate_nonneg (m : Step) (hm : Nonneg m) (n : ℕ) :
    0 ≤ (iterate m n).1 ∧ 0 ≤ (iterate m n).2 := by
  rcases hm with ⟨ha, hb, hc⟩
  induction n with
  | zero => norm_num [iterate]
  | succ n ih =>
    change 0 ≤ m.a * (iterate m n).1 + m.b * (iterate m n).2 ∧
      0 ≤ m.c * (iterate m n).1
    exact ⟨add_nonneg (mul_nonneg ha ih.1) (mul_nonneg hb ih.2),
      mul_nonneg hc ih.1⟩

theorem iterate_mono (m M : Step) (hm : Nonneg m) (hM : Nonneg M)
    (h : Le m M) (n : ℕ) :
    (iterate m n).1 ≤ (iterate M n).1 ∧
      (iterate m n).2 ≤ (iterate M n).2 := by
  rcases hM with ⟨hA, hB, hC⟩
  rcases h with ⟨ha, hb, hc⟩
  induction n with
  | zero => exact ⟨le_rfl, le_rfl⟩
  | succ n ih =>
    have hn := iterate_nonneg m hm n
    change m.a * (iterate m n).1 + m.b * (iterate m n).2 ≤
      M.a * (iterate M n).1 + M.b * (iterate M n).2 ∧
      m.c * (iterate m n).1 ≤ M.c * (iterate M n).1
    exact ⟨add_le_add (mul_le_mul ha ih.1 hn.1 hA)
      (mul_le_mul hb ih.2 hn.2 hB), mul_le_mul hc ih.1 hn.1 hC⟩

def mixed (beta y e b U V : ℚ) : Step :=
  ⟨beta * e * (3 * V * U^2 + 178 * y * U^3),
   beta * e * U^3, beta * b * U^3⟩

def normal (beta y e b U V : ℚ) : Step :=
  ⟨beta * e * (3 * (V / U) + 178 * y), beta * e, beta * b⟩

def scale (s : ℚ) (m : Step) : Step := ⟨s*m.a, s*m.b, s*m.c⟩

theorem mixed_eq_scale (beta y e b U V : ℚ) (hU : U ≠ 0) :
    mixed beta y e b U V = scale (U^3) (normal beta y e b U V) := by
  ext <;> dsimp [mixed, scale, normal] <;> field_simp [hU] <;> ring

theorem mixed_nonneg (beta y e b U V : ℚ)
    (hβ : 0 ≤ beta) (hy : 0 ≤ y) (he : 0 ≤ e) (hb : 0 ≤ b)
    (hU : 0 ≤ U) (hV : 0 ≤ V) : Nonneg (mixed beta y e b U V) := by
  unfold Nonneg mixed
  exact ⟨by positivity, by positivity, by positivity⟩

theorem mixed_mono (beta y e b U V E B UU VV : ℚ)
    (hβ : 0 ≤ beta) (hy : 0 ≤ y)
    (he0 : 0 ≤ e) (hb0 : 0 ≤ b) (hU0 : 0 ≤ U) (hV0 : 0 ≤ V)
    (he : e ≤ E) (hb : b ≤ B) (hU : U ≤ UU) (hV : V ≤ VV) :
    Le (mixed beta y e b U V) (mixed beta y E B UU VV) := by
  have hE0 : 0 ≤ E := he0.trans he
  have hB0 : 0 ≤ B := hb0.trans hb
  have hUU0 : 0 ≤ UU := hU0.trans hU
  have hVV0 : 0 ≤ VV := hV0.trans hV
  unfold Le mixed
  refine ⟨?_, ?_, ?_⟩ <;> gcongr

theorem mixed_iterate_mono (beta y e b U V E B UU VV : ℚ)
    (hβ : 0 ≤ beta) (hy : 0 ≤ y)
    (he0 : 0 ≤ e) (hb0 : 0 ≤ b) (hU0 : 0 ≤ U) (hV0 : 0 ≤ V)
    (he : e ≤ E) (hb : b ≤ B) (hU : U ≤ UU) (hV : V ≤ VV) (n : ℕ) :
    (iterate (mixed beta y e b U V) n).1 ≤
      (iterate (mixed beta y E B UU VV) n).1 := by
  exact (iterate_mono _ _
    (mixed_nonneg beta y e b U V hβ hy he0 hb0 hU0 hV0)
    (mixed_nonneg beta y E B UU VV hβ hy (he0.trans he)
      (hb0.trans hb) (hU0.trans hU) (hV0.trans hV))
    (mixed_mono beta y e b U V E B UU VV hβ hy he0 hb0 hU0 hV0
      he hb hU hV) n).1

/-- Different accepted child laws are allowed at the three bottom nodes. -/
def hetero (beta y e b U₀ U₁ U₂ V₀ V₁ V₂ : ℚ) : Step :=
  ⟨beta*e*(V₀*U₁*U₂ + U₀*V₁*U₂ + U₀*U₁*V₂ + 178*y*(U₀*U₁*U₂)),
   beta*e*(U₀*U₁*U₂), beta*b*(U₀*U₁*U₂)⟩

theorem hetero_eq_mixed (beta y e b U V : ℚ) :
    hetero beta y e b U U U V V V = mixed beta y e b U V := by
  ext <;> dsimp [hetero, mixed] <;> ring

theorem hetero_dominates_mixed (beta y e b U V E B U₀ U₁ U₂ V₀ V₁ V₂ : ℚ)
    (hβ : 0 ≤ beta) (hy : 0 ≤ y) (he0 : 0 ≤ e) (hb0 : 0 ≤ b)
    (hU0 : 0 ≤ U) (hV0 : 0 ≤ V) (he : e ≤ E) (hb : b ≤ B)
    (hu₀ : U ≤ U₀) (hu₁ : U ≤ U₁) (hu₂ : U ≤ U₂)
    (hv₀ : V ≤ V₀) (hv₁ : V ≤ V₁) (hv₂ : V ≤ V₂) :
    Le (mixed beta y e b U V) (hetero beta y E B U₀ U₁ U₂ V₀ V₁ V₂) := by
  have hE0 : 0 ≤ E := he0.trans he
  have hB0 : 0 ≤ B := hb0.trans hb
  have hu₀' := hU0.trans hu₀
  have hu₁' := hU0.trans hu₁
  have hu₂' := hU0.trans hu₂
  have hv₀' := hV0.trans hv₀
  have hv₁' := hV0.trans hv₁
  have hv₂' := hV0.trans hv₂
  rw [← hetero_eq_mixed beta y e b U V]
  unfold Le hetero
  refine ⟨?_, ?_, ?_⟩ <;> gcongr

/-- The list is in reverse chronological order, so its head acts last. -/
def runSequence : List Step → ℚ × ℚ
  | [] => (1, 0)
  | m :: ms => runStep m (runSequence ms)

theorem sequence_dominates (lo : Step) (hlo : Nonneg lo) (ms : List Step)
    (h : ∀ m ∈ ms, Nonneg m ∧ Le lo m) :
    (iterate lo ms.length).1 ≤ (runSequence ms).1 ∧
    (iterate lo ms.length).2 ≤ (runSequence ms).2 := by
  induction ms with
  | nil => exact ⟨le_rfl, le_rfl⟩
  | cons m ms ih =>
    have ht : ∀ t ∈ ms, Nonneg t ∧ Le lo t := by
      intro t ht
      exact h t (List.mem_cons_of_mem m ht)
    have hv := ih ht
    have hn := iterate_nonneg lo hlo ms.length
    rcases h m (by simp) with ⟨⟨hA,hB,hC⟩,⟨ha,hb,hc⟩⟩
    change lo.a * (iterate lo ms.length).1 + lo.b * (iterate lo ms.length).2 ≤
      m.a * (runSequence ms).1 + m.b * (runSequence ms).2 ∧
      lo.c * (iterate lo ms.length).1 ≤ m.c * (runSequence ms).1
    exact ⟨add_le_add (mul_le_mul ha hv.1 hn.1 hA)
      (mul_le_mul hb hv.2 hn.2 hB), mul_le_mul hc hv.1 hn.1 hC⟩

#print axioms hetero_dominates_mixed
#print axioms sequence_dominates

#print axioms iterate_mono
#print axioms mixed_eq_scale
#print axioms mixed_iterate_mono

end CapSetFiniteRateBinding
