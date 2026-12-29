import Mathlib

/-!
# F：32次元の極値格子のキス数 146,880（テータ級数のモジュラー性は仮定）

重さ16・レベル1のモジュラー形式 `f` の q 展開が `1 + 0·q + c₂ q² + ⋯` なら `c₂ = 146,880`。
証明は Mathlib の Sturm の上界（`sturm_bound_levelOne`、重さ16では係数0と1で決まる）と、
`E₄`・`E₆` の q 展開の係数（`E_qExpansion_coeff`）だけを使う。
`f = (4/9) E₄⁴ + (5/9) E₄E₆²` で、q² の係数は `(4/9)·354240 + (5/9)·(−19008) = 146880`。
-/

open UpperHalfPlane ModularForm EisensteinSeries ModularFormClass PowerSeries SlashInvariantFormClass
open scoped MatrixGroups

namespace Extremal32.KissingNumber

/-- 冪級数の積の係数（2次まで）。 -/
theorem coeff_mul_two (p q : PowerSeries ℂ) :
    coeff 0 (p * q) = coeff 0 p * coeff 0 q ∧
    coeff 1 (p * q) = coeff 0 p * coeff 1 q + coeff 1 p * coeff 0 q ∧
    coeff 2 (p * q) = coeff 0 p * coeff 2 q + coeff 1 p * coeff 1 q + coeff 2 p * coeff 0 q := by
  refine ⟨?_, ?_, ?_⟩ <;>
  simp [PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk,
    Finset.sum_range_succ]

theorem E₄_coeff : coeff 0 (qExpansion 1 E₄) = 1 ∧ coeff 1 (qExpansion 1 E₄) = 240 ∧
    coeff 2 (qExpansion 1 E₄) = 2160 := by
  have hb : bernoulli 4 = -1 / 30 := by decide +kernel
  have h1 : (ArithmeticFunction.sigma 3 1 : ℂ) = 1 := by norm_num
  have h2 : (ArithmeticFunction.sigma 3 2 : ℂ) = 9 := by
    rw [show ArithmeticFunction.sigma 3 2 = 9 by decide]; norm_num
  refine ⟨?_, ?_, ?_⟩ <;> rw [E_qExpansion_coeff _ ⟨2, rfl⟩] <;> norm_num [hb, h1, h2]

theorem E₆_coeff : coeff 0 (qExpansion 1 E₆) = 1 ∧ coeff 1 (qExpansion 1 E₆) = -504 ∧
    coeff 2 (qExpansion 1 E₆) = -16632 := by
  have hb : bernoulli 6 = 1 / 42 := by decide +kernel
  have h1 : (ArithmeticFunction.sigma 5 1 : ℂ) = 1 := by norm_num
  have h2 : (ArithmeticFunction.sigma 5 2 : ℂ) = 33 := by
    rw [show ArithmeticFunction.sigma 5 2 = 33 by decide]; norm_num
  refine ⟨?_, ?_, ?_⟩ <;> rw [E_qExpansion_coeff _ ⟨3, rfl⟩] <;> norm_num [hb, h1, h2]

/-- `E₄⁴`（重さ16）。 -/
noncomputable def P₁ : ModularForm 𝒮ℒ 16 :=
  ModularForm.mcast (by norm_num) ((E₄.mul E₄).mul (E₄.mul E₄))

/-- `E₄E₆²`（重さ16）。 -/
noncomputable def P₂ : ModularForm 𝒮ℒ 16 :=
  ModularForm.mcast (by norm_num) (E₄.mul (E₆.mul E₆))

theorem qExpansion_P₁ : qExpansion 1 P₁ =
    (qExpansion 1 E₄ * qExpansion 1 E₄) * (qExpansion 1 E₄ * qExpansion 1 E₄) := by
  simp only [P₁, ModularForm.qExpansion_mcast,
    ModularForm.qExpansion_mul one_pos one_mem_strictPeriods_SL]

theorem qExpansion_P₂ : qExpansion 1 P₂ =
    qExpansion 1 E₄ * (qExpansion 1 E₆ * qExpansion 1 E₆) := by
  simp only [P₂, ModularForm.qExpansion_mcast,
    ModularForm.qExpansion_mul one_pos one_mem_strictPeriods_SL]

theorem P₁_coeff : coeff 0 (qExpansion 1 P₁) = 1 ∧ coeff 1 (qExpansion 1 P₁) = 960 ∧
    coeff 2 (qExpansion 1 P₁) = 354240 := by
  obtain ⟨a0, a1, a2⟩ := E₄_coeff
  obtain ⟨b0, b1, b2⟩ := coeff_mul_two (qExpansion 1 E₄) (qExpansion 1 E₄)
  simp only [a0, a1, a2] at b0 b1 b2
  obtain ⟨c0, c1, c2⟩ := coeff_mul_two (qExpansion 1 E₄ * qExpansion 1 E₄)
    (qExpansion 1 E₄ * qExpansion 1 E₄)
  rw [qExpansion_P₁, c0, c1, c2, b0, b1, b2]
  norm_num

theorem P₂_coeff : coeff 0 (qExpansion 1 P₂) = 1 ∧ coeff 1 (qExpansion 1 P₂) = -768 ∧
    coeff 2 (qExpansion 1 P₂) = -19008 := by
  obtain ⟨a0, a1, a2⟩ := E₄_coeff
  obtain ⟨e0, e1, e2⟩ := E₆_coeff
  obtain ⟨b0, b1, b2⟩ := coeff_mul_two (qExpansion 1 E₆) (qExpansion 1 E₆)
  simp only [e0, e1, e2] at b0 b1 b2
  obtain ⟨c0, c1, c2⟩ := coeff_mul_two (qExpansion 1 E₄) (qExpansion 1 E₆ * qExpansion 1 E₆)
  rw [qExpansion_P₂, c0, c1, c2, b0, b1, b2, a0, a1, a2]
  norm_num

/-- 重さ16・レベル1で q 展開が `1 + 0·q + ⋯` なら、q² の係数は 146,880。 -/
theorem coeff_two_eq (f : ModularForm 𝒮ℒ 16) (h0 : coeff 0 (qExpansion 1 f) = 1)
    (h1 : coeff 1 (qExpansion 1 f) = 0) : coeff 2 (qExpansion 1 f) = 146880 := by
  set g : ModularForm 𝒮ℒ 16 := f - ((4 / 9 : ℂ) • P₁ + (5 / 9 : ℂ) • P₂)
  have hg : qExpansion 1 g =
      qExpansion 1 f - ((4 / 9 : ℂ) • qExpansion 1 P₁ + (5 / 9 : ℂ) • qExpansion 1 P₂) := by
    simp only [g]
    rw [FunLike.coe_sub, ModularForm.qExpansion_sub one_pos one_mem_strictPeriods_SL,
      FunLike.coe_add, ModularForm.qExpansion_add one_pos one_mem_strictPeriods_SL,
      FunLike.coe_smul, FunLike.coe_smul,
      ModularForm.qExpansion_smul one_pos one_mem_strictPeriods_SL,
      ModularForm.qExpansion_smul one_pos one_mem_strictPeriods_SL]
  obtain ⟨p0, p1, p2⟩ := P₁_coeff
  obtain ⟨r0, r1, r2⟩ := P₂_coeff
  have hord : (2 : ℕ∞) ≤ (qExpansion 1 g).order := by
    refine PowerSeries.nat_le_order _ 2 fun i hi => ?_
    interval_cases i <;> rw [hg, map_sub, map_add, map_smul, map_smul] <;>
      simp only [p0, p1, r0, r1, h0, h1, smul_eq_mul] <;> norm_num
  have hzero : g = 0 := sturm_bound_levelOne (k := 16) (lt_of_lt_of_le (by norm_num) hord)
  have hq0 : qExpansion 1 g = 0 :=
    (ModularForm.qExpansion_eq_zero_iff one_pos one_mem_strictPeriods_SL g).mpr hzero
  have h2 := congrArg (coeff 2) hg
  rw [hq0, map_zero, map_sub, map_add, map_smul, map_smul, p2, r2, smul_eq_mul, smul_eq_mul] at h2
  linear_combination -h2

end Extremal32.KissingNumber
