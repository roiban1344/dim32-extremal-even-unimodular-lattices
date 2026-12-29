import Extremal32.GoldenRatio

/-!
# 補題「黄金比」の残り：階数16と `H` の値域（旧第2論文 補題 7.1）

* `finrank_eq`：`ℚ` 上の有限次元ベクトル空間 `V` の線形写像 `P` が `P² = P + 1` を満たせば、
  `V` は `K = ℚ(φ) = ℚ[X]/(X² − X − 1)` 上のベクトル空間で `dim_ℚ V = 2 · dim_K V`
* `rank_sixteen`：位数5で固定ベクトルのない `τ ∈ Aut L`（32次元）について、`Ψ = −(τ² + τ³)` を `φ` として
  `L ⊗ ℚ` は `K` 上16次元（論文の「`L` は階数16の `ℤ[φ]` 加群」の、有理数体に上げた形）
* `H_mem`：`2H(x,y) = (x,y) + (x,sy)/√5` で `(x,sy) ≡ (x,y) mod 2` なら `√5·H(x,y) ∈ ℤ[φ]`（`H ∈ 𝔡⁻¹`）
-/

namespace Extremal32

open Polynomial Matrix

/-- `X² − X − 1`。 -/
noncomputable def goldenPoly : ℚ[X] := X ^ 2 - X - 1

theorem goldenPoly_monic : goldenPoly.Monic := by
  unfold goldenPoly; monicity!

theorem goldenPoly_natDegree : goldenPoly.natDegree = 2 := by
  unfold goldenPoly; compute_degree!

theorem goldenPoly_irreducible : Irreducible goldenPoly := by
  rw [goldenPoly_monic.irreducible_iff_roots_eq_zero_of_degree_le_three (by rw [goldenPoly_natDegree])
    (by rw [goldenPoly_natDegree]; norm_num)]
  refine Multiset.eq_zero_of_forall_notMem fun r hr => ?_
  rw [mem_roots goldenPoly_monic.ne_zero, IsRoot, goldenPoly] at hr
  simp only [eval_sub, eval_pow, eval_X, eval_one] at hr
  have h5 : ((2 * r - 1 : ℚ) : ℝ) ^ 2 = 5 := by
    have : (2 * r - 1) ^ 2 = 5 := by linear_combination 4 * hr
    exact_mod_cast this
  have hirr := Nat.prime_five.irrational_sqrt
  apply hirr
  refine ⟨|2 * r - 1|, ?_⟩
  have h5' : (2 * (r : ℝ) - 1) ^ 2 = 5 := by rw [← h5]; push_cast; ring
  push_cast
  rw [← Real.sqrt_sq_eq_abs, h5']

instance : Fact (Irreducible goldenPoly) := ⟨goldenPoly_irreducible⟩

/-- `K = ℚ(φ)`。 -/
abbrev Kφ := AdjoinRoot goldenPoly

theorem finrank_Kφ : Module.finrank ℚ Kφ = 2 := by
  rw [(AdjoinRoot.powerBasis goldenPoly_monic.ne_zero).finrank, AdjoinRoot.powerBasis_dim,
    goldenPoly_natDegree]

section Rank

variable {V : Type*} [AddCommGroup V] [Module ℚ V]
  (P : Module.End ℚ V) (hP : P * P = P + 1)

include hP in
theorem eval₂_goldenPoly : eval₂ (algebraMap ℚ (Module.End ℚ V)) P goldenPoly = 0 := by
  simp only [goldenPoly, eval₂_sub, eval₂_X_pow, eval₂_X, eval₂_one]
  rw [sq, hP]; abel

/-- `P` を `φ` の作用とする `K` 加群の構造。 -/
noncomputable def toEnd : Kφ →+* Module.End ℚ V :=
  Ideal.Quotient.lift _ (aeval P).toRingHom fun a ha => by
    obtain ⟨c, rfl⟩ := Ideal.mem_span_singleton.mp ha
    have h0 : aeval P goldenPoly = 0 := by rw [aeval_def]; exact eval₂_goldenPoly P hP
    simp [h0]

/-- `dim_ℚ V = 2 · dim_K V`。 -/
theorem finrank_eq :
    letI : Module Kφ V := Module.compHom V (toEnd P hP)
    Module.finrank ℚ V = 2 * Module.finrank Kφ V := by
  let _ : Module Kφ V := Module.compHom V (toEnd P hP)
  have : IsScalarTower ℚ Kφ V := by
    constructor
    intro q k v
    change toEnd P hP (q • k) v = q • toEnd P hP k v
    rw [Algebra.smul_def, map_mul, AdjoinRoot.algebraMap_eq, AdjoinRoot.of, RingHom.comp_apply]
    change ((Ideal.Quotient.lift _ (aeval P).toRingHom _) (Ideal.Quotient.mk _ (C q)) *
      toEnd P hP k) v = _
    rw [Ideal.Quotient.lift_mk]
    simp
  rw [← Module.finrank_mul_finrank ℚ Kφ V, finrank_Kφ]

end Rank

/-- 32次元で位数5・固定ベクトルなしの `τ`：`L ⊗ ℚ` は `ℚ(φ)` 上16次元。 -/
theorem rank_sixteen {τ : Gram 32} (h5 : τ ^ 5 = 1) (hfix : ∀ x, τ *ᵥ x = x → x = 0) :
    let P : Module.End ℚ (Fin 32 → ℚ) := Matrix.toLin' ((Int.castRingHom ℚ).mapMatrix (goldenPsi τ))
    ∃ hP : P * P = P + 1,
      letI : Module Kφ (Fin 32 → ℚ) := Module.compHom _ (toEnd P hP)
      Module.finrank Kφ (Fin 32 → ℚ) = 16 := by
  intro P
  have hP : P * P = P + 1 := by
    have h := goldenPsi_sq h5 hfix
    have hq : (Int.castRingHom ℚ).mapMatrix (goldenPsi τ) * (Int.castRingHom ℚ).mapMatrix (goldenPsi τ)
        = (Int.castRingHom ℚ).mapMatrix (goldenPsi τ) + 1 := by
      rw [← map_mul, h, map_add, map_one]
    have := congrArg Matrix.toLinAlgEquiv' hq
    rw [map_mul, map_add, map_one] at this
    exact this
  refine ⟨hP, ?_⟩
  have := finrank_eq P hP
  simp only [Module.finrank_fin_fun] at this
  omega

/-- `H ∈ 𝔡⁻¹`：整数 `a = (x,y)`、`b = (x,sy)` が `a ≡ b mod 2` なら、
`√5 · (a + b/√5)/2 = p + qφ`（`p, q ∈ ℤ`、`φ = (1 + √5)/2`）。 -/
theorem H_mem (a b : ℤ) (hab : (a - b) % 2 = 0) :
    ∃ p q : ℤ, Real.sqrt 5 * ((a + b / Real.sqrt 5) / 2) = p + q * ((1 + Real.sqrt 5) / 2) := by
  refine ⟨(b - a) / 2, a, ?_⟩
  have h5 : Real.sqrt 5 ≠ 0 := by positivity
  have hd : (((b - a) / 2 : ℤ) : ℝ) = ((b : ℝ) - a) / 2 := by
    have : 2 ∣ b - a := by omega
    obtain ⟨c, hc⟩ := this
    rw [hc, Int.mul_ediv_cancel_left _ (by norm_num)]
    have : (b : ℝ) - a = 2 * c := by exact_mod_cast hc
    linarith
  rw [hd]
  field_simp
  ring

end Extremal32
