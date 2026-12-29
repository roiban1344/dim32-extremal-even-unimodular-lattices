import Extremal32.Defs

/-!
# 正定値の格子の有限性

ノルムが与えられた値のベクトルが有限個であること。自己同型群の有限性（`Completeness.lean`）に使う。
-/

namespace Extremal32

open Matrix

/-- 内積の対称性。 -/
theorem inner_comm {n : ℕ} {G : Gram n} (hG : G.IsSymm) (x y : Fin n → ℤ) :
    inner G x y = inner G y x := by
  unfold inner
  rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hG.eq, dotProduct_comm]

/-- Cauchy–Schwarz の不等式（整数の Gram 行列）。 -/
theorem inner_sq_le {n : ℕ} {G : Gram n} (hG : IsEvenUnimodular G) (x y : Fin n → ℤ) :
    inner G x y ^ 2 ≤ norm G x * norm G y := by
  by_cases hy : y = 0
  · subst hy; simp [inner, norm]
  have hy' := hG.2.2.2 y hy
  have hnn : 0 ≤ norm G (norm G y • x - inner G x y • y) := by
    by_cases h : norm G y • x - inner G x y • y = 0
    · rw [h]; simp [inner, norm]
    · exact (hG.2.2.2 _ h).le
  have hexp : norm G (norm G y • x - inner G x y • y)
      = norm G y * (norm G x * norm G y - inner G x y ^ 2) := by
    have hs := inner_comm hG.1 y x
    simp only [norm, inner, Matrix.mulVec_sub, Matrix.mulVec_smul, sub_dotProduct,
      dotProduct_sub, smul_dotProduct, dotProduct_smul, smul_eq_mul] at hs ⊢
    rw [hs]; ring
  rw [hexp] at hnn
  linarith [nonneg_of_mul_nonneg_right hnn hy']

/-- ノルムが与えられた値のベクトルは有限個。行列式が1なので `G⁻¹` は整数行列で、
座標 `x i = (G⁻¹ eᵢ, x)` が Cauchy–Schwarz で抑えられる。 -/
theorem finite_norm_eq {n : ℕ} {G : Gram n} (hG : IsEvenUnimodular G) (m : ℤ) :
    {x : Fin n → ℤ | norm G x = m}.Finite := by
  let w : Fin n → Fin n → ℤ := fun i => G⁻¹ *ᵥ Pi.single i 1
  have hu : IsUnit G.det := by rw [hG.2.2.1]; exact isUnit_one
  have hw : ∀ i x, inner G (w i) x = x i := by
    intro i x
    rw [inner_comm hG.1]
    simp only [inner, w, Matrix.mulVec_mulVec, Matrix.mul_nonsing_inv G hu, Matrix.one_mulVec]
    simp
  refine (Set.finite_Icc (fun i => -(norm G (w i) * m)) (fun i => norm G (w i) * m)).subset ?_
  intro x hx
  have hb : ∀ i, |x i| ≤ norm G (w i) * m := fun i => by
    have h := inner_sq_le hG (w i) x
    rw [hw, hx] at h
    rw [← sq_abs] at h
    nlinarith [Int.natAbs_abs (x i), abs_nonneg (x i), Int.le_self_sq (|x i|)]
  exact ⟨fun i => (abs_le.1 (hb i)).1, fun i => (abs_le.1 (hb i)).2⟩

end Extremal32
