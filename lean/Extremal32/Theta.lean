import Extremal32.Finiteness
import Extremal32.KissingNumber

/-!
# F：ルートなし ⇔ 極値、キス数 146,880（Gram 行列の形で）

* `even_norm`：対称で対角が偶数の整数 Gram 行列では、ノルムはすべて偶数
* `extremal_iff_rootless`：偶ユニモジュラーなら、極値（0 でないベクトルのノルムが4以上）⇔ ノルム2のベクトルがない
* `kissing_number`：テータ級数 `Σ_n #{x | (x,x) = 2n} qⁿ` が重さ16・レベル1のモジュラー形式である（仮定
  `ThetaModular`）極値格子では、ノルム4のベクトルはちょうど 146,880 個

仮定 `ThetaModular` を外すには多変数の Poisson 和公式が要り、Mathlib にはない。
-/

namespace Extremal32

open Matrix UpperHalfPlane ModularForm ModularFormClass PowerSeries
open scoped MatrixGroups

/-- 対称で対角が偶数なら、ノルムは偶数。 -/
theorem even_norm {n : ℕ} {G : Gram n} (hsymm : G.IsSymm) (hdiag : ∀ i, Even (G i i))
    (x : Fin n → ℤ) : Even (norm G x) := by
  let U : Gram n := Matrix.of fun i j => if i < j then G i j else 0
  have hG : G = U + Uᵀ + Matrix.diagonal (fun i => G i i) := by
    ext i j
    simp only [U, Matrix.add_apply, Matrix.of_apply, Matrix.transpose_apply, Matrix.diagonal_apply]
    rcases lt_trichotomy i j with h | rfl | h
    · simp [h, h.ne, not_lt.mpr h.le]
    · simp
    · have := hsymm.apply i j
      simp [h, h.ne', not_lt.mpr h.le, this]
  have hT : x ⬝ᵥ (Uᵀ *ᵥ x) = x ⬝ᵥ (U *ᵥ x) := by
    rw [Matrix.mulVec_transpose, Matrix.dotProduct_mulVec, dotProduct_comm]
  have hD : Even (x ⬝ᵥ (Matrix.diagonal (fun i => G i i) *ᵥ x)) := by
    simp only [dotProduct, Matrix.mulVec_diagonal]
    exact Finset.even_sum _ fun i _ => by
      obtain ⟨m, hm⟩ := hdiag i
      exact ⟨x i * m * x i, by rw [hm]; ring⟩
  unfold norm inner
  rw [hG, Matrix.add_mulVec, Matrix.add_mulVec, dotProduct_add, dotProduct_add, hT]
  obtain ⟨m, hm⟩ := hD
  exact ⟨x ⬝ᵥ (U *ᵥ x) + m, by rw [hm]; ring⟩

/-- 偶ユニモジュラーなら、極値 ⇔ ルート（ノルム2のベクトル）がない。 -/
theorem extremal_iff_rootless {G : Gram 32} (hG : IsEvenUnimodular G) :
    IsExtremal32 G ↔ ∀ x, norm G x ≠ 2 := by
  constructor
  · rintro ⟨-, hmin⟩ x hx
    by_cases h0 : x = 0
    · subst h0; simp [norm, inner] at hx
    · have := hmin x h0; omega
  · intro h
    refine ⟨hG, fun x hx => ?_⟩
    have hpos := hG.2.2.2 x hx
    obtain ⟨m, hm⟩ := even_norm hG.1 hG.2.1 x
    have := h x
    omega

/-- 仮定：テータ級数 `Σ_n #{x | (x,x) = 2n} qⁿ` が重さ16・レベル1のモジュラー形式の q 展開。 -/
def ThetaModular (G : Gram 32) : Prop :=
  ∃ f : ModularForm 𝒮ℒ 16, ∀ m : ℕ,
    coeff m (qExpansion 1 f) = (({x | norm G x = 2 * m} : Set (Fin 32 → ℤ)).ncard : ℂ)

/-- キス数：テータ級数のモジュラー性を仮定すれば、極値格子のノルム4のベクトルは 146,880 個。 -/
theorem kissing_number {G : Gram 32} (hG : IsExtremal32 G) (hθ : ThetaModular G) :
    ({x | norm G x = 4} : Set (Fin 32 → ℤ)).ncard = 146880 := by
  obtain ⟨f, hf⟩ := hθ
  have h0 : ({x | norm G x = 2 * (0 : ℕ)} : Set (Fin 32 → ℤ)) = {0} := by
    ext x
    simp only [Set.mem_ofPred_eq, Set.mem_singleton_iff, Nat.cast_zero, mul_zero]
    constructor
    · intro hx; by_contra h; have := hG.1.2.2.2 x h; omega
    · rintro rfl; simp [norm, inner]
  have h1 : ({x | norm G x = 2 * (1 : ℕ)} : Set (Fin 32 → ℤ)) = ∅ := by
    ext x
    simp only [Set.mem_ofPred_eq, Set.mem_empty_iff_false, iff_false, Nat.cast_one, mul_one]
    exact (extremal_iff_rootless hG.1).mp hG x
  have hc := KissingNumber.coeff_two_eq f (by rw [hf, h0]; simp) (by rw [hf, h1]; simp)
  rw [hf] at hc
  have h4 : ({x | norm G x = 2 * ((2 : ℕ) : ℤ)} : Set (Fin 32 → ℤ)) = {x | norm G x = 4} := by
    norm_num
  rw [h4] at hc
  exact_mod_cast hc

end Extremal32
