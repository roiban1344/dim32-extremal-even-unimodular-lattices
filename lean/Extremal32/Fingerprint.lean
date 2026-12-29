import Extremal32.Defs

/-!
# B：指紋が同型不変量であること

等長 `Uᵀ G U = G'` は `ℤ³²` の自己同型 `x ↦ U x` を与え、ノルムと剰余類の対応を保つので、
`k(c)` とフレームの分布 `a_k` を保つ。

論文の指紋（(a_k)、k ≥ 2 の文字列のハッシュ）はフレームの分布の関数なので、これも同型不変量になる。
この形の完全性の定理は `Completeness.lean` の `complete_of_mass_of_frameDist`。
-/

namespace Extremal32

open Matrix

/-- 等長はノルムを移す：`norm G' x = norm G (U x)`。 -/
theorem norm_transform {n : ℕ} (G : Gram n) (U : GL (Fin n) ℤ) (x : Fin n → ℤ) :
    norm ((U : Gram n)ᵀ * G * (U : Gram n)) x = norm G ((U : Gram n) *ᵥ x) := by
  simp only [norm, inner, ← Matrix.mulVec_mulVec]
  rw [Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]

/-- 法2の還元は行列の積と両立する。 -/
theorem reduce_mulVec {n : ℕ} (M : Gram n) (x : Fin n → ℤ) :
    reduce (M *ᵥ x) = M.map (Int.castRingHom (ZMod 2)) *ᵥ reduce x := by
  funext i
  simp [reduce, Matrix.mulVec, dotProduct]

/-- `GL_n(ℤ)` の元は `ℤⁿ` に全単射で作用する。 -/
theorem mulVec_bijective {n : ℕ} (U : GL (Fin n) ℤ) :
    Function.Bijective (fun x : Fin n → ℤ => (U : Gram n) *ᵥ x) := by
  refine Function.bijective_iff_has_inverse.2
    ⟨fun x => ((U⁻¹ : GL (Fin n) ℤ) : Gram n) *ᵥ x, fun x => ?_, fun x => ?_⟩
  · simp only [Matrix.mulVec_mulVec, ← Units.val_mul, inv_mul_cancel, Units.val_one,
      Matrix.one_mulVec]
  · simp only [Matrix.mulVec_mulVec, ← Units.val_mul, mul_inv_cancel, Units.val_one,
      Matrix.one_mulVec]

/-- `GL_n(ℤ)` の元は剰余類 `F₂ⁿ` にも全単射で作用する。 -/
theorem mulVec_bijective_mod2 {n : ℕ} (U : GL (Fin n) ℤ) :
    Function.Bijective
      (fun c : Coset n => (U : Gram n).map (Int.castRingHom (ZMod 2)) *ᵥ c) := by
  have key : ∀ V W : GL (Fin n) ℤ, V * W = 1 → ∀ c : Coset n,
      (V : Gram n).map (Int.castRingHom (ZMod 2)) *ᵥ
        ((W : Gram n).map (Int.castRingHom (ZMod 2)) *ᵥ c) = c := by
    intro V W h c
    rw [Matrix.mulVec_mulVec, ← Matrix.map_mul, ← Units.val_mul, h]
    simp
  exact Function.bijective_iff_has_inverse.2
    ⟨fun c => ((U⁻¹ : GL (Fin n) ℤ) : Gram n).map (Int.castRingHom (ZMod 2)) *ᵥ c,
      key _ _ (inv_mul_cancel U), key _ _ (mul_inv_cancel U)⟩

/-- フレームの大きさの対応：`k_{G'}(c) = k_G(Ū c)`。 -/
theorem frameSize_transform {n : ℕ} (G : Gram n) (U : GL (Fin n) ℤ) (c : Coset n) :
    frameSize ((U : Gram n)ᵀ * G * (U : Gram n)) c
      = frameSize G (((U : Gram n).map (Int.castRingHom (ZMod 2))) *ᵥ c) := by
  unfold frameSize
  congr 1
  symm
  rw [← Set.ncard_preimage_of_injective_subset_range (mulVec_bijective U).injective
    (by rw [(mulVec_bijective U).surjective.range_eq]; exact Set.subset_univ _)]
  congr 1
  ext x
  simp only [Set.mem_ofPred_eq, Set.mem_preimage, norm_transform, reduce_mulVec]
  exact and_congr_right fun _ => (mulVec_bijective_mod2 U).injective.eq_iff

/-- フレームの分布は同型不変量。 -/
theorem frameDist_of_isometric {n : ℕ} {G G' : Gram n} (h : Isometric G G') :
    frameDist G = frameDist G' := by
  obtain ⟨U, rfl⟩ := h
  funext k
  unfold frameDist
  rw [← Set.ncard_preimage_of_injective_subset_range (mulVec_bijective_mod2 U).injective
    (by rw [(mulVec_bijective_mod2 U).surjective.range_eq]; exact Set.subset_univ _)]
  congr 1
  ext c
  simp only [Set.mem_ofPred_eq, Set.mem_preimage, frameSize_transform]

end Extremal32
