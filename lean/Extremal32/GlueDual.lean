import Extremal32.GlueUnimodular

/-!
# 貼り合わせの逆向きの残り：射影は双対（§4.3 命題「フレームと貼り合わせ」(ii)）

有限次元の `ℚ` ベクトル空間 `V` に非退化な双線形形式 `B`、`V` を張る有限生成の自己双対な格子 `L` を取る。
`F ≤ L` が原始的（`L/F` に捩れがない）なら、`F` 上の任意の整数値の線形汎関数 `λ` は `L` の元 `v` で
`λ = B(v, ·)|_F` と表せる（`exists_rep`）。

`V = V₁ × V₂`、`F = L ∩ V₁` に当てはめ、`λ = B₁(ξ, ·)`（`ξ ∈ F^#`）とすると、`p₁(v)` と `ξ` は `F` 上で同じ汎関数を与え、
`F` が `V₁` を張り `B₁` が非退化なら `p₁(v) = ξ`。つまり `p₁(L) = F^#`（`proj_eq_dual`）。
-/

set_option linter.unusedSectionVars false

namespace Extremal32.GlueDual

open Extremal32.GlueUnimodular

variable {V : Type*} [AddCommGroup V] [Module ℚ V]

instance torsionFree_rat : Module.IsTorsionFree ℤ V :=
  Module.IsTorsionFree.of_smul_eq_zero fun r m h => by
    by_cases hr : r = 0
    · exact Or.inl hr
    · right
      have : (r : ℚ) • m = 0 := by rw [Int.cast_smul_eq_zsmul]; exact h
      exact (smul_eq_zero.mp this).resolve_left (by exact_mod_cast hr)

/-- 原始的な部分格子の上の汎関数は、`L` の元との内積で表せる。 -/
theorem exists_rep [FiniteDimensional ℚ V] (B : LinearMap.BilinForm ℚ V) (hB : B.Nondegenerate)
    (L : Submodule ℤ V) (hfg : L.FG) (hspan : Submodule.span ℚ (L : Set V) = ⊤)
    (hself : ∀ v, v ∈ L ↔ ∀ w ∈ L, IsInt (B v w))
    (F : Submodule ℤ V) (hFL : F ≤ L)
    (hprim : ∀ v ∈ L, ∀ n : ℤ, n ≠ 0 → n • v ∈ F → v ∈ F)
    (lam : F →ₗ[ℤ] ℤ) : ∃ v ∈ L, ∀ f : F, B v f = lam f := by
  have : Module.Finite ℤ L := Module.Finite.iff_fg.mpr hfg
  let Ft : Submodule ℤ L := F.comap L.subtype
  have : Module.IsTorsionFree ℤ (L ⧸ Ft) :=
    Module.IsTorsionFree.of_smul_eq_zero fun r q h => by
      obtain ⟨m, rfl⟩ := Ft.mkQ_surjective q
      by_cases hr : r = 0
      · exact Or.inl hr
      · right
        rw [← map_smul, Submodule.mkQ_apply, Submodule.Quotient.mk_eq_zero] at h
        rw [Submodule.mkQ_apply, Submodule.Quotient.mk_eq_zero]
        exact hprim m.1 m.2 r hr h
  have : Module.Free ℤ (L ⧸ Ft) := Module.free_of_finite_type_torsion_free'
  obtain ⟨s, hs⟩ := Module.projective_lifting_property Ft.mkQ LinearMap.id Ft.mkQ_surjective
  let r : L →ₗ[ℤ] L := LinearMap.id - s ∘ₗ Ft.mkQ
  have hr : ∀ m, r m ∈ Ft := fun m => by
    rw [← Submodule.Quotient.mk_eq_zero, ← Submodule.mkQ_apply]
    have := LinearMap.congr_fun hs (Ft.mkQ m)
    simp only [LinearMap.comp_apply, LinearMap.id_apply, Submodule.mkQ_apply] at this
    simp only [r, LinearMap.sub_apply, LinearMap.id_apply, LinearMap.comp_apply, map_sub,
      Submodule.mkQ_apply, this, sub_self]
  let toF : Ft →ₗ[ℤ] F :=
    { toFun := fun x => ⟨x.1.1, x.2⟩, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl }
  let μ : L →ₗ[ℤ] ℤ := lam ∘ₗ toF ∘ₗ LinearMap.codRestrict Ft r hr
  have hμF : ∀ f : F, μ ⟨f.1, hFL f.2⟩ = lam f := by
    intro f
    have h0 : Ft.mkQ ⟨f.1, hFL f.2⟩ = 0 := by
      rw [Submodule.mkQ_apply, Submodule.Quotient.mk_eq_zero]; exact f.2
    simp only [μ, LinearMap.comp_apply]
    congr 1
    apply Subtype.ext
    simp [toF, r, h0]
  have : Module.Free ℤ L := Module.free_of_finite_type_torsion_free'
  let b := Module.Free.chooseBasis ℤ L
  let bV : Module.Free.ChooseBasisIndex ℤ L → V := fun i => (b i : V)
  have hli : LinearIndependent ℚ bV :=
    (LinearIndependent.iff_fractionRing ℤ ℚ).mp (b.linearIndependent.map' L.subtype (by simp))
  have hsp : ⊤ ≤ Submodule.span ℚ (Set.range bV) := by
    rw [← hspan]
    apply Submodule.span_le.mpr
    intro v hv
    have hv' : (⟨v, hv⟩ : L) ∈ Submodule.span ℤ (Set.range b) := by rw [b.span_eq]; trivial
    have := Submodule.span_le_restrictScalars ℤ ℚ (Set.range bV)
    apply this
    have hmap := Submodule.mem_map_of_mem (f := L.subtype) hv'
    rw [Submodule.map_span, ← Set.range_comp] at hmap
    exact hmap
  let bQ := Module.Basis.mk hli hsp
  let μQ : Module.Dual ℚ V := bQ.constr ℚ fun i => (μ (b i) : ℚ)
  have hμQ : ∀ m : L, μQ m = μ m := by
    intro m
    have : (μQ.restrictScalars ℤ) ∘ₗ L.subtype = (Int.castAddHom ℚ).toIntLinearMap ∘ₗ μ := by
      apply b.ext
      intro i
      simp only [LinearMap.comp_apply, LinearMap.restrictScalars_apply, Submodule.subtype_apply]
      have := bQ.constr_basis ℚ (fun i => (μ (b i) : ℚ)) i
      rw [Module.Basis.mk_apply] at this
      simpa [μQ, bV] using this
    simpa using LinearMap.congr_fun this m
  refine ⟨(B.toDual hB).symm μQ, ?_, fun f => ?_⟩
  · rw [hself]
    intro w hw
    refine ⟨μ ⟨w, hw⟩, ?_⟩
    rw [LinearMap.BilinForm.apply_toDual_symm_apply, hμQ ⟨w, hw⟩]
  · rw [LinearMap.BilinForm.apply_toDual_symm_apply]
    have := hμQ ⟨f.1, hFL f.2⟩
    simp only at this
    rw [this, hμF]

section Product

variable {V₁ V₂ : Type*} [AddCommGroup V₁] [Module ℚ V₁] [AddCommGroup V₂] [Module ℚ V₂]
  [FiniteDimensional ℚ V₁] [FiniteDimensional ℚ V₂]

/-- 直和の形式 `B₁ ⊕ B₂`。 -/
def sumForm (B₁ : LinearMap.BilinForm ℚ V₁) (B₂ : LinearMap.BilinForm ℚ V₂) :
    LinearMap.BilinForm ℚ (V₁ × V₂) :=
  B₁.compl₁₂ (LinearMap.fst ℚ V₁ V₂) (LinearMap.fst ℚ V₁ V₂) +
    B₂.compl₁₂ (LinearMap.snd ℚ V₁ V₂) (LinearMap.snd ℚ V₁ V₂)

theorem sumForm_apply (B₁ : LinearMap.BilinForm ℚ V₁) (B₂ : LinearMap.BilinForm ℚ V₂) (v w : V₁ × V₂) :
    sumForm B₁ B₂ v w = B B₁ B₂ v w := rfl

theorem sumForm_nondegenerate {B₁ : LinearMap.BilinForm ℚ V₁} {B₂ : LinearMap.BilinForm ℚ V₂}
    (h₁ : B₁.Nondegenerate) (h₂ : B₂.Nondegenerate) : (sumForm B₁ B₂).Nondegenerate := by
  constructor
  · intro v hv
    have a := h₁.1 v.1 fun w => by simpa [sumForm] using hv (w, 0)
    have b := h₂.1 v.2 fun w => by simpa [sumForm] using hv (0, w)
    exact Prod.ext a b
  · intro v hv
    have a := h₁.2 v.1 fun w => by simpa [sumForm] using hv (w, 0)
    have b := h₂.2 v.2 fun w => by simpa [sumForm] using hv (0, w)
    exact Prod.ext a b

/-- `p₁(L) = F^#`：自己双対な `L ≤ V₁ × V₂` について、`F = {x | (x,0) ∈ L}` が `V₁` を張り `B₁` が非退化なら、
`F` との内積が整数の `ξ ∈ V₁` には `(ξ, y) ∈ L` となる `y` がある（逆の包含は `L` が整であることから）。 -/
theorem proj_eq_dual {B₁ : LinearMap.BilinForm ℚ V₁} {B₂ : LinearMap.BilinForm ℚ V₂}
    (h₁ : B₁.Nondegenerate) (h₂ : B₂.Nondegenerate)
    (L : Submodule ℤ (V₁ × V₂)) (hfg : L.FG) (hspan : Submodule.span ℚ (L : Set (V₁ × V₂)) = ⊤)
    (hself : ∀ v, v ∈ L ↔ ∀ w ∈ L, IsInt (B B₁ B₂ v w))
    (hFspan : Submodule.span ℚ {x : V₁ | (x, (0 : V₂)) ∈ L} = ⊤)
    (ξ : V₁) (hξ : ∀ x, (x, (0 : V₂)) ∈ L → IsInt (B₁ ξ x)) : ∃ y, (ξ, y) ∈ L := by
  let F : Submodule ℤ (V₁ × V₂) := L ⊓ (LinearMap.snd ℤ V₁ V₂).ker
  have hFL : F ≤ L := inf_le_left
  have hmemF : ∀ v, v ∈ F ↔ v ∈ L ∧ v.2 = 0 := fun v => Iff.rfl
  have hprim : ∀ v ∈ L, ∀ n : ℤ, n ≠ 0 → n • v ∈ F → v ∈ F := by
    intro v hv n hn hnv
    refine (hmemF v).2 ⟨hv, ?_⟩
    have h2 : n • v.2 = 0 := ((hmemF _).1 hnv).2
    have : ((n : ℚ)) • v.2 = 0 := by rw [Int.cast_smul_eq_zsmul]; exact h2
    exact (smul_eq_zero.mp this).resolve_left (by exact_mod_cast hn)
  have hint : ∀ f : F, (⌊B₁ ξ f.1.1⌋ : ℚ) = B₁ ξ f.1.1 := by
    intro f
    have hf := (hmemF _).1 f.2
    obtain ⟨n, hn⟩ := hξ f.1.1 (by rw [← hf.2]; exact hf.1)
    rw [← hn, Int.floor_intCast]
  let lam : F →ₗ[ℤ] ℤ :=
    { toFun := fun f => ⌊B₁ ξ f.1.1⌋
      map_add' := fun f g => by
        change ⌊B₁ ξ (f.1.1 + g.1.1)⌋ = ⌊B₁ ξ f.1.1⌋ + ⌊B₁ ξ g.1.1⌋
        rw [map_add, ← hint f, ← hint g, ← Int.cast_add, Int.floor_intCast, Int.floor_intCast,
          Int.floor_intCast]
      map_smul' := fun n f => by
        change ⌊B₁ ξ (n • f.1.1)⌋ = n • ⌊B₁ ξ f.1.1⌋
        rw [map_zsmul, ← hint f, Int.floor_intCast, ← Int.cast_smul_eq_zsmul ℚ, smul_eq_mul,
          ← Int.cast_mul, Int.floor_intCast, smul_eq_mul] }
  obtain ⟨v, hv, hrep⟩ := exists_rep (sumForm B₁ B₂) (sumForm_nondegenerate h₁ h₂) L hfg hspan
    (by simpa [sumForm_apply] using hself) F hFL hprim lam
  refine ⟨v.2, ?_⟩
  have hx : v.1 = ξ := by
    have hzero : ∀ x ∈ Submodule.span ℚ {x : V₁ | (x, (0 : V₂)) ∈ L}, B₁ (v.1 - ξ) x = 0 := by
      intro x hx
      induction hx using Submodule.span_induction with
      | mem x hx =>
        have := hrep ⟨(x, 0), (hmemF _).2 ⟨hx, rfl⟩⟩
        simp only [sumForm, LinearMap.add_apply, LinearMap.compl₁₂_apply, LinearMap.fst_apply,
          LinearMap.snd_apply, map_zero, add_zero] at this
        rw [map_sub, LinearMap.sub_apply, this]
        exact sub_eq_zero.mpr (hint ⟨(x, 0), (hmemF _).2 ⟨hx, rfl⟩⟩)
      | zero => simp
      | add x y _ _ hx hy => rw [map_add, hx, hy, add_zero]
      | smul a x _ hx => rw [map_smul, hx, smul_zero]
    have := h₁.1 (v.1 - ξ) fun w => hzero w (by rw [hFspan]; trivial)
    exact sub_eq_zero.mp this
  rw [← hx]; exact hv

end Product

end Extremal32.GlueDual
