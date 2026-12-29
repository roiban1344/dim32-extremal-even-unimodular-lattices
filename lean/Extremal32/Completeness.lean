import Extremal32.MassCompleteness
import Extremal32.Finiteness
import Extremal32.Fingerprint

/-!
# 完全性の定理（A と B を合わせた形）

一覧 `X`（Gram 行列の有限集合）について、次を仮定する。

* 同型類は有限個で、質量は King の値に等しい（`hfin`、`hKing`。形式化しない文献の結果）。
* `X` の各元は極値格子（`hX`。Gram 行列の検査、候補 E で検証の予定）。
* 各元の `|Aut|` が `aut` に記録した値に等しい（`hAut`。計算の結果）。
* 同型不変量 `fp` の値が互いに異なる（`hinv`、`hfp`）。`fp` にはフレームの分布（B）や公開データの指紋を使う。
* `Σ 1/aut = kingMass`（`hsum`。有理数の計算）。

このとき、すべての極値格子は `X` のどれかと等長。
-/

namespace Extremal32

open Matrix

/-- 自己同型群の位数は等長で変わらない。 -/
theorem card_aut_of_isometric {n : ℕ} {G G' : Gram n} (h : Isometric G G') :
    Nat.card (Aut G) = Nat.card (Aut G') := by
  obtain ⟨U, hU⟩ := h
  have hU' := transform_inv U hU
  -- V ↦ U⁻¹ V U
  refine Nat.card_congr ((MulAut.conj U⁻¹).toEquiv.subtypeEquiv fun V => ?_)
  change (V : Gram n)ᵀ * G * V = G ↔
    ((U⁻¹ * V * U⁻¹⁻¹ : GL (Fin n) ℤ) : Gram n)ᵀ * G' * (U⁻¹ * V * U⁻¹⁻¹ : GL (Fin n) ℤ) = G'
  rw [inv_inv, transform_mul, transform_mul, hU']
  constructor
  · intro h; rw [h, hU]
  · intro h
    have := transform_inv U h
    rw [hU'] at this
    exact this.symm

/-- 偶ユニモジュラー格子の自己同型群は有限：`U` の各列のノルムは `G` の対角成分。 -/
theorem finite_aut {n : ℕ} {G : Gram n} (hG : IsEvenUnimodular G) : Finite (Aut G) := by
  have hfin : (Set.univ.pi fun j => {x : Fin n → ℤ | norm G x = G j j}).Finite :=
    Set.Finite.pi fun j => finite_norm_eq hG (G j j)
  have := hfin.to_subtype
  let f : Aut G → (Set.univ.pi fun j => {x : Fin n → ℤ | norm G x = G j j}) := fun U =>
    ⟨fun j i => (U.1 : Gram n) i j, fun j _ => by
      have h := norm_transform G U.1 (Pi.single j 1)
      have hU : (U.1 : Gram n)ᵀ * G * (U.1 : Gram n) = G := U.2
      rw [hU] at h
      have hc : (U.1 : Gram n) *ᵥ Pi.single j 1 = fun i => (U.1 : Gram n) i j := by
        funext i; simp
      rw [hc] at h
      show norm G _ = G j j
      rw [← h]; simp [norm, inner]⟩
  refine Finite.of_injective f fun U V h => Subtype.ext (Units.ext ?_)
  ext i j
  exact congrFun (congrFun (congrArg Subtype.val h) j) i

/-- 正定値の格子の自己同型群は有限で、位数は正。 -/
theorem card_aut_pos (G : Gram 32) (hG : IsExtremal32 G) : 0 < Nat.card (Aut G) := by
  have := finite_aut hG.1
  exact Nat.card_pos

/-- **完全性の定理**：質量が King の値に一致する一覧は、すべての極値格子を等長を除いて含む。 -/
theorem complete_of_mass {α : Type*} (hfin : Finite ExtremalClass) (hKing : mass = kingMass)
    (X : Finset (Gram 32)) (hX : ∀ G ∈ X, IsExtremal32 G)
    (aut : Gram 32 → ℕ) (hAut : ∀ G ∈ X, Nat.card (Aut G) = aut G)
    (fp : Gram 32 → α) (hinv : ∀ G G', Isometric G G' → fp G = fp G')
    (hfp : ∀ G ∈ X, ∀ G' ∈ X, fp G = fp G' → G = G')
    (hsum : ∑ G ∈ X, (1 : ℚ) / aut G = kingMass) :
    ∀ G', IsExtremal32 G' → ∃ G ∈ X, Isometric G G' := by
  classical
  have : Fintype ExtremalClass := Fintype.ofFinite _
  let cl : ExtremalGram → ExtremalClass := Quotient.mk extremalSetoid
  have hcl : ∀ {A B : ExtremalGram}, cl A = cl B ↔ Isometric A.1 B.1 := Quotient.eq
  let q : X → ExtremalClass := fun G => cl ⟨G.1, hX G.1 G.2⟩
  have hinj : Function.Injective q := fun A B h =>
    Subtype.ext (hfp _ A.2 _ B.2 (hinv _ _ (hcl.1 h)))
  have hw : ∀ G : X, (1 : ℚ) / (q G).autOrder = 1 / aut G.1 := fun G => by
    have h : Isometric (q G).out.1 G.1 := hcl.1 (Quotient.out_eq (q G))
    rw [ExtremalClass.autOrder, card_aut_of_isometric h, hAut _ G.2]
  have huniv : Finset.univ.image q = Finset.univ := by
    refine list_complete_of_mass ExtremalClass.autOrder (fun c => card_aut_pos _ c.out.2) _ ?_
    rw [Finset.sum_image hinj.injOn, Finset.sum_congr rfl (fun G _ => hw G),
      Finset.sum_coe_sort X (fun G => (1 : ℚ) / aut G), hsum, ← hKing, mass,
      finsum_eq_sum_of_fintype]
  intro G' hG'
  obtain ⟨G, _, h⟩ := Finset.mem_image.1 (huniv ▸ Finset.mem_univ (cl ⟨G', hG'⟩))
  exact ⟨G.1, G.2, hcl.1 h⟩

/-- `mass = kingMass` から、同型類が有限個であることが出る：重みはすべて正で、無限個なら
`finsum` の約束で `mass = 0 ≠ kingMass` となる。 -/
theorem finite_extremalClass (hKing : mass = kingMass) : Finite ExtremalClass := by
  by_contra h
  have hinf : (Function.support fun c : ExtremalClass => (1 : ℚ) / c.autOrder).Infinite := by
    have : (Function.support fun c : ExtremalClass => (1 : ℚ) / c.autOrder) = Set.univ := by
      refine Set.eq_univ_of_forall fun c => ?_
      have : (c.autOrder : ℚ) ≠ 0 := by exact_mod_cast (card_aut_pos _ c.out.2).ne'
      exact one_div_ne_zero this
    rw [this]
    exact Set.infinite_univ_iff.2 (not_finite_iff_infinite.1 h)
  have h0 : mass = 0 := finsum_of_infinite_support hinf
  rw [h0] at hKing
  norm_num [kingMass] at hKing

/-- 完全性の定理で、不変量をフレームの分布の関数 `F` としたもの。論文の指紋はフレームの分布の関数なので、
この形に当てはまる。不変性の仮定 `hinv` はフレームの分布が同型不変量であること（B）から、
有限性の仮定 `hfin` は `hKing` から出るので、どちらも要らない。 -/
theorem complete_of_mass_of_frameDist {α : Type*}
    (hKing : mass = kingMass) (X : Finset (Gram 32)) (hX : ∀ G ∈ X, IsExtremal32 G)
    (aut : Gram 32 → ℕ) (hAut : ∀ G ∈ X, Nat.card (Aut G) = aut G) (F : (ℕ → ℕ) → α)
    (hfp : ∀ G ∈ X, ∀ G' ∈ X, F (frameDist G) = F (frameDist G') → G = G')
    (hsum : ∑ G ∈ X, (1 : ℚ) / aut G = kingMass) :
    ∀ G', IsExtremal32 G' → ∃ G ∈ X, Isometric G G' :=
  complete_of_mass (finite_extremalClass hKing) hKing X hX aut hAut (fun G => F (frameDist G))
    (fun _ _ h => congrArg F (frameDist_of_isometric h)) hfp hsum

end Extremal32
