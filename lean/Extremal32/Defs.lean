import Mathlib

/-!
# 定義

格子は Gram 行列 `G : Matrix (Fin n) (Fin n) ℤ` で表し、ℤⁿ に内積 `(x, y) = xᵀ G y` を入れたものとみなす。
公開するデータ（各格子の Gram 行列）と同じ形。
-/

namespace Extremal32

open Matrix

/-- n 次の整数 Gram 行列。 -/
abbrev Gram (n : ℕ) := Matrix (Fin n) (Fin n) ℤ

variable {n : ℕ}

/-- 内積 `(x, y) = xᵀ G y`。 -/
def inner (G : Gram n) (x y : Fin n → ℤ) : ℤ := x ⬝ᵥ (G *ᵥ y)

/-- ノルム `(x, x)`。 -/
def norm (G : Gram n) (x : Fin n → ℤ) : ℤ := inner G x x

/-- 偶ユニモジュラー（正定値）：対称、対角が偶数、行列式1、正定値。 -/
def IsEvenUnimodular (G : Gram n) : Prop :=
  G.IsSymm ∧ (∀ i, Even (G i i)) ∧ G.det = 1 ∧ ∀ x, x ≠ 0 → 0 < norm G x

/-- 32次元の極値格子：偶ユニモジュラーで、0 でないベクトルのノルムが4以上。 -/
def IsExtremal32 (G : Gram 32) : Prop :=
  IsEvenUnimodular G ∧ ∀ x, x ≠ 0 → 4 ≤ norm G x

/-- 等長：`U ∈ GL_n(ℤ)` で `Uᵀ G U = G'`。 -/
def Isometric (G G' : Gram n) : Prop :=
  ∃ U : GL (Fin n) ℤ, (U : Gram n)ᵀ * G * U = G'

theorem transform_mul (G : Gram n) (U V : GL (Fin n) ℤ) :
    ((U * V : GL (Fin n) ℤ) : Gram n)ᵀ * G * (U * V : GL (Fin n) ℤ)
      = (V : Gram n)ᵀ * ((U : Gram n)ᵀ * G * U) * V := by
  simp only [Units.val_mul, Matrix.transpose_mul, Matrix.mul_assoc]

theorem transform_inv {G G' : Gram n} (U : GL (Fin n) ℤ) (h : (U : Gram n)ᵀ * G * U = G') :
    ((U⁻¹ : GL (Fin n) ℤ) : Gram n)ᵀ * G' * (U⁻¹ : GL (Fin n) ℤ) = G := by
  rw [← h, ← transform_mul, mul_inv_cancel]
  simp

theorem isometric_refl (G : Gram n) : Isometric G G := ⟨1, by simp⟩

theorem Isometric.symm {G G' : Gram n} : Isometric G G' → Isometric G' G :=
  fun ⟨U, h⟩ => ⟨U⁻¹, transform_inv U h⟩

theorem Isometric.trans {G G' G'' : Gram n} :
    Isometric G G' → Isometric G' G'' → Isometric G G'' :=
  fun ⟨U, h⟩ ⟨V, h'⟩ => ⟨U * V, by rw [transform_mul, h, h']⟩

/-- 自己同型群 `Aut G = {U ∈ GL_n(ℤ) | Uᵀ G U = G}`。 -/
def Aut (G : Gram n) : Subgroup (GL (Fin n) ℤ) where
  carrier := {U | (U : Gram n)ᵀ * G * U = G}
  one_mem' := by simp
  mul_mem' := by
    intro U V hU hV
    simp only [Set.mem_ofPred_eq] at *
    rw [transform_mul, hU, hV]
  inv_mem' := by
    intro U hU
    exact transform_inv U hU

/-! ## 剰余類とフレーム -/

/-- 剰余類 `L/2L ≅ F₂ⁿ`。 -/
abbrev Coset (n : ℕ) := Fin n → ZMod 2

/-- ベクトルの剰余類。 -/
def reduce (x : Fin n → ℤ) : Coset n := fun i => (x i : ZMod 2)

/-- `k(c)`：剰余類 `c` に入るノルム8の直線（符号を除いたベクトル）の数。 -/
noncomputable def frameSize (G : Gram n) (c : Coset n) : ℕ :=
  Set.ncard {x : Fin n → ℤ | norm G x = 8 ∧ reduce x = c} / 2

/-- フレームの分布 `a_k`：`k(c) = k` となる剰余類の数。 -/
noncomputable def frameDist (G : Gram n) (k : ℕ) : ℕ :=
  Set.ncard {c : Coset n | frameSize G c = k}

/-! ## 同型類と質量 -/

/-- 極値格子の Gram 行列の全体。 -/
abbrev ExtremalGram := {G : Gram 32 // IsExtremal32 G}

/-- 等長による同値関係。 -/
def extremalSetoid : Setoid ExtremalGram where
  r G G' := Isometric G.1 G'.1
  iseqv := ⟨fun G => isometric_refl G.1, Isometric.symm, Isometric.trans⟩

/-- 32次元の極値格子の同型類。 -/
abbrev ExtremalClass := Quotient extremalSetoid

/-- 同型類の自己同型群の位数（代表の取り方に依らないことは `Completeness.lean` の補題）。 -/
noncomputable def ExtremalClass.autOrder (c : ExtremalClass) : ℕ := Nat.card (Aut c.out.1)

/-- 質量 `Σ 1/|Aut L|`（同型類の全体で）。同型類が有限個でなければ 0（`finsum` の約束）。 -/
noncomputable def mass : ℚ := ∑ᶠ c : ExtremalClass, (1 : ℚ) / c.autOrder

/-- King [Kin03] による32次元のルートなし偶ユニモジュラー格子の質量（論文の (2.1)）。
形式化しない。完全性の定理では `mass = kingMass` を仮定にする。 -/
def kingMass : ℚ := 1310037331282023326658917 / 238863431761920000

end Extremal32
