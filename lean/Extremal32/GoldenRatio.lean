import Extremal32.Defs

/-!
# 位数5の自己同型と黄金比（付録の補題「黄金比」、旧第2論文の補題 7.1）

`τ ∈ Aut G` が位数5（`τ⁵ = 1`）で、0 でない固定ベクトルを持たなければ、
`s = τ + τ⁴ − τ² − τ³` と `Ψ = −(τ² + τ³)` は整数行列で、`s² = 5`、`2Ψ = 1 + s`、`Ψ² = Ψ + 1`、
`s` は自己随伴で `(sx, sx) = 5(x, x)`。また `(x, sy) ≡ (x, y) (mod 2)`。
論文の証明は `ℤ[τ] ≅ ℤ[ζ₅]`（`Φ₅` の既約性）を使うが、ここでは `Φ₅(τ) = 0` から直接示す。
-/

namespace Extremal32

open Matrix

variable {n : ℕ}

/-- 0 でない固定ベクトルがなければ `Φ₅(τ) = 0`。 -/
theorem cyclotomic5_eq_zero {τ : Gram n} (h5 : τ ^ 5 = 1) (hfix : ∀ x, τ *ᵥ x = x → x = 0) :
    τ ^ 4 + τ ^ 3 + τ ^ 2 + τ + 1 = 0 := by
  have key : ∀ x, (τ ^ 4 + τ ^ 3 + τ ^ 2 + τ + 1) *ᵥ x = 0 := by
    intro x
    apply hfix
    rw [Matrix.mulVec_mulVec]
    have : τ * (τ ^ 4 + τ ^ 3 + τ ^ 2 + τ + 1) = τ ^ 4 + τ ^ 3 + τ ^ 2 + τ + 1 := by
      have e : τ * (τ ^ 4 + τ ^ 3 + τ ^ 2 + τ + 1) = τ ^ 5 + τ ^ 4 + τ ^ 3 + τ ^ 2 + τ := by
        simp only [mul_add, mul_one, ← pow_succ', ← sq]
      rw [e, h5]; abel
    rw [this]
  ext i j
  have := congrFun (key (Pi.single j 1)) i
  simpa [Matrix.mulVec_single] using this

/-- `s = τ + τ⁴ − τ² − τ³`。 -/
def goldenS (τ : Gram n) : Gram n := τ + τ ^ 4 - τ ^ 2 - τ ^ 3

/-- `Ψ = −(τ² + τ³)`。 -/
def goldenPsi (τ : Gram n) : Gram n := -(τ ^ 2 + τ ^ 3)

variable {τ : Gram n} (h5 : τ ^ 5 = 1) (hfix : ∀ x, τ *ᵥ x = x → x = 0)
include h5 hfix

/-- `τ` の多項式についての恒等式は、`Φ₅` で割った余りで決まる。 -/
theorem aeval_eq_zero_of_dvd {p : Polynomial ℤ}
    (hp : Polynomial.X ^ 4 + Polynomial.X ^ 3 + Polynomial.X ^ 2 + Polynomial.X + 1 ∣ p) :
    Polynomial.aeval τ p = 0 := by
  obtain ⟨q, rfl⟩ := hp
  rw [map_mul]
  simp [cyclotomic5_eq_zero h5 hfix]

omit h5 hfix in
theorem goldenS_eq : goldenS τ = Polynomial.aeval τ (Polynomial.X + Polynomial.X ^ 4
    - Polynomial.X ^ 2 - Polynomial.X ^ 3 : Polynomial ℤ) := by
  simp [goldenS]

omit h5 hfix in
theorem goldenPsi_eq : goldenPsi τ = Polynomial.aeval τ (-(Polynomial.X ^ 2 + Polynomial.X ^ 3)
    : Polynomial ℤ) := by
  simp [goldenPsi]

/-- `s² = 5`。 -/
theorem goldenS_sq : goldenS τ * goldenS τ = 5 := by
  have h := aeval_eq_zero_of_dvd h5 hfix
    (p := (Polynomial.X + Polynomial.X ^ 4 - Polynomial.X ^ 2 - Polynomial.X ^ 3) *
      (Polynomial.X + Polynomial.X ^ 4 - Polynomial.X ^ 2 - Polynomial.X ^ 3) - 5)
    ⟨Polynomial.X ^ 4 - 3 * Polynomial.X ^ 3 + Polynomial.X ^ 2 + 5 * Polynomial.X - 5, by ring⟩
  rw [map_sub, map_mul, ← goldenS_eq] at h
  have h5' : Polynomial.aeval τ (5 : Polynomial ℤ) = 5 := by
    rw [show (5 : Polynomial ℤ) = Polynomial.C 5 by simp, Polynomial.aeval_C]; simp
  rw [h5'] at h
  exact sub_eq_zero.1 h

/-- `2Ψ = 1 + s`。 -/
theorem two_goldenPsi : 2 * goldenPsi τ = 1 + goldenS τ := by
  have h := aeval_eq_zero_of_dvd h5 hfix
    (p := 2 * (-(Polynomial.X ^ 2 + Polynomial.X ^ 3)) - (1 + (Polynomial.X + Polynomial.X ^ 4
      - Polynomial.X ^ 2 - Polynomial.X ^ 3)))
    ⟨-1, by ring⟩
  rw [map_sub, map_mul, map_add, ← goldenS_eq, ← goldenPsi_eq] at h
  rw [map_one, sub_eq_zero] at h
  rw [← h]
  congr 1
  exact (map_ofNat (Polynomial.aeval τ) 2).symm

/-- `Ψ² = Ψ + 1`。 -/
theorem goldenPsi_sq : goldenPsi τ * goldenPsi τ = goldenPsi τ + 1 := by
  have h := aeval_eq_zero_of_dvd h5 hfix
    (p := (-(Polynomial.X ^ 2 + Polynomial.X ^ 3)) * (-(Polynomial.X ^ 2 + Polynomial.X ^ 3))
      - (-(Polynomial.X ^ 2 + Polynomial.X ^ 3)) - 1)
    ⟨Polynomial.X ^ 2 + Polynomial.X - 1, by ring⟩
  rw [map_sub, map_sub, map_mul, ← goldenPsi_eq] at h
  simp only [map_one] at h
  rw [sub_sub, sub_eq_zero] at h
  rw [h, add_comm]

omit hfix in
/-- `τ` が `G` を保てば、`τᵀ G = G τ⁴`（`τ` の随伴は `τ⁻¹ = τ⁴`）。 -/
theorem transpose_mul_eq {G : Gram n} (hτ : τᵀ * G * τ = G) : τᵀ * G = G * τ ^ 4 := by
  calc τᵀ * G = τᵀ * G * τ ^ 5 := by rw [h5, mul_one]
    _ = τᵀ * G * τ * τ ^ 4 := by rw [pow_succ', Matrix.mul_assoc (τᵀ * G)]
    _ = G * τ ^ 4 := by rw [hτ]

omit hfix in
/-- `s` は自己随伴：`sᵀ G = G s`。 -/
theorem goldenS_selfAdjoint {G : Gram n} (hτ : τᵀ * G * τ = G) :
    (goldenS τ)ᵀ * G = G * goldenS τ := by
  have h1 := transpose_mul_eq h5 hτ
  have hp : ∀ m : ℕ, (τ ^ m)ᵀ * G = G * τ ^ (4 * m) := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      rw [pow_succ, Matrix.transpose_mul, Matrix.mul_assoc, ih, ← Matrix.mul_assoc, h1,
        Matrix.mul_assoc, ← pow_add]
      ring_nf
  have r : ∀ m : ℕ, τ ^ (5 * m) = 1 := fun m => by rw [pow_mul, h5, one_pow]
  have e4 : τ ^ (4 * 4) = τ := by rw [show 4 * 4 = 5 * 3 + 1 by norm_num, pow_add, r, one_mul, pow_one]
  have e2 : τ ^ (4 * 2) = τ ^ 3 := by rw [show 4 * 2 = 5 * 1 + 3 by norm_num, pow_add, r, one_mul]
  have e3 : τ ^ (4 * 3) = τ ^ 2 := by rw [show 4 * 3 = 5 * 2 + 2 by norm_num, pow_add, r, one_mul]
  have e1 : τ ^ (4 * 1) = τ ^ 4 := by norm_num
  have t1 := hp 1; have t2 := hp 2; have t3 := hp 3; have t4 := hp 4
  rw [pow_one] at t1
  rw [e1] at t1; rw [e2] at t2; rw [e3] at t3; rw [e4] at t4
  simp only [goldenS, Matrix.transpose_sub, Matrix.transpose_add, Matrix.sub_mul, Matrix.add_mul,
    Matrix.mul_sub, Matrix.mul_add, t1, t2, t3, t4]
  abel

omit h5 hfix in
/-- 内積の変換：`(x, y)_{UᵀGU} = (Ux, Uy)_G`。 -/
theorem inner_transform (G U : Gram n) (x y : Fin n → ℤ) :
    inner (Uᵀ * G * U) x y = inner G (U *ᵥ x) (U *ᵥ y) := by
  simp only [inner, ← Matrix.mulVec_mulVec]
  rw [Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]

/-- `(sx, sy) = 5 (x, y)`。特に `(sx, sx) = 5(x, x)`。 -/
theorem inner_goldenS {G : Gram n} (hτ : τᵀ * G * τ = G) (x y : Fin n → ℤ) :
    inner G (goldenS τ *ᵥ x) (goldenS τ *ᵥ y) = 5 * inner G x y := by
  rw [← inner_transform, goldenS_selfAdjoint h5 hτ, Matrix.mul_assoc, goldenS_sq h5 hfix]
  unfold inner
  rw [← Matrix.mulVec_mulVec, show (5 : Gram n) *ᵥ y = (5 : ℤ) • y by simp,
    Matrix.mulVec_smul, dotProduct_smul, smul_eq_mul]

/-- `(x, sy) ≡ (x, y) (mod 2)`：`(x, sy) + (x, y) = 2(x, Ψy)`。 -/
theorem inner_goldenS_add {G : Gram n} (x y : Fin n → ℤ) :
    inner G x (goldenS τ *ᵥ y) + inner G x y = 2 * inner G x (goldenPsi τ *ᵥ y) := by
  have h := congrArg (fun M : Gram n => inner G x (M *ᵥ y)) (two_goldenPsi h5 hfix)
  unfold inner at h ⊢
  rw [← Matrix.mulVec_mulVec, show (2 : Gram n) *ᵥ (goldenPsi τ *ᵥ y) = (2 : ℤ) • (goldenPsi τ *ᵥ y)
    by simp, Matrix.mulVec_smul, dotProduct_smul, smul_eq_mul, Matrix.add_mulVec,
    Matrix.one_mulVec, Matrix.mulVec_add, dotProduct_add] at h
  linarith

end Extremal32
