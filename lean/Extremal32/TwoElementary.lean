import Extremal32.Gluing

/-!
# 2-elementary の成分の貼り合わせの極値性（旧第1論文 §4.1.3）

対合 `σ ≠ ±1` の成分 `F = L^σ`、`K = L^{-σ}` は 2-elementary（`2F^# ⊆ F`）で、`√2U ⊆ F`（`U` はユニモジュラー、
最小ノルム2以上）を含む。そこから

* `F^#` の0でないベクトルのノルムは1以上（`√2U` の双対は `U/√2 = ½·√2U`）、
* `L_φ` が極値 ⇔ ノルム1のベクトルを含む `F^#/F` の類 `a` で、`φ(a)` もノルム1のベクトルを含むものがない。

ここでは `M = √2U` を「`F^#` の元の2倍が `M` に入り、`M` の0でない元のノルムが4以上」という性質だけで扱う。
-/

namespace Extremal32.Gluing

variable {V : Type*} [AddCommGroup V] [Module ℚ V] {B : LinearMap.BilinForm ℚ V}

/-- `2x ∈ M` で、`M` の0でない元のノルムが4以上なら、`x ≠ 0` のノルムは1以上。 -/
theorem one_le_norm_of_two_mem {M : AddSubgroup V} (hM : ∀ m ∈ M, m ≠ 0 → 4 ≤ B m m)
    {x : V} (hx : (2 : ℚ) • x ∈ M) (hx0 : x ≠ 0) : 1 ≤ B x x := by
  have h2 : (2 : ℚ) • x ≠ 0 := smul_ne_zero two_ne_zero hx0
  have := hM _ hx h2
  simp only [map_smul, LinearMap.smul_apply, smul_eq_mul] at this
  linarith

variable {R Rd C Cd : AddSubgroup V} {glue : V → V → Prop}
  (hpos : ∀ v, v ≠ 0 → 0 < B v v) (horth : ∀ x ∈ Rd, ∀ y ∈ Cd, B x y = 0)
  (hsymm : ∀ x y, B x y = B y x)
  (hRmin : ∀ x ∈ R, x ≠ 0 → 4 ≤ B x x) (hCmin : ∀ y ∈ C, y ≠ 0 → 4 ≤ B y y)
  (hglue : ∀ x ∈ Rd, ∀ y ∈ Cd, glue x y → (x ∈ R ↔ y ∈ C))
  (hR1 : ∀ x ∈ Rd, x ≠ 0 → 1 ≤ B x x) (hC1 : ∀ y ∈ Cd, y ≠ 0 → 1 ≤ B y y)
include hpos horth hsymm hRmin hCmin hglue hR1 hC1

/-- §4.1.3 の判定：偶格子 `L_φ` が極値 ⇔ 両方がノルム1の、貼り合わせの対 `(x, y)`（`x ∉ R`）がない。 -/
theorem glued_extremal_iff_no_norm_one
    (heven : ∀ v ∈ glued Rd Cd glue, ∃ m : ℤ, B v v = 2 * m)
    (hhalfR : ∀ x ∈ Rd, ∃ m : ℤ, B x x = m / 2) (hhalfC : ∀ y ∈ Cd, ∃ m : ℤ, B y y = m / 2) :
    (∀ v ∈ glued Rd Cd glue, B v v ≠ 2) ↔
      ¬ ∃ x ∈ Rd, ∃ y ∈ Cd, glue x y ∧ x ∉ R ∧ B x x = 1 ∧ B y y = 1 := by
  rw [glued_extremal_iff hpos horth hsymm hRmin hCmin hglue heven]
  constructor
  · rintro h ⟨x, hx, y, hy, hg, hxR, h1, h2⟩
    have := h x hx y hy hg hxR
    linarith
  · intro h x hx y hy hg hxR
    have hx0 : x ≠ 0 := by rintro rfl; exact hxR R.zero_mem
    have hyC : y ∉ C := fun hyC => hxR ((hglue x hx y hy hg).2 hyC)
    have hy0 : y ≠ 0 := by rintro rfl; exact hyC C.zero_mem
    have h1 := hR1 x hx hx0
    have h2 := hC1 y hy hy0
    by_contra hle
    push Not at hle
    obtain ⟨a, ha⟩ := hhalfR x hx
    obtain ⟨b, hb⟩ := hhalfC y hy
    rw [ha] at h1 hle; rw [hb] at h2 hle
    have ha2 : (2 : ℚ) ≤ a := by linarith
    have hb2 : (2 : ℚ) ≤ b := by linarith
    have hab : (a : ℚ) + b ≤ 4 := by linarith
    have ha' : a = 2 := by
      have : (a : ℤ) ≤ 2 := by exact_mod_cast (show (a : ℚ) ≤ 2 by linarith)
      have : (2 : ℤ) ≤ a := by exact_mod_cast ha2
      omega
    have hb' : b = 2 := by
      have : (b : ℤ) ≤ 2 := by exact_mod_cast (show (b : ℚ) ≤ 2 by linarith)
      have : (2 : ℤ) ≤ b := by exact_mod_cast hb2
      omega
    exact h ⟨x, hx, y, hy, hg, hxR, by rw [ha, ha']; norm_num, by rw [hb, hb']; norm_num⟩

end Extremal32.Gluing
