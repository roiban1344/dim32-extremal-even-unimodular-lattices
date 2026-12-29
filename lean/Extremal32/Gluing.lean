import Mathlib

/-!
# 貼り合わせた格子の極値性の判定

§4.3 命題「フレームと貼り合わせ」(iv) と、旧第1論文 補題 4.3・§4.1.3 の判定の、計算によらない部分。

有理数値の対称な正定値の双線形形式 `B` を持つ空間に、互いに直交する部分群 `R`、`C` とその双対 `R^#`、`C^#` があり、
`R^# × C^#` 上の関係 `glue x y`（`φ(x + R) = y + C`）で `L_φ = {x + y | glue x y}` を作る。
`φ` が同型で `φ(0) = 0` であることは、`glue x y` のとき `x ∈ R ↔ y ∈ C` という形でだけ使う。
-/

namespace Extremal32.Gluing

variable {V : Type*} [AddCommGroup V] [Module ℚ V] (B : LinearMap.BilinForm ℚ V)
  (R Rd C Cd : AddSubgroup V) (glue : V → V → Prop)

/-- 貼り合わせた格子 `L_φ = {x + y | x ∈ R^#, y ∈ C^#, φ(x + R) = y + C}`。 -/
def glued : Set V := {v | ∃ x ∈ Rd, ∃ y ∈ Cd, glue x y ∧ v = x + y}

variable {B R Rd C Cd glue}
variable (hpos : ∀ v, v ≠ 0 → 0 < B v v) (horth : ∀ x ∈ Rd, ∀ y ∈ Cd, B x y = 0)
  (hsymm : ∀ x y, B x y = B y x)
  (hRmin : ∀ x ∈ R, x ≠ 0 → 4 ≤ B x x) (hCmin : ∀ y ∈ C, y ≠ 0 → 4 ≤ B y y)
  (hglue : ∀ x ∈ Rd, ∀ y ∈ Cd, glue x y → (x ∈ R ↔ y ∈ C))
include hpos horth hsymm

omit hpos in
theorem norm_add (x y : V) (hx : x ∈ Rd) (hy : y ∈ Cd) : B (x + y) (x + y) = B x x + B y y := by
  have h1 := horth x hx y hy
  have h2 : B y x = 0 := by rw [hsymm]; exact h1
  simp [h1, h2]

omit horth hsymm in
theorem norm_nonneg (v : V) : 0 ≤ B v v := by
  by_cases h : v = 0
  · simp [h]
  · exact (hpos v h).le

include hRmin hCmin hglue

/-- 命題 (iv)：`L_φ` の 0 でないベクトルのノルムがすべて2より大きい ⇔ `R` の外の類 `a` と
その像 `φ(a)` から1つずつ取ったベクトルのノルムの和が、いつも2より大きい（`min(a) + min(φ(a)) > 2`）。 -/
theorem glued_min_gt_two_iff :
    (∀ v ∈ glued Rd Cd glue, v ≠ 0 → 2 < B v v) ↔
      ∀ x ∈ Rd, ∀ y ∈ Cd, glue x y → x ∉ R → 2 < B x x + B y y := by
  constructor
  · intro h x hx y hy hg hxR
    have hne : x + y ≠ 0 := by
      intro h0
      have hxy : x = -y := eq_neg_of_add_eq_zero_left h0
      have : B x x = 0 := by
        have := horth x hx y hy
        rw [hxy] at this ⊢
        simpa using this
      have hx0 : x = 0 := by
        by_contra hx0; exact (hpos x hx0).ne' this
      exact hxR (hx0 ▸ R.zero_mem)
    have := h (x + y) ⟨x, hx, y, hy, hg, rfl⟩ hne
    rwa [norm_add horth hsymm x y hx hy] at this
  · rintro h v ⟨x, hx, y, hy, hg, rfl⟩ hv
    rw [norm_add horth hsymm x y hx hy]
    by_cases hxR : x ∈ R
    · have hyC := (hglue x hx y hy hg).1 hxR
      have hx0 := norm_nonneg hpos x
      have hy0 := norm_nonneg hpos y
      by_cases hx' : x = 0
      · have hy' : y ≠ 0 := by rintro rfl; simp [hx'] at hv
        have := hCmin y hyC hy'
        linarith
      · have := hRmin x hxR hx'
        linarith
    · exact h x hx y hy hg hxR

/-- 偶格子なら「ノルム2のベクトルがない」は上の条件と同じ（命題 (iv) の最後の一文）。 -/
theorem glued_extremal_iff (heven : ∀ v ∈ glued Rd Cd glue, ∃ m : ℤ, B v v = 2 * m) :
    (∀ v ∈ glued Rd Cd glue, B v v ≠ 2) ↔
      ∀ x ∈ Rd, ∀ y ∈ Cd, glue x y → x ∉ R → 2 < B x x + B y y := by
  rw [← glued_min_gt_two_iff hpos horth hsymm hRmin hCmin hglue]
  constructor
  · intro h v hv hv0
    obtain ⟨m, hm⟩ := heven v hv
    have h0 := hpos v hv0
    have h2 := h v hv
    rw [hm] at h0 h2 ⊢
    have hm1 : (1 : ℤ) ≤ m := by
      by_contra hc
      have : m ≤ 0 := by omega
      have : (m : ℚ) ≤ 0 := by exact_mod_cast this
      linarith
    have hm2 : m ≠ 1 := by rintro rfl; norm_num at h2
    have : (2 : ℤ) ≤ m := by omega
    have : (2 : ℚ) ≤ m := by exact_mod_cast this
    linarith
  · intro h v hv h2
    have hv0 : v ≠ 0 := by rintro rfl; simp at h2
    linarith [h v hv hv0]

end Extremal32.Gluing

namespace Extremal32

/-- 旧第1論文 補題 4.3 の算術：`p` が奇数で、`p q ∈ ℤ`、`p² q ∈ 2ℤ` なら `q ∈ (2/p)ℤ`
（`q = (x, x)`、`px ∈ F` で `F` が偶格子のとき）。 -/
theorem mem_two_div_of_odd {p : ℤ} (hp : Odd p) {q : ℚ} {a b : ℤ} (ha : (p : ℚ) * q = a)
    (hb : (p : ℚ) ^ 2 * q = 2 * b) : ∃ c : ℤ, (p : ℚ) * q = 2 * c := by
  have hpa : (p * a : ℚ) = 2 * b := by rw [← ha, ← hb]; ring
  have hpa' : p * a = 2 * b := by exact_mod_cast hpa
  have : Even (p * a) := ⟨b, by rw [hpa']; ring⟩
  obtain ⟨c, hc⟩ := (Int.even_mul.1 this).resolve_left (Int.not_even_iff_odd.2 hp)
  exact ⟨c, by rw [ha, hc]; push_cast; ring⟩

/-- 補題 4.3 の結論の形：`(x,x) + (y,y) = 2`、`(x,x) ∈ (2/p)ℤ` が正、`(y,y) ≥ 2 − 2/p` なら
`(x,x) = 2/p`、`(y,y) = 2 − 2/p`。 -/
theorem norms_of_sum_two {p : ℚ} (hp : 0 < p) {s t : ℚ} {c : ℤ} (hs : p * s = 2 * c) (hs0 : 0 < s)
    (ht : 2 - 2 / p ≤ t) (hst : s + t = 2) : s = 2 / p ∧ t = 2 - 2 / p := by
  have hc : (1 : ℤ) ≤ c := by
    by_contra h
    have : (c : ℚ) ≤ 0 := by exact_mod_cast (by omega : c ≤ 0)
    have : p * s ≤ 0 := by rw [hs]; linarith
    nlinarith
  have hc' : (1 : ℚ) ≤ c := by exact_mod_cast hc
  have hs2 : 2 / p ≤ s := by
    rw [div_le_iff₀ hp]; nlinarith
  constructor <;> linarith

end Extremal32
