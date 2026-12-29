import Mathlib

/-!
# 補題「フレームの大きさ」の前半（§2.2）

`L` を偶整格子（`ℚ` 上のベクトル空間 `V` の加法部分群）で、0 でないベクトルのノルムが4以上とする。
ノルム8のベクトル `v₁ ∈ L` に対し `M = {x ∈ L | (x, v₁) ∈ 2ℤ}`、`L' = M ∪ (M + v₁/2)` とおくと
* `L'` は加法について閉じ、整で偶（`integral`、`even`）
* `L'` のルート（ノルム2）は、剰余類 `c = v₁ + 2L` のノルム8のベクトルの半分にちょうど一致する（`root_iff`）

行列式1（`[L : M] = [L' : M] = 2`）と、後半（`L'/2L'` の極大全等方部分空間、SPLAG 表16.7）は扱わない。
-/

namespace Extremal32.FrameSizes

variable {V : Type*} [AddCommGroup V] [Module ℚ V] (B : LinearMap.BilinForm ℚ V) (L : AddSubgroup V)
  (v₁ : V)

/-- 有理数が整数。 -/
def IsInt (q : ℚ) : Prop := ∃ n : ℤ, q = n

/-- `M = {x ∈ L | (x, v₁) ∈ 2ℤ}`。 -/
def M : Set V := {x | x ∈ L ∧ ∃ n : ℤ, B x v₁ = 2 * n}

/-- `L' = M ∪ (M + v₁/2)`。 -/
def L' : Set V := {y | ∃ m ∈ M B L v₁, y = m ∨ y = m + (1 / 2 : ℚ) • v₁}

variable (hsymm : ∀ x y, B x y = B y x)
  (hint : ∀ x ∈ L, ∀ y ∈ L, IsInt (B x y))
  (heven : ∀ x ∈ L, ∃ n : ℤ, B x x = 2 * n)
  (hmin : ∀ x ∈ L, x ≠ 0 → 4 ≤ B x x)
  (hv₁ : v₁ ∈ L) (hv₁8 : B v₁ v₁ = 8)

theorem M_add {x y : V} (hx : x ∈ M B L v₁) (hy : y ∈ M B L v₁) : x + y ∈ M B L v₁ := by
  obtain ⟨hxL, a, ha⟩ := hx; obtain ⟨hyL, b, hb⟩ := hy
  exact ⟨L.add_mem hxL hyL, a + b, by simp [ha, hb]; ring⟩

include hv₁ hv₁8 in
theorem v₁_mem_M : v₁ ∈ M B L v₁ := ⟨hv₁, 4, by rw [hv₁8]; norm_num⟩

theorem M_neg {x : V} (hx : x ∈ M B L v₁) : -x ∈ M B L v₁ := by
  obtain ⟨hxL, a, ha⟩ := hx
  exact ⟨L.neg_mem hxL, -a, by simp [ha]⟩

include hv₁ hv₁8 in
theorem L'_add {x y : V} (hx : x ∈ L' B L v₁) (hy : y ∈ L' B L v₁) : x + y ∈ L' B L v₁ := by
  obtain ⟨m, hm, hx⟩ := hx
  obtain ⟨m', hm', hy⟩ := hy
  have hmm := M_add B L v₁ hm hm'
  rcases hx with hx | hx <;> rcases hy with hy | hy <;> subst x y
  · exact ⟨m + m', hmm, Or.inl rfl⟩
  · exact ⟨m + m', hmm, Or.inr (by module)⟩
  · exact ⟨m + m', hmm, Or.inr (by module)⟩
  · exact ⟨m + m' + v₁, M_add B L v₁ hmm (v₁_mem_M B L v₁ hv₁ hv₁8), Or.inl (by module)⟩

include hv₁ hv₁8 in
theorem L'_neg {x : V} (hx : x ∈ L' B L v₁) : -x ∈ L' B L v₁ := by
  obtain ⟨m, hm, hx | hx⟩ := hx <;> subst x
  · exact ⟨-m, M_neg B L v₁ hm, Or.inl rfl⟩
  · refine ⟨-m + -v₁, M_add B L v₁ (M_neg B L v₁ hm) (M_neg B L v₁ (v₁_mem_M B L v₁ hv₁ hv₁8)),
      Or.inr (by module)⟩

include hsymm hint in
/-- `L'` は整：内積は整数。 -/
theorem integral {x y : V} (hx : x ∈ L' B L v₁) (hy : y ∈ L' B L v₁) (hv₁8 : B v₁ v₁ = 8) :
    IsInt (B x y) := by
  obtain ⟨m, ⟨hmL, a, ha⟩, hx⟩ := hx
  obtain ⟨m', ⟨hm'L, b, hb⟩, hy⟩ := hy
  obtain ⟨c, hc⟩ := hint m hmL m' hm'L
  rcases hx with hx | hx <;> rcases hy with hy | hy <;> subst x y
  · exact ⟨c, hc⟩
  · exact ⟨c + a, by simp [hc, ha]⟩
  · exact ⟨c + b, by simp [hc, hb, hsymm v₁ m']⟩
  · exact ⟨c + a + b + 2, by simp [hc, ha, hb, hsymm v₁ m', hv₁8]; ring⟩

include hsymm heven in
/-- `L'` は偶：ノルムは偶数。 -/
theorem even {x : V} (hx : x ∈ L' B L v₁) (hv₁8 : B v₁ v₁ = 8) : ∃ n : ℤ, B x x = 2 * n := by
  obtain ⟨m, ⟨hmL, a, ha⟩, hx | hx⟩ := hx <;> subst x
  · exact heven m hmL
  · obtain ⟨c, hc⟩ := heven m hmL
    exact ⟨c + a + 1, by simp [hc, ha, hsymm v₁ m, hv₁8]; ring⟩

include hsymm heven hmin in
/-- `L'` のルートは、剰余類 `v₁ + 2L` のノルム8のベクトルの半分にちょうど一致する。 -/
theorem root_iff (hv₁8 : B v₁ v₁ = 8) (y : V) :
    (y ∈ L' B L v₁ ∧ B y y = 2) ↔
      (∃ x ∈ L, (2 : ℚ) • y = v₁ + (2 : ℚ) • x) ∧ B ((2 : ℚ) • y) ((2 : ℚ) • y) = 8 := by
  constructor
  · rintro ⟨⟨m, ⟨hmL, a, ha⟩, hy | hy⟩, hyy⟩ <;> subst y
    · exfalso
      have hm0 : m ≠ 0 := by rintro rfl; simp at hyy
      have := hmin m hmL hm0; linarith
    · refine ⟨⟨m, hmL, by module⟩, ?_⟩
      simp only [map_smul, LinearMap.smul_apply, smul_eq_mul, hyy]; norm_num
  · rintro ⟨⟨x, hxL, hx⟩, hyy⟩
    have hy : y = x + (1 / 2 : ℚ) • v₁ := by
      have : y = (1 / 2 : ℚ) • ((2 : ℚ) • y) := by module
      rw [this, hx]; module
    obtain ⟨c, hc⟩ := heven x hxL
    have hexp : B ((2 : ℚ) • y) ((2 : ℚ) • y) = B v₁ v₁ + 4 * B x v₁ + 4 * B x x := by
      rw [hx]; simp [hsymm v₁ x]; ring
    rw [hyy, hv₁8, hc] at hexp
    refine ⟨⟨x, ⟨hxL, -c, by push_cast; linarith⟩, Or.inr hy⟩, ?_⟩
    have : B ((2 : ℚ) • y) ((2 : ℚ) • y) = 4 * B y y := by
      simp only [map_smul, LinearMap.smul_apply, smul_eq_mul]; ring
    linarith

end Extremal32.FrameSizes
