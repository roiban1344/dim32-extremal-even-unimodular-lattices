import Mathlib

/-!
# 貼り合わせた格子は偶ユニモジュラー（§4.3 命題「フレームと貼り合わせ」(i)）

`V₁`、`V₂` に有理数値の双線形形式 `B₁`、`B₂`、その中の格子 `F`、`Z` と双対 `F^#`、`Z^#` を取る。
判別群の同型 `φ : F^#/F → Z^#/Z` を、加法的な写像 `g : V₁ → V₂` で `φ(x + F) = g(x) + Z` と表す
（`F^#` は自由加群なので、このような持ち上げはいつも取れる）。
`L_φ = {(x, y) | x ∈ F^#, y ∈ Z^#, y − g(x) ∈ Z}` とする。

* `glued_selfDual`：`φ` が判別形式の双線形形式について反等長（`B₁(x,x') + B₂(gx,gx') ∈ ℤ`）で全射なら、
  `L_φ` は `V₁ × V₂` の中で自己双対：`v ∈ L_φ ⇔ ∀ w ∈ L_φ, B(v,w) ∈ ℤ`
* `glued_even`：さらに判別二次形式について反等長（`B₁(x,x) + B₂(gx,gx) ∈ 2ℤ`）で `Z` が偶なら `L_φ` は偶

格子であること・正定値は使わない。使う双対の性質は `F^# = F` の双対、`Z^# = Z` の双対、`Z = Z^#` の双対の3つ。
-/

set_option linter.unusedSectionVars false

namespace Extremal32.GlueUnimodular

/-- 有理数が整数。 -/
def IsInt (q : ℚ) : Prop := ∃ n : ℤ, (n : ℚ) = q

theorem IsInt.add {a b : ℚ} : IsInt a → IsInt b → IsInt (a + b) := by
  rintro ⟨m, rfl⟩ ⟨n, rfl⟩; exact ⟨m + n, by push_cast; ring⟩

theorem IsInt.sub {a b : ℚ} : IsInt a → IsInt b → IsInt (a - b) := by
  rintro ⟨m, rfl⟩ ⟨n, rfl⟩; exact ⟨m - n, by push_cast; ring⟩

theorem IsInt.two_mul {a : ℚ} : IsInt a → IsInt (2 * a) := by
  rintro ⟨m, rfl⟩; exact ⟨2 * m, by push_cast; ring⟩

/-- 有理数が偶数。 -/
def IsEven (q : ℚ) : Prop := ∃ n : ℤ, (2 * n : ℚ) = q

theorem IsEven.add {a b : ℚ} : IsEven a → IsEven b → IsEven (a + b) := by
  rintro ⟨m, rfl⟩ ⟨n, rfl⟩; exact ⟨m + n, by push_cast; ring⟩

variable {V₁ V₂ : Type*} [AddCommGroup V₁] [Module ℚ V₁] [AddCommGroup V₂] [Module ℚ V₂]
  (B₁ : LinearMap.BilinForm ℚ V₁) (B₂ : LinearMap.BilinForm ℚ V₂)
  (F Fd : Set V₁) (Z Zd : Set V₂) (g : V₁ →+ V₂)

/-- `V₁ × V₂` の直和の形式。 -/
def B (v w : V₁ × V₂) : ℚ := B₁ v.1 w.1 + B₂ v.2 w.2

/-- 貼り合わせた格子 `L_φ`。 -/
def glued : Set (V₁ × V₂) := {v | v.1 ∈ Fd ∧ v.2 ∈ Zd ∧ v.2 - g v.1 ∈ Z}

variable {B₁ B₂ F Fd Z Zd g}

/-- 仮定：`F^#`・`Z^#` は双対、`Z` は `Z^#` の双対、`g` は `F^# → Z^#`、`F → Z`、`F^#/F → Z^#/Z` は全射。 -/
structure Hyp (B₁ : LinearMap.BilinForm ℚ V₁) (B₂ : LinearMap.BilinForm ℚ V₂)
    (F Fd : Set V₁) (Z Zd : Set V₂) (g : V₁ →+ V₂) : Prop where
  Fd_iff : ∀ x, x ∈ Fd ↔ ∀ f ∈ F, IsInt (B₁ x f)
  Zd_iff : ∀ y, y ∈ Zd ↔ ∀ z ∈ Z, IsInt (B₂ y z)
  Z_iff : ∀ y, y ∈ Z ↔ ∀ z ∈ Zd, IsInt (B₂ y z)
  F_sub : F ⊆ Fd
  F_zero : (0 : V₁) ∈ F
  Z_zero : (0 : V₂) ∈ Z
  Z_neg : ∀ a ∈ Z, -a ∈ Z
  Z_sub : Z ⊆ Zd
  Zd_sub : ∀ a ∈ Zd, ∀ b ∈ Zd, a - b ∈ Zd
  g_Fd : ∀ x ∈ Fd, g x ∈ Zd
  g_F : ∀ x ∈ F, g x ∈ Z
  surj : ∀ z ∈ Zd, ∃ x ∈ Fd, z - g x ∈ Z
  anti : ∀ x ∈ Fd, ∀ x' ∈ Fd, IsInt (B₁ x x' + B₂ (g x) (g x'))

theorem mem_glued {x : V₁} {y : V₂} : (x, y) ∈ glued Fd Z Zd g ↔ x ∈ Fd ∧ y ∈ Zd ∧ y - g x ∈ Z :=
  Iff.rfl

variable (h : Hyp B₁ B₂ F Fd Z Zd g)
include h

/-- `L_φ` は整：`v, w ∈ L_φ ⇒ B(v,w) ∈ ℤ`。 -/
theorem glued_integral {v w : V₁ × V₂} (hv : v ∈ glued Fd Z Zd g) (hw : w ∈ glued Fd Z Zd g) :
    IsInt (B B₁ B₂ v w) := by
  obtain ⟨x, y⟩ := v; obtain ⟨x', y'⟩ := w
  obtain ⟨hx, hy, hz⟩ := hv; obtain ⟨hx', hy', hz'⟩ := hw
  dsimp only at *
  have e : B B₁ B₂ (x, y) (x', y') = (B₁ x x' + B₂ (g x) (g x')) + B₂ (g x) (y' - g x')
      + B₂ (y - g x) (y' - g x') + B₂ (y - g x) (g x') := by
    simp only [B, map_sub, LinearMap.sub_apply]; ring
  rw [e]
  refine ((((h.anti x hx x' hx').add ?_).add ?_).add ?_)
  · exact (h.Zd_iff _).1 (h.g_Fd x hx) _ hz'
  · exact (h.Z_iff _).1 hz _ (h.Z_sub hz')
  · exact (h.Z_iff _).1 hz _ (h.g_Fd x' hx')

/-- `L_φ` は自己双対（ユニモジュラー）。 -/
theorem glued_selfDual (v : V₁ × V₂) :
    v ∈ glued Fd Z Zd g ↔ ∀ w ∈ glued Fd Z Zd g, IsInt (B B₁ B₂ v w) := by
  refine ⟨fun hv w hw => glued_integral h hv hw, fun hv => ?_⟩
  obtain ⟨x, y⟩ := v
  have hFd0 : (0 : V₁) ∈ Fd := h.F_sub h.F_zero
  have hx : x ∈ Fd := by
    rw [h.Fd_iff]; intro f hf
    have hw : ((f, 0) : V₁ × V₂) ∈ glued Fd Z Zd g := by
      refine ⟨h.F_sub hf, h.Z_sub h.Z_zero, ?_⟩
      simpa using h.Z_neg _ (h.g_F f hf)
    simpa [B] using hv _ hw
  have hy : y ∈ Zd := by
    rw [h.Zd_iff]; intro z hz
    have hw : ((0, z) : V₁ × V₂) ∈ glued Fd Z Zd g := ⟨hFd0, h.Z_sub hz, by simpa using hz⟩
    simpa [B] using hv _ hw
  refine ⟨hx, hy, ?_⟩
  rw [h.Z_iff]; intro z' hz'
  obtain ⟨x', hx', hzx⟩ := h.surj z' hz'
  have hw : ((x', g x') : V₁ × V₂) ∈ glued Fd Z Zd g :=
    ⟨hx', h.g_Fd x' hx', by simpa using h.Z_zero⟩
  have h1 := (hv _ hw).sub (h.anti x hx x' hx')
  have h2 := (h.Zd_iff _).1 (h.Zd_sub _ hy _ (h.g_Fd x hx)) _ hzx
  have e : B₂ (y - g x) z' = (B B₁ B₂ (x, y) (x', g x') - (B₁ x x' + B₂ (g x) (g x')))
      + B₂ (y - g x) (z' - g x') := by
    simp only [B, map_sub, LinearMap.sub_apply]; ring
  rw [e]; exact h1.add h2

/-- `φ` が判別二次形式について反等長で `Z` が偶なら、`L_φ` は偶。 -/
theorem glued_even (hsymm : ∀ a b, B₂ a b = B₂ b a)
    (hZeven : ∀ z ∈ Z, IsEven (B₂ z z))
    (hq : ∀ x ∈ Fd, IsEven (B₁ x x + B₂ (g x) (g x)))
    {v : V₁ × V₂} (hv : v ∈ glued Fd Z Zd g) : IsEven (B B₁ B₂ v v) := by
  obtain ⟨x, y⟩ := v
  obtain ⟨hx, hy, hz⟩ := hv
  dsimp only at *
  have e : B B₁ B₂ (x, y) (x, y) = (B₁ x x + B₂ (g x) (g x)) + 2 * B₂ (y - g x) (g x)
      + B₂ (y - g x) (y - g x) := by
    simp only [B, map_sub, LinearMap.sub_apply]; rw [hsymm (g x) y]; ring
  rw [e]
  obtain ⟨n, hn⟩ := (h.Z_iff _).1 hz _ (h.g_Fd x hx)
  exact ((hq x hx).add ⟨n, by rw [hn]⟩).add (hZeven _ hz)

section Converse

/-! ## 逆向き（(ii) の、射影が双対であること以外の部分）

`V₁ × V₂` の整な部分群 `L` から `F = L ∩ V₁`、`Z = L ∩ V₂`、射影 `p₁(L)`、`p₂(L)` を取ると、
`(x,y) ↦ (x + F ↦ y + Z)` は `p₁(L)/F → p₂(L)/Z` の well-defined な全単射で、判別形式について反等長、
`L` はこの対応の貼り合わせに等しい。`p₁(L) = F^#`、`p₂(L) = Z^#` は（`F` が原始的で `Z = F^⊥` のとき）
階数と行列式の議論が要り、ここでは示さない。 -/

variable (L : AddSubgroup (V₁ × V₂))

/-- 同じ `x + F` の上にある2点は、`y` が `Z` を法として一致（well-defined・単射の両方）。 -/
theorem glue_rel {x x' : V₁} {y y' : V₂} (hv : (x, y) ∈ L) (hw : (x', y') ∈ L) :
    ((x - x', (0 : V₂)) ∈ L ↔ ((0 : V₁), y - y') ∈ L) := by
  have hd : (x - x', y - y') ∈ L := by simpa using L.sub_mem hv hw
  constructor
  · intro h0; simpa using L.sub_mem hd h0
  · intro h0; simpa using L.sub_mem hd h0

/-- `L` が整なら対応は反等長。 -/
theorem glue_anti (hint : ∀ v ∈ L, ∀ w ∈ L, IsInt (B B₁ B₂ v w))
    {x x' : V₁} {y y' : V₂} (hv : (x, y) ∈ L) (hw : (x', y') ∈ L) :
    IsInt (B₁ x x' + B₂ y y') := hint _ hv _ hw

/-- `L` は対応の貼り合わせ：`(x, y)` は、同じ `x` の上の点 `(x, y₀)` があって `(0, y − y₀) ∈ L` なら `L` の元。 -/
theorem mem_of_glue {x : V₁} {y y₀ : V₂} (hv : (x, y₀) ∈ L) (hz : ((0 : V₁), y - y₀) ∈ L) :
    (x, y) ∈ L := by
  simpa using L.add_mem hv hz

end Converse

end Extremal32.GlueUnimodular
