import Mathlib

/-!
# フレームの拡大（§4.3 補題「フレームの拡大」）

`k` 本のフレーム `±v_i`（同じ剰余類のノルム8の直線）について、その剰余類にフレームの外のノルム8の直線があることと、
`φ(τ)`（`τ` は `v₁/2 = √2e₁` の類）がノルム2のベクトルを含むことは同値。

抽象形：`L` は有理数値の対称な双線形形式を持つ空間の部分群で、0 でない元のノルムは4以上。
「`y ∈ C^#` が類 `φ(τ)` に入る」は「`y` がすべての `v_i` に直交し、`v₁/2 + y ∈ L`」と書く
（`R ⊗ ℚ` は `v_i` で張られ、`L_φ` の元は `R^#` と `C^#` の元の和なので、これは論文の条件と同じ）。
-/

namespace Extremal32.FrameExtends

variable {V : Type*} [AddCommGroup V] [Module ℚ V] {B : LinearMap.BilinForm ℚ V} {L : AddSubgroup V}
  (hsymm : ∀ x y, B x y = B y x) (hmin : ∀ v ∈ L, v ≠ 0 → 4 ≤ B v v)

/-- `x - y ∈ 2L`。 -/
def SameCoset (L : AddSubgroup V) (x y : V) : Prop := ∃ z ∈ L, x - y = (2 : ℚ) • z

include hsymm hmin

/-- 同じ剰余類のノルム8のベクトルは、符号を除いて一致するか直交する（有理数値の形）。 -/
theorem orth_of_sameCoset {u v : V} (hv : v ∈ L) (huu : B u u = 8) (hvv : B v v = 8)
    (hc : SameCoset L u v) (h1 : u ≠ v) (h2 : u ≠ -v) : B u v = 0 := by
  obtain ⟨z, hz, hzuv⟩ := hc
  have hw : z + v ∈ L := L.add_mem hz hv
  have hu' : u = (2 : ℚ) • z + v := by rw [← hzuv]; abel
  have hz0 : z ≠ 0 := by rintro rfl; apply h1; simpa [sub_eq_zero] using hzuv
  have hw0 : z + v ≠ 0 := by
    intro h; apply h2
    rw [hu', show z = -v from eq_neg_of_add_eq_zero_left h, smul_neg, two_smul]; abel
  have e1 := hmin z hz hz0
  have e2 := hmin _ hw hw0
  have huv : B u v = 2 * B z v + 8 := by
    rw [hu']; simp [hvv]
  have huu' : B u u = 4 * B z z + 4 * B z v + 8 := by
    rw [hu']; simp [hvv, hsymm v z]; ring
  have hww : B (z + v) (z + v) = B z z + 2 * B z v + 8 := by
    simp [hvv, hsymm v z]; ring
  nlinarith

/-- 補題「フレームの拡大」。 -/
theorem frame_extends_iff {k : ℕ} (v : Fin (k + 1) → V) (hvL : ∀ i, v i ∈ L) (hv8 : ∀ i, B (v i) (v i) = 8)
    (hvc : ∀ i, SameCoset L (v i) (v 0)) :
    (∃ u ∈ L, B u u = 8 ∧ SameCoset L u (v 0) ∧ ∀ i, u ≠ v i ∧ u ≠ -v i) ↔
      ∃ y : V, B y y = 2 ∧ (∀ i, B y (v i) = 0) ∧ (1 / 2 : ℚ) • v 0 + y ∈ L := by
  constructor
  · rintro ⟨u, hu, hu8, hc, hne⟩
    have horth : ∀ i, B u (v i) = 0 := by
      intro i
      refine orth_of_sameCoset hsymm hmin (hvL i) hu8 (hv8 i) ?_ (hne i).1 (hne i).2
      obtain ⟨z, hz, e⟩ := hc
      obtain ⟨z', hz', e'⟩ := hvc i
      exact ⟨z - z', L.sub_mem hz hz', by rw [smul_sub, ← e, ← e']; abel⟩
    refine ⟨(1 / 2 : ℚ) • u, ?_, fun i => ?_, ?_⟩
    · simp [hu8]; norm_num
    · simp [horth i]
    · obtain ⟨z, hz, e⟩ := hc
      have : (1 / 2 : ℚ) • v 0 + (1 / 2 : ℚ) • u = z + v 0 := by
        rw [show u = (2 : ℚ) • z + v 0 by rw [← e]; abel, smul_add, smul_smul]
        norm_num
        rw [← add_assoc, add_comm _ z, add_assoc, ← add_smul]
        norm_num
      rw [this]; exact L.add_mem hz (hvL 0)
  · rintro ⟨y, hy2, horth, hyL⟩
    set m := (1 / 2 : ℚ) • v 0 + y
    have hu : (2 : ℚ) • y = (2 : ℚ) • m - v 0 := by
      simp only [m, smul_add, smul_smul]; norm_num
    refine ⟨(2 : ℚ) • y, ?_, ?_, ?_, fun i => ⟨?_, ?_⟩⟩
    · rw [hu]
      exact L.sub_mem (by rw [two_smul]; exact L.add_mem hyL hyL) (hvL 0)
    · simp [hy2]; norm_num
    · refine ⟨m - v 0, L.sub_mem hyL (hvL 0), ?_⟩
      rw [hu, smul_sub, two_smul ℚ (v 0)]; abel
    · intro h
      have : B y (v i) = 4 := by rw [← h]; simp [hy2]; norm_num
      linarith [horth i]
    · intro h
      have := horth i
      have h' : v i = -((2 : ℚ) • y) := by rw [h, neg_neg]
      have : B y (v i) = -4 := by rw [h']; simp [hy2]; norm_num
      linarith [horth i]

end Extremal32.FrameExtends
