import Extremal32.Finiteness

/-!
# C：同じ剰余類のノルム8のベクトル

最小ノルム4の偶格子では、同じ `L/2L` の剰余類に入るノルム8のベクトルは、符号を除いて一致するか
直交する。フレーム（互いに直交するノルム8の直線の組）の定義が意味を持つ根拠。
-/

namespace Extremal32

open Matrix

/-- 抽象形（双線形形式）：証明済み。 -/
theorem norm8_same_coset_orth {L : Type*} [AddCommGroup L] (B : LinearMap.BilinForm ℤ L)
    (hsymm : ∀ x y, B x y = B y x) (hmin : ∀ v, v ≠ 0 → 4 ≤ B v v)
    {x y z : L} (hx : B x x = 8) (hy : B y y = 8) (hz : x - y = 2 • z)
    (hxy : x ≠ y) (hxy' : x ≠ -y) : B x y = 0 := by
  have hz0 : z ≠ 0 := by rintro rfl; apply hxy; simpa [sub_eq_zero] using hz
  set w := z + y with hw
  have hw2 : x + y = 2 • w := by
    rw [hw, smul_add, ← hz]; abel
  have hw0 : w ≠ 0 := by
    rintro h; apply hxy'; rw [h, smul_zero] at hw2; exact eq_neg_of_add_eq_zero_left hw2
  have h1 := hmin z hz0
  have h2 := hmin w hw0
  have ez : B (2 • z) (2 • z) = 16 - 2 * B x y := by
    rw [← hz]; simp [hx, hy, hsymm y x]; ring
  have ew : B (2 • w) (2 • w) = 16 + 2 * B x y := by
    rw [← hw2]; simp [hx, hy, hsymm y x]; ring
  simp only [map_nsmul, LinearMap.smul_apply, nsmul_eq_mul] at ez ew
  push_cast at ez ew
  nlinarith

/-- Gram 行列の内積の双線形形式。 -/
def form {n : ℕ} (G : Gram n) : LinearMap.BilinForm ℤ (Fin n → ℤ) := Matrix.toLinearMap₂' ℤ G

theorem form_apply {n : ℕ} (G : Gram n) (x y : Fin n → ℤ) : form G x y = inner G x y := by
  simp [form, inner, Matrix.toLinearMap₂'_apply']

/-- `reduce x = reduce y` は `x - y ∈ 2ℤⁿ` と同じ。 -/
theorem exists_two_smul_of_reduce_eq {n : ℕ} {x y : Fin n → ℤ} (h : reduce x = reduce y) :
    ∃ z : Fin n → ℤ, x - y = 2 • z := by
  have : ∀ i, ∃ k, x i - y i = 2 * k := fun i => by
    have := (ZMod.intCast_eq_intCast_iff_dvd_sub (y i) (x i) 2).1 (congrFun h i).symm
    exact_mod_cast this
  choose z hz using this
  exact ⟨z, funext fun i => by simp [hz i]⟩

/-- Gram 行列の形。`reduce x = reduce y` は `x - y ∈ 2ℤ³²` と同じ。 -/
theorem norm8_same_coset_orth_gram {G : Gram 32} (hG : IsExtremal32 G)
    {x y : Fin 32 → ℤ} (hx : norm G x = 8) (hy : norm G y = 8) (hc : reduce x = reduce y)
    (hxy : x ≠ y) (hxy' : x ≠ -y) : inner G x y = 0 := by
  obtain ⟨z, hz⟩ := exists_two_smul_of_reduce_eq hc
  rw [← form_apply]
  refine norm8_same_coset_orth (form G) (fun a b => ?_) (fun v hv => ?_) ?_ ?_ hz hxy hxy'
  · rw [form_apply, form_apply, inner_comm hG.1.1]
  · rw [form_apply]; exact hG.2 v hv
  · rw [form_apply]; exact hx
  · rw [form_apply]; exact hy

/-- 互いに直交する、ノルムが 0 でないベクトルは `n` 本以下。 -/
theorem card_le_of_orthogonal {n : ℕ} (G : Gram n) {ι : Type*} [Fintype ι] (v : ι → Fin n → ℤ)
    (h0 : ∀ i, norm G (v i) ≠ 0) (horth : ∀ i j, i ≠ j → inner G (v i) (v j) = 0) :
    Fintype.card ι ≤ n := by
  classical
  have hli : LinearIndependent ℤ v := by
    rw [Fintype.linearIndependent_iff]
    intro g hg j
    have h1 : form G (∑ i, g i • v i) (v j) = 0 := by rw [hg]; simp
    rw [map_sum, LinearMap.sum_apply, Finset.sum_eq_single j] at h1
    · rw [map_smul, LinearMap.smul_apply, form_apply, smul_eq_mul] at h1
      exact (mul_eq_zero.1 h1).resolve_right (h0 j)
    · intro i _ hij
      rw [map_smul, LinearMap.smul_apply, form_apply, horth i j hij, smul_zero]
    · intro h; exact absurd (Finset.mem_univ j) h
  simpa using hli.fintype_card_le_finrank

/-- 剰余類のノルム8の直線は高々32本（互いに直交する0でないベクトルは32次元で高々32本）。
k(c) = 32 は実際に起こる（論文の命題「k_max」、5個の格子）ので、上界は最良。 -/
theorem frameSize_le (G : Gram 32) (hG : IsExtremal32 G) (c : Coset 32) : frameSize G c ≤ 32 := by
  classical
  unfold frameSize
  set S := {x : Fin 32 → ℤ | norm G x = 8 ∧ reduce x = c} with hS
  suffices h : S.ncard ≤ 2 * 32 by omega
  rcases S.finite_or_infinite with hf | hinf
  swap
  · rw [hinf.ncard]; omega
  let T := hf.toFinset
  have hT : ∀ {x}, x ∈ T ↔ norm G x = 8 ∧ reduce x = c := by intro x; simp [T, hS]
  -- 直線 {x, -x} への写像
  let line : (Fin 32 → ℤ) → Finset (Fin 32 → ℤ) := fun x => {x, -x}
  have hline : ∀ {x y}, line x = line y → x = y ∨ x = -y := by
    intro x y h
    have : x ∈ line y := h ▸ (by simp [line])
    simpa [line] using this
  rw [Set.ncard_eq_toFinset_card S hf]
  refine (Finset.card_le_mul_card_image (f := line) T 2 ?_).trans (Nat.mul_le_mul_left 2 ?_)
  · intro a ha
    obtain ⟨x, _, rfl⟩ := Finset.mem_image.1 ha
    refine (Finset.card_le_card (t := {x, -x}) ?_).trans Finset.card_le_two
    intro y hy
    simpa using hline (Finset.mem_filter.1 hy).2
  · have hex : ∀ l : T.image line, ∃ x ∈ T, line x = l := fun l => Finset.mem_image.1 l.2
    choose v hvT hv using hex
    have := card_le_of_orthogonal G v (fun i => by rw [(hT.1 (hvT i)).1]; norm_num) ?_
    · simpa using this
    · intro i j hij
      have hi := hT.1 (hvT i)
      have hj := hT.1 (hvT j)
      refine norm8_same_coset_orth_gram hG hi.1 hj.1 (hi.2.trans hj.2.symm) ?_ ?_
      · intro h; exact hij (Subtype.ext (by rw [← hv i, ← hv j, h]))
      · intro h; exact hij (Subtype.ext (by rw [← hv i, ← hv j, h]; simp [line, Finset.pair_comm]))
end Extremal32
