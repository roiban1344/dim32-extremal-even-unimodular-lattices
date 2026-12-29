import Mathlib

/-!
# 二次形式の指標和（§4.2 補題「Walsh 和」の証明の後半）

有限アーベル群 `A`（`L/2L`）上の `ZMod 2` 値の二次形式 `q` と、その極形式 `B`
（`q(a+b) = q(a) + q(b) + B(a,b)`、第1引数について加法的、非退化）について、
`𝓔 = {c | q(c) = 0}` とし、Gauss 和を `G = Σ_c (−1)^{q(c)}` とする。このとき

`2 Σ_{c∈𝓔} (−1)^{B(c,t)} = |A|·[t = 0] + (−1)^{q(t)} G`。

論文では `|A| = 2³²`、`G = 2¹⁶` で `Σ_{c∈𝓔}(−1)^{B(c,t)} = 2³¹[t=0] + 2¹⁵(−1)^{q(t)}`。
`G = 2¹⁶`（符号が `+`）は種の不変量としての Gauss 和で、ここでは仮定のまま。
さらに、ベクトル `x_j` の Walsh 和 `𝓦(c) = Σ_j (−1)^{B(c,x_j)}` の `𝓔` 上の和と二乗和の公式を出す。
-/

namespace Extremal32.CharSum

/-- `(−1)^x`（`x ∈ ZMod 2`）。 -/
def sgn (x : ZMod 2) : ℤ := if x = 0 then 1 else -1

theorem sgn_add (a b : ZMod 2) : sgn (a + b) = sgn a * sgn b := by
  fin_cases a <;> fin_cases b <;> rfl

theorem sgn_zero : sgn 0 = 1 := rfl

theorem indicator_eq (x : ZMod 2) : (if x = 0 then (2 : ℤ) else 0) = 1 + sgn x := by
  fin_cases x <;> rfl

variable {A : Type*} [AddCommGroup A] [Fintype A] [DecidableEq A]
  (q : A → ZMod 2) (B : A → A → ZMod 2)
  (hq : ∀ a b, q (a + b) = q a + q b + B a b)
  (hB : ∀ a a' t, B (a + a') t = B a t + B a' t)
  (hnd : ∀ t, t ≠ 0 → ∃ c, B c t ≠ 0)

include hB hnd in
/-- 指標の直交性：`Σ_c (−1)^{B(c,t)} = |A|·[t = 0]`。 -/
theorem sum_sgn_B (hB0 : ∀ a, B a 0 = 0) (t : A) :
    ∑ c, sgn (B c t) = if t = 0 then (Fintype.card A : ℤ) else 0 := by
  split_ifs with ht
  · subst ht; simp [hB0, sgn_zero]
  · obtain ⟨c0, hc0⟩ := hnd t ht
    have hc0' : B c0 t = 1 := by
      have : ∀ x : ZMod 2, x ≠ 0 → x = 1 := by decide
      exact this _ hc0
    have hshift : ∑ c, sgn (B c t) = ∑ c, sgn (B (c + c0) t) :=
      (Fintype.sum_equiv (Equiv.addRight c0) _ _ (fun _ => rfl)).symm
    have hflip : ∑ c, sgn (B (c + c0) t) = -∑ c, sgn (B c t) := by
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun c _ => ?_
      rw [hB, hc0', sgn_add]; show sgn (B c t) * (-1) = _; ring
    linarith [hshift.trans hflip]

omit [DecidableEq A] in
include hq in
/-- `(−1)^{q(c) + B(c,t)} = (−1)^{q(c+t)} (−1)^{q(t)}`、和をとって `(−1)^{q(t)} G`。 -/
theorem sum_sgn_q_B (t : A) :
    ∑ c, sgn (q c + B c t) = sgn (q t) * ∑ c, sgn (q c) := by
  have : ∀ c, sgn (q c + B c t) = sgn (q t) * sgn (q (c + t)) := by
    intro c
    rw [hq, ← sgn_add]
    congr 1
    have h2 : q t + q t = 0 := CharTwo.add_self_eq_zero _
    calc q c + B c t = q t + q t + (q c + B c t) := by rw [h2, zero_add]
      _ = q t + (q c + q t + B c t) := by ring
  rw [Finset.sum_congr rfl (fun c _ => this c), ← Finset.mul_sum]
  congr 1
  exact Fintype.sum_equiv (Equiv.addRight t) _ _ (fun _ => rfl)

include hq hB hnd in
/-- 主公式：`2 Σ_{q(c)=0} (−1)^{B(c,t)} = |A|·[t=0] + (−1)^{q(t)} G`。 -/
theorem two_mul_sum_E (hB0 : ∀ a, B a 0 = 0) (t : A) :
    2 * ∑ c ∈ Finset.univ.filter (fun c => q c = 0), sgn (B c t)
      = (if t = 0 then (Fintype.card A : ℤ) else 0) + sgn (q t) * ∑ c, sgn (q c) := by
  rw [Finset.mul_sum, Finset.sum_filter]
  have : ∀ c, (if q c = 0 then 2 * sgn (B c t) else 0) = sgn (B c t) + sgn (q c + B c t) := by
    intro c
    rw [sgn_add]
    unfold sgn
    split_ifs <;> simp_all
  rw [Finset.sum_congr rfl (fun c _ => this c), Finset.sum_add_distrib, sum_sgn_B B hB hnd hB0,
    sum_sgn_q_B q B hq]

include hq hB hnd in
/-- Walsh 和 `𝓦(c) = Σ_j (−1)^{B(c,x_j)}` の `𝓔` 上の和。 -/
theorem two_mul_sum_E_walsh (hB0 : ∀ a, B a 0 = 0) {ι : Type*} (s : Finset ι) (x : ι → A) :
    2 * ∑ c ∈ Finset.univ.filter (fun c => q c = 0), ∑ j ∈ s, sgn (B c (x j))
      = ∑ j ∈ s, ((if x j = 0 then (Fintype.card A : ℤ) else 0) + sgn (q (x j)) * ∑ c, sgn (q c)) := by
  rw [Finset.sum_comm, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => two_mul_sum_E q B hq hB hnd hB0 (x j)

include hq hB hnd in
/-- `𝓦(c)²` の `𝓔` 上の和（極形式が第2引数について加法的なとき）。 -/
theorem two_mul_sum_E_walsh_sq (hB0 : ∀ a, B a 0 = 0) (hB' : ∀ c t t', B c (t + t') = B c t + B c t')
    {ι : Type*} (s : Finset ι) (x : ι → A) :
    2 * ∑ c ∈ Finset.univ.filter (fun c => q c = 0), (∑ j ∈ s, sgn (B c (x j))) ^ 2
      = ∑ j ∈ s, ∑ l ∈ s, ((if x j + x l = 0 then (Fintype.card A : ℤ) else 0)
          + sgn (q (x j + x l)) * ∑ c, sgn (q c)) := by
  have : ∀ c, (∑ j ∈ s, sgn (B c (x j))) ^ 2 = ∑ j ∈ s, ∑ l ∈ s, sgn (B c (x j + x l)) := by
    intro c
    rw [sq, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun l _ => ?_
    rw [hB', sgn_add]
  simp_rw [this]
  rw [Finset.sum_comm, Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_comm, Finset.mul_sum]
  exact Finset.sum_congr rfl fun l _ => two_mul_sum_E q B hq hB hnd hB0 (x j + x l)

end Extremal32.CharSum
