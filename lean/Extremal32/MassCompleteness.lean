import Extremal32.Defs

/-!
# A：質量の照合による一覧の完全性（抽象形）

重みが正なら、部分集合の重みの和が全体の和に等しいとき、部分集合は全体である。
格子に載せた形は `Completeness.lean`。
-/

namespace Extremal32

open Finset

/-- 正の重みの有限和：部分集合の和が全体の和に等しければ、部分集合は全体。 -/
theorem eq_of_sum_eq_of_pos {ι : Type*} {s t : Finset ι} (hst : s ⊆ t) (w : ι → ℚ)
    (hw : ∀ i ∈ t, 0 < w i) (h : ∑ i ∈ s, w i = ∑ i ∈ t, w i) : s = t := by
  by_contra hne
  have hss : s ⊂ t := Finset.ssubset_iff_subset_ne.mpr ⟨hst, hne⟩
  obtain ⟨i, hit, his⟩ := Finset.exists_of_ssubset hss
  have := Finset.sum_lt_sum_of_subset hst hit his (hw i hit) (fun j hj _ => (hw j hj).le)
  exact absurd h (ne_of_lt this)

/-- 有限型 `C`（同型類の全体）と正の位数 `aut` について、`Σ_{c∈X} 1/aut c` が全体の和に
等しければ `X` は全体。 -/
theorem list_complete_of_mass {C : Type*} [Fintype C] [DecidableEq C] (aut : C → ℕ)
    (haut : ∀ c, 0 < aut c) (X : Finset C)
    (hmass : ∑ c ∈ X, (1 : ℚ) / aut c = ∑ c : C, (1 : ℚ) / aut c) : X = univ :=
  eq_of_sum_eq_of_pos (subset_univ X) _ (fun c _ => by have := haut c; positivity) hmass

end Extremal32
