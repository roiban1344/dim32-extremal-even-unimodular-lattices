import Mathlib

/-!
# 多重巡回表示からの位数の上界（旧第2論文 補題 2.1）

群 `G` の元 `x₀, …, x_{m−1}` と正の整数 `r_i` が
* `x_i^{r_i} ∈ ⟨x_{i+1}, …, x_{m−1}⟩`
* `x_i⁻¹ x_j x_i ∈ ⟨x_{i+1}, …, x_{m−1}⟩`（`i < j`）

を満たせば `|⟨x_i, …, x_{m−1}⟩| ≤ r_i ⋯ r_{m−1}`。特に `x` が `G` を生成すれば `|G| ≤ r₀ ⋯ r_{m−1}`。

論文の補題は表示 `⟨Σ | 𝓡⟩` の群 `Ĝ` についての主張だが、`Ĝ` の生成元は上の条件を満たすので、
ここでは任意の群で示す（表示の群は特別な場合）。論文の証明と違い、`x_i` が `⟨x_{i+1},…⟩` を正規化する
（両辺の位数が等しい）ことは使わない：`x_i⁻¹ K x_i ⊆ K` の向きだけで、`⟨x_i,…⟩ = {x_i^k h | k < r_i, h ∈ K}` が出る。
-/

namespace Extremal32.Polycyclic

variable {G : Type*} [Group G] (m : ℕ) (x : ℕ → G) (r : ℕ → ℕ)

/-- `⟨x_i, …, x_{m−1}⟩`。 -/
def H (i : ℕ) : Subgroup G := Subgroup.closure (x '' Set.Ico i m)

/-- 生成元の条件から、`x_i` による共役は `K = H (i+1)` を保つ（片方の向き）。 -/
theorem conj_mem {i : ℕ} (hconj : ∀ j, i < j → j < m → (x i)⁻¹ * x j * x i ∈ H m x (i + 1))
    {g : G} (hg : g ∈ H m x (i + 1)) : (x i)⁻¹ * g * x i ∈ H m x (i + 1) := by
  induction hg using Subgroup.closure_induction with
  | mem g hg =>
    obtain ⟨j, hj, rfl⟩ := hg
    exact hconj j (by have := hj.1; omega) hj.2
  | one => simp
  | mul a b _ _ ha hb =>
    have : (x i)⁻¹ * (a * b) * x i = ((x i)⁻¹ * a * x i) * ((x i)⁻¹ * b * x i) := by group
    rw [this]; exact Subgroup.mul_mem _ ha hb
  | inv a _ ha =>
    have : (x i)⁻¹ * a⁻¹ * x i = ((x i)⁻¹ * a * x i)⁻¹ := by group
    rw [this]; exact Subgroup.inv_mem _ ha

theorem conj_pow_mem {i : ℕ} (hconj : ∀ j, i < j → j < m → (x i)⁻¹ * x j * x i ∈ H m x (i + 1))
    {g : G} (hg : g ∈ H m x (i + 1)) (k : ℕ) : (x i ^ k)⁻¹ * g * x i ^ k ∈ H m x (i + 1) := by
  induction k with
  | zero => simpa using hg
  | succ k ih =>
    have : (x i ^ (k + 1))⁻¹ * g * x i ^ (k + 1) = (x i)⁻¹ * ((x i ^ k)⁻¹ * g * x i ^ k) * x i := by
      rw [pow_succ]; group
    rw [this]; exact conj_mem m x hconj ih

theorem H_eq_closure_insert {i : ℕ} (hi : i < m) :
    H m x i = Subgroup.closure (insert (x i) (x '' Set.Ico (i + 1) m)) := by
  unfold H
  congr 1
  rw [← Set.image_insert_eq]
  congr 1
  ext j; simp only [Set.mem_insert_iff, Set.mem_Ico]; omega

/-- 1段の評価：`⟨x_i,…⟩ ⊆ {x_i^k h | k < r_i, h ∈ ⟨x_{i+1},…⟩}`。 -/
theorem mem_pow_mul {i : ℕ} (hi : i < m) (hr : 1 ≤ r i)
    (hpow : x i ^ r i ∈ H m x (i + 1))
    (hconj : ∀ j, i < j → j < m → (x i)⁻¹ * x j * x i ∈ H m x (i + 1))
    {y : G} (hy : y ∈ H m x i) : ∃ k < r i, ∃ h ∈ H m x (i + 1), y = x i ^ k * h := by
  set K := H m x (i + 1)
  have hS : ∀ g ∈ x '' Set.Ico (i + 1) m, g ∈ K := fun g hg => Subgroup.subset_closure hg
  rw [H_eq_closure_insert m x hi] at hy
  induction hy using Subgroup.closure_induction_left with
  | one => exact ⟨0, hr, 1, K.one_mem, by simp⟩
  | mul_left g hg y _ ih =>
    obtain ⟨k, hk, h, hh, rfl⟩ := ih
    rcases hg with rfl | hg
    · by_cases hk' : k + 1 < r i
      · exact ⟨k + 1, hk', h, hh, by rw [pow_succ', mul_assoc]⟩
      · have hk1 : k + 1 = r i := by omega
        refine ⟨0, hr, x i ^ r i * h, K.mul_mem hpow hh, ?_⟩
        rw [← hk1, pow_succ', pow_zero, one_mul, mul_assoc]
    · refine ⟨k, hk, (x i ^ k)⁻¹ * g * x i ^ k * h,
        K.mul_mem (conj_pow_mem m x hconj (hS g hg) k) hh, by group⟩
  | inv_mul_cancel g hg y _ ih =>
    obtain ⟨k, hk, h, hh, rfl⟩ := ih
    rcases hg with rfl | hg
    · rcases Nat.eq_zero_or_pos k with rfl | hk0
      · refine ⟨r i - 1, by omega, (x i ^ r i)⁻¹ * h, K.mul_mem (K.inv_mem hpow) hh, ?_⟩
        have : x i ^ r i = x i ^ (r i - 1) * x i := by rw [← pow_succ]; congr 1; omega
        rw [this]; group
      · refine ⟨k - 1, by omega, h, hh, ?_⟩
        have : x i ^ k = x i * x i ^ (k - 1) := by rw [← pow_succ']; congr 1; omega
        rw [this]; group
    · refine ⟨k, hk, (x i ^ k)⁻¹ * g⁻¹ * x i ^ k * h,
        K.mul_mem (conj_pow_mem m x hconj (K.inv_mem (hS g hg)) k) hh, by group⟩

/-- 補題 2.1：`|⟨x_i, …, x_{m−1}⟩| ≤ r_i ⋯ r_{m−1}`（有限であることも）。 -/
theorem card_H_le (hr : ∀ i < m, 1 ≤ r i)
    (hpow : ∀ i < m, x i ^ r i ∈ H m x (i + 1))
    (hconj : ∀ i j, i < j → j < m → (x i)⁻¹ * x j * x i ∈ H m x (i + 1)) :
    ∀ n i, i + n = m →
      (H m x i : Set G).Finite ∧ Nat.card (H m x i) ≤ ∏ j ∈ Finset.Ico i m, r j := by
  intro n
  induction n with
  | zero =>
    intro i hi
    have : H m x i = ⊥ := by
      unfold H; rw [show Set.Ico i m = ∅ by ext; simp; omega]; simp
    obtain rfl : m = i := by omega
    simp [this]
  | succ n ih =>
    classical
    intro i hi
    have him : i < m := by omega
    obtain ⟨hKf, hKc⟩ := ih (i + 1) (by omega)
    set K := H m x (i + 1)
    let f : ℕ × G → G := fun p => x i ^ p.1 * p.2
    let T : Finset G := (Finset.range (r i) ×ˢ hKf.toFinset).image f
    have hsub : (H m x i : Set G) ⊆ T := by
      intro y hy
      obtain ⟨k, hk, h, hh, rfl⟩ := mem_pow_mul m x r him (hr i him) (hpow i him) (hconj i) hy
      rw [Finset.coe_image]
      exact ⟨(k, h), by simpa [hk] using hh, rfl⟩
    refine ⟨T.finite_toSet.subset hsub, ?_⟩
    change Nat.card (H m x i : Set G) ≤ _
    rw [Nat.card_coe_set_eq]
    calc (H m x i : Set G).ncard ≤ (T : Set G).ncard := Set.ncard_le_ncard hsub T.finite_toSet
      _ = T.card := Set.ncard_coe_finset T
      _ ≤ (Finset.range (r i) ×ˢ hKf.toFinset).card := Finset.card_image_le
      _ = r i * Nat.card K := by
        change _ = r i * Nat.card (K : Set G)
        rw [Finset.card_product, Finset.card_range, Nat.card_coe_set_eq, Set.ncard_eq_toFinset_card _ hKf]
      _ ≤ r i * ∏ j ∈ Finset.Ico (i + 1) m, r j := Nat.mul_le_mul_left _ hKc
      _ = ∏ j ∈ Finset.Ico i m, r j := (Finset.prod_eq_prod_Ico_succ_bot him r).symm

/-- 系：`x` が `G` を生成すれば `G` は有限で `|G| ≤ r₀ ⋯ r_{m−1}`。 -/
theorem card_le_prod (hr : ∀ i < m, 1 ≤ r i)
    (hpow : ∀ i < m, x i ^ r i ∈ H m x (i + 1))
    (hconj : ∀ i j, i < j → j < m → (x i)⁻¹ * x j * x i ∈ H m x (i + 1))
    (hgen : H m x 0 = ⊤) :
    Finite G ∧ Nat.card G ≤ ∏ j ∈ Finset.range m, r j := by
  obtain ⟨hf, hc⟩ := card_H_le m x r hr hpow hconj m 0 (by simp)
  rw [hgen] at hf hc
  rw [Finset.range_eq_Ico]
  refine ⟨?_, ?_⟩
  · rw [Subgroup.coe_top] at hf; exact Set.finite_univ_iff.mp hf
  · rwa [Subgroup.card_top] at hc

end Extremal32.Polycyclic
