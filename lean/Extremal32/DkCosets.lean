import Mathlib

/-!
# `D(R)` の類の最小ノルム（§4.3 命題「フレームと貼り合わせ」(iv) の具体形の `R` の側）

`R = √2 D_k`、`R^# = D_k^#/√2`。`a ∈ R^#` を `w = 2√2 a ∈ ℤ^k`（成分がすべて偶数か、すべて奇数）で表すと
`(a, a) = |w|²/8`、類 `a + R` は `w + 4D_k`。よって `min(a) = min_{d ∈ D_k} |w + 4d|² / 8`。

* 成分がすべて偶数、`w = 2y`：`y` の奇数の成分の個数を `ε` とすると、`ε > 0` なら `min |y + 2d|² = ε`
  （`min(a) = ε/2`）、`ε = 0`、`y = 2z` なら `Σz` が偶数で `0`、奇数で `4`（`min(a) = 2`）
* 成分がすべて奇数（スピノルの類）：`r_i = ±1`、`r_i ≡ w_i (mod 4)` とすると
  `Σr ≡ Σw (mod 8)` なら `min |w + 4d|² = k`（`min(a) = k/8`）、そうでなければ `k + 8`（`min(a) = k/8 + 1`）

計算のコード（`disc.py` の `minreps`）は `R` の Gram 行列から PARI の列挙で同じ値を求めている。
-/

namespace Extremal32.DkCosets

variable {k : ℕ}

theorem nsmul_apply' (n : ℕ) (f : Fin k → ℤ) (i : Fin k) : (n • f) i = (n : ℤ) * f i := by
  simp

/-- `|u|²`。 -/
def nsq (u : Fin k → ℤ) : ℤ := ∑ i, u i ^ 2

/-- `d ∈ D_k`：成分の和が偶数。 -/
def InDk (d : Fin k → ℤ) : Prop := Even (∑ i, d i)

theorem one_le_sq_of_odd {x : ℤ} (hx : Odd x) : 1 ≤ x ^ 2 := by
  have hx0 : x ≠ 0 := by rintro rfl; simp at hx
  have := Int.one_le_abs hx0
  nlinarith [abs_nonneg x, sq_abs x]

/-- 奇数の成分の個数。 -/
def nodd (y : Fin k → ℤ) : ℕ := (Finset.univ.filter fun i => Odd (y i)).card

/-- 下からの評価：`|y + 2d|² ≥ ε`。 -/
theorem nodd_le (y d : Fin k → ℤ) : (nodd y : ℤ) ≤ nsq (y + 2 • d) := by
  unfold nodd nsq
  rw [Finset.card_filter, Nat.cast_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  split_ifs with h
  · simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat, Nat.cast_one]
    exact one_le_sq_of_odd (by rcases h with ⟨m, hm⟩; exact ⟨m + d i, by rw [hm]; ring⟩)
  · simp only [Nat.cast_zero]; positivity

/-- `y + 2d₀` の成分が `y % 2 ∈ {0, 1}` になる `d₀`。 -/
def d0 (y : Fin k → ℤ) : Fin k → ℤ := fun i => -(y i / 2)

theorem add_two_d0 (y : Fin k → ℤ) (i : Fin k) : (y + 2 • d0 y) i = y i % 2 := by
  simp only [d0, Pi.add_apply, nsmul_apply', Nat.cast_ofNat]
  have := Int.mul_ediv_add_emod (y i) 2
  linarith

theorem sq_emod_two (x : ℤ) : (x % 2) ^ 2 = if Odd x then 1 else 0 := by
  rcases Int.emod_two_eq_zero_or_one x with h | h
  · simp [h, Int.odd_iff]
  · simp [h, Int.odd_iff]

theorem nsq_d0 (y : Fin k → ℤ) : nsq (y + 2 • d0 y) = nodd y := by
  unfold nsq nodd
  rw [Finset.card_filter, Nat.cast_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [add_two_d0, sq_emod_two]; split_ifs <;> simp

/-- 成分が偶数の類、`ε > 0`：`min_{d ∈ D_k} |y + 2d|² = ε`。 -/
theorem min_even_pos (y : Fin k → ℤ) (hε : 0 < nodd y) :
    (∀ d, InDk d → (nodd y : ℤ) ≤ nsq (y + 2 • d)) ∧ ∃ d, InDk d ∧ nsq (y + 2 • d) = nodd y := by
  refine ⟨fun d _ => nodd_le y d, ?_⟩
  by_cases hpar : InDk (d0 y)
  · exact ⟨d0 y, hpar, nsq_d0 y⟩
  · obtain ⟨i₀, hi₀⟩ : ∃ i, Odd (y i) := by
      unfold nodd at hε
      obtain ⟨i, hi⟩ := Finset.card_pos.mp hε
      exact ⟨i, (Finset.mem_filter.mp hi).2⟩
    let d := d0 y - Pi.single i₀ 1
    refine ⟨d, ?_, ?_⟩
    · unfold InDk at hpar ⊢
      have : ∑ i, d i = ∑ i, d0 y i - 1 := by
        simp only [d, Pi.sub_apply, Finset.sum_sub_distrib, Finset.sum_pi_single', Finset.mem_univ,
          ite_true]
      rw [this, Int.even_sub_one]; exact hpar
    · have hcoord : ∀ i, (y + 2 • d) i ^ 2 = (y + 2 • d0 y) i ^ 2 := by
        intro i
        have h1 : (y + 2 • d) i = (y + 2 • d0 y) i - 2 * (Pi.single i₀ (1 : ℤ) : Fin k → ℤ) i := by
          simp only [d, Pi.add_apply, Pi.sub_apply, nsmul_apply', Nat.cast_ofNat]; ring
        rw [h1, add_two_d0]
        by_cases hi : i = i₀
        · subst hi
          rw [Int.odd_iff.mp hi₀]; simp
        · simp [hi]
      unfold nsq
      rw [Finset.sum_congr rfl fun i _ => hcoord i]
      exact nsq_d0 y

/-- 成分が偶数の類、`ε = 0`（`y = 2z`）：`Σz` が偶数なら最小は0、奇数なら4。 -/
theorem min_even_zero (z : Fin k → ℤ) (hk : 0 < k) :
    (InDk z → ∃ d, InDk d ∧ nsq (2 • z + 2 • d) = 0) ∧
    (¬ InDk z → (∀ d, InDk d → 4 ≤ nsq (2 • z + 2 • d)) ∧ ∃ d, InDk d ∧ nsq (2 • z + 2 • d) = 4) := by
  refine ⟨fun hz => ⟨-z, ?_, by simp [nsq]⟩, fun hz => ⟨?_, ?_⟩⟩
  · unfold InDk at hz ⊢; simpa [Finset.sum_neg_distrib] using hz
  · intro d hd
    have hne : ∃ i, z i + d i ≠ 0 := by
      by_contra h
      push Not at h
      apply hz
      unfold InDk at hd ⊢
      have : ∑ i, z i = -∑ i, d i := by
        rw [← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun i _ => by linarith [h i]
      rw [this]; exact hd.neg
    obtain ⟨i, hi⟩ := hne
    have h1 : 4 ≤ (2 • z + 2 • d) i ^ 2 := by
      simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat]
      have := Int.one_le_abs hi
      nlinarith [abs_nonneg (z i + d i), sq_abs (z i + d i)]
    calc (4 : ℤ) ≤ (2 • z + 2 • d) i ^ 2 := h1
      _ ≤ nsq (2 • z + 2 • d) := Finset.single_le_sum (f := fun j => (2 • z + 2 • d) j ^ 2)
          (fun j _ => sq_nonneg _) (Finset.mem_univ i)
  · let i₀ : Fin k := ⟨0, hk⟩
    refine ⟨-z + Pi.single i₀ 1, ?_, ?_⟩
    · unfold InDk at hz ⊢
      simp only [Pi.add_apply, Pi.neg_apply]
      rw [Finset.sum_add_distrib, Finset.sum_neg_distrib, Finset.sum_pi_single']
      simp only [Finset.mem_univ, ite_true]
      rw [Int.not_even_iff_odd] at hz
      rcases hz with ⟨m, hm⟩
      exact ⟨-m, by rw [hm]; ring⟩
    · unfold nsq
      have : ∀ j, ((2 • z + 2 • (-z + Pi.single i₀ (1 : ℤ)) : Fin k → ℤ) j) ^ 2 = if j = i₀ then 4 else 0 := by
        intro j
        simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat, Pi.neg_apply, Pi.single_apply]
        split_ifs <;> ring
      rw [Finset.sum_congr rfl fun j _ => this j]; simp

/-- スピノルの類の代表 `r_i = ±1`、`r_i ≡ w_i (mod 4)`。 -/
def rep (w : Fin k → ℤ) : Fin k → ℤ := fun i => if w i % 4 = 1 then 1 else -1

theorem sq_odd_mod8 {x : ℤ} (hx : Odd x) : x ^ 2 % 8 = 1 := by
  obtain ⟨m, rfl⟩ := hx
  have : (2 * m + 1) ^ 2 = 8 * (m * (m + 1) / 2) + 1 := by
    have h2 : 2 ∣ m * (m + 1) := by
      rcases Int.even_or_odd m with ⟨t, ht⟩ | ⟨t, ht⟩ <;> [exact ⟨t * (m + 1), by rw [ht]; ring⟩;
        exact ⟨m * (t + 1), by rw [ht]; ring⟩]
    obtain ⟨c, hc⟩ := h2
    rw [hc, Int.mul_ediv_cancel_left _ (by norm_num : (2 : ℤ) ≠ 0)]
    nlinarith [hc]
  rw [this]; omega

/-- スピノルの類：`|w + 4d|² ≥ k`、`≡ k (mod 8)`、等号は `w + 4d = r` のときだけ。 -/
theorem nsq_odd (w d : Fin k → ℤ) (hw : ∀ i, Odd (w i)) :
    (k : ℤ) ≤ nsq (w + 4 • d) ∧ nsq (w + 4 • d) % 8 = k % 8 := by
  have hodd : ∀ i, Odd ((w + 4 • d) i) := fun i => by
    obtain ⟨m, hm⟩ := hw i
    exact ⟨m + 2 * d i, by simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat, hm]; ring⟩
  constructor
  · unfold nsq
    calc (k : ℤ) = ∑ _i : Fin k, (1 : ℤ) := by simp
      _ ≤ _ := Finset.sum_le_sum fun i _ => one_le_sq_of_odd (hodd i)
  · unfold nsq
    have : ∀ i, (w + 4 • d) i ^ 2 = 8 * ((w + 4 • d) i ^ 2 / 8) + 1 := fun i => by
      have := sq_odd_mod8 (hodd i); omega
    rw [Finset.sum_congr rfl fun i _ => this i, Finset.sum_add_distrib, ← Finset.mul_sum]
    simp

theorem rep_sub_dvd (w : Fin k → ℤ) (hw : ∀ i, Odd (w i)) (i : Fin k) : 4 ∣ rep w i - w i := by
  unfold rep
  have := Int.odd_iff.mp (hw i)
  split_ifs with h <;> omega

/-- `d₁ = (r − w)/4`。 -/
def d1 (w : Fin k → ℤ) : Fin k → ℤ := fun i => (rep w i - w i) / 4

theorem add_four_d1 (w : Fin k → ℤ) (hw : ∀ i, Odd (w i)) : w + 4 • d1 w = rep w := by
  funext i
  simp only [d1, Pi.add_apply, nsmul_apply', Nat.cast_ofNat]
  rw [Int.mul_ediv_cancel' (rep_sub_dvd w hw i)]; ring

theorem nsq_rep (w : Fin k → ℤ) : nsq (rep w) = k := by
  unfold nsq rep
  rw [Finset.sum_congr rfl fun i _ => (show (if w i % 4 = 1 then (1 : ℤ) else -1) ^ 2 = 1 by
    split_ifs <;> norm_num)]
  simp

/-- スピノルの類の最小：`Σr ≡ Σw (mod 8)` なら `k`、そうでなければ `k + 8`。 -/
theorem min_odd (w : Fin k → ℤ) (hw : ∀ i, Odd (w i)) :
    (∑ i, rep w i) % 8 = (∑ i, w i) % 8 →
      ∃ d, InDk d ∧ nsq (w + 4 • d) = k := by
  intro h
  refine ⟨d1 w, ?_, by rw [add_four_d1 w hw, nsq_rep]⟩
  have hsum : ∑ i, rep w i = ∑ i, w i + 4 * ∑ i, d1 w i := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by
      have := congrFun (add_four_d1 w hw) i
      simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat] at this; linarith
  unfold InDk
  rw [Int.even_iff]; omega

theorem min_odd' (w : Fin k → ℤ) (hw : ∀ i, Odd (w i)) (hk : 0 < k) :
    (∑ i, rep w i) % 8 ≠ (∑ i, w i) % 8 →
      (∀ d, InDk d → (k : ℤ) + 8 ≤ nsq (w + 4 • d)) ∧ ∃ d, InDk d ∧ nsq (w + 4 • d) = k + 8 := by
  intro h
  have hsum : ∑ i, rep w i = ∑ i, w i + 4 * ∑ i, d1 w i := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by
      have := congrFun (add_four_d1 w hw) i
      simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat] at this; linarith
  constructor
  · intro d hd
    obtain ⟨hge, hmod⟩ := nsq_odd w d hw
    rcases eq_or_lt_of_le hge with heq | hlt
    · -- 等号なら成分はすべて ±1 で `w + 4d = r`、和の合同に反する
      exfalso; apply h
      have hall : ∀ i, (w + 4 • d) i ^ 2 = 1 := by
        intro i
        by_contra hne
        have hodd : Odd ((w + 4 • d) i) := by
          obtain ⟨m, hm⟩ := hw i
          exact ⟨m + 2 * d i, by simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat, hm]; ring⟩
        have h1 := one_le_sq_of_odd hodd
        have hgt : 1 < (w + 4 • d) i ^ 2 := lt_of_le_of_ne h1 (Ne.symm hne)
        have : (k : ℤ) < nsq (w + 4 • d) := by
          unfold nsq
          calc (k : ℤ) = ∑ _j : Fin k, (1 : ℤ) := by simp
            _ < _ := Finset.sum_lt_sum (fun j _ => one_le_sq_of_odd (by
                obtain ⟨m, hm⟩ := hw j
                exact ⟨m + 2 * d j, by simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat, hm]; ring⟩))
                ⟨i, Finset.mem_univ _, hgt⟩
        omega
      have hr : w + 4 • d = rep w := by
        funext i
        have hsq := hall i
        have hpm : (w + 4 • d) i = 1 ∨ (w + 4 • d) i = -1 := by
          generalize (w + 4 • d) i = x at hsq ⊢
          have : (x - 1) * (x + 1) = 0 := by ring_nf; linarith
          rcases mul_eq_zero.mp this with h | h
          · left; linarith
          · right; linarith
        have hmod4 : (w + 4 • d) i % 4 = w i % 4 := by
          simp only [Pi.add_apply, nsmul_apply', Nat.cast_ofNat]; omega
        unfold rep
        rcases hpm with h1 | h1 <;> rw [h1] at hmod4 ⊢ <;> split_ifs with h2 <;> omega
      have hs : ∑ i, (w + 4 • d) i = ∑ i, w i + 4 * ∑ i, d i := by
        rw [Finset.mul_sum, ← Finset.sum_add_distrib]; rfl
      rw [← hr, hs]
      unfold InDk at hd; rw [Int.even_iff] at hd; omega
    · have : (k : ℤ) + 8 ≤ nsq (w + 4 • d) := by omega
      exact this
  · let i₀ : Fin k := ⟨0, hk⟩
    let d := d1 w - Pi.single i₀ (rep w i₀)
    have hr0 : rep w i₀ = 1 ∨ rep w i₀ = -1 := by unfold rep; split_ifs <;> simp
    refine ⟨d, ?_, ?_⟩
    · unfold InDk
      have : ∑ i, d i = ∑ i, d1 w i - rep w i₀ := by
        simp only [d, Pi.sub_apply, Finset.sum_sub_distrib, Finset.sum_pi_single', Finset.mem_univ,
          ite_true]
      rw [this, Int.even_iff]
      rcases hr0 with hr | hr <;> rw [hr] <;> omega
    · have hcoord : ∀ i, (w + 4 • d) i ^ 2 = rep w i ^ 2 + if i = i₀ then 8 else 0 := by
        intro i
        have h1 : (w + 4 • d) i = rep w i - 4 * (Pi.single i₀ (rep w i₀) : Fin k → ℤ) i := by
          have := congrFun (add_four_d1 w hw) i
          simp only [d, Pi.add_apply, Pi.sub_apply, nsmul_apply', Nat.cast_ofNat] at this ⊢
          linarith
        rw [h1]
        by_cases hi : i = i₀
        · rw [hi]
          rcases hr0 with hr | hr <;> simp [hr]
        · simp [hi]
      unfold nsq
      rw [Finset.sum_congr rfl fun i _ => hcoord i, Finset.sum_add_distrib]
      have := nsq_rep w; unfold nsq at this
      rw [this]; simp

end Extremal32.DkCosets
