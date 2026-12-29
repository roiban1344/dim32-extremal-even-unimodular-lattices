import Mathlib

/-!
# 殻の数え上げの算術（補題 `F_j` と補題「Walsh 和」の計算の部分）

論文 §2.2 の補題（`F₀,…,F₃` の値）と §4.2 の補題（`𝓦(c) = 256k(c) − 288`）の証明のうち、
球面7デザインの等式（Venkov）と数え上げの対応から先の算術を検証する。
デザインの等式の値は、等式の右辺 `|X| r^s Σ_π … / (n(n+2)⋯)` を有理数で計算したもの。
デザインの性質そのもの、ベクトルと剰余類の対応（「8通り」「12通り」）は仮定のまま。
-/

namespace Extremal32.ShellCounts

/-- デザインの等式の右辺（ベクトルの和）：`|X| r^s / (n(n+2)⋯(n+2s-2)) · Σ_π`。 -/
def designRHS (card r : ℚ) (s : ℕ) (pairings : ℚ) : ℚ :=
  card * r ^ s / (∏ i ∈ Finset.range s, (32 + 2 * i : ℚ)) * pairings

/-- 補題 `F_j` の証明で使う右辺の値（最小ベクトル 146,880 本、`r = 4`）。
`u = x`（ノルム4）で `s = 1, 2`、ペアの和はそれぞれ `4`・`3·16`。 -/
theorem design_minimal :
    designRHS 146880 4 1 4 = 73440 ∧ designRHS 146880 4 2 (3 * 16) = 103680 := by
  unfold designRHS; norm_num [Finset.prod_range_succ]

/-- `A₂` の3本組 `(x,x,y,y,z,z)` の、6元の組の15通りのペアへの分け方についての和は96。 -/
theorem pairing_sum_A2 :
    let g : Fin 3 → Fin 3 → ℚ := fun a b => if a = b then 4 else -2
    -- (x,x,y,y,z,z) の15通りのペア分け
    g 0 0 * g 1 1 * g 2 2 + g 0 0 * g 1 2 * g 1 2 * 2 + g 0 1 * g 0 1 * g 2 2 * 2
      + g 0 1 * g 0 2 * g 1 2 * 8 + g 0 2 * g 0 2 * g 1 1 * 2 = 96 := by
  norm_num

/-- 補題 `F_j`：最小ベクトル `x` を固定し、`(x,y) = ±j` となる最小ベクトルの数を `N_j` とする。 -/
theorem N_values (N0 N1 N2 : ℤ) (h1 : N1 + 4 * N2 + 2 * 16 = 73440)
    (h2 : N1 + 16 * N2 + 2 * 256 = 103680) (h0 : N0 + N1 + N2 + 2 = 146880) :
    N0 = 80910 ∧ N1 = 63488 ∧ N2 = 2480 := by omega

/-- `F₁`（ノルム8の直線の数）と `F₂`。 -/
theorem F1_F2 : (4844836800 : ℤ) / 2 = 2422418400 ∧ (146880 * 80910 : ℤ) / 8 = 1485507600 ∧
    (146880 * 80910 : ℤ) % 8 = 0 := by norm_num

/-- `A₂` の3本組の数：`73,440 · (N₂/2) / 6`。 -/
theorem A2_triples : (73440 * (2480 / 2) : ℤ) / 6 = 15177600 ∧ (73440 * (2480 / 2) : ℤ) % 6 = 0 := by
  norm_num

/-- `s = 3` の右辺（直線なので半分）。 -/
theorem design_triple : designRHS 146880 4 3 96 / 2 = 11520 := by
  unfold designRHS; norm_num [Finset.prod_range_succ]

/-- 3本組の外の直線の型ごとの数 `M₂₂₀, M₂₁₁, M₁₁₀`。 -/
theorem M_values (M220 M211 M110 : ℤ) (h3 : 4 * M211 = 11520 - 3 * (16 * 4 * 4))
    (h1 : 8 * M220 + 6 * M211 + 2 * M110 = 3 * 36720 - 3 * 24)
    (h2 : 32 * M220 + 18 * M211 + 2 * M110 = 3 * 51840 - 3 * 288) :
    M211 = 2688 ∧ M220 = 513 ∧ M110 = 44928 := by omega

/-- 直線についての右辺（`s = 1, 2`、ノルム4の `u`）：`36,720` と `51,840`。 -/
theorem design_lines : designRHS 146880 4 1 4 / 2 = 36720 ∧
    designRHS 146880 4 2 (3 * 16) / 2 = 51840 := by
  unfold designRHS; norm_num [Finset.prod_range_succ]

/-- `F₃ = 15,177,600 · M₂₂₀ / 12`。 -/
theorem F3_value : (15177600 * 513 : ℤ) / 12 = 648842400 ∧ (15177600 * 513 : ℤ) % 12 = 0 := by
  norm_num

/-- 補題「Walsh 和」の右辺（ノルム8の `v`、直線なので半分、`s = 1, 2, 3`）。 -/
theorem design_norm8 : designRHS 146880 4 1 8 / 2 = 73440 ∧
    designRHS 146880 4 2 (3 * 64) / 2 = 207360 ∧ designRHS 146880 4 3 (15 * 512) / 2 = 921600 := by
  unfold designRHS; norm_num [Finset.prod_range_succ]

/-- 補題「Walsh 和」：`|(v,x)| = j` の最小直線の数 `n_j` から `𝓦(c) = 256k − 288`。 -/
theorem walsh_of_moments (k n1 n2 n3 n4 W : ℤ) (h4 : n4 = 2 * (k - 1))
    (e1 : n1 + 4 * n2 + 9 * n3 + 16 * n4 = 73440)
    (e2 : n1 + 16 * n2 + 81 * n3 + 256 * n4 = 207360)
    (e3 : n1 + 64 * n2 + 729 * n3 + 4096 * n4 = 921600)
    (hW : W = 73440 - 2 * (n1 + n3)) :
    n1 + n3 = 36864 - 128 * k ∧ n2 = 8128 + 56 * k ∧ W = 256 * k - 288 := by omega

/-- 最小ベクトルの剰余類の Walsh 和 `(N₀ + N₂ + N₄ − N₁)/2 = 9,952`。 -/
theorem walsh_minimal : ((80910 + 2480 + 2 - 63488) : ℤ) / 2 = 9952 := by norm_num

/-- `E₈/2E₈` の二次形式の Gauss 和は `136 − 120 = 2⁴`、4個の直和で `2¹⁶`、
`q = 0` の剰余類は `(2³² + 2¹⁶)/2 = 2³¹ + 2¹⁵` 個。 -/
theorem gauss_E8 : (1 + 135 - 120 : ℤ) = 2 ^ 4 ∧ ((2 : ℤ) ^ 4) ^ 4 = 2 ^ 16 ∧
    ((2 : ℤ) ^ 32 + 2 ^ 16) / 2 = 2 ^ 31 + 2 ^ 15 := by norm_num

/-- 補題「Walsh 和」の最後の照合：`Σ_{c∈𝓔} (𝓦(c)+288)²` は、剰余類 `0`、最小ベクトルの剰余類、
`k(c) ≥ 1` の剰余類の寄与の和にちょうど等しい。 -/
theorem walsh_square_sum :
    let s1 : ℤ := 2 ^ 15 * 73440
    let s2 : ℤ := 2 ^ 31 * 73440 + 2 ^ 15 * 73440 * 9952
    let total := s2 + 2 * 288 * s1 + 288 ^ 2 * (2 ^ 31 + 2 ^ 15)
    total = 361170242371584 ∧
    total = (73440 + 288) ^ 2 + 73440 * (9952 + 288) ^ 2 + 256 ^ 2 * (2422418400 + 2 * 1485507600) := by
  norm_num

/-- 照合の論法：非負の項の和が、そのうち一部の項の和に等しければ、残りの項は0。 -/
theorem eq_zero_of_sum_eq_sum_subset {ι : Type*} {s t : Finset ι} (hts : t ⊆ s) (f : ι → ℤ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (h : ∑ i ∈ s, f i = ∑ i ∈ t, f i) : ∀ i ∈ s, i ∉ t → f i = 0 := by
  classical
  have hsd : ∑ i ∈ s \ t, f i = 0 := by
    have := Finset.sum_sdiff hts (f := f)
    linarith
  intro i hi hit
  exact (Finset.sum_eq_zero_iff_of_nonneg (fun j hj => hf j (Finset.mem_sdiff.1 hj).1)).1 hsd i
    (Finset.mem_sdiff.2 ⟨hi, hit⟩)

end Extremal32.ShellCounts
