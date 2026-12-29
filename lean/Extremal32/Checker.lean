import Extremal32.Theta

/-!
# E：Gram 行列の検査器の正しさ（命題の固定と、LDLᵀ の証明書の部分）

検査 1（`verify/extremal.c`）は、各 Gram 行列 `G` について
対称・対角が偶数・正定値・`det G = 1`・ノルム2以下の0でないベクトルがない、を確かめる。
C の実装は Bareiss 法で首座小行列式を求め（Sylvester の判定法）、Fincke–Pohst の列挙で短いベクトルを探す。

Lean では同じ判定を、証明書を検査する形に分ける。
* LDLᵀ 分解 `G = L D Lᵀ`（`L` は対角が1の下三角、`D = diag d`、有理数）を検査すれば、
  `det G = ∏ dᵢ`（`ldl_det`）、すべての `dᵢ > 0` なら正定値（`ldl_posDef`）。分解の求め方の正しさは要らない
* 短いベクトルの列挙：`y = Lᵀx` で `(x,x) = Σ dᵢ yᵢ²`。後ろの座標から、残りの予算に収まる整数だけを試す。
  列挙が何も返さなければノルム `B` 以下の0でないベクトルはない（仕様 `ShortVectorsSpec`、`short_spec`）
* 全体：`check G = true` なら `IsExtremal32 G`（`check_correct`）。LDLᵀ は `ldlOf` で求め、正しさは検査するだけ

計算した 11,044,268 個の行列にこの検査器を走らせることは、ここでは扱わない（C の実装と同じ判定かどうかは、
検査器を走らせて出力を照合する別の作業）。
-/

namespace Extremal32.Checker

open Matrix

variable {n : ℕ}

/-- LDLᵀ の証明書。 -/
structure LDL (n : ℕ) where
  L : Matrix (Fin n) (Fin n) ℚ
  d : Fin n → ℚ

/-- 証明書が `G` の分解になっている：`L` は対角が1の下三角で `G = L diag(d) Lᵀ`。 -/
def LDL.Valid (G : Gram n) (c : LDL n) : Prop :=
  (∀ i j, i < j → c.L i j = 0) ∧ (∀ i, c.L i i = 1) ∧
  G.map (Int.cast : ℤ → ℚ) = c.L * diagonal c.d * c.Lᵀ

instance (G : Gram n) (c : LDL n) : Decidable (LDL.Valid G c) := by
  have h0 : DecidableEq (Matrix (Fin n) (Fin n) ℚ) := inferInstanceAs (DecidableEq (Fin n → Fin n → ℚ))
  have h1 : Decidable (∀ i j : Fin n, i < j → c.L i j = 0) :=
    @Fintype.decidableForallFintype _ _ (fun _ => @Fintype.decidableForallFintype _ _
      (fun _ => inferInstance) _) _
  have h2 : Decidable (∀ i : Fin n, c.L i i = 1) := Fintype.decidableForallFintype
  unfold LDL.Valid; exact instDecidableAnd

theorem det_L {c : LDL n} (hlow : ∀ i j, i < j → c.L i j = 0) (hdiag : ∀ i, c.L i i = 1) :
    c.L.det = 1 := by
  have hbt : c.L.BlockTriangular OrderDual.toDual := fun i j hij => hlow i j hij
  rw [Matrix.det_of_isLowerTriangular _ hbt]
  simp [hdiag]

/-- `det G = ∏ dᵢ`。 -/
theorem ldl_det {G : Gram n} {c : LDL n} (h : LDL.Valid G c) : (G.det : ℚ) = ∏ i, c.d i := by
  obtain ⟨hlow, hdiag, hG⟩ := h
  have : (G.det : ℚ) = (G.map (Int.cast : ℤ → ℚ)).det := by
    rw [show (Int.cast : ℤ → ℚ) = ⇑(Int.castRingHom ℚ) from rfl, ← RingHom.mapMatrix_apply,
      ← RingHom.map_det]
  rw [this, hG, det_mul, det_mul, det_transpose, det_L hlow hdiag, det_diagonal]; ring

/-- `(x,x) = Σ dᵢ yᵢ²`、`y = Lᵀx`。 -/
theorem norm_eq_sum {G : Gram n} {c : LDL n} (h : LDL.Valid G c) (x : Fin n → ℤ) :
    (norm G x : ℚ) = ∑ i, c.d i * ((c.Lᵀ *ᵥ (fun j => (x j : ℚ))) i) ^ 2 := by
  obtain ⟨-, -, hG⟩ := h
  set xq : Fin n → ℚ := fun j => (x j : ℚ)
  have h1 : (norm G x : ℚ) = xq ⬝ᵥ (G.map (Int.cast : ℤ → ℚ) *ᵥ xq) := by
    simp only [norm, inner, dotProduct, mulVec, Matrix.map_apply, xq]; push_cast; rfl
  rw [h1, hG, ← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec, ← mulVec_transpose]
  simp only [dotProduct, mulVec_diagonal]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

/-- すべての `dᵢ > 0` なら正定値。 -/
theorem ldl_posDef {G : Gram n} {c : LDL n} (h : LDL.Valid G c) (hd : ∀ i, 0 < c.d i)
    (x : Fin n → ℤ) (hx : x ≠ 0) : 0 < norm G x := by
  have hq := norm_eq_sum h x
  obtain ⟨hlow, hdiag, -⟩ := h
  set y := c.Lᵀ *ᵥ (fun j => (x j : ℚ))
  have hy : y ≠ 0 := by
    intro hy0
    apply hx
    have hdet : IsUnit c.Lᵀ.det := by rw [det_transpose, det_L hlow hdiag]; exact isUnit_one
    have := congrArg (fun v => c.Lᵀ⁻¹ *ᵥ v) hy0
    simp only [y, mulVec_mulVec, nonsing_inv_mul _ hdet, one_mulVec, mulVec_zero] at this
    funext j
    have := congrFun this j
    simp only [Pi.zero_apply, Int.cast_eq_zero] at this
    exact this
  obtain ⟨i, hi⟩ := Function.ne_iff.mp hy
  have hpos : (0 : ℚ) < ∑ i, c.d i * y i ^ 2 := by
    refine lt_of_lt_of_le ?_ (Finset.single_le_sum (f := fun i => c.d i * y i ^ 2)
      (fun j _ => mul_nonneg (hd j).le (sq_nonneg _)) (Finset.mem_univ i))
    exact mul_pos (hd i) (by simpa using pow_pos (abs_pos.mpr hi) 2)
  exact_mod_cast hq ▸ hpos

/-- 列挙の仕様：分解が正しく `dᵢ > 0` なら、ノルム `B` 以下の0でないベクトルはすべて `short c B` に入る。 -/
def ShortVectorsSpec (short : LDL n → ℚ → List (Fin n → ℤ)) : Prop :=
  ∀ (G : Gram n) (c : LDL n) (B : ℚ), LDL.Valid G c → (∀ i, 0 < c.d i) →
    ∀ x : Fin n → ℤ, x ≠ 0 → (norm G x : ℚ) ≤ B → x ∈ short c B

/-- 検査器の健全性：対称・対角が偶数・証明書が正しく `dᵢ > 0`・`∏ dᵢ = 1`・ノルム2以下の短いベクトルなし
⇒ 極値（列挙の仕様を仮定した形）。 -/
theorem check_sound {short : LDL 32 → ℚ → List (Fin 32 → ℤ)} (hspec : ShortVectorsSpec short)
    {G : Gram 32} (c : LDL 32) (hsymm : G.IsSymm) (hdiag : ∀ i, Even (G i i))
    (hc : LDL.Valid G c) (hd : ∀ i, 0 < c.d i) (hprod : ∏ i, c.d i = 1) (hshort : short c 2 = []) :
    IsExtremal32 G := by
  have hdet : G.det = 1 := by have := ldl_det hc; rw [hprod] at this; exact_mod_cast this
  have hEU : IsEvenUnimodular G := ⟨hsymm, hdiag, hdet, ldl_posDef hc hd⟩
  refine (extremal_iff_rootless hEU).mpr fun x hx => ?_
  have hx0 : x ≠ 0 := by rintro rfl; simp [norm, inner] at hx
  have := hspec G c 2 hc hd x hx0 (by rw [hx]; norm_num)
  rw [hshort] at this
  simp at this

/-! ## 短いベクトルの列挙（Fincke–Pohst） -/

/-- `yᵢ = (Lᵀx)ᵢ = Σⱼ L_{ji} xⱼ`。 -/
def yv (c : LDL n) (x : Fin n → ℤ) (i : Fin n) : ℚ := ∑ j, c.L j i * x j

/-- 座標 `i` 以降の部分和 `Σ_{i' ≥ m} d_{i'} y_{i'}²`。 -/
def tail (c : LDL n) (x : Fin n → ℤ) (m : ℕ) : ℚ :=
  ∑ i ∈ Finset.univ.filter (fun i : Fin n => m ≤ (i : ℕ)), c.d i * yv c x i ^ 2

/-- 座標 `i` の中心 `−Σ_{j > i} L_{ji} xⱼ`。 -/
def center (c : LDL n) (x : Fin n → ℤ) (i : Fin n) : ℚ :=
  -∑ j ∈ Finset.univ.filter (fun j : Fin n => i < j), c.L j i * x j

/-- 座標 `i` の候補：`d_i (t − 中心)² ≤ 残りの予算` の整数 `t`。 -/
def candidates (c : LDL n) (B : ℚ) (x : Fin n → ℤ) (i : Fin n) (m : ℕ) : List ℤ :=
  let cen := center c x i
  let rem := B - tail c x m
  let K : ℤ := ⌈rem / c.d i⌉ + 1
  ((List.range ((⌈cen⌉ + K - (⌊cen⌋ - K) + 1).toNat)).map fun k : ℕ => ⌊cen⌋ - K + (k : ℤ)).filter
    fun t => decide (c.d i * (t - cen) ^ 2 ≤ rem)

/-- 後ろの座標から順に決める列挙。`search m x` は座標 `0, …, m−1` を決める。 -/
def search (c : LDL n) (B : ℚ) : ℕ → (Fin n → ℤ) → List (Fin n → ℤ)
  | 0, x => [x]
  | m + 1, x =>
    if h : m < n then
      (candidates c B x ⟨m, h⟩ (m + 1)).flatMap fun t => search c B m (Function.update x ⟨m, h⟩ t)
    else []

/-- 列挙の結果から0を除いたもの。 -/
def short (c : LDL n) (B : ℚ) : List (Fin n → ℤ) :=
  (search c B n 0).filter fun x => decide (x ≠ 0)

section Spec

variable {c : LDL n} (hlow : ∀ i j, i < j → c.L i j = 0) (hdiag : ∀ i, c.L i i = 1)

include hlow hdiag in
theorem yv_eq (x : Fin n → ℤ) (i : Fin n) : yv c x i = x i - center c x i := by
  unfold yv center
  rw [sub_neg_eq_add, ← Finset.sum_filter_add_sum_filter_not Finset.univ (fun j => i < j), add_comm]
  congr 1
  rw [Finset.sum_eq_single_of_mem i (by simp)]
  · rw [hdiag]; ring
  · intro j hj hji
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, not_lt] at hj
    rw [hlow j i (lt_of_le_of_ne hj hji)]; ring

theorem center_congr {x x' : Fin n → ℤ} {i : Fin n} (h : ∀ j, i < j → x j = x' j) :
    center c x i = center c x' i := by
  unfold center
  congr 1
  exact Finset.sum_congr rfl fun j hj => by rw [h j (Finset.mem_filter.mp hj).2]

include hlow hdiag in
theorem yv_congr {x x' : Fin n → ℤ} {i : Fin n} (h : ∀ j, i ≤ j → x j = x' j) :
    yv c x i = yv c x' i := by
  rw [yv_eq hlow hdiag, yv_eq hlow hdiag, h i le_rfl,
    center_congr fun j hj => h j hj.le]

include hlow hdiag in
theorem tail_congr {x x' : Fin n → ℤ} {m : ℕ} (h : ∀ j : Fin n, m ≤ (j : ℕ) → x j = x' j) :
    tail c x m = tail c x' m := by
  unfold tail
  refine Finset.sum_congr rfl fun i hi => ?_
  have hi := (Finset.mem_filter.mp hi).2
  rw [yv_congr hlow hdiag fun j hj => h j (le_trans hi (Fin.le_def.mp hj))]

theorem tail_succ (x : Fin n → ℤ) {m : ℕ} (hm : m < n) :
    tail c x m = c.d ⟨m, hm⟩ * yv c x ⟨m, hm⟩ ^ 2 + tail c x (m + 1) := by
  unfold tail
  have : Finset.univ.filter (fun i : Fin n => m ≤ (i : ℕ))
      = insert ⟨m, hm⟩ (Finset.univ.filter (fun i : Fin n => m + 1 ≤ (i : ℕ))) := by
    ext i
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_insert, Fin.ext_iff]
    omega
  rw [this, Finset.sum_insert (by simp)]

theorem tail_le_tail_zero (hd : ∀ i, 0 < c.d i) (x : Fin n → ℤ) (m : ℕ) : tail c x m ≤ tail c x 0 := by
  unfold tail
  exact Finset.sum_le_sum_of_subset_of_nonneg
    (fun i _ => by simp)
    (fun i _ _ => mul_nonneg (hd i).le (sq_nonneg _))

theorem abs_le_sq_add_one (s : ℚ) : |s| ≤ s ^ 2 + 1 := by
  rcases le_or_gt |s| 1 with h | h
  · nlinarith [sq_nonneg s]
  · have : |s| ≤ |s| ^ 2 := by nlinarith
    rw [sq_abs] at this; linarith

theorem mem_candidates (hd : ∀ i, 0 < c.d i) {B : ℚ} {x : Fin n → ℤ} {i : Fin n} {m : ℕ} {t : ℤ}
    (ht : c.d i * (t - center c x i) ^ 2 ≤ B - tail c x m) : t ∈ candidates c B x i m := by
  unfold candidates
  simp only
  set cen := center c x i
  set rem := B - tail c x m
  set K : ℤ := ⌈rem / c.d i⌉ + 1
  rw [List.mem_filter, List.mem_map]
  refine ⟨?_, by simpa using ht⟩
  have hsq : (t - cen) ^ 2 ≤ rem / c.d i := by
    rw [le_div_iff₀ (hd i)]; linarith
  have habs : |(t : ℚ) - cen| ≤ K := by
    have h1 := abs_le_sq_add_one ((t : ℚ) - cen)
    have h2 : rem / c.d i ≤ (⌈rem / c.d i⌉ : ℚ) := Int.le_ceil _
    simp only [K]; push_cast; linarith
  have hlo : ⌊cen⌋ - K ≤ t := by
    have : (⌊cen⌋ : ℚ) - K ≤ t := by
      have := Int.floor_le cen; have := (abs_le.mp habs).1; linarith
    exact_mod_cast this
  have hhi : t ≤ ⌈cen⌉ + K := by
    have : (t : ℚ) ≤ ⌈cen⌉ + K := by
      have := Int.le_ceil cen; have := (abs_le.mp habs).2; linarith
    exact_mod_cast this
  refine ⟨(t - (⌊cen⌋ - K)).toNat, ?_, ?_⟩
  · rw [List.mem_range]; omega
  · omega

include hlow hdiag in
/-- 列挙は、ノルムが `B` 以下のベクトル `xs` を漏らさない。 -/
theorem mem_search (hd : ∀ i, 0 < c.d i) {B : ℚ} {xs : Fin n → ℤ} (hB : tail c xs 0 ≤ B) :
    ∀ m, m ≤ n → ∀ x : Fin n → ℤ, (∀ j : Fin n, m ≤ (j : ℕ) → x j = xs j) → xs ∈ search c B m x := by
  intro m
  induction m with
  | zero =>
    intro _ x hx
    have : x = xs := funext fun j => hx j (Nat.zero_le _)
    simp [search, this]
  | succ m ih =>
    intro hm x hx
    have hmn : m < n := hm
    simp only [search, hmn, dite_true]
    set i : Fin n := ⟨m, hmn⟩
    rw [List.mem_flatMap]
    refine ⟨xs i, mem_candidates hd ?_, ih (Nat.le_of_succ_le hm) _ ?_⟩
    · have hcen : center c x i = center c xs i :=
        center_congr fun j hj => hx j (by have := Fin.lt_def.mp hj; simp [i] at this; omega)
      have htail : tail c x (m + 1) = tail c xs (m + 1) := tail_congr hlow hdiag hx
      rw [hcen, htail, ← yv_eq hlow hdiag]
      have := tail_succ (c := c) xs hmn
      have := tail_le_tail_zero hd xs m
      linarith
    · intro j hj
      by_cases hji : j = i
      · rw [hji, Function.update_self]
      · rw [Function.update_of_ne hji]
        exact hx j (by
          have : (j : ℕ) ≠ m := fun h => hji (Fin.ext h)
          omega)

end Spec

theorem yv_eq_mulVec (c : LDL n) (x : Fin n → ℤ) (i : Fin n) :
    yv c x i = (c.Lᵀ *ᵥ (fun j => (x j : ℚ))) i := by
  simp [yv, mulVec, dotProduct, transpose_apply]

/-- 列挙 `short` は仕様を満たす。 -/
theorem short_spec : ShortVectorsSpec (n := n) short := by
  intro G c B hc hd x hx hB
  have hn := norm_eq_sum hc x
  obtain ⟨hlow, hdiag, -⟩ := hc
  have htail : tail c x 0 ≤ B := by
    have : tail c x 0 = (norm G x : ℚ) := by
      rw [hn]; unfold tail
      rw [Finset.filter_true_of_mem (fun i _ => Nat.zero_le _)]
      exact Finset.sum_congr rfl fun i _ => by rw [yv_eq_mulVec]
    linarith
  have := mem_search hlow hdiag hd htail n le_rfl 0 (fun j hj => absurd j.2 (by omega))
  unfold short
  rw [List.mem_filter]
  exact ⟨this, by simpa using hx⟩

/-! ## 検査器 -/

/-- LDLᵀ 分解を求める（正しさは証明しない。結果は `LDL.Valid` で検査する）。 -/
def ldlOf (G : Gram n) : LDL n := Id.run do
  let g : ℕ → ℕ → ℚ := fun i j => if h : i < n ∧ j < n then (G ⟨i, h.1⟩ ⟨j, h.2⟩ : ℚ) else 0
  let mut L : Array (Array ℚ) := Array.replicate n (Array.replicate n 0)
  let mut d : Array ℚ := Array.replicate n 0
  for j in List.range n do
    let dj : ℚ := g j j - (List.range j).foldl (fun acc k => acc + ((L.getD j #[]).getD k 0) ^ 2 * d.getD k 0) 0
    d := d.set! j dj
    L := L.set! j ((L.getD j #[]).set! j 1)
    for i in List.range n do
      if j < i then
        let num : ℚ := g i j - (List.range j).foldl (fun acc k => acc + (L.getD i #[]).getD k 0 * (L.getD j #[]).getD k 0 * d.getD k 0) 0
        L := L.set! i ((L.getD i #[]).set! j (if dj = 0 then 0 else num / dj))
  return ⟨Matrix.of fun i j => (L.getD i #[]).getD j 0, fun i => d.getD i 0⟩

/-- 検査器：対称、対角が偶数、`G = L D Lᵀ`、`dᵢ > 0`、`∏ dᵢ = 1`、ノルム2以下の0でないベクトルなし。 -/
def check (G : Gram 32) : Bool :=
  let c := ldlOf G
  decide (G.IsSymm) && decide (∀ i, Even (G i i)) && decide (LDL.Valid G c) &&
    decide (∀ i, 0 < c.d i) && decide (∏ i, c.d i = 1) && (short c 2).isEmpty

/-- 検査器の健全性：`check G = true` なら `G` は32次元の極値格子。 -/
theorem check_correct {G : Gram 32} (h : check G = true) : IsExtremal32 G := by
  simp only [check, Bool.and_eq_true, decide_eq_true_eq, List.isEmpty_iff] at h
  obtain ⟨⟨⟨⟨⟨hs, he⟩, hv⟩, hd⟩, hp⟩, hsh⟩ := h
  exact check_sound short_spec (ldlOf G) hs he hv hd hp hsh

end Extremal32.Checker
