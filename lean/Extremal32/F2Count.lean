import Extremal32.PairCount

/-!
# `F₂` の数え上げ（補題 `F_j` の証明の第3段落の残り）

剰余類 `c` のノルム8のベクトルは `2k(c)` 本（`±` の対）。同じ剰余類のノルム8の順序対 `(v, w)`、`w ≠ ±v` は
`Σ_c 2k(c)(2k(c) − 2) = 8 Σ_c (k(c) choose 2) = 8F₂` 個。`ncard_norm8Pairs` と合わせると、
`8F₂` は直交する最小ベクトルの順序対の数に等しい（論文の `F₂ = 146,880 · N₀ / 8`）。
-/

namespace Extremal32

open Matrix

variable {G : Gram 32}

/-- 剰余類 `c` のノルム8のベクトルの集合（有限集合）。 -/
noncomputable def norm8In (hG : IsExtremal32 G) (c : Coset 32) : Finset (Fin 32 → ℤ) :=
  (Set.Finite.subset (finite_norm_eq hG.1 8) (t := {x | norm G x = 8 ∧ reduce x = c})
    (fun _ hx => hx.1)).toFinset

theorem mem_norm8In (hG : IsExtremal32 G) {c : Coset 32} {x : Fin 32 → ℤ} :
    x ∈ norm8In hG c ↔ norm G x = 8 ∧ reduce x = c := by
  simp [norm8In]

theorem norm_neg' (x : Fin 32 → ℤ) : norm G (-x) = norm G x := by
  simp [norm, inner, Matrix.mulVec_neg]

theorem reduce_neg (x : Fin 32 → ℤ) : reduce (-x) = reduce x := by
  funext i; simp [reduce, ZMod.neg_eq_self_mod_two]

/-- 剰余類のノルム8のベクトルは `2k(c)` 本。 -/
theorem card_norm8In (hG : IsExtremal32 G) (c : Coset 32) :
    (norm8In hG c).card = 2 * frameSize G c := by
  classical
  let line : (Fin 32 → ℤ) → Finset (Fin 32 → ℤ) := fun x => {x, -x}
  have hfib : ∀ b ∈ (norm8In hG c).image line,
      ((norm8In hG c).filter (fun a => line a = b)).card = 2 := by
    intro b hb
    obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hb
    have hx' := (mem_norm8In hG).1 hx
    have hne : x ≠ -x := by
      intro h
      have : x = 0 := by
        funext i; have := congrFun h i; simp only [Pi.neg_apply] at this; simp only [Pi.zero_apply]; omega
      rw [this] at hx'; simp [norm, inner] at hx'
    have : (norm8In hG c).filter (fun a => line a = line x) = {x, -x} := by
      ext y
      simp only [Finset.mem_filter, Finset.mem_insert, Finset.mem_singleton]
      constructor
      · rintro ⟨-, h⟩
        have : y ∈ line x := h ▸ (by simp [line])
        simpa [line] using this
      · rintro (rfl | rfl)
        · exact ⟨hx, rfl⟩
        · refine ⟨(mem_norm8In hG).2 ⟨by rw [norm_neg']; exact hx'.1, by rw [reduce_neg]; exact hx'.2⟩, ?_⟩
          simp [line, Finset.pair_comm]
    rw [this, Finset.card_pair hne]
  have h1 := Finset.card_eq_sum_card_image line (norm8In hG c)
  rw [Finset.sum_congr rfl hfib, Finset.sum_const, smul_eq_mul, mul_comm] at h1
  have h2 : frameSize G c = (norm8In hG c).card / 2 := by
    unfold frameSize
    congr 1
    rw [← Set.ncard_coe_finset]
    congr 1
    ext x; simp [mem_norm8In]
  rw [h2]; omega

/-- 同じ剰余類のノルム8の順序対（`w ≠ ±v`）は `Σ_c 2k(c)(2k(c) − 2)` 個。 -/
theorem ncard_norm8Pairs_eq_sum (hG : IsExtremal32 G) :
    (norm8Pairs G).ncard = ∑ c : Coset 32, 2 * frameSize G c * (2 * frameSize G c - 2) := by
  classical
  let T : Finset (Fin 32 → ℤ) := (finite_norm_eq hG.1 8).toFinset
  have hT : ∀ {x}, x ∈ T ↔ norm G x = 8 := by intro x; simp [T]
  let P := (T ×ˢ T).filter (fun p : (Fin 32 → ℤ) × (Fin 32 → ℤ) =>
    reduce p.1 = reduce p.2 ∧ p.1 ≠ p.2 ∧ p.1 ≠ -p.2)
  have hP : norm8Pairs G = ↑P := by
    ext ⟨v, w⟩
    simp only [norm8Pairs, Set.mem_ofPred_eq, Finset.coe_filter, Finset.mem_product, hT, P]
    tauto
  rw [hP, Set.ncard_coe_finset]
  -- 1本目 v を固定して数える
  have hinner : ∀ v ∈ T, (T.filter (fun w => reduce v = reduce w ∧ v ≠ w ∧ v ≠ -w)).card
      = 2 * frameSize G (reduce v) - 2 := by
    intro v hv
    have hsub : T.filter (fun w => reduce v = reduce w ∧ v ≠ w ∧ v ≠ -w)
        = (norm8In hG (reduce v)) \ {v, -v} := by
      ext w
      simp only [Finset.mem_filter, Finset.mem_sdiff, mem_norm8In, hT, Finset.mem_insert,
        Finset.mem_singleton]
      constructor
      · rintro ⟨hw, hc, h1, h2⟩
        exact ⟨⟨hw, hc.symm⟩, by rintro (rfl | rfl) <;> simp_all⟩
      · rintro ⟨⟨hw, hc⟩, h⟩
        refine ⟨hw, hc.symm, fun e => h (Or.inl e.symm), fun e => h (Or.inr ?_)⟩
        rw [e, neg_neg]
    have hvv : {v, -v} ⊆ norm8In hG (reduce v) := by
      intro w hw
      simp only [Finset.mem_insert, Finset.mem_singleton] at hw
      rcases hw with rfl | rfl
      · exact (mem_norm8In hG).2 ⟨hT.1 hv, rfl⟩
      · exact (mem_norm8In hG).2 ⟨by rw [norm_neg']; exact hT.1 hv, reduce_neg v⟩
    have hne : v ≠ -v := by
      intro h
      have : v = 0 := by funext i; have := congrFun h i; simp only [Pi.neg_apply] at this; simp only [Pi.zero_apply]; omega
      have := hT.1 hv; rw [‹v = 0›] at this; simp [norm, inner] at this
    rw [hsub, Finset.card_sdiff_of_subset hvv, Finset.card_pair hne, card_norm8In]
  have hcount : P.card = ∑ v ∈ T, (2 * frameSize G (reduce v) - 2) := by
    rw [Finset.card_filter, Finset.sum_product]
    refine Finset.sum_congr rfl fun v hv => ?_
    rw [← hinner v hv, Finset.card_filter]
  rw [hcount]
  -- v を剰余類ごとにまとめる
  rw [← Finset.sum_fiberwise_of_maps_to (g := reduce) (t := Finset.univ) (fun _ _ => Finset.mem_univ _)]
  refine Finset.sum_congr rfl fun c _ => ?_
  have : T.filter (fun v => reduce v = c) = norm8In hG c := by
    ext x; simp [mem_norm8In, hT]
  rw [Finset.sum_congr rfl (fun v hv => by rw [(Finset.mem_filter.1 hv).2]), Finset.sum_const, this,
    card_norm8In, smul_eq_mul]

/-- `Σ_c 2k(2k − 2) = 8 Σ_c (k choose 2) = 8F₂`。 -/
theorem ncard_norm8Pairs_eq_eight_F2 (hG : IsExtremal32 G) :
    (norm8Pairs G).ncard = 8 * ∑ c : Coset 32, (frameSize G c).choose 2 := by
  rw [ncard_norm8Pairs_eq_sum hG, Finset.mul_sum]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [Nat.choose_two_right]
  generalize frameSize G c = k
  rcases k with _ | k
  · simp
  · have : (k + 1) * k % 2 = 0 := by
      rcases Nat.even_or_odd k with ⟨m, rfl⟩ | ⟨m, rfl⟩ <;> ring_nf <;> omega
    have h := Nat.div_mul_cancel (Nat.dvd_of_mod_eq_zero this)
    simp only [Nat.add_sub_cancel]
    rw [show 2 * (k + 1) - 2 = 2 * k by omega]
    nlinarith [h]

/-- 論文の形：`8F₂` は直交する最小ベクトルの順序対の数。 -/
theorem eight_F2_eq (hG : IsExtremal32 G) :
    8 * ∑ c : Coset 32, (frameSize G c).choose 2 = (orthMinPairs G).ncard := by
  rw [← ncard_norm8Pairs_eq_eight_F2 hG, ncard_norm8Pairs hG]

end Extremal32
