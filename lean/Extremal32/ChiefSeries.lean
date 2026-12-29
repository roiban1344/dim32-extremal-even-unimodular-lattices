import Mathlib

/-!
# 主組成列に沿う表示からの位数の上界（旧第2論文 補題 2.3）

生成元を段 `1, …, s` に分け、各段は次のどちらか。
* 巡回の段：生成元 `x` が1つで、`x^r` は後ろの段の語（`cyclic_stage`）
* ブロックの段：生成元の組 `Y_1, …, Y_k`、それぞれ表示 `⟨Y_j | 𝓡_j⟩` を持ち、関係子は後ろの段の語、
  別の組の生成元 `a`、`b` の交換子 `a⁻¹b⁻¹ab` も後ろの段の語（`block_stage`）

さらに段 `t` の生成元 `x` と後ろの段の生成元 `y` について `x⁻¹yx` が後ろの段の語なら、
`|Ĝ| ≤ ∏_t m_t`（巡回の段は `m_t = r_t`、ブロックの段は `m_t = ∏_j |⟨Y_j | 𝓡_j⟩|`）。

論文と同じく、表示の群に限らず任意の群で示す。1段の議論（`stage_card`）：`K` が有限で `s⁻¹Ks ⊆ K`
なら、有限性から `sKs⁻¹ = K` となり `K` は `N = ⟨S, K⟩` の正規部分群、`|N| = |N/K| |K|`。
-/

namespace Extremal32.ChiefSeries

open Subgroup

variable {G : Type*} [Group G]

/-- 1段の評価が成り立つこと：`K` が有限なら `|⟨S, K⟩| ≤ m |K|`。 -/
def StageOK (K : Subgroup G) (S : Set G) (m : ℕ) : Prop :=
  (K : Set G).Finite → (closure (S ∪ K) : Set G).Finite ∧ Nat.card (closure (S ∪ K)) ≤ m * Nat.card K

section Stage

variable (K : Subgroup G) (S : Set G)

/-- 有限な `K` について `x⁻¹Kx ⊆ K` なら `xKx⁻¹ ⊆ K`。 -/
theorem conj_mem_of_finite (hK : (K : Set G).Finite) {x : G} (h : ∀ g ∈ K, x⁻¹ * g * x ∈ K)
    {g : G} (hg : g ∈ K) : x * g * x⁻¹ ∈ K := by
  have : Finite K := hK.to_subtype
  let f : K → K := fun k => ⟨x⁻¹ * k * x, h k k.2⟩
  have hf : Function.Injective f := by
    intro a b hab
    have := congrArg Subtype.val hab
    simp only [f, mul_left_inj, mul_right_inj] at this
    exact Subtype.ext this
  obtain ⟨k, hk⟩ := (Finite.injective_iff_surjective.mp hf) ⟨g, hg⟩
  have hk' : x⁻¹ * k * x = g := congrArg Subtype.val hk
  have : x * g * x⁻¹ = k := by rw [← hk']; group
  rw [this]; exact k.2

theorem le_closure : K ≤ closure (S ∪ K) := fun _ hg => subset_closure (Or.inr hg)

/-- `K` は `N = ⟨S, K⟩` で正規。 -/
theorem normal (hK : (K : Set G).Finite) (hS : ∀ s ∈ S, ∀ g ∈ K, s⁻¹ * g * s ∈ K) :
    (K.subgroupOf (closure (S ∪ K))).Normal := by
  have key : ∀ n ∈ closure (S ∪ (K : Set G)), ∀ g ∈ K, n * g * n⁻¹ ∈ K ∧ n⁻¹ * g * n ∈ K := by
    intro n hn
    induction hn using closure_induction with
    | mem s hs =>
      intro g hg
      rcases hs with hs | hs
      · exact ⟨conj_mem_of_finite K hK (hS s hs) hg, hS s hs g hg⟩
      · exact ⟨K.mul_mem (K.mul_mem hs hg) (K.inv_mem hs), K.mul_mem (K.mul_mem (K.inv_mem hs) hg) hs⟩
    | one => intro g hg; simpa using hg
    | mul a b _ _ ha hb =>
      intro g hg
      refine ⟨?_, ?_⟩
      · have := (ha _ (hb g hg).1).1
        rwa [show a * b * g * (a * b)⁻¹ = a * (b * g * b⁻¹) * a⁻¹ by group]
      · have := (hb _ (ha g hg).2).2
        rwa [show (a * b)⁻¹ * g * (a * b) = b⁻¹ * (a⁻¹ * g * a) * b by group]
    | inv a _ ha =>
      intro g hg
      exact ⟨by simpa using (ha g hg).2, by simpa using (ha g hg).1⟩
  constructor
  intro k hk n
  simp only [mem_subgroupOf, coe_mul, coe_inv] at hk ⊢
  exact (key n n.2 k hk).1

/-- 商群への写像。 -/
abbrev π (hn : (K.subgroupOf (closure (S ∪ K))).Normal) :
    closure (S ∪ K) →* closure (S ∪ K) ⧸ K.subgroupOf (closure (S ∪ K)) :=
  haveI := hn; QuotientGroup.mk' _

theorem π_eq_one (hn : (K.subgroupOf (closure (S ∪ K))).Normal) (x : closure (S ∪ (K : Set G))) :
    π K S hn x = 1 ↔ (x : G) ∈ K := by
  have := hn
  rw [QuotientGroup.mk'_apply, QuotientGroup.eq_one_iff, mem_subgroupOf]

/-- 商群は `S` の像で生成される。 -/
theorem closure_image_eq_top (hn : (K.subgroupOf (closure (S ∪ K))).Normal) :
    closure {γ | ∃ s, ∃ hs : s ∈ S, γ = π K S hn ⟨s, subset_closure (Or.inl hs)⟩} = ⊤ := by
  have := hn
  rw [eq_top_iff]
  rintro γ -
  obtain ⟨⟨x, hx⟩, rfl⟩ := QuotientGroup.mk'_surjective (K.subgroupOf (closure (S ∪ K))) γ
  induction hx using closure_induction with
  | mem s hs =>
    rcases hs with hs | hs
    · exact subset_closure ⟨s, hs, rfl⟩
    · have : π K S hn ⟨s, subset_closure (Or.inr hs)⟩ = 1 := (π_eq_one K S hn _).2 hs
      change π K S hn _ ∈ _
      rw [this]; exact one_mem _
  | one => exact one_mem _
  | mul a b ha hb iha ihb =>
    have := mul_mem iha ihb
    rwa [← map_mul] at this
  | inv a ha iha =>
    have := inv_mem iha
    rwa [← map_inv] at this

/-- 1段の評価：`K` が有限で、商の位数が `m` 以下なら `|⟨S, K⟩| ≤ m |K|`。 -/
theorem stage_card (hK : (K : Set G).Finite) (m : ℕ)
    (hQfin : Finite (closure (S ∪ K) ⧸ K.subgroupOf (closure (S ∪ K))))
    (hm : Nat.card (closure (S ∪ K) ⧸ K.subgroupOf (closure (S ∪ K))) ≤ m) :
    (closure (S ∪ K) : Set G).Finite ∧ Nat.card (closure (S ∪ K)) ≤ m * Nat.card K := by
  have hcard := Subgroup.card_eq_card_quotient_mul_card_subgroup (K.subgroupOf (closure (S ∪ K)))
  rw [Nat.card_congr (subgroupOfEquivOfLe (le_closure K S)).toEquiv] at hcard
  have : Finite K := hK.to_subtype
  have hKpos : 0 < Nat.card K := Nat.card_pos
  have hQpos : 0 < Nat.card (closure (S ∪ K) ⧸ K.subgroupOf (closure (S ∪ K))) := Nat.card_pos
  have hNpos : Nat.card (closure (S ∪ K)) ≠ 0 := by
    rw [hcard]; exact Nat.mul_ne_zero (by omega) (by omega)
  refine ⟨?_, ?_⟩
  · have := Nat.finite_of_card_ne_zero hNpos
    exact Set.toFinite _
  · rw [hcard]; exact Nat.mul_le_mul_right _ hm

/-- 巡回の段。 -/
theorem cyclic_stage (x : G) (r : ℕ) (hr : 0 < r) (hpow : x ^ r ∈ K)
    (hconj : ∀ g ∈ K, x⁻¹ * g * x ∈ K) : StageOK K {x} r := by
  intro hK
  have hS : ∀ s ∈ ({x} : Set G), ∀ g ∈ K, s⁻¹ * g * s ∈ K := by
    rintro s rfl; exact hconj
  have hn := normal K {x} hK hS
  have := hn
  have htop := closure_image_eq_top K {x} hn
  have hset : {γ | ∃ s, ∃ hs : s ∈ ({x} : Set G), γ = π K {x} hn ⟨s, subset_closure (Or.inl hs)⟩}
      = {π K {x} hn ⟨x, subset_closure (Or.inl rfl)⟩} := by
    ext γ; constructor
    · rintro ⟨s, rfl, rfl⟩; rfl
    · rintro rfl; exact ⟨x, rfl, rfl⟩
  rw [hset, ← zpowers_eq_closure] at htop
  set y := π K {x} hn ⟨x, subset_closure (Or.inl rfl)⟩
  have hy : y ^ r = 1 := by
    rw [← map_pow, π_eq_one, Subgroup.coe_pow]; exact hpow
  have hcardQ : Nat.card (closure ({x} ∪ (K : Set G)) ⧸ K.subgroupOf (closure ({x} ∪ K)))
      = orderOf y := by
    rw [← Nat.card_zpowers, htop, Subgroup.card_top]
  have hle : orderOf y ≤ r := orderOf_le_of_pow_eq_one hr hy
  have hpos : 0 < orderOf y := orderOf_pos_iff.mpr (isOfFinOrder_iff_pow_eq_one.mpr ⟨r, hr, hy⟩)
  exact stage_card K {x} hK r (Nat.finite_of_card_ne_zero (by omega)) (by omega)

omit [Group G] in
theorem commute_of_comm_eq_one {Γ : Type*} [Group Γ] {a b : Γ} (h : a⁻¹ * b⁻¹ * a * b = 1) :
    Commute a b := by
  change a * b = b * a
  calc a * b = b * a * (a⁻¹ * b⁻¹ * a * b) := by group
    _ = b * a := by rw [h, mul_one]

omit [Group G] in
theorem closure_commute {Γ : Type*} [Group Γ] {s t : Set Γ} (h : ∀ a ∈ s, ∀ b ∈ t, Commute a b)
    {x y : Γ} (hx : x ∈ closure s) (hy : y ∈ closure t) : Commute x y := by
  have : closure t ≤ centralizer (closure s : Set Γ) := by
    rw [centralizer_closure, closure_le]
    intro b hb
    rw [SetLike.mem_coe, mem_centralizer_iff]
    intro a ha
    exact (h a ha b hb).eq
  exact (mem_centralizer_iff.mp (this hy)) x hx

/-- ブロックの段。 -/
theorem block_stage {J α : Type*} [Fintype J] (Y : J → α → G) (R : J → Set (FreeGroup α))
    [∀ j, Finite (PresentedGroup (R j))]
    (hrel : ∀ j, ∀ w ∈ R j, FreeGroup.lift (Y j) w ∈ K)
    (hcomm : ∀ j j', j ≠ j' → ∀ a b, (Y j a)⁻¹ * (Y j' b)⁻¹ * Y j a * Y j' b ∈ K)
    (hconj : ∀ j a, ∀ g ∈ K, (Y j a)⁻¹ * g * Y j a ∈ K) :
    StageOK K (⋃ j, Set.range (Y j)) (∏ j, Nat.card (PresentedGroup (R j))) := by
  intro hK
  set S := ⋃ j, Set.range (Y j)
  have hS : ∀ s ∈ S, ∀ g ∈ K, s⁻¹ * g * s ∈ K := by
    intro s hs
    obtain ⟨j, a, rfl⟩ := Set.mem_iUnion.mp hs
    exact hconj j a
  have hn := normal K S hK hS
  have := hn
  have hYS : ∀ j a, Y j a ∈ closure (S ∪ (K : Set G)) :=
    fun j a => subset_closure (Or.inl (Set.mem_iUnion.mpr ⟨j, a, rfl⟩))
  let Y' : J → α → closure (S ∪ (K : Set G)) := fun j a => ⟨Y j a, hYS j a⟩
  let y : J → α → _ := fun j a => π K S hn (Y' j a)
  have hlift : ∀ j w, ((FreeGroup.lift (Y' j) w : closure (S ∪ (K : Set G))) : G)
      = FreeGroup.lift (Y j) w := by
    intro j w
    have : (closure (S ∪ (K : Set G))).subtype.comp (FreeGroup.lift (Y' j)) = FreeGroup.lift (Y j) :=
      FreeGroup.ext_hom _ _ fun a => by simp [Y']
    exact DFunLike.congr_fun this w
  have hrel' : ∀ j, ∀ w ∈ R j, FreeGroup.lift (y j) w = 1 := by
    intro j w hw
    have : FreeGroup.lift (y j) = (π K S hn).comp (FreeGroup.lift (Y' j)) :=
      FreeGroup.ext_hom _ _ fun a => by simp [y]
    rw [this, MonoidHom.comp_apply, π_eq_one, hlift]
    exact hrel j w hw
  let f : ∀ j, PresentedGroup (R j) →* _ := fun j => PresentedGroup.toGroup (hrel' j)
  let H : J → Subgroup _ := fun j => closure (Set.range (y j))
  have hrange : ∀ j, (f j).range = H j := by
    intro j
    rw [MonoidHom.range_eq_map, ← PresentedGroup.closure_range_of, MonoidHom.map_closure,
      ← Set.range_comp]
    congr 2
    funext a
    exact PresentedGroup.toGroup.of (hrel' j)
  have hHfin : ∀ j, Finite (H j) := fun j => by
    rw [← hrange j]; exact Finite.of_surjective _ (f j).rangeRestrict_surjective
  have hHcard : ∀ j, Nat.card (H j) ≤ Nat.card (PresentedGroup (R j)) := fun j => by
    rw [← hrange j]; exact Nat.card_le_card_of_surjective _ (f j).rangeRestrict_surjective
  have hpair : Pairwise fun j j' => ∀ a b, a ∈ H j → b ∈ H j' → Commute a b := by
    intro j j' hjj' a b ha hb
    refine closure_commute ?_ ha hb
    rintro _ ⟨c, rfl⟩ _ ⟨d, rfl⟩
    apply commute_of_comm_eq_one
    simp only [y, ← map_inv, ← map_mul]
    rw [π_eq_one]
    exact hcomm j j' hjj' c d
  have htop := closure_image_eq_top K S hn
  have hset : {γ | ∃ s, ∃ hs : s ∈ S, γ = π K S hn ⟨s, subset_closure (Or.inl hs)⟩}
      = ⋃ j, Set.range (y j) := by
    ext γ; constructor
    · rintro ⟨s, hs, rfl⟩
      obtain ⟨j, a, rfl⟩ := Set.mem_iUnion.mp hs
      exact Set.mem_iUnion.mpr ⟨j, a, rfl⟩
    · intro hγ
      obtain ⟨j, a, rfl⟩ := Set.mem_iUnion.mp hγ
      exact ⟨Y j a, Set.mem_iUnion.mpr ⟨j, a, rfl⟩, rfl⟩
  rw [hset, Subgroup.closure_iUnion] at htop
  let F := Subgroup.noncommPiCoprod hpair
  have hsurj : Function.Surjective F := by
    rw [← MonoidHom.range_eq_top, Subgroup.noncommPiCoprod_range]; exact htop
  have hQfin : Finite (closure (S ∪ (K : Set G)) ⧸ K.subgroupOf (closure (S ∪ K))) :=
    Finite.of_surjective _ hsurj
  refine stage_card K S hK _ hQfin ?_
  calc Nat.card (closure (S ∪ (K : Set G)) ⧸ K.subgroupOf (closure (S ∪ K)))
      ≤ Nat.card (∀ j, H j) := Nat.card_le_card_of_surjective _ hsurj
    _ = ∏ j, Nat.card (H j) := Nat.card_pi
    _ ≤ ∏ j, Nat.card (PresentedGroup (R j)) := Finset.prod_le_prod fun j _ => hHcard j

end Stage

/-- 生成元についての条件 `x⁻¹yx ∈ ⟨T⟩`（`y ∈ T`）から、`⟨T⟩` 全体について。 -/
theorem conj_mem_closure {T : Set G} {x : G} (h : ∀ y ∈ T, x⁻¹ * y * x ∈ closure T) :
    ∀ g ∈ closure T, x⁻¹ * g * x ∈ closure T := by
  intro g hg
  induction hg using closure_induction with
  | mem y hy => exact h y hy
  | one => simp
  | mul a b _ _ ha hb =>
    rw [show x⁻¹ * (a * b) * x = (x⁻¹ * a * x) * (x⁻¹ * b * x) by group]
    exact mul_mem ha hb
  | inv a _ ha =>
    rw [show x⁻¹ * a⁻¹ * x = (x⁻¹ * a * x)⁻¹ by group]
    exact inv_mem ha

section Chain

variable (s : ℕ) (S : ℕ → Set G) (m : ℕ → ℕ)

/-- 段 `t` 以降の生成元で生成される部分群 `Ĝ_t`。 -/
def Hst (t : ℕ) : Subgroup G := closure (⋃ t' ∈ Set.Ico t s, S t')

theorem Hst_eq (t : ℕ) (ht : t < s) : Hst s S t = closure (S t ∪ (Hst s S (t + 1) : Set G)) := by
  apply le_antisymm
  · rw [Hst, closure_le]
    intro g hg
    obtain ⟨t', ht', hg'⟩ := Set.mem_iUnion₂.mp hg
    rcases Nat.lt_or_ge t t' with h | h
    · exact Subgroup.subset_closure (Or.inr (Subgroup.subset_closure (Set.mem_iUnion₂.mpr
        ⟨t', ⟨by omega, ht'.2⟩, hg'⟩)))
    · have : t' = t := by have := ht'.1; omega
      subst this
      exact Subgroup.subset_closure (Or.inl hg')
  · rw [closure_le]
    rintro g (hg | hg)
    · exact Subgroup.subset_closure (Set.mem_iUnion₂.mpr ⟨t, ⟨le_rfl, ht⟩, hg⟩)
    · refine (Subgroup.closure_mono ?_) hg
      intro x hx
      obtain ⟨t', ht', hx⟩ := Set.mem_iUnion₂.mp hx
      exact Set.mem_iUnion₂.mpr ⟨t', ⟨by have := ht'.1; omega, ht'.2⟩, hx⟩

/-- 補題 2.3：各段が評価 `m_t` を満たせば `|Ĝ_t| ≤ m_t ⋯ m_{s−1}`。 -/
theorem card_Hst_le (hstage : ∀ t < s, StageOK (Hst s S (t + 1)) (S t) (m t)) :
    ∀ n t, t + n = s → (Hst s S t : Set G).Finite ∧ Nat.card (Hst s S t) ≤ ∏ j ∈ Finset.Ico t s, m j := by
  intro n
  induction n with
  | zero =>
    intro t ht
    obtain rfl : s = t := by omega
    have : Hst s S s = ⊥ := by
      rw [Hst, show Set.Ico s s = ∅ by simp]; simp
    simp [this]
  | succ n ih =>
    intro t ht
    have hts : t < s := by omega
    obtain ⟨hf, hc⟩ := ih (t + 1) (by omega)
    obtain ⟨hf', hc'⟩ := hstage t hts hf
    rw [← Hst_eq s S t hts] at hf' hc'
    refine ⟨hf', hc'.trans ?_⟩
    rw [Finset.prod_eq_prod_Ico_succ_bot hts]
    exact Nat.mul_le_mul_left _ hc

/-- 系：段の生成元が `G` を生成すれば `|G| ≤ ∏_t m_t`。 -/
theorem card_le_prod (hstage : ∀ t < s, StageOK (Hst s S (t + 1)) (S t) (m t))
    (hgen : Hst s S 0 = ⊤) : Finite G ∧ Nat.card G ≤ ∏ t ∈ Finset.range s, m t := by
  obtain ⟨hf, hc⟩ := card_Hst_le s S m hstage s 0 (by simp)
  rw [hgen] at hf hc
  rw [Finset.range_eq_Ico]
  refine ⟨?_, ?_⟩
  · rw [Subgroup.coe_top] at hf; exact Set.finite_univ_iff.mp hf
  · rwa [Subgroup.card_top] at hc

end Chain

end Extremal32.ChiefSeries
