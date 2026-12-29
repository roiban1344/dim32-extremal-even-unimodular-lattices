import Extremal32.MassCompleteness

/-!
# D：軌道の和による代表系の完全性（論文の式 (4.1) の形）

有限群 `G` が有限集合 `X` に作用するとき、互いに別の軌道にある代表 `R` について
`Σ_{r∈R} 1/|Stab r| = |X|/|G|` なら、`R` はすべての軌道を代表する。
貼り合わせの軌道の一覧と、降下の各補空間クラスでの軌道の一覧の完全性に使う。
-/

namespace Extremal32

/-- 軌道・安定化群の公式：`1/|Stab x| = |Gx|/|G|`。 -/
theorem inv_card_stabilizer {G X : Type*} [Group G] [Fintype G] [MulAction G X] [Finite X] (x : X) :
    (1 : ℚ) / Nat.card (MulAction.stabilizer G x)
      = (Nat.card (MulAction.orbit G x) : ℚ) / Nat.card G := by
  have h := (MulAction.stabilizer G x).card_mul_index
  rw [MulAction.index_stabilizer] at h
  have hs : (Nat.card (MulAction.stabilizer G x) : ℚ) ≠ 0 := by
    exact_mod_cast Nat.card_pos.ne'
  have hG : (Nat.card G : ℚ) ≠ 0 := by exact_mod_cast Nat.card_pos.ne'
  rw [div_eq_div_iff hs hG, one_mul, ← h, Nat.card_coe_set_eq]
  push_cast; ring

/-- 軌道ごとの和：`Σ_{軌道} 1/|Stab| = |X|/|G|`。 -/
theorem sum_orbits_inv_card_stabilizer {G X : Type*} [Group G] [Fintype G] [MulAction G X]
    [Fintype X] :
    ∑ᶠ ω : MulAction.orbitRel.Quotient G X,
        (1 : ℚ) / Nat.card (MulAction.stabilizer G ω.out)
      = (Fintype.card X : ℚ) / Fintype.card G := by
  classical
  have : Fintype (MulAction.orbitRel.Quotient G X) := Fintype.ofFinite _
  rw [finsum_eq_sum_of_fintype]
  simp_rw [inv_card_stabilizer]
  rw [← Finset.sum_div, Nat.card_eq_fintype_card (α := G), ← Nat.cast_sum,
    ← Nat.card_eq_fintype_card (α := X), Nat.card_congr (MulAction.selfEquivSigmaOrbits G X),
    Nat.card_sigma]

/-- 軌道の和が `|X|/|G|` に等しい代表系は、すべての軌道を代表する。 -/
theorem orbit_reps_complete {G X : Type*} [Group G] [Fintype G] [MulAction G X] [Fintype X]
    [DecidableEq X] (R : Finset X)
    (hdist : ∀ r ∈ R, ∀ r' ∈ R, r' ∈ MulAction.orbit G r → r = r')
    (hsum : ∑ r ∈ R, (1 : ℚ) / Nat.card (MulAction.stabilizer G r)
        = (Fintype.card X : ℚ) / Fintype.card G) :
    ∀ x : X, ∃ r ∈ R, x ∈ MulAction.orbit G r := by
  classical
  have : Fintype (MulAction.orbitRel.Quotient G X) := Fintype.ofFinite _
  let q : X → MulAction.orbitRel.Quotient G X := Quotient.mk _
  have hq : ∀ {x y : X}, q x = q y ↔ x ∈ MulAction.orbit G y := fun {x y} =>
    Quotient.eq.trans MulAction.orbitRel_apply
  have hinj : Set.InjOn q R := fun a ha b hb h => hdist a ha b hb (hq.1 h.symm)
  have hw : ∀ x, (1 : ℚ) / Nat.card (MulAction.stabilizer G (q x).out)
      = 1 / Nat.card (MulAction.stabilizer G x) := by
    intro x
    have h : (q x).out ∈ MulAction.orbit G x := hq.1 (Quotient.out_eq (q x))
    rw [inv_card_stabilizer, inv_card_stabilizer, MulAction.orbit_eq_iff.2 h]
  have huniv : R.image q = Finset.univ := by
    refine list_complete_of_mass (fun ω => Nat.card (MulAction.stabilizer G ω.out))
      (fun ω => Nat.card_pos) _ ?_
    rw [Finset.sum_image hinj, Finset.sum_congr rfl (fun x _ => hw x), hsum,
      ← sum_orbits_inv_card_stabilizer (G := G) (X := X), finsum_eq_sum_of_fintype]
  intro x
  obtain ⟨r, hr, h⟩ := Finset.mem_image.1 (huniv ▸ Finset.mem_univ (q x))
  exact ⟨r, hr, hq.1 h.symm⟩

end Extremal32
