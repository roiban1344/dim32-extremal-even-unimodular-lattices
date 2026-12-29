import Mathlib
import Extremal32.OrbitSum

/-!
# 命題「フレームと貼り合わせ」(iii) の質量の式（§4.3、式 (frame-mass)）

判別群 `A = D(R)`、`A' = D(C)` と、その上の（任意の値の）二次形式 `q`、`q'` について
`Iso(q, −q') = {φ : A ≃+ A' | q'(φ a) = −q(a)}` とおく。群 `W`、`K`（`W_k`、`Aut C`）が
`A`・`A'` に `q`・`q'` を保って加法的に作用し、`Iso` に `(u, v)·φ = v ∘ φ ∘ u⁻¹` と作用するとき、
`Iso` が空でなければ

`Σ_{[φ]} 1/|Stab(φ)| = |O(q)| / (|W| |K|)`。

`|Iso| = |O(q)|` は、`O(q)` が前からの合成で `Iso` に単純推移的に作用することから（`card_iso_eq`）。
-/

namespace Extremal32.FrameMass

variable {A A' Q : Type*} [AddCommGroup A] [AddCommGroup A'] [InvolutiveNeg Q] (q : A → Q) (q' : A' → Q)

/-- `Iso(q, −q')`。 -/
def Iso : Set (A ≃+ A') := {φ | ∀ a, q' (φ a) = -q a}

/-- `O(q)`（`q` を保つ `A` の自己同型）。 -/
def O : Set (A ≃+ A) := {u | ∀ a, q (u a) = q a}

/-- `φ₀ ∈ Iso` を1つ固定すると `u ↦ φ₀ ∘ u` は `O(q) ≃ Iso`。 -/
def torsor {φ₀ : A ≃+ A'} (h₀ : φ₀ ∈ Iso q q') : O q ≃ Iso q q' where
  toFun u := ⟨(u : A ≃+ A).trans φ₀, fun a => by
    change q' (φ₀ ((u : A ≃+ A) a)) = -q a
    rw [h₀, u.2 a]⟩
  invFun φ := ⟨(φ : A ≃+ A').trans φ₀.symm, fun a => by
    change q (φ₀.symm ((φ : A ≃+ A') a)) = q a
    have h := h₀ (φ₀.symm ((φ : A ≃+ A') a))
    rw [AddEquiv.apply_symm_apply, φ.2 a] at h
    exact neg_injective h.symm⟩
  left_inv u := by ext a; simp
  right_inv φ := by ext a; simp

theorem card_iso_eq {φ₀ : A ≃+ A'} (h₀ : φ₀ ∈ Iso q q') :
    Nat.card (Iso q q') = Nat.card (O q) :=
  (Nat.card_congr (torsor q q' h₀)).symm

variable {W K : Type*} [Group W] [Group K] [DistribMulAction W A] [DistribMulAction K A']
  (hρ : ∀ (w : W) a, q (w • a) = q a) (hσ : ∀ (k : K) b, q' (k • b) = q' b)

/-- 作用 `(u, v)·φ = v ∘ φ ∘ u⁻¹`。 -/
def act (g : W × K) (φ : Iso q q') : Iso q q' :=
  ⟨(DistribMulAction.toAddEquiv A g.1⁻¹).trans
      ((φ : A ≃+ A').trans (DistribMulAction.toAddEquiv A' g.2)), fun a => by
    change q' (g.2 • (φ : A ≃+ A') (g.1⁻¹ • a)) = -q a
    rw [hσ, φ.2, hρ]⟩

/-- `act` は群の作用。 -/
@[instance_reducible]
def mulAction : MulAction (W × K) (Iso q q') where
  smul := act q q' hρ hσ
  one_smul φ := by
    apply Subtype.ext; ext a
    change (1 : K) • (φ : A ≃+ A') ((1 : W)⁻¹ • a) = (φ : A ≃+ A') a
    simp
  mul_smul g h φ := by
    apply Subtype.ext; ext a
    change (g.2 * h.2) • (φ : A ≃+ A') ((g.1 * h.1)⁻¹ • a)
      = g.2 • h.2 • (φ : A ≃+ A') (h.1⁻¹ • g.1⁻¹ • a)
    simp [mul_inv_rev, mul_smul]

/-- 式 (frame-mass)：`Σ_{[φ]} 1/|Stab(φ)| = |O(q_R)| / (|W_k| |Aut C|)`。 -/
theorem frame_mass [Fintype W] [Fintype K] [Finite A] [Finite A']
    {φ₀ : A ≃+ A'} (h₀ : φ₀ ∈ Iso q q') :
    letI := mulAction q q' hρ hσ
    letI : Fintype (Iso q q') := Fintype.ofFinite _
    ∑ᶠ ω : MulAction.orbitRel.Quotient (W × K) (Iso q q'),
        (1 : ℚ) / Nat.card (MulAction.stabilizer (W × K) ω.out)
      = (Nat.card (O q) : ℚ) / (Fintype.card W * Fintype.card K) := by
  let _ := mulAction q q' hρ hσ
  let _ : Fintype (Iso q q') := Fintype.ofFinite _
  rw [sum_orbits_inv_card_stabilizer, Fintype.card_prod, ← Nat.card_eq_fintype_card,
    card_iso_eq q q' h₀]
  push_cast; rfl

end Extremal32.FrameMass
