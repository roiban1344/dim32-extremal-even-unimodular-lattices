import Extremal32.Cosets

/-!
# `F₂` の数え上げの対応（補題 `F_j` の証明の第3段落）

同じ剰余類に入るノルム8のベクトルの順序対 `(v, w)`、`w ≠ ±v` と、直交する最小ベクトルの
順序対 `(y, z)` は、`(y, z) ↦ (y + z, y − z)` で1対1に対応する。
論文はこの対応で `F₂ = 146,880 · N₀ / 8` を出す（`8` は、直線の対1つあたりの `(v, w)` の数）。
-/

namespace Extremal32

open Matrix

variable {G : Gram 32}

/-- 同じ剰余類のノルム8のベクトルの順序対（`w ≠ ±v`）。 -/
def norm8Pairs (G : Gram 32) : Set ((Fin 32 → ℤ) × (Fin 32 → ℤ)) :=
  {p | norm G p.1 = 8 ∧ norm G p.2 = 8 ∧ reduce p.1 = reduce p.2 ∧ p.1 ≠ p.2 ∧ p.1 ≠ -p.2}

/-- 直交する最小ベクトルの順序対。 -/
def orthMinPairs (G : Gram 32) : Set ((Fin 32 → ℤ) × (Fin 32 → ℤ)) :=
  {p | norm G p.1 = 4 ∧ norm G p.2 = 4 ∧ inner G p.1 p.2 = 0}

theorem norm_add_sub (hG : G.IsSymm) (y z : Fin 32 → ℤ) :
    norm G (y + z) = norm G y + 2 * inner G y z + norm G z ∧
    norm G (y - z) = norm G y - 2 * inner G y z + norm G z := by
  have hs := inner_comm hG z y
  simp only [norm, inner, Matrix.mulVec_add, Matrix.mulVec_sub, add_dotProduct, dotProduct_add,
    sub_dotProduct, dotProduct_sub] at hs ⊢
  constructor <;> linarith

theorem two_smul_injective : Function.Injective (fun x : Fin 32 → ℤ => (2 : ℤ) • x) := by
  intro a b h
  funext i
  have := congrFun h i
  simp only [Pi.smul_apply, smul_eq_mul] at this
  omega

/-- 対応 `(y, z) ↦ (y + z, y − z)` は全単射。特に2つの集合の元の数は等しい。 -/
theorem ncard_norm8Pairs (hG : IsExtremal32 G) : (norm8Pairs G).ncard = (orthMinPairs G).ncard := by
  have hsymm := hG.1.1
  have hB : ∀ a b, form G a b = form G b a := fun a b => by
    rw [form_apply, form_apply, inner_comm hsymm]
  have hmin : ∀ v, v ≠ 0 → 4 ≤ form G v v := fun v hv => by rw [form_apply]; exact hG.2 v hv
  symm
  refine Set.ncard_congr (fun p _ => (p.1 + p.2, p.1 - p.2)) ?_ ?_ ?_
  · rintro ⟨y, z⟩ ⟨hy, hz, hyz⟩
    obtain ⟨e1, e2⟩ := norm_add_sub hsymm y z
    refine ⟨by simp only; rw [e1, hy, hz, hyz]; norm_num, by simp only; rw [e2, hy, hz, hyz]; norm_num,
      ?_, ?_, ?_⟩
    · funext i; simp only [reduce, Pi.add_apply, Pi.sub_apply, Int.cast_add, Int.cast_sub]
      rw [sub_eq_add_neg, ZMod.neg_eq_self_mod_two]
    · intro h
      have : z = 0 := by
        apply two_smul_injective
        simp only [smul_zero]
        rw [two_smul]
        have := congrArg (· - (y - z)) h
        simp only [sub_self] at this
        rw [← this]; abel
      rw [this] at hz; simp [norm, inner] at hz
    · intro h
      have : y = 0 := by
        apply two_smul_injective
        simp only [smul_zero]
        rw [two_smul]
        have := congrArg (· + (y - z)) h
        simp only [neg_add_cancel] at this
        rw [← this]; abel
      rw [this] at hy; simp [norm, inner] at hy
  · rintro ⟨y, z⟩ ⟨y', z'⟩ _ _ h
    simp only [Prod.mk.injEq] at h
    obtain ⟨h1, h2⟩ := h
    have hy : y = y' := two_smul_injective (by
      simp only [two_smul]
      calc y + y = (y + z) + (y - z) := by abel
        _ = (y' + z') + (y' - z') := by rw [h1, h2]
        _ = y' + y' := by abel)
    subst hy
    have : z = z' := by
      have := congrArg (· - y) h1
      simpa using this
    rw [this]
  · rintro ⟨v, w⟩ ⟨hv, hw, hc, hne, hne'⟩
    obtain ⟨z, hz⟩ := exists_two_smul_of_reduce_eq hc
    have hv' : form G v v = 8 := by rw [form_apply]; exact hv
    have hw' : form G w w = 8 := by rw [form_apply]; exact hw
    obtain ⟨h1, h2⟩ := norm8_same_coset_halves (form G) hB hmin hv' hw' hz hne hne'
    rw [form_apply] at h1 h2
    change norm G z = 4 at h1
    change norm G (z + w) = 4 at h2
    refine ⟨(z + w, z), ⟨h2, h1, ?_⟩, ?_⟩
    · obtain ⟨e1, -⟩ := norm_add_sub hsymm (z + w) z
      have : z + w + z = v := by
        rw [show z + w + z = (2 : ℕ) • z + w by rw [two_smul]; abel, ← hz]; abel
      rw [this, hv, h2, h1] at e1
      show inner G (z + w) z = 0
      linarith
    · simp only [Prod.mk.injEq]
      constructor
      · rw [show z + w + z = (2 : ℕ) • z + w by rw [two_smul]; abel, ← hz]; abel
      · abel

end Extremal32
