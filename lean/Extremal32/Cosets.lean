import Extremal32.FrameCoset

/-!
# 同じ剰余類のベクトル（補題「同じ剰余類」の後半と、その直後の段落）

`x ≡ y (mod 2L)` なら `x - y = 2z`、`x + y = 2w` で、`2((z,z) + (w,w)) = (x,x) + (y,y)`。
最小ノルム4の偶格子では、ここから次が出る（論文 §2.2、補題「同じ剰余類」とその直後）。

* ノルム8の `x ≠ ±y` なら、`(x+y)/2` と `(x-y)/2` はノルム4。
* 剰余類 `0` と、ノルム4のベクトルの剰余類は、ノルム8のベクトルを含まない。
* 剰余類はノルム4、またはノルム6の直線を高々1本しか含まない。
-/

namespace Extremal32

variable {L : Type*} [AddCommGroup L] (B : LinearMap.BilinForm ℤ L)

/-- 平行四辺形の等式：`x - y = 2z`、`x + y = 2w` なら `2((z,z) + (w,w)) = (x,x) + (y,y)`。 -/
theorem two_mul_add_of_coset (hsymm : ∀ x y, B x y = B y x) {x y z w : L}
    (hz : x - y = 2 • z) (hw : x + y = 2 • w) :
    2 * (B z z + B w w) = B x x + B y y := by
  have ez : B (2 • z) (2 • z) = B x x - 2 * B x y + B y y := by
    rw [← hz]; simp [hsymm y x]; ring
  have ew : B (2 • w) (2 • w) = B x x + 2 * B x y + B y y := by
    rw [← hw]; simp [hsymm y x]; ring
  simp only [map_nsmul, LinearMap.smul_apply, nsmul_eq_mul] at ez ew
  push_cast at ez ew
  linarith

/-- `x - y = 2z` から `x + y = 2(z + y)`。 -/
theorem add_eq_two_smul (x y z : L) (hz : x - y = 2 • z) : x + y = 2 • (z + y) := by
  rw [smul_add, ← hz]; abel

variable (hsymm : ∀ x y, B x y = B y x) (hmin : ∀ v, v ≠ 0 → 4 ≤ B v v)
include hsymm hmin

/-- 同じ剰余類のノルム8のベクトル `x ≠ ±y` について、`(x-y)/2` と `(x+y)/2` はノルム4。 -/
theorem norm8_same_coset_halves {x y z : L} (hx : B x x = 8) (hy : B y y = 8)
    (hz : x - y = 2 • z) (hxy : x ≠ y) (hxy' : x ≠ -y) :
    B z z = 4 ∧ B (z + y) (z + y) = 4 := by
  have hz0 : z ≠ 0 := by rintro rfl; apply hxy; simpa [sub_eq_zero] using hz
  have hw0 : z + y ≠ 0 := by
    intro h; apply hxy'
    have := add_eq_two_smul x y z hz
    rw [h, smul_zero] at this
    exact eq_neg_of_add_eq_zero_left this
  have := two_mul_add_of_coset B hsymm hz (add_eq_two_smul x y z hz)
  have h1 := hmin z hz0
  have h2 := hmin _ hw0
  constructor <;> linarith

/-- ノルムの和が16未満なら、同じ剰余類の2本は符号を除いて一致する（半分の2本のノルムの和が8未満）。 -/
theorem eq_or_eq_neg_of_same_coset {x y z : L} (hz : x - y = 2 • z)
    (hlt : B x x + B y y < 16) : x = y ∨ x = -y := by
  have h := two_mul_add_of_coset B hsymm hz (add_eq_two_smul x y z hz)
  by_cases hz0 : z = 0
  · left; simpa [hz0, sub_eq_zero] using hz
  by_cases hw0 : z + y = 0
  · right
    have := add_eq_two_smul x y z hz
    rw [hw0, smul_zero] at this
    exact eq_neg_of_add_eq_zero_left this
  have := hmin z hz0
  have := hmin _ hw0
  linarith

/-- 剰余類はノルム4の直線を高々1本しか含まない。 -/
theorem norm4_same_coset {x y z : L} (hx : B x x = 4) (hy : B y y = 4) (hz : x - y = 2 • z) :
    x = y ∨ x = -y :=
  eq_or_eq_neg_of_same_coset B hsymm hmin hz (by rw [hx, hy]; norm_num)

/-- 剰余類はノルム6の直線を高々1本しか含まない。 -/
theorem norm6_same_coset {x y z : L} (hx : B x x = 6) (hy : B y y = 6) (hz : x - y = 2 • z) :
    x = y ∨ x = -y :=
  eq_or_eq_neg_of_same_coset B hsymm hmin hz (by rw [hx, hy]; norm_num)

/-- ノルム4のベクトルの剰余類は、ノルム8のベクトルを含まない。 -/
theorem not_norm8_of_norm4_coset {x y z : L} (hx : B x x = 8) (hy : B y y = 4)
    (hz : x - y = 2 • z) : False := by
  have h := two_mul_add_of_coset B hsymm hz (add_eq_two_smul x y z hz)
  rcases eq_or_eq_neg_of_same_coset B hsymm hmin hz (by rw [hx, hy]; norm_num) with h' | h'
  · rw [h'] at hx; rw [hx] at hy; norm_num at hy
  · rw [h'] at hx; simp at hx; rw [hx] at hy; norm_num at hy

omit hsymm in
/-- 剰余類 `0`（`2L`）は、ノルム8のベクトルを含まない。 -/
theorem not_norm8_of_zero_coset {z : L} (hx : B (2 • z) (2 • z) = 8) : False := by
  simp only [map_nsmul, LinearMap.smul_apply, nsmul_eq_mul] at hx
  push_cast at hx
  by_cases hz0 : z = 0
  · simp [hz0] at hx
  have := hmin z hz0
  linarith

end Extremal32
