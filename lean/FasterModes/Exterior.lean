import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# From endpoint bounds to real frequencies (section 6.4)

The component estimates on the tangential and radial triples and the
nonnegative screen value at the pure root enter as explicit hypotheses.
This file proves the strict interpolation, including the endpoint coupling,
and the splitting into four real linear factors with multiplicity.
-/

namespace FasterModes

/-- Linear interpolation between the tangential (z = 0) and radial (z = 1)
values. In the application z is the squared radial fraction. -/
def blend (z x y : ℝ) : ℝ := (1 - z) * x + z * y

/-- The nonnegative part 2|L|² of the mixing term. -/
def energy (u v w : ℝ) : ℝ := 2 * (u ^ 2 + v ^ 2 + w ^ 2)

/-- The endpoint estimates are strictly below 27/4 at every finite
exterior radius. Strictness on the left depends on s being positive. -/
theorem endpoint_bounds {s : ℝ} (hs : 0 < s) (hs1 : s < 1) :
    27 / 4 * (1 - s) ^ 2 + 3 * s * (1 - s) + 51 / 8 * s ^ 2 < 27 / 4 ∧
    9 / 2 * (1 - s) ^ 2 + 3 / 2 * s * (1 - s) + 9 / 16 * s ^ 2 < 27 / 4 := by
  constructor <;> nlinarith [mul_pos hs (sub_pos.mpr hs1)]

/-- The deficit in convexity is exactly a sum of squares. -/
theorem energy_convex {z : ℝ} (hz : 0 ≤ z) (hz1 : z ≤ 1) (u v w U V W : ℝ) :
    energy (blend z u U) (blend z v V) (blend z w W) ≤
      blend z (energy u v w) (energy U V W) := by
  have pos : 0 ≤ z * (1 - z) * energy (u - U) (v - V) (w - W) :=
    mul_nonneg (mul_nonneg hz (sub_nonneg.mpr hz1)) (by unfold energy; positivity)
  unfold energy at pos
  unfold energy blend
  linarith

private theorem blend_pos {z x y : ℝ} (hz : 0 ≤ z) (hz1 : z ≤ 1)
    (hx : 0 < x) (hy : 0 < y) : 0 < blend z x y := by
  unfold blend
  rcases hz.eq_or_lt with h | h
  · rw [← h]
    simpa
  exact add_pos_of_nonneg_of_pos (mul_nonneg (sub_nonneg.mpr hz1) hx.le) (mul_pos h hy)

/-- If both endpoint triples satisfy the component bounds of section 6.4,
the spatial constant term is strictly negative in every direction. The
factor κ = 16λ² may attain 4/27. -/
theorem spatial_negative {s z κ d e u v w U V W : ℝ}
    (hs : 0 < s) (hs1 : s < 1) (hz : 0 ≤ z) (hz1 : z ≤ 1)
    (hk : 0 ≤ κ) (cap : κ ≤ 4 / 27) (hd : 0 < d) (he : 0 < e)
    (tangent : energy u v w ≤
      (27 / 4 * (1 - s) ^ 2 + 3 * s * (1 - s) + 51 / 8 * s ^ 2) * d)
    (radial : energy U V W ≤
      (9 / 2 * (1 - s) ^ 2 + 3 / 2 * s * (1 - s) + 9 / 16 * s ^ 2) * e) :
    -blend z d e + κ * (energy (blend z u U) (blend z v V) (blend z w W) -
      (blend z u U + blend z v V + blend z w W) ^ 2) < 0 := by
  obtain ⟨bt, br⟩ := endpoint_bounds hs hs1
  have t := tangent.trans_lt (mul_lt_mul_of_pos_right bt hd)
  have r := radial.trans_lt (mul_lt_mul_of_pos_right br he)
  have gap := blend_pos hz hz1 (sub_pos.mpr t) (sub_pos.mpr r)
  have bounded : energy (blend z u U) (blend z v V) (blend z w W) < 27 / 4 * blend z d e := by
    refine (energy_convex hz hz1 u v w U V W).trans_lt ?_
    unfold blend at gap ⊢
    linarith
  have en : 0 ≤ energy (blend z u U) (blend z v V) (blend z w W) := by
    unfold energy
    positivity
  linarith only [bounded, mul_le_mul_of_nonneg_right cap en, mul_nonneg hk
    (sq_nonneg (blend z u U + blend z v V + blend z w W))]

/-- A negative leading coefficient, negative value at zero and a
nonnegative value at a positive pure root force two positive real roots
straddling that root. Coincidence is allowed. -/
theorem interlacing {A B C t : ℝ} (ha : 0 < A) (hc : 0 < C) (ht : 0 < t)
    (screen : 0 ≤ -A * t ^ 2 + B * t - C) :
    ∃ u v : ℝ, 0 < u ∧ u ≤ t ∧ t ≤ v ∧
      ∀ w : ℝ, -A * w ^ 2 + B * w - C = -A * (w - u) * (w - v) := by
  have hb : 0 < B := by
    have pos : 0 < B * t := by linarith [mul_pos ha (pow_pos ht 2)]
    exact pos_of_mul_pos_left pos ht.le
  have disc : (2 * A * t - B) ^ 2 ≤ B ^ 2 - 4 * A * C := by
    linarith [mul_nonneg ha.le screen]
  let d := Real.sqrt (B ^ 2 - 4 * A * C)
  have hd : 0 ≤ d := Real.sqrt_nonneg _
  have ds : d ^ 2 = B ^ 2 - 4 * A * C := Real.sq_sqrt ((sq_nonneg _).trans disc)
  have small : d < B := by nlinarith [mul_pos ha hc]
  have sides : |2 * A * t - B| ≤ d := by
    have root := Real.sqrt_le_sqrt disc
    rwa [Real.sqrt_sq_eq_abs] at root
  obtain ⟨lo, hi⟩ := abs_le.mp sides
  refine ⟨(B - d) / (2 * A), (B + d) / (2 * A),
    div_pos (sub_pos.mpr small) (by positivity), ?_, ?_, ?_⟩
  · rw [div_le_iff₀ (by positivity)]
    linarith
  · rw [le_div_iff₀ (by positivity)]
    linarith
  · intro w
    field_simp
    linarith

/-- Apply the screen test directly to Q(ω²). The resulting four real
linear factors retain their multiplicities when the two roots coincide. -/
theorem real_frequencies {A B Q₀ t : ℝ} (ha : 0 < A) (h0 : Q₀ < 0) (ht : 0 < t)
    (screen : 0 ≤ -A * t ^ 2 + B * t + Q₀) :
    ∃ p q : ℝ, 0 < p ∧ p ^ 2 ≤ t ∧ t ≤ q ^ 2 ∧ 0 < q ∧
      ∀ ω : ℝ, -A * (ω ^ 2) ^ 2 + B * ω ^ 2 + Q₀ =
        -A * (ω - p) * (ω + p) * (ω - q) * (ω + q) := by
  obtain ⟨u, v, hu, lo, hi, fact⟩ :=
    interlacing ha (neg_pos.mpr h0) ht (by simpa using screen)
  have hv := ht.trans_le hi
  refine ⟨Real.sqrt u, Real.sqrt v, Real.sqrt_pos_of_pos hu,
    by rwa [Real.sq_sqrt hu.le], by rwa [Real.sq_sqrt hv.le], Real.sqrt_pos_of_pos hv, ?_⟩
  intro ω
  have f := fact (ω ^ 2)
  rw [sub_neg_eq_add] at f
  rw [show u = Real.sqrt u ^ 2 from (Real.sq_sqrt hu.le).symm,
    show v = Real.sqrt v ^ 2 from (Real.sq_sqrt hv.le).symm] at f
  rw [f]
  ring

end FasterModes
