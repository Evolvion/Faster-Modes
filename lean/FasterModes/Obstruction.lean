import Mathlib.Analysis.Real.Sqrt
import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# Changing the time covector (section 6.5)

A time direction is represented by (t,r,x,y) in the static coframe.
The hypotheses explicitly expose the consequences of Gårding's theorem,
connected rotations, the Lorentzian factor and failure of static time.
The radial part of the proof constructs a path and checks it has no roots.
-/

namespace FasterModes

/-- On a radial timelike covector the two distinct factors of the physical
polynomial are both strictly positive up to an overall normalization. -/
theorem radial_nonzero {a b k kh t r scale : ℝ} (ha : 0 < a) (ab : a < b)
    (hk : 0 < k) (order : k < kh) (unit : scale ≠ 0) (time : b * r ^ 2 < a * t ^ 2) :
    scale * (a * t ^ 2 - b * r ^ 2) ^ 2 * (kh * t ^ 2 - k * r ^ 2) ≠ 0 := by
  have cmp := mul_le_mul_of_nonneg_right ab.le (sq_nonneg r)
  have rt : r ^ 2 < t ^ 2 := (mul_lt_mul_iff_right₀ ha).mp (cmp.trans_lt time)
  have slow : 0 < kh * t ^ 2 - k * r ^ 2 := sub_pos.mpr
    ((mul_lt_mul_of_pos_left rt hk).trans_le
      (mul_le_mul_of_nonneg_right order.le (sq_nonneg t)))
  exact mul_ne_zero (mul_ne_zero unit (pow_ne_zero _ (sub_pos.mpr time).ne')) slow.ne'

/-- Conditional reduction from an arbitrary hyperbolic direction to static
time. The half-turn midpoint belongs to the same convex cone. The radial
path then contracts the spatial part to zero in the nonvanishing set. -/
theorem no_time_direction {a b k kh scale : ℝ} (ha : 0 < a) (ab : a < b)
    (hk : 0 < k) (order : k < kh) (unit : scale ≠ 0)
    {H : ℝ → ℝ → ℝ → ℝ → Prop} {P : ℝ → ℝ → ℝ → ℝ → ℝ}
    (average : ∀ t r x y, H t r x y → H t r ((x + -x) / 2) ((y + -y) / 2))
    (timelike : ∀ t r, H t r 0 0 → b * r ^ 2 < a * t ^ 2)
    (component : ∀ t (ρ : ℝ → ℝ), Continuous ρ → H t (ρ 0) 0 0 →
      (∀ u ∈ Set.Icc (0 : ℝ) 1, P t (ρ u) 0 0 ≠ 0) → H t (ρ 1) 0 0)
    (factor : ∀ t r, P t r 0 0 =
      scale * (a * t ^ 2 - b * r ^ 2) ^ 2 * (kh * t ^ 2 - k * r ^ 2))
    (static : ∀ t, ¬ H t 0 0 0) :
    ∀ t r x y, ¬ H t r x y := by
  intro t r x y candidate
  have radial : H t r 0 0 := by simpa using average t r x y candidate
  let ρ := fun u : ℝ => (1 - u) * r
  have path : Continuous ρ := (continuous_const.sub continuous_id).mul continuous_const
  have start : H t (ρ 0) 0 0 := by simpa [ρ] using radial
  have clear (u : ℝ) (hu : u ∈ Set.Icc (0 : ℝ) 1) : P t (ρ u) 0 0 ≠ 0 := by
    rw [factor]
    apply radial_nonzero ha ab hk order unit
    have one : (1 - u) ^ 2 ≤ 1 := by nlinarith [hu.1, hu.2]
    have less : (ρ u) ^ 2 ≤ r ^ 2 := by
      unfold ρ
      rw [mul_pow]
      simpa using mul_le_mul_of_nonneg_right one (sq_nonneg r)
    exact (mul_le_mul_of_nonneg_left less (ha.trans ab).le).trans_lt (timelike t r radial)
  apply static t
  simpa [ρ] using component t ρ path start clear

end FasterModes
