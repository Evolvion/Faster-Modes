import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity

/-!
# Why an exterior direction cannot be exceptional (section 6.2)

The background estimates imply b > a and b − a > 2(h − b).
The local screen lemmas in the manuscript require a nonnegative transverse
entry for an exceptional direction. Here we prove that the three metric
equations and the pure-speed inequality force the opposite sign.
-/

namespace FasterModes

/-- A pure squared speed at most one forces a nonradial normal and a
strict tilt bound. No assumption on reality of the mixed roots is used. -/
theorem tilt_bound {a b h z : ℝ} (ha : 0 < a) (hh : 0 < h) (ab : a < b)
    (gap : 2 * (h - b) < b - a) (hz : 0 ≤ z) (hz1 : z ≤ 1)
    (pure : b * (z / a + (1 - z) / h) ≤ 1) :
    z < 1 ∧ b ≤ h ∧ 2 * h * z < a * (1 - z) := by
  field_simp at pure
  have cmp : (b - a) * (h * z) ≤ (h - b) * (a * (1 - z)) := by linarith
  have lt : z < 1 := by
    rcases hz1.eq_or_lt with he | he
    · rw [he] at cmp
      linarith [mul_pos (sub_pos.mpr ab) hh]
    exact he
  have pos := mul_pos ha (sub_pos.mpr lt)
  have nonneg := (mul_nonneg (sub_nonneg.mpr ab.le) (mul_nonneg hh.le hz)).trans cmp
  have bh : b ≤ h := sub_nonneg.mp (nonneg_of_mul_nonneg_left nonneg pos)
  refine ⟨lt, bh, ?_⟩
  apply (mul_lt_mul_iff_right₀ (sub_pos.mpr ab)).mp
  linarith [mul_lt_mul_of_pos_right gap pos]

/-- Metric-equation reduction of the upper bound for the transverse entry,
with all denominators cleared. -/
theorem screen_identity {a b h U V T W σ : ℝ}
    (temporal : a * W + 2 * h * V = σ) (radial : 2 * h * U - b * W = σ)
    (angular : h * T = b * V - a * U - σ) :
    h * (2 * h * (V + T) + a * (U + V)) =
      (b - h) * σ - a * W * (h + 2 * b - (b - a) / 2) := by
  linear_combination (h + b + a / 2) * temporal - a / 2 * radial + 2 * h * angular

/-- Either the pure root is faster than light or the screen entry is
strictly negative. Together with the necessary screen sign for exceptions
this is the algebraic contradiction in the all-direction proof. -/
theorem exterior_dichotomy {a b h z U V T W σ : ℝ}
    (ha : 0 < a) (hh : 0 < h) (ab : a < b) (gap : 2 * (h - b) < b - a)
    (hz : 0 ≤ z) (hz1 : z ≤ 1) (hw : 0 < W) (hs : 0 ≤ σ)
    (temporal : a * W + 2 * h * V = σ) (radial : 2 * h * U - b * W = σ)
    (angular : h * T = b * V - a * U - σ) :
    1 < b * (z / a + (1 - z) / h) ∨ V + U * z + T * (1 - z) < 0 := by
  rcases lt_or_ge 1 (b * (z / a + (1 - z) / h)) with fast | pure
  · exact Or.inl fast
  right
  obtain ⟨lt, bh, tilt⟩ := tilt_bound ha hh ab gap hz hz1 pure
  have uv : 0 < U + V := by
    have pos : 0 < h * (U + V) := by
      linarith [mul_pos (sub_pos.mpr ab) hw]
    exact pos_of_mul_pos_right pos hh.le
  have bound : 2 * h * (V + T) + a * (U + V) < 0 := by
    apply neg_of_mul_neg_right _ hh.le
    rw [screen_identity temporal radial angular]
    exact sub_neg.mpr (lt_of_le_of_lt (mul_nonpos_of_nonpos_of_nonneg
      (sub_nonpos.mpr bh) hs) (mul_pos (mul_pos ha hw) (by linarith)))
  apply neg_of_mul_neg_right _ hh.le
  linarith only [mul_lt_mul_of_pos_right tilt uv, mul_neg_of_neg_of_pos bound (sub_pos.mpr lt)]

end FasterModes
