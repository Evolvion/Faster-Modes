import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# The angular threshold (sections 6.3 and 6.6)

The input is the horizon polynomial for a tangential normal in the limiting
static frame. The variable w denotes squared phase speed. The proofs use the
open regular branch 1 < c < 2 and do not assign an observer to the horizon.
-/

noncomputable section
namespace FasterModes

private theorem mul_neg_left_iff {a b : ℝ} (ha : 0 < a) : a * b < 0 ↔ b < 0 := by
  simpa only [mul_zero] using (mul_lt_mul_iff_right₀ ha (b := b) (c := 0))

/-- Limiting tangential quartic, expressed as a quadratic in w. -/
def horizonQ (c w : ℝ) : ℝ :=
  (c - 2) * w ^ 2 + c * (3 * c - 1) * w + c ^ 2 * (2 * c - 3)

/-- Faster coupled squared speed in the tangential limit. -/
def fast (c : ℝ) : ℝ :=
  c * (3 * c - 1 + Real.sqrt ((c - 1) * (c + 23))) / (2 * (2 - c))

/-- Slower coupled squared speed, which can be negative. -/
def slow (c : ℝ) : ℝ :=
  c * (3 * c - 1 - Real.sqrt ((c - 1) * (c + 23))) / (2 * (2 - c))

/-- Exact factorization proves the two displayed expressions exhaust the
tangential quadratic, including the zero at the threshold. -/
theorem horizon_factor {c : ℝ} (lo : 1 < c) (hi : c < 2) (w : ℝ) :
    horizonQ c w = (c - 2) * (w - slow c) * (w - fast c) := by
  have h : 0 ≤ (c - 1) * (c + 23) := mul_nonneg (by linarith) (by linarith)
  have dn : 2 - c ≠ 0 := by linarith
  unfold horizonQ slow fast
  field_simp
  linear_combination c ^ 2 * (c - 2) * Real.sq_sqrt h

/-- The fast root exceeds even the pure tangential value, and the slow
root lies below the light value. -/
theorem root_order {c : ℝ} (lo : 1 < c) (hi : c < 2) :
    slow c < 1 ∧ c < fast c := by
  have hc : 0 < c := by linarith
  have sep : slow c ≤ fast c := by
    unfold slow fast
    apply div_le_div_of_nonneg_right _ (by linarith)
    apply mul_le_mul_of_nonneg_left _ hc.le
    linarith [Real.sqrt_nonneg ((c - 1) * (c + 23))]
  have between (w : ℝ) (hw : 0 < horizonQ c w) : slow c < w ∧ w < fast c := by
    rw [horizon_factor lo hi] at hw
    have neg : (w - slow c) * (w - fast c) < 0 := by
      rw [mul_assoc] at hw
      exact neg_of_mul_pos_right hw (by linarith)
    constructor
    · by_contra! h
      exact neg.not_ge (mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith))
    · by_contra! h
      exact neg.not_ge (mul_nonneg (by linarith) (by linarith))
  have p1 : 0 < horizonQ c 1 := by
    have he : horizonQ c 1 = 2 * (c - 1) * (c ^ 2 + c + 1) := by unfold horizonQ; ring
    rw [he]
    have : 0 < c - 1 := by linarith
    positivity
  have pc : 0 < horizonQ c c := by
    have he : horizonQ c c = 6 * c ^ 2 * (c - 1) := by unfold horizonQ; ring
    rw [he]
    have : 0 < c - 1 := by linarith
    positivity
  exact ⟨(between 1 p1).1, (between c pc).2⟩

/-- The sign change occurs exactly at c = 3/2. All three cases, including
the limiting zero, follow from the product of the roots. -/
theorem slow_sign {c : ℝ} (lo : 1 < c) (hi : c < 2) :
    (0 < slow c ↔ c < 3 / 2) ∧ (slow c = 0 ↔ c = 3 / 2) ∧
    (slow c < 0 ↔ 3 / 2 < c) := by
  have hf : 0 < fast c := by linarith [(root_order lo hi).2]
  have hc : 0 < c := by linarith
  have hp : 0 < (2 - c) * fast c := mul_pos (by linarith) hf
  have he : (2 - c) * fast c * slow c = c ^ 2 * (3 - 2 * c) := by
    have h := horizon_factor lo hi 0
    unfold horizonQ at h
    linarith
  rw [← mul_pos_iff_of_pos_left hp, ← mul_eq_zero_iff_left hp.ne',
    ← mul_neg_left_iff hp, he, mul_pos_iff_of_pos_left (pow_pos hc 2),
    mul_eq_zero_iff_left (pow_pos hc 2).ne', mul_neg_left_iff (pow_pos hc 2)]
  constructor
  · constructor <;> intro <;> linarith
  constructor <;> constructor <;> intro <;> linarith

/-- The regular horizon equation transfers the sign test to the exact
coupling 1/√108. The upper endpoint c = 2 is excluded. -/
theorem coupling_threshold {c γ : ℝ} (lo : 1 < c) (hi : c < 2) (hg : 0 < γ)
    (branch : c = 1 + 24 * γ ^ 2 * c ^ 2) :
    (0 < slow c ↔ γ < 1 / Real.sqrt 108) ∧
    (slow c = 0 ↔ γ = 1 / Real.sqrt 108) ∧
    (slow c < 0 ↔ 1 / Real.sqrt 108 < γ) := by
  have hc : 0 < c := by linarith
  have d : 0 < Real.sqrt 108 := by positivity
  have sign : 0 < 3 - c := by linarith
  have pos : 0 < 2 * c ^ 2 * (γ * Real.sqrt 108 + 1) := by positivity
  have key : 2 * c ^ 2 * (γ * Real.sqrt 108 + 1) * (γ * Real.sqrt 108 - 1)
      = (3 - c) * (2 * c - 3) := by
    rw [mul_assoc, show (γ * Real.sqrt 108 + 1) * (γ * Real.sqrt 108 - 1)
      = γ ^ 2 * (Real.sqrt 108) ^ 2 - 1 by ring, Real.sq_sqrt (by norm_num)]
    linarith
  obtain ⟨h1, h2, h3⟩ := slow_sign lo hi
  rw [h1, h2, h3, lt_div_iff₀ d, eq_div_iff d.ne', div_lt_iff₀ d]
  have neg := (mul_neg_left_iff pos).symm.trans
    ((congrArg (· < 0) key).to_iff.trans (mul_neg_left_iff sign))
  have zero := (mul_eq_zero_iff_left pos.ne').symm.trans
    ((congrArg (· = 0) key).to_iff.trans (mul_eq_zero_iff_left sign.ne'))
  have plus := (mul_pos_iff_of_pos_left pos).symm.trans
    ((congrArg (0 < ·) key).to_iff.trans (mul_pos_iff_of_pos_left sign))
  rw [sub_neg, sub_neg] at neg
  rw [sub_eq_zero, sub_eq_zero] at zero
  rw [sub_pos, sub_pos] at plus
  rw [neg, zero, plus]
  constructor
  · constructor <;> intro <;> linarith
  constructor <;> constructor <;> intro <;> linarith

/-- Boost interpolation turns a negative tangential squared speed into
an exact band in the squared radial fraction z. -/
theorem angular_band {x : ℝ} (hx : x < 1) (z : ℝ) :
    z + (1 - z) * x < 0 ↔ z < -x / (1 - x) := by
  rw [lt_div_iff₀ (sub_pos.mpr hx)]
  constructor <;> intro <;> linarith

end FasterModes
