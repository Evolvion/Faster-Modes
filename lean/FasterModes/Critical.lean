import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Critical nonlinear horizons (section 6.6)

The metric jet and a differentiable simple root are inputs. Here x is the
logarithmic radius and μ is the dimensionless second coupling derivative.
Only the tangential root is treated in the one-sided sign test.
-/

open Filter Topology
namespace FasterModes

/-- Tangential spatial value of the mixed polynomial when ℓ = λ/√3.
Products and powers of functions are pointwise. -/
def constantTerm (a b h ℓ U V T : ℝ → ℝ) : ℝ → ℝ :=
  let X := -b * V
  let Y := h * T
  let Z := a * U
  (-a) * b * h + (fun x => 48 * (ℓ ^ 2) x) *
    ((fun x => 2 * ((X ^ 2 + Y ^ 2 + Z ^ 2) x)) - (X + Y + Z) ^ 2)

/-- Differentiate the full spatial expression using the product rule and
the critical metric jet. This computes C′(0), including the nonlinear term. -/
theorem derivative_constant {μ : ℝ} {a b h ℓ U V T : ℝ → ℝ}
    (a0 : a 0 = 3 / 2) (b0 : b 0 = 3 / 2) (h0 : h 0 = 1) (l0 : ℓ 0 = 1 / 18)
    (u0 : U 0 = 3 / 4) (v0 : V 0 = -(3 / 4)) (t0 : T 0 = -(9 / 4))
    (da : HasDerivAt a (-93 / 4 - 243 * μ / 2) 0)
    (db : HasDerivAt b (-35 / 4 - 81 * μ / 2) 0) (dh : HasDerivAt h 1 0)
    (dl : HasDerivAt ℓ (-1 / 9 - μ) 0)
    (du : HasDerivAt U (-91 / 16 - 81 * μ / 4) 0)
    (dv : HasDerivAt V (225 / 16 + 243 * μ / 4) 0)
    (dt : HasDerivAt T (219 / 4 + 243 * μ) 0) :
    HasDerivAt (constantTerm a b h ℓ U V T) (-69 - 324 * μ) 0 := by
  have dx := db.neg.mul dv
  have dy := dh.mul dt
  have dz := da.mul du
  have energy := (((dx.pow 2).add (dy.pow 2)).add (dz.pow 2)).const_mul 2
  have traceSq := ((dx.add dy).add dz).pow 2
  have mix := ((dl.pow 2).const_mul 48).mul (energy.sub traceSq)
  have total := ((da.neg.mul db).mul dh).add mix
  convert total using 1
  · rfl
  simp only [Pi.mul_apply, Pi.neg_apply, Pi.pow_apply, Pi.add_apply, Pi.sub_apply,
    a0, b0, h0, l0, u0, v0, t0, Nat.cast_ofNat]
  ring

/-- A differentiable root through zero of A w² + B w + C = 0 has the
displayed derivative. Derivatives of A and B cancel at the critical point. -/
theorem critical_slope {μ A' B' d : ℝ} {A B C w : ℝ → ℝ}
    (root : ∀ᶠ x in 𝓝 (0 : ℝ), A x * w x ^ 2 + B x * w x + C x = 0)
    (w0 : w 0 = 0) (b0 : B 0 = 21 / 4) (da : HasDerivAt A A' 0)
    (db : HasDerivAt B B' 0) (dc : HasDerivAt C (-69 - 324 * μ) 0)
    (dw : HasDerivAt w d 0) :
    d = (92 + 432 * μ) / 7 := by
  have deriv := ((da.mul (dw.pow 2)).add (db.mul dw)).add dc
  have eq : A * w ^ 2 + B * w + C =ᶠ[𝓝 (0 : ℝ)] (fun _ => 0) := root
  have zero := deriv.unique ((hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq eq)
  simp only [Pi.pow_apply, w0, b0, zero_pow (by decide : 2 ≠ 0), mul_zero, zero_mul,
    show 2 - 1 = 1 by rfl, pow_one] at zero
  linarith

/-- The strict sign of μ + 23/108 decides the sign of the slow tangential
squared speed on a sufficiently small open right neighbourhood. Equality is
deliberately left open, since the first derivative then vanishes. -/
theorem critical_collar {μ : ℝ} {w : ℝ → ℝ} (w0 : w 0 = 0)
    (dw : HasDerivAt w ((92 + 432 * μ) / 7) 0) :
    (-23 / 108 < μ → ∀ᶠ x in 𝓝[>] (0 : ℝ), 0 < w x) ∧
    (μ < -23 / 108 → ∀ᶠ x in 𝓝[>] (0 : ℝ), w x < 0) := by
  have lim : Tendsto (fun x : ℝ => x⁻¹ * w x) (𝓝[>] 0) (𝓝 ((92 + 432 * μ) / 7)) := by
    simpa only [zero_add, w0, sub_zero, smul_eq_mul] using dw.tendsto_slope_zero_right
  have pos : ∀ᶠ x in 𝓝[>] (0 : ℝ), 0 < x := self_mem_nhdsWithin
  constructor
  · intro hm
    have d : 0 < (92 + 432 * μ) / 7 := by linarith
    exact (pos.and (lim.eventually (lt_mem_nhds d))).mono fun _ h =>
      pos_of_mul_pos_right h.2 (inv_pos.mpr h.1).le
  · intro hm
    have d : (92 + 432 * μ) / 7 < 0 := by linarith
    exact (pos.and (lim.eventually (gt_mem_nhds d))).mono fun _ h =>
      neg_of_mul_neg_right h.2 (inv_pos.mpr h.1).le

/-- In the dilatonic convention the physical horizon ratio equals 16γ².
This is the exact open window, with neither endpoint silently included. -/
theorem dilatonic_window {γ R : ℝ} (hg : 0 < γ) (ratio : R = 16 * γ ^ 2) :
    (1 / Real.sqrt 108 < γ ∧ γ < 1 / Real.sqrt 96) ↔ (4 / 27 < R ∧ R < 1 / 6) := by
  have p : 0 < Real.sqrt 108 := by positivity
  have q : 0 < Real.sqrt 96 := by positivity
  have sp : (γ * Real.sqrt 108) ^ 2 = γ ^ 2 * 108 := by
    rw [mul_pow, Real.sq_sqrt (by norm_num)]
  have sq : (γ * Real.sqrt 96) ^ 2 = γ ^ 2 * 96 := by
    rw [mul_pow, Real.sq_sqrt (by norm_num)]
  rw [div_lt_iff₀ p, lt_div_iff₀ q, ratio]
  exact and_congr (by constructor <;> intro <;> nlinarith [mul_pos hg p])
    (by constructor <;> intro <;> nlinarith [mul_pos hg q])

end FasterModes
