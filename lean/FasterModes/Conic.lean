import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Finset.Card
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
# Prescribing zeros on the transverse conic (section 7)

In the affine chart k₀ = -1 the null conic is the unit circle. This
construction allows the reader to place the marked points freely. Its
extension to curvature and solutions of the field equations is separate.
-/

namespace FasterModes.Conic

/-- A point on the unit conic in the affine chart. -/
structure Point where
  x : ℝ
  y : ℝ
  unit : x ^ 2 + y ^ 2 = 1

/-- A homogeneous linear form restricted to the affine chart. -/
structure Line where
  a : ℝ
  b : ℝ
  c : ℝ

/-- Evaluate a factor at a transverse direction. -/
def value (L : Line) (p : Point) : ℝ := L.a * p.x + L.b * p.y + L.c

private theorem same {u v : Point} (hx : u.x = v.x) (hy : u.y = v.y) : u = v := by
  cases u
  cases v
  congr

/-- The tangent selects its point with no other real intersection. -/
theorem tangent (u p : Point) :
    value ⟨u.x, u.y, -1⟩ p = 0 ↔ p = u := by
  change u.x * p.x + u.y * p.y + -1 = 0 ↔ p = u
  constructor
  · intro h
    have d : (p.x - u.x) ^ 2 + (p.y - u.y) ^ 2 = 0 := by
      linarith [p.unit, u.unit]
    apply same <;> nlinarith [sq_nonneg (p.x - u.x), sq_nonneg (p.y - u.y)]
  · rintro rfl
    nlinarith [p.unit]

/-- A chord in determinant form works for vertical lines and antipodal pairs. -/
def chord (u v : Point) : Line :=
  ⟨v.y - u.y, u.x - v.x, v.x * u.y - u.x * v.y⟩

private theorem on_line {u v p : Point} (ne : u ≠ v) (zero : value (chord u v) p = 0) :
    ∃ t : ℝ, p.x = u.x + t * (v.x - u.x) ∧ p.y = u.y + t * (v.y - u.y) := by
  unfold value chord at zero
  dsimp only at zero
  by_cases hx : v.x - u.x = 0
  · have hy : v.y - u.y ≠ 0 := fun h =>
      ne (same (sub_eq_zero.mp hx).symm (sub_eq_zero.mp h).symm)
    refine ⟨(p.y - u.y) / (v.y - u.y), ?_, ?_⟩
    · rw [hx, mul_zero, add_zero]
      apply (mul_left_cancel₀ hy)
      linarith [congrArg (fun x => x * (p.y - u.y)) hx]
    · rw [div_mul_cancel₀ _ hy]
      ring
  · refine ⟨(p.x - u.x) / (v.x - u.x), ?_, ?_⟩
    · rw [div_mul_cancel₀ _ hx]
      ring
    · field_simp
      linarith

/-- A chord through distinct points has precisely those two zeros on the conic. -/
theorem chord_zeros {u v : Point} (ne : u ≠ v) (p : Point) :
    value (chord u v) p = 0 ↔ p = u ∨ p = v := by
  constructor
  · intro zero
    obtain ⟨t, px, py⟩ := on_line ne zero
    have norm : (v.x - u.x) ^ 2 + (v.y - u.y) ^ 2 ≠ 0 := by
      intro h
      apply ne
      apply same <;> nlinarith [sq_nonneg (v.x - u.x), sq_nonneg (v.y - u.y)]
    have unit := p.unit
    rw [px, py] at unit
    have product : t * (t - 1) * ((v.x - u.x) ^ 2 + (v.y - u.y) ^ 2) = 0 := by
      linear_combination unit - (1 - t) * u.unit - t * v.unit
    rcases mul_eq_zero.mp ((mul_eq_zero.mp product).resolve_right norm) with ht | ht
    · rw [ht] at px py
      exact Or.inl (same (by linarith) (by linarith))
    · rw [sub_eq_zero.mp ht] at px py
      exact Or.inr (same (by linarith) (by linarith))
  · rintro (rfl | rfl) <;> unfold value chord <;> dsimp only <;> ring

/-- Up to two points can be selected by one factor. The constant factor
one is the restriction of the line at infinity. -/
theorem one_factor (S : Finset Point) (size : S.card ≤ 2) :
    ∃ L : Line, ∀ p : Point, value L p = 0 ↔ p ∈ S := by
  classical
  by_cases empty : S.card = 0
  · rw [Finset.card_eq_zero.mp empty]
    exact ⟨⟨0, 0, 1⟩, by simp [value]⟩
  by_cases single : S.card = 1
  · obtain ⟨u, rfl⟩ := Finset.card_eq_one.mp single
    exact ⟨⟨u.x, u.y, -1⟩, fun p => by simp only [tangent, Finset.mem_singleton]⟩
  obtain ⟨u, v, ne, rfl⟩ := Finset.card_eq_two.mp (show S.card = 2 by omega)
  exact ⟨chord u v, fun p => by simpa using chord_zeros ne p⟩

/-- Any prescribed set of zero through four points is exactly the zero
set on the circle of the product of two affine factors. -/
theorem prescribe (S : Finset Point) (size : S.card ≤ 4) :
    ∃ L M : Line, ∀ p : Point, value L p * value M p = 0 ↔ p ∈ S := by
  classical
  obtain ⟨T, sub, card⟩ := Finset.exists_subset_card_eq (min_le_left S.card 2)
  obtain ⟨L, left⟩ := one_factor T (by omega)
  obtain ⟨M, right⟩ := one_factor (S \ T) (by rw [Finset.card_sdiff_of_subset sub]; omega)
  refine ⟨L, M, fun p => ?_⟩
  rw [mul_eq_zero, left, right, Finset.mem_sdiff]
  exact ⟨fun h => h.elim (fun h => sub h) And.left,
    fun h => (em (p ∈ T)).imp_right fun ht => ⟨h, ht⟩⟩

end FasterModes.Conic
