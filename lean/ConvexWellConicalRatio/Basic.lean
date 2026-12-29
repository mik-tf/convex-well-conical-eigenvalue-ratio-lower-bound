/-!
Zero-Mathlib ordered-field prelude for the convex-well conical eigenvalue ratio
lower-bound formalization (`ConvexWellConicalRatio`).
-/
namespace ConvexWellConicalRatio
open Lean.Grind

class OF (R : Type) extends Field R, LE R, LT R, Std.IsLinearOrder R, OrderedRing R,
  Std.LawfulOrderLT R

instance : OF Rat where

instance (R : Type) [OF R] : NatCast R := Lean.Grind.Semiring.natCast

section
variable {R : Type} [OF R]

theorem sq_nonneg (x : R) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Lean.Grind.OrderedRing.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by grind
    have h := Lean.Grind.OrderedRing.mul_nonneg hnx hnx
    grind

theorem sq_pos {x : R} (hx : 0 < x) : 0 < x * x := by
  have h1 : 0 ≤ x * x := sq_nonneg x
  by_cases hz : x * x = 0
  · have : x = 0 := by grind
    grind
  · grind

theorem mul_nonneg {a b : R} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a * b :=
  Lean.Grind.OrderedRing.mul_nonneg ha hb

theorem mul_pos {a b : R} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  have h0 : 0 ≤ a * b := mul_nonneg (by grind) (by grind)
  by_cases hz : a * b = 0
  · have : a = 0 ∨ b = 0 := by grind
    grind
  · grind

theorem inv_pos {a : R} (ha : 0 < a) : 0 < a⁻¹ := by
  have hne : a ≠ 0 := by grind
  have h1 : a * a⁻¹ = 1 := Field.mul_inv_cancel hne
  by_cases hi : a⁻¹ ≤ 0
  · have hneg : 0 ≤ -a⁻¹ := by grind
    have hm : 0 ≤ a * (-a⁻¹) := mul_nonneg (by grind) hneg
    have : a * (-a⁻¹) = -(a * a⁻¹) := by grind
    grind
  · grind

theorem div_pos {a b : R} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  have hinv : 0 < b⁻¹ := inv_pos hb
  have hmul : 0 < a * b⁻¹ := mul_pos ha hinv
  have hdef : a / b = a * b⁻¹ := by grind
  grind

theorem div_nonneg {a b : R} (ha : 0 ≤ a) (hb : 0 < b) : 0 ≤ a / b := by
  have hinv : 0 < b⁻¹ := inv_pos hb
  have hmul : 0 ≤ a * b⁻¹ := mul_nonneg ha (by grind)
  have hdef : a / b = a * b⁻¹ := by grind
  grind

theorem div_le_div_of_nonneg_left {a b c : R} (hc : 0 < c) (hab : a ≤ b) : a / c ≤ b / c := by
  have hinv : 0 < c⁻¹ := inv_pos hc
  have hdiff : 0 ≤ (b - a) * c⁻¹ := mul_nonneg (by grind) (by grind)
  have h1 : a / c = a * c⁻¹ := by grind
  have h2 : b / c = b * c⁻¹ := by grind
  grind

theorem mul_le_mul_of_nonneg_left {a b c : R} (hc : 0 ≤ c) (hab : a ≤ b) : c * a ≤ c * b := by
  have hdiff : 0 ≤ c * (b - a) := mul_nonneg hc (by grind)
  grind

theorem mul_le_mul_of_nonneg_right {a b c : R} (hc : 0 ≤ c) (hab : a ≤ b) : a * c ≤ b * c := by
  have hdiff : 0 ≤ (b - a) * c := mul_nonneg (by grind) hc
  grind

theorem mul_lt_mul_of_pos_left {a b c : R} (hc : 0 < c) (hab : a < b) : c * a < c * b := by
  have hdiff : 0 < c * (b - a) := mul_pos hc (by grind)
  grind

theorem mul_lt_mul_of_pos_right {a b c : R} (hc : 0 < c) (hab : a < b) : a * c < b * c := by
  have hdiff : 0 < (b - a) * c := mul_pos (by grind) hc
  grind

theorem sq_lt_sq_of_nonneg {a b : R} (ha : 0 ≤ a) (hab : a < b) : a * a < b * b := by
  have hsum : 0 < a + b := by grind
  have hdiff : 0 < b - a := by grind
  have hprod : 0 < (b - a) * (a + b) := mul_pos hdiff hsum
  grind

end

end ConvexWellConicalRatio
