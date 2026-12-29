import ConvexWellConicalRatio.Basic

/-!
Core abstract algebra for the dilation-virial homotopy proof:
1. Weighted flux sign-preservation & single-crossing lemma for `F(r) = u_sq(r) * (R(r)^2 - beta)`.
2. Virial-convexity sign theorem (`h * I1 + I2 = 0` with `h > 0`, `I2 >= 0` -> `I1 <= 0`, and
   strict `I2 > 0` -> `I1 < 0`).
3. Monotone-crossing kernel nonnegativity `(H(r) - h) * F(r) >= 0` and strict positivity when
   `H` is non-constant away from the crossing `s`.
4. Homotopy monotonicity & equality characterization (`f 0 >= L`, with `f 0 > L` when strict drop
   occurs on `[0, 1]`).
-/
namespace ConvexWellConicalRatio
open Lean.Grind

section
variable {R : Type} [OF R]

/-- Single-crossing lemma: if `Rfun` is strictly increasing on `(0, inf)` with `Rfun r >= 0`,
`u_sq r > 0` for all `r > 0`, `beta > 0`, and `Rfun s * Rfun s = beta` at `s > 0`,
then `F(r) := u_sq r * (Rfun r * Rfun r - beta)` is strictly negative on `(0, s)`,
zero at `s`, and strictly positive on `(s, inf)`. -/
theorem flux_single_crossing_lt {Rfun u_sq : R → R} {s beta r : R}
    (hr : 0 < r) (hrs : r < s)
    (hR_nonneg : 0 ≤ Rfun r)
    (hR_mono : Rfun r < Rfun s)
    (hu : 0 < u_sq r)
    (hcross : Rfun s * Rfun s = beta) :
    u_sq r * (Rfun r * Rfun r - beta) < 0 := by
  have _ := hr
  have _ := hrs
  have hsq : Rfun r * Rfun r < Rfun s * Rfun s := sq_lt_sq_of_nonneg hR_nonneg hR_mono
  have hdiff : Rfun r * Rfun r - beta < 0 := by grind
  have hneg : 0 < -(Rfun r * Rfun r - beta) := by grind
  have hp : 0 < u_sq r * (-(Rfun r * Rfun r - beta)) := mul_pos hu hneg
  grind

theorem flux_single_crossing_eq {Rfun u_sq : R → R} {s beta : R}
    (hcross : Rfun s * Rfun s = beta) :
    u_sq s * (Rfun s * Rfun s - beta) = 0 := by
  grind

theorem flux_single_crossing_gt {Rfun u_sq : R → R} {s beta r : R}
    (hsr : s < r)
    (hRs_nonneg : 0 ≤ Rfun s)
    (hR_mono : Rfun s < Rfun r)
    (hu : 0 < u_sq r)
    (hcross : Rfun s * Rfun s = beta) :
    0 < u_sq r * (Rfun r * Rfun r - beta) := by
  have _ := hsr
  have hsq : Rfun s * Rfun s < Rfun r * Rfun r := sq_lt_sq_of_nonneg hRs_nonneg hR_mono
  have hdiff : 0 < Rfun r * Rfun r - beta := by grind
  exact mul_pos hu hdiff

/-- Pointwise nonnegativity of the virial-convexity kernel `(H(r) - h) * F(r)`
when `H` is nondecreasing relative to `h` at the crossing `s`. -/
theorem virial_kernel_nonneg_left {Hval h Fval : R}
    (hH : Hval ≤ h) (hF : Fval < 0) :
    0 ≤ (Hval - h) * Fval := by
  have ha : 0 ≤ h - Hval := by grind
  have hb : 0 ≤ -Fval := by grind
  have hm : 0 ≤ (h - Hval) * (-Fval) := mul_nonneg ha hb
  grind

theorem virial_kernel_nonneg_right {Hval h Fval : R}
    (hH : h ≤ Hval) (hF : 0 < Fval) :
    0 ≤ (Hval - h) * Fval := by
  have ha : 0 ≤ Hval - h := by grind
  have hb : 0 ≤ Fval := by grind
  exact mul_nonneg ha hb

theorem virial_kernel_strict_left {Hval h Fval : R}
    (hH : Hval < h) (hF : Fval < 0) :
    0 < (Hval - h) * Fval := by
  have ha : 0 < h - Hval := by grind
  have hb : 0 < -Fval := by grind
  have hm : 0 < (h - Hval) * (-Fval) := mul_pos ha hb
  grind

theorem virial_kernel_strict_right {Hval h Fval : R}
    (hH : h < Hval) (hF : 0 < Fval) :
    0 < (Hval - h) * Fval := by
  have ha : 0 < Hval - h := by grind
  exact mul_pos ha hF

/-- Virial-convexity sign theorem:
from `h * I1 + I2 = 0` with `0 < h` and `0 ≤ I2`, deduce `I1 ≤ 0`. -/
theorem virial_sign_nonpos {h I1 I2 : R}
    (hh : 0 < h) (hI2 : 0 ≤ I2) (hvir : h * I1 + I2 = 0) :
    I1 ≤ 0 := by
  have hneg : h * I1 ≤ 0 := by grind
  have h1 : 0 ≤ -(h * I1) := by grind
  have h2 : 0 ≤ h * (-I1) := by grind
  by_cases hi : 0 ≤ -I1
  · grind
  · have hip : 0 < I1 := by grind
    have hp : 0 < h * I1 := mul_pos hh hip
    grind

/-- Strict virial-convexity sign theorem:
from `h * I1 + I2 = 0` with `0 < h` and `0 < I2`, deduce `I1 < 0`. -/
theorem virial_sign_strict_neg {h I1 I2 : R}
    (hh : 0 < h) (hI2 : 0 < I2) (hvir : h * I1 + I2 = 0) :
    I1 < 0 := by
  have hneg : h * I1 < 0 := by grind
  by_cases hi : I1 < 0
  · exact hi
  · have hnn : 0 ≤ I1 := by grind
    have hp : 0 ≤ h * I1 := mul_nonneg (by grind) hnn
    grind

/-- Homotopy monotonicity & equality characterization (non-strict):
if `f0 ≥ f1` and `f1 ≥ L`, then `f0 ≥ L`. -/
theorem homotopy_lower_bound {f0 f1 L : R}
    (hdec : f1 ≤ f0) (hlim : L ≤ f1) :
    L ≤ f0 := by
  grind

/-- Homotopy strict separation:
if `f0 > f1` (from strict negative derivative on `(0, 1]` and continuity at `0`)
and `f1 ≥ L`, then `f0 > L`. -/
theorem homotopy_strict_lower_bound {f0 f1 L : R}
    (hdrop : f1 < f0) (hlim : L ≤ f1) :
    L < f0 := by
  grind

end

end ConvexWellConicalRatio
