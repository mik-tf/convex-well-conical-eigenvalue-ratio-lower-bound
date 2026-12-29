import ConvexWellConicalRatio.Basic

/-!
Linear-cone characterization, convex secant-slope monotonicity, scaling invariance
of eigenvalue ratios, exact `d = 3` Liouville-Airy reduction, and the exact
effective-potential factorization around `r_*` for large-dimension asymptotics.
-/
namespace ConvexWellConicalRatio
open Lean.Grind

section
variable {R : Type} [OF R]

/-- For a linear cone `V(r) = c * r`, `2 * V(r)/r + c = 3 * c` for all `r ≠ 0`. -/
theorem linear_cone_virial_const {c r : R} (hr : r ≠ 0) :
    2 * (c * r) / r + c = 3 * c := by
  have hinv : r * r⁻¹ = 1 := Field.mul_inv_cancel hr
  have h1 : (c * r) / r = c := by grind
  have h2 : 2 * (c * r) / r = 2 * ((c * r) / r) := by grind
  grind

/-- Conversely, integrating `(r^2 V(r))' = 3 c r^2` from `V(0) = 0` yields `r^2 V(r) = c r^3`,
which cancels `r^2` to `V(r) = c * r` for every `r > 0`. -/
theorem linear_cone_of_integrated_ode {Vval c r : R}
    (hr : 0 < r) (hint : r * r * Vval = c * (r * r * r)) :
    Vval = c * r := by
  have hr2 : 0 < r * r := sq_pos hr
  have hr2ne : r * r ≠ 0 := by grind
  have hinv := Field.mul_inv_cancel hr2ne
  grind

/-- Convexity slope monotonicity: for convex `V` with `V(0) = 0`, evaluating convexity at
`r1 = (r1 / r2) * r2 + (1 - r1 / r2) * 0` gives `V(r1) ≤ (r1 / r2) * V(r2)`, i.e.,
`V(r1) / r1 ≤ V(r2) / r2` for `0 < r1 ≤ r2`. -/
theorem convex_slope_mono {V1 V2 r1 r2 : R}
    (hr1 : 0 < r1) (hr2 : 0 < r2) (hconv : r2 * V1 ≤ r1 * V2) :
    V1 / r1 ≤ V2 / r2 := by
  have hinv1 : 0 < r1⁻¹ := inv_pos hr1
  have hinv2 : 0 < r2⁻¹ := inv_pos hr2
  have hprod : 0 < r1⁻¹ * r2⁻¹ := mul_pos hinv1 hinv2
  have hmul : (r2 * V1) * (r1⁻¹ * r2⁻¹) ≤ (r1 * V2) * (r1⁻¹ * r2⁻¹) :=
    mul_le_mul_of_nonneg_right (by grind) (by grind)
  have hne1 : r1 ≠ 0 := by grind
  have hne2 : r2 ≠ 0 := by grind
  have hi1 : r1 * r1⁻¹ = 1 := Field.mul_inv_cancel hne1
  have hi2 : r2 * r2⁻¹ = 1 := Field.mul_inv_cancel hne2
  grind

/-- Scaling invariance of the eigenvalue ratio under positive homogeneous scaling:
for a linearly homogeneous cone `V(x) = c |x|` (`c > 0`), `H_{cV}` scales both
eigenvalues by `s = c^(2/3) > 0` (unlike quadratic wells `c |x|^2`, which scale by `c^(1/2)`),
leaving `b / a` invariant. -/
theorem scaling_invariance_ratio {a b s : R} (ha : a ≠ 0) (hs : s ≠ 0) :
    (s * b) / (s * a) = b / a := by
  have hsa : s * a ≠ 0 := by
    intro h
    have hsinv : s * s⁻¹ = 1 := Field.mul_inv_cancel hs
    grind
  have hinv_sa : (s * a) * (s * a)⁻¹ = 1 := Field.mul_inv_cancel hsa
  have hinv_a : a * a⁻¹ = 1 := Field.mul_inv_cancel ha
  have hinv_s : s * s⁻¹ = 1 := Field.mul_inv_cancel hs
  grind

/-- Exact Liouville centrifugal shift identity:
`(d - 1)*(d - 3)/4 + ell*(ell + d - 2) = (ell + d/2 - 1)^2 - 1/4`. -/
theorem liouville_centrifugal_id (d ell : R) :
    (d - 1) * (d - 3) / 4 + ell * (ell + d - 2) =
    (ell + d / 2 - 1) * (ell + d / 2 - 1) - 1 / 4 := by
  have h4 : (4 : R) ≠ 0 := by grind
  have h2 : (2 : R) ≠ 0 := by grind
  have hi4 : (4 : R) * (4 : R)⁻¹ = 1 := Field.mul_inv_cancel h4
  have hi2 : (2 : R) * (2 : R)⁻¹ = 1 := Field.mul_inv_cancel h2
  grind

/-- Exact `d = 3, ell = 0` Airy reduction: the centrifugal shift vanishes identically! -/
theorem d3_airy_reduction :
    ((3 : Rat) - 1) * ((3 : Rat) - 3) / 4 + 0 * (0 + (3 : Rat) - 2) = 0 := by
  grind

/-- Exact effective-potential factorization around `r_*` (where `2 * k = r_*^3`):
`(r_*^3 / 2) / r^2 + r - (3/2) * r_* = ((r - r_*)^2 * (2*r + r_*)) / (2 * r^2)` for `r ≠ 0`. -/
theorem veff_exact_factorization {r rstar : R} (hr : r ≠ 0) :
    (rstar * rstar * rstar) / (2 * r * r) + r - (3 * rstar) / 2 =
    ((r - rstar) * (r - rstar) * (2 * r + rstar)) / (2 * r * r) := by
  have h2 : (2 : R) ≠ 0 := by grind
  have hi2 : (2 : R) * (2 : R)⁻¹ = 1 := Field.mul_inv_cancel h2
  have h2r2 : 2 * r * r ≠ 0 := by grind
  have hi2r2 : (2 * r * r) * (2 * r * r)⁻¹ = 1 := Field.mul_inv_cancel h2r2
  grind

end

end ConvexWellConicalRatio
