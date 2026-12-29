import ConvexWellConicalRatio.Basic

/-!
Ordered-field interval arithmetic audit lemmas and exact rational verification of the
certified conical bounds `C_d^cone` (`d = 1..12`) and benchmark strict inequalities
(`r^2`, `r^4`, `r + r^2`, `max(0, r - 1)`) generated directly from the hexadecimal
endpoints in `results/cert_convex_cone.txt` via `code/gen_lean_interval_audit.py`.
-/
namespace ConvexWellConicalRatio
open Lean.Grind

section
variable {R : Type} [OF R]

/-- Outward interval division enclosure:
if `0 < nlo ≤ num ≤ nhi` and `0 < dlo ≤ den ≤ dhi`, then
`nlo / dhi ≤ num / den ≤ nhi / dlo`. -/
theorem interval_div_enclosure {nlo num nhi dlo den dhi : R}
    (hnlo : 0 < nlo) (hnl : nlo ≤ num) (hnh : num ≤ nhi)
    (hdlo : 0 < dlo) (hdl : dlo ≤ den) (hdh : den ≤ dhi) :
    nlo / dhi ≤ num / den ∧ num / den ≤ nhi / dlo := by
  have hden_pos : 0 < den := by grind
  have hdhi_pos : 0 < dhi := by grind
  have hinv_den : 0 < den⁻¹ := inv_pos hden_pos
  have hinv_dlo : 0 < dlo⁻¹ := inv_pos hdlo
  have hinv_dhi : 0 < dhi⁻¹ := inv_pos hdhi_pos
  have hinv1 : dhi⁻¹ ≤ den⁻¹ := by
    have hprod_pos : 0 ≤ den⁻¹ * dhi⁻¹ := mul_nonneg (by grind) (by grind)
    have hmul : (den * (den⁻¹ * dhi⁻¹)) ≤ (dhi * (den⁻¹ * dhi⁻¹)) :=
      mul_le_mul_of_nonneg_right hprod_pos hdh
    have hne_den : den ≠ 0 := by grind
    have hne_dhi : dhi ≠ 0 := by grind
    have hi1 : den * den⁻¹ = 1 := Field.mul_inv_cancel hne_den
    have hi2 : dhi * dhi⁻¹ = 1 := Field.mul_inv_cancel hne_dhi
    grind
  have hinv2 : den⁻¹ ≤ dlo⁻¹ := by
    have hprod_pos : 0 ≤ dlo⁻¹ * den⁻¹ := mul_nonneg (by grind) (by grind)
    have hmul : (dlo * (dlo⁻¹ * den⁻¹)) ≤ (den * (dlo⁻¹ * den⁻¹)) :=
      mul_le_mul_of_nonneg_right hprod_pos hdl
    have hne_dlo : dlo ≠ 0 := by grind
    have hne_den : den ≠ 0 := by grind
    have hi1 : dlo * dlo⁻¹ = 1 := Field.mul_inv_cancel hne_dlo
    have hi2 : den * den⁻¹ = 1 := Field.mul_inv_cancel hne_den
    grind
  have hd_nlo : nlo / dhi = nlo * dhi⁻¹ := by grind
  have hd_num : num / den = num * den⁻¹ := by grind
  have hd_nhi : nhi / dlo = nhi * dlo⁻¹ := by grind
  constructor
  · have hm1 : nlo * dhi⁻¹ ≤ nlo * den⁻¹ := mul_le_mul_of_nonneg_left (by grind) hinv1
    have hm2 : nlo * den⁻¹ ≤ num * den⁻¹ := mul_le_mul_of_nonneg_right (by grind) hnl
    grind
  · have hm1 : num * den⁻¹ ≤ nhi * den⁻¹ := mul_le_mul_of_nonneg_right (by grind) hnh
    have hm2 : nhi * den⁻¹ ≤ nhi * dlo⁻¹ := mul_le_mul_of_nonneg_left (by grind) hinv2
    grind

/-- Strict benchmark separation from certified interval enclosures:
if `C ≤ Chi`, `Chi < bench_lo`, and `bench_lo ≤ bench`, then `C < bench`. -/
theorem ratio_strict_gt_of_enclosures {C Chi bench_lo bench : R}
    (hC : C ≤ Chi) (hsep : Chi < bench_lo) (hb : bench_lo ≤ bench) :
    C < bench := by
  grind

end

/-! ### Exact rational lower/upper bounds `[C_lo(d), C_hi(d)]` from `results/cert_convex_cone.txt` (`d = 1..12`) -/

def coneRatioLowerNum : Nat → Nat
  | 1  => 2294977954822
  | 2  => 1653274421066
  | 3  => 1437596283189
  | 4  => 1329170622438
  | 5  => 1263868067150
  | 6  => 1220211466590
  | 7  => 1188961614445
  | 8  => 1165484778724
  | 9  => 1147200180945
  | 10 => 1132556095875
  | 11 => 1120563302867
  | 12 => 1110561315007
  | _  => 0

def coneRatioUpperNum : Nat → Nat
  | 1  => 2294977954824
  | 2  => 1653274421069
  | 3  => 1437596283191
  | 4  => 1329170622440
  | 5  => 1263868067151
  | 6  => 1220211466592
  | 7  => 1188961614447
  | 8  => 1165484778725
  | 9  => 1147200180947
  | 10 => 1132556095876
  | 11 => 1120563302868
  | 12 => 1110561315009
  | _  => 0

def coneDen : Nat := 1000000000000

def coneRatioLowerRat (d : Nat) : Rat :=
  (coneRatioLowerNum d : Rat) / (coneDen : Rat)

def coneRatioUpperRat (d : Nat) : Rat :=
  (coneRatioUpperNum d : Rat) / (coneDen : Rat)

def harmonicNum : Nat → Nat
  | 1 => 3
  | d => d + 2

def harmonicDen : Nat → Nat
  | 1 => 1
  | d => d

/-- Certified strict monotonicity `C_{d+1}^cone < C_d^cone` for `d = 1..11`
via disjoint lower/upper rational enclosures (`upper(d+1) < lower(d)`) from `cert_convex_cone.c`. -/
theorem cone_constants_strictly_decreasing_1_to_12 :
    coneRatioUpperNum 12 < coneRatioLowerNum 11 ∧
    coneRatioUpperNum 11 < coneRatioLowerNum 10 ∧
    coneRatioUpperNum 10 < coneRatioLowerNum 9  ∧
    coneRatioUpperNum 9  < coneRatioLowerNum 8  ∧
    coneRatioUpperNum 8  < coneRatioLowerNum 7  ∧
    coneRatioUpperNum 7  < coneRatioLowerNum 6  ∧
    coneRatioUpperNum 6  < coneRatioLowerNum 5  ∧
    coneRatioUpperNum 5  < coneRatioLowerNum 4  ∧
    coneRatioUpperNum 4  < coneRatioLowerNum 3  ∧
    coneRatioUpperNum 3  < coneRatioLowerNum 2  ∧
    coneRatioUpperNum 2  < coneRatioLowerNum 1  := by
  decide

/-- Certified strict separation between the harmonic oscillator ratio `(d+2)/d` (and `3` for `d=1`)
and the conical lower bound `C_d^cone` for all `d = 1..12` (cross-multiplied exact `Nat` form). -/
theorem harmonic_strict_above_cone_1_to_12 :
    coneRatioUpperNum 1  * harmonicDen 1  < harmonicNum 1  * coneDen ∧
    coneRatioUpperNum 2  * harmonicDen 2  < harmonicNum 2  * coneDen ∧
    coneRatioUpperNum 3  * harmonicDen 3  < harmonicNum 3  * coneDen ∧
    coneRatioUpperNum 4  * harmonicDen 4  < harmonicNum 4  * coneDen ∧
    coneRatioUpperNum 5  * harmonicDen 5  < harmonicNum 5  * coneDen ∧
    coneRatioUpperNum 6  * harmonicDen 6  < harmonicNum 6  * coneDen ∧
    coneRatioUpperNum 7  * harmonicDen 7  < harmonicNum 7  * coneDen ∧
    coneRatioUpperNum 8  * harmonicDen 8  < harmonicNum 8  * coneDen ∧
    coneRatioUpperNum 9  * harmonicDen 9  < harmonicNum 9  * coneDen ∧
    coneRatioUpperNum 10 * harmonicDen 10 < harmonicNum 10 * coneDen ∧
    coneRatioUpperNum 11 * harmonicDen 11 < harmonicNum 11 * coneDen ∧
    coneRatioUpperNum 12 * harmonicDen 12 < harmonicNum 12 * coneDen := by
  decide

/-- Certified strict separation of quartic `r^4`, perturbed cone `r + r^2`, and flat-bottom
`max(0, r - 1)` benchmark ratios above `C_d^cone` (using `floor(lo * 10^12)` from exact hex endpoints). -/
theorem benchmarks_strict_above_cone :
    coneRatioUpperNum 1 < 3583373136308 ∧  -- r^4 (quartic) d=1
    coneRatioUpperNum 2 < 2300477773357 ∧  -- r^4 (quartic) d=2
    coneRatioUpperNum 3 < 1870804175008 ∧  -- r^4 (quartic) d=3
    coneRatioUpperNum 4 < 1655117948896 ∧  -- r^4 (quartic) d=4
    coneRatioUpperNum 1 < 2669492354457 ∧  -- r + r^2 (perturbed) d=1
    coneRatioUpperNum 2 < 1857764421643 ∧  -- r + r^2 (perturbed) d=2
    coneRatioUpperNum 3 < 1581620395190 ∧  -- r + r^2 (perturbed) d=3
    coneRatioUpperNum 4 < 1441462514814 ∧  -- r + r^2 (perturbed) d=4
    coneRatioUpperNum 1 < 3360585114461 ∧  -- max(0, r-1) d=1
    coneRatioUpperNum 2 < 2110808620453 ∧  -- max(0, r-1) d=2
    coneRatioUpperNum 3 < 1693917144038  -- max(0, r-1) d=3
    := by
  decide

end ConvexWellConicalRatio
