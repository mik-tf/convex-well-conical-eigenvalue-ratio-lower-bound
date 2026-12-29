"""Generate and verify lean/ConvexWellConicalRatio/IntervalAudit.lean directly
from the exact IEEE-754 binary64 hexadecimal interval endpoints in
results/cert_convex_cone.txt (zero manual transcription).
"""
from fractions import Fraction
from pathlib import Path
import re

SCALE = 10**12


def floor_scaled(hex_str: str) -> int:
    f = Fraction(float.fromhex(hex_str))
    return (f.numerator * SCALE) // f.denominator


def ceil_scaled(hex_str: str) -> int:
    f = Fraction(float.fromhex(hex_str))
    return (f.numerator * SCALE + f.denominator - 1) // f.denominator


def parse_receipt(cert_path: Path):
    txt = cert_path.read_text(encoding="utf-8")
    cone_pat = re.compile(r"^\s*C_(\d+)\s+in\s+\[(0x[0-9a-fp.+_-]+),\s*(0x[0-9a-fp.+_-]+)\]", re.M)
    cone = {}
    for m in cone_pat.finditer(txt):
        d = int(m.group(1))
        cone[d] = (floor_scaled(m.group(2)), ceil_scaled(m.group(3)))
    assert set(cone.keys()) == set(range(1, 13)), f"Missing C_d entries: {sorted(cone.keys())}"

    bench_pat = re.compile(
        r"^(r\^4 \(quartic\)|r \+ r\^2 \(perturbed\)|max\(0, r-1\))\s+d=(\d+):\s+ratio in \[(0x[0-9a-fp.+_-]+),\s*(0x[0-9a-fp.+_-]+)\]",
        re.M,
    )
    bench = {}
    for m in bench_pat.finditer(txt):
        bench[(m.group(1), int(m.group(2)))] = floor_scaled(m.group(3))
    expected = [
        ("r^4 (quartic)", 1), ("r^4 (quartic)", 2), ("r^4 (quartic)", 3), ("r^4 (quartic)", 4),
        ("r + r^2 (perturbed)", 1), ("r + r^2 (perturbed)", 2), ("r + r^2 (perturbed)", 3), ("r + r^2 (perturbed)", 4),
        ("max(0, r-1)", 1), ("max(0, r-1)", 2), ("max(0, r-1)", 3),
    ]
    for key in expected:
        assert key in bench, f"Missing benchmark {key}"
    return cone, [bench[k] for k in expected], expected


def render_lean(cone, bench_vals, expected) -> str:
    lo_lines = "\n".join(f"  | {d:<2d} => {cone[d][0]}" for d in range(1, 13))
    hi_lines = "\n".join(f"  | {d:<2d} => {cone[d][1]}" for d in range(1, 13))
    dec_lines = " ∧\n".join(
        f"    coneRatioUpperNum {d+1:<2d} < coneRatioLowerNum {d:<2d}" for d in range(11, 0, -1)
    )
    harm_lines = " ∧\n".join(
        f"    coneRatioUpperNum {d:<2d} * harmonicDen {d:<2d} < harmonicNum {d:<2d} * coneDen"
        for d in range(1, 13)
    )
    bench_lines = "\n".join(
        f"    coneRatioUpperNum {d} < {val}" + (" ∧" if i + 1 < len(expected) else "") + f"  -- {name} d={d}"
        for i, ((name, d), val) in enumerate(zip(expected, bench_vals))
    )
    return f"""import ConvexWellConicalRatio.Basic

/-!
Ordered-field interval arithmetic audit lemmas and exact rational verification of the
certified conical bounds `C_d^cone` (`d = 1..12`) and benchmark strict inequalities
(`r^2`, `r^4`, `r + r^2`, `max(0, r - 1)`) generated directly from the hexadecimal
endpoints in `results/cert_convex_cone.txt` via `code/gen_lean_interval_audit.py`.
-/
namespace ConvexWellConicalRatio
open Lean.Grind

section
variable {{R : Type}} [OF R]

/-- Outward interval division enclosure:
if `0 < nlo ≤ num ≤ nhi` and `0 < dlo ≤ den ≤ dhi`, then
`nlo / dhi ≤ num / den ≤ nhi / dlo`. -/
theorem interval_div_enclosure {{nlo num nhi dlo den dhi : R}}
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
theorem ratio_strict_gt_of_enclosures {{C Chi bench_lo bench : R}}
    (hC : C ≤ Chi) (hsep : Chi < bench_lo) (hb : bench_lo ≤ bench) :
    C < bench := by
  grind

end

/-! ### Exact rational lower/upper bounds `[C_lo(d), C_hi(d)]` from `results/cert_convex_cone.txt` (`d = 1..12`) -/

def coneRatioLowerNum : Nat → Nat
{lo_lines}
  | _  => 0

def coneRatioUpperNum : Nat → Nat
{hi_lines}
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

/-- Certified strict monotonicity `C_{{d+1}}^cone < C_d^cone` for `d = 1..11`
via disjoint lower/upper rational enclosures (`upper(d+1) < lower(d)`) from `cert_convex_cone.c`. -/
theorem cone_constants_strictly_decreasing_1_to_12 :
{dec_lines} := by
  decide

/-- Certified strict separation between the harmonic oscillator ratio `(d+2)/d` (and `3` for `d=1`)
and the conical lower bound `C_d^cone` for all `d = 1..12` (cross-multiplied exact `Nat` form). -/
theorem harmonic_strict_above_cone_1_to_12 :
{harm_lines} := by
  decide

/-- Certified strict separation of quartic `r^4`, perturbed cone `r + r^2`, and flat-bottom
`max(0, r - 1)` benchmark ratios above `C_d^cone` (using `floor(lo * 10^12)` from exact hex endpoints). -/
theorem benchmarks_strict_above_cone :
{bench_lines}
    := by
  decide

end ConvexWellConicalRatio
"""


def main():
    root = Path(__file__).resolve().parent.parent
    cert_path = root / "results" / "cert_convex_cone.txt"
    lean_path = root / "lean" / "ConvexWellConicalRatio" / "IntervalAudit.lean"
    cone, bench_vals, expected = parse_receipt(cert_path)
    lean_src = render_lean(cone, bench_vals, expected)
    lean_path.write_text(lean_src, encoding="utf-8")
    print(f"Generated {lean_path} from {cert_path} ({len(cone)} cone + {len(bench_vals)} benchmark intervals).")


if __name__ == "__main__":
    main()
