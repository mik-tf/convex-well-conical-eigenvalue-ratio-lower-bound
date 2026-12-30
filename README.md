# Sharp Conical Lower Bounds for the Fundamental Eigenvalue Ratio of Symmetric Confining Convex Potentials in All Dimensions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25774926.svg)](https://doi.org/10.5281/zenodo.25774926)

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25774926](https://doi.org/10.5281/zenodo.25774926). Preprint. CC BY 4.0.*

Universal sharp lower bounds on the fundamental eigenvalue ratio $\lambda_2(V)/\lambda_1(V)$ of even ($d = 1$) and radial ($d \ge 2$) confining convex Schrödinger operators $H_V = -\Delta + V$ on $\mathbb{R}^d$ in all dimensions $d \ge 1$, together with strict angular-momentum sector ordering and exact equality characterization $V(x) = c|x|$.

## Main results

- **1D Even Confining Convex Wells (Theorem 1):** For every even, non-constant, confining convex potential $V : \mathbb{R} \to [0, \infty)$ with $V(0) = 0$,
  $$\frac{\lambda_2(V)}{\lambda_1(V)} \ge \frac{|a_1|}{|a_1'|} = 2.2949779548\ldots,$$
  with equality if and only if $V(x) = c|x|$ for some $c > 0$.
- **All-Dimension $d \ge 2$ Radial Confining Convex Wells (Theorem 2):** For every $d \ge 2$ and every radial, non-constant, confining convex potential $V(x) = v(|x|) \ge 0$ with $v(0) = 0$:
  1. **Strict Sector Ordering:** $\lambda_{0,0}(V) < \lambda_{0,1}(V) < \lambda_{1,0}(V)$, so $\lambda_2(V) = \lambda_{0,1}(V)$ occurs exclusively in the dipole ($\ell = 1$) sector.
  2. **Sharp Conical Lower Bound:** $\lambda_2(V)/\lambda_1(V) \ge C_d^{\mathrm{cone}} := \mu_{0,1}^{(d)}/\mu_{0,0}^{(d)}$, with equality if and only if $V(x) = c|x|$ ($c > 0$), and exact $d = 3$ reduction $\mu_{0,0}^{(3)} = |a_1|$.
  3. **Certified Constants and Asymptotics:** $C_d^{\mathrm{cone}}$ is interval-certified for $1 \le d \le 12$ and satisfies $C_d^{\mathrm{cone}} = 1 + \frac{4}{3} d^{-1} + O(d^{-2})$ as $d \to \infty$.

## Contents

- `convex-well-conical-eigenvalue-ratio-lower-bound.pdf` and `paper.md`: the research paper.
- `intro/`: plain-language companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/fig1_convex_well_overview.pdf`).
- `figures/`: manuscript figures and `figures/make_figures.py`.
- `code/`: zero-libm C99 directed-rounding interval ODE certifier (`code/cert_convex_cone.c`), dual-compiler parity/audit script (`code/replay.sh`), and high-precision `mpmath`/SymPy cross-check (`code/mpmath_crosscheck.py`).
- `lean/`: standalone zero-`sorry` Lean 4.36.0 library (`lean/ConvexWellConicalRatio/`, `lean/AxiomsCheck.lean`, 29 audited declarations).
- `results/`: verification transcripts (`cert_convex_cone.txt`, `cert_sabotage.txt`, `mpmath_crosscheck.txt`, `cert_gcc15.txt`, `cert_gcc13.txt`, `lean_check.txt`) and `results/SHA256SUMS`.
- `PROVENANCE.md`: timeline, model-family provenance, unformalized-prose inventory, and authorship record.

## Verification

```bash
make check      # C99 zero-libm build, FMA=0/hwsqrt=0/x87=0/libm=0, 3-way parity, 6/6 sabotage
make mpmath     # High-precision mpmath + SymPy cross-checks
make figures    # redraws vector PDF figures
make pdf        # builds both PDFs via mdtexpdf
make lean       # runs lake build, AxiomsCheck.lean, and leanchecker
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean formalization are under the MIT License (`LICENSE`).
