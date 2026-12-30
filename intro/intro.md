---
title: "Conical Wells: Why the Sharp Cone Minimizes the Fundamental Energy Ratio of Symmetric Convex Potentials"
author: "Michaël Perreault"
description: "A plain-English introduction to sharp conical lower bounds for the fundamental eigenvalue ratio of symmetric confining convex potentials across all dimensions: why the linear cone V(x) = c|x| sets the universal floor for even 1D wells and radial wells in every dimension d >= 2, and why the dipole oscillation always precedes the first radial overtone."
date: "2026-12-30"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Conical lower bounds for convex wells"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Suppose a quantum particle moves in a symmetric confining bowl-shaped potential $V(x)$ that grows without bound at infinity, has its minimum at the origin ($V(0) = 0$), and is convex. What is the smallest possible energy ratio $\lambda_2 / \lambda_1$ between its first excited energy and its ground-state energy? While decades of spectral theory have focused on upper bounds for eigenvalue ratios or additive gaps on bounded intervals, this plain-English companion introduces a universal lower bound across the entire space $\mathbb{R}^d$ in every dimension under even ($d = 1$) or radial ($d \ge 2$) symmetry. In one dimension, for any even confining convex potential, the ratio can never drop below the Airy ratio $|a_1|/|a_1'| = 2.2949779548\ldots$, achieved uniquely by the sharp V-shaped cone $V(x) = c|x|$. In every higher dimension $d \ge 2$, for any radial confining convex potential, the first excited state is always a dipole oscillation rather than a radial overtone, and the ratio is uniquely minimized by the radial cone $V(x) = c|x|$, approaching $1 + \frac{4}{3} d^{-1}$ as the dimension grows.

**Keywords.** Schrödinger operator, convex potential, eigenvalue ratio, Airy function, conical potential, Brascamp-Lieb log-concavity.

**MSC 2020.** 35P15 (primary); 35J10, 34L15, 81Q10 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25774926](https://doi.org/10.5281/zenodo.25774926). Preprint. CC BY 4.0.*

# The shape of a quantum bowl {#sec.bowl}

In quantum mechanics, a particle trapped inside a potential energy well $V(x)$ vibrates only at discrete quantized energy levels $\lambda_1 < \lambda_2 \le \lambda_3 \le \cdots$, the eigenvalues of the Schrödinger operator $H_V = -\Delta + V(x)$. The lowest energy $\lambda_1$ sets the ground state, while $\lambda_2$ sets the first excited state. Because replacing $V(x)$ by $\alpha^2 V(\alpha x)$ ($\alpha > 0$) rescales every eigenvalue by $\alpha^2$ (and amplitude scaling $c|x|$ rescales conical eigenvalues uniformly by $c^{2/3}$), the dimensionless energy ratio $\lambda_2(V)/\lambda_1(V)$ measures the pure *shape* of the confining well.

For the familiar isotropic harmonic oscillator $V(x) = |x|^2$, the energy ratio is exact and elementary: $3$ in one dimension, and $(d + 2)/d$ in $d$ dimensions. In the tested examples shown in Figure \ref{fig.intro}, steeper bowls like the quartic well $V(x) = |x|^4$ and the flat-bottom trough $\max(0, |x| - 1)$ both give higher ratios than the harmonic oscillator, while anisotropic harmonic oscillators in $d \ge 2$ can push the ratio arbitrarily close to $1$. A natural question arises: among all symmetric (even in $d = 1$, radial in $d \ge 2$) confining convex bowls with $V(0) = 0$, how *low* can $\lambda_2/\lambda_1$ go?

![Comparison of confining convex potentials and sharp conical lower bounds. Panel (a) displays four one-dimensional convex wells: the sharp linear cone $|x|$, the harmonic parabola $x^2$, the steeper quartic $x^4$, and the flat-bottom trough $\max(0, |x|-1)$. Panel (b) plots the universal lower bound $C_d^{\mathrm{cone}}$ across space dimensions $1 \le d \le 12$ alongside the harmonic benchmark.](figures/fig1_convex_well_overview.pdf){#fig.intro}

Figure \ref{fig.intro} compares four representative convex wells in one dimension and plots the sharp conical floor across dimensions $1 \le d \le 12$.

<!-- audio-description
Two-panel vector plot. Panel (a) plots four symmetric convex potentials on [-2.1, 2.1]: the V-shaped cone |x| (blue solid, ratio 2.2950), harmonic x^2 (green dashed, ratio 3.0000), quartic x^4 (orange dotted, ratio 3.5834), and flat-bottom max(0, |x|-1) (purple dash-dot, ratio 3.3606). Panel (b) plots the sharp conical floor C_d^cone from d=1 (2.2950) down to d=12 (1.1106) below the harmonic curve (d+2)/d, with the forbidden region below C_d^cone shaded (no symmetric convex well below C_d^cone).
-->

# Why the sharp cone wins in one dimension {#sec.oned}

In one dimension, for any even confining convex well $V(x)$ with $V(0) = 0$, the ground state $\psi_1$ is even and positive while the first excited state $\psi_2$ is odd with a single node at the origin. The linear cone $V(x) = c|x|$ solves directly via the classical Airy function $\mathrm{Ai}$, whose first derivative zero $-a_1'$ and first function zero $-a_1$ give
$$\frac{\lambda_2(c|x|)}{\lambda_1(c|x|)} = \frac{|a_1|}{|a_1'|} = \frac{2.3381074104\ldots}{1.0187929716\ldots} \approx 2.2949779548.$$
Any smoother or steeper symmetric convex well, such as $x^2$, $x^4$, or a flat-bottomed trough, pulls the excited state upward faster than the ground state relative to its energy, forcing $\lambda_2(V)/\lambda_1(V) > |a_1|/|a_1'|$ strictly whenever $V$ is not a pure cone.

# Why the dipole comes first in higher dimensions {#sec.dipole}

In two or more dimensions ($d \ge 2$), rotational symmetry of a radial potential $V(x) = v(|x|)$ splits the spectrum into angular momentum sectors $\ell = 0, 1, 2, \dots$. Two competing candidates vie for the first excited energy $\lambda_2(V)$:

- **The dipole mode ($\ell = 1$):** one angular nodal plane passing through the origin, with $d$-fold degeneracy.
- **The first radial overtone ($\ell = 0$, one radial node):** spherically symmetric with a spherical nodal shell around the origin.

By log-concavity of the ground state (a theorem of Brascamp and Lieb), the radial profile $u_0(r) = e^{-f(r)}$ satisfies $f''(r) \ge 0$. Differentiating the conjugated radial overtone turns it into an exact test state for the dipole sector plus an extra nonnegative potential $2 f''(r)$ that is strictly positive somewhere. Consistent with classical level-ordering results of Baumgartner, Grosse, and Martin [BGM84; BGM85], Ashbaugh and Benguria [AB88], and Benguria and Linde [BL06], this self-contained proof yields $\lambda_{0,0}(V) < \lambda_{0,1}(V) < \lambda_{1,0}(V)$ for finite radial confining convex potentials (including nonsmooth corners and $d = 2$): the dipole excitation always arrives strictly before the first radial overtone, so $\lambda_2(V) = \lambda_{0,1}(V)$.

# Sliding smoothly to the cone {#sec.homotopy}

Rather than searching over an abstract space of convex functions, the proof connects any convex well $V(r)$ directly to the cone through the family $U_t(r) = V(r) + t r$ for $t \ge 0$. At each $t$, a weighted Wronskian flux identity forces the eigenfunction ratio $v_t/u_t$ to increase strictly everywhere on $(0, \infty)$, and a dilation virial identity forces the energy-normalized density difference $v_t^2/b_t - u_t^2/a_t$ to cross from negative to positive at a unique radius $s_t$. Because $V$ is convex with $V(0) = 0$, the virial slope $H_t(r) = 2 U_t(r)/r + U_t'(r)$ increases monotonically, so for any intermediate crossing slope $h_t \in [H_t^-(s_t), H_t^+(s_t)]$ ($h_t > 0$) the difference $H_t - h_t$ matches the sign of the crossing weakly almost everywhere and drives the logarithmic derivative $\frac{d}{dt}\ln(b_t/a_t)$ strictly negative unless $V(r) = c r$. Rescaling coordinates by $t^{-1/3}$ as $t \to \infty$ lands squarely on the conical ratio $C_d^{\mathrm{cone}}$, closing both the inequality and the uniqueness of the cone in one stroke. As the dimension $d$ grows, the centrifugal barrier concentrates the ground and dipole modes around $r_* \asymp 2^{-1/3} d^{2/3}$ and yields $C_d^{\mathrm{cone}} = 1 + \frac{4}{3} d^{-1} + O(d^{-2})$.

# Verification and scope {#sec.scope}

All core algebraic steps of the flux-crossing, virial-sign, homotopy-monotonicity, linear-cone, and Liouville-Airy identities are formalized without `sorry` in the standalone Lean 4.36.0 library `lean/ConvexWellConicalRatio/`, audited in `lean/AxiomsCheck.lean` (`lake env leanchecker` exit 0), along with exact rational verification of the strict decrease $C_{d+1}^{\mathrm{cone}} < C_d^{\mathrm{cone}}$ ($1 \le d \le 11$) and benchmark separations. Concrete conical lower bounds for dimensions $1$ through $12$ and strict separations on benchmark wells ($|x|^2$, $|x|^4$, $|x| + |x|^2$, and $\max(0, |x|-1)$) are certified by the authoritative zero-libm directed-rounding C99 interval ODE solver `code/cert_convex_cone.c` with byte-identical `-O0`, `-O2`, and sanitizer parity and a paired 6-target sabotage suite, independently cross-checked at high precision in `code/mpmath_crosscheck.py`. The results apply specifically to even 1D confining convex potentials and radial $d \ge 2$ confining convex potentials for the fundamental eigenvalue ratio $\lambda_2/\lambda_1$; asymmetric 1D wells, higher 1D gap ratios, and radial overtone ratios are outside the scope of the present bounds.

# Acknowledgements {#sec.ack}

We are grateful to Baumgartner, Grosse, and Martin [BGM84; BGM85], Ashbaugh and Benguria [AB88; AB89; AB93], Benguria and Linde [BL06], Brascamp and Lieb [BL76], Lavine [Lav94], and Andrews and Clutterbuck [AC11], whose spectral comparison and eigenvalue-gap theory laid the foundations for this work.

# Use of AI {#sec.ai}

Gemini (Google), ChatGPT (OpenAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# References {#sec.references}

- **[AB88]** M. S. Ashbaugh, R. D. Benguria, *Log-concavity of the ground state of Schrödinger operators: A new proof of the Baumgartner-Grosse-Martin inequality*, Phys. Lett. A **131** (1988), no. 4-5, 273-276, doi:10.1016/0375-9601(88)90026-6.
- **[AB89]** M. S. Ashbaugh, R. D. Benguria, *Optimal lower bound for the gap between the first two eigenvalues of one-dimensional Schrödinger operators with symmetric single-well potentials*, Proc. Amer. Math. Soc. **105** (1989), no. 2, 419-424, doi:10.2307/2046959.
- **[AB93]** M. S. Ashbaugh, R. D. Benguria, *Eigenvalue ratios for Sturm-Liouville operators*, J. Differential Equations **103** (1993), no. 1, 205-219, doi:10.1006/jdeq.1993.1047.
- **[AC11]** B. Andrews, J. Clutterbuck, *Proof of the fundamental gap conjecture*, J. Amer. Math. Soc. **24** (2011), no. 3, 899-916, doi:10.1090/s0894-0347-2011-00699-1, arXiv:1006.1686.
- **[BGM84]** B. Baumgartner, H. Grosse, A. Martin, *The Laplacian of the potential and the order of energy levels*, Phys. Lett. B **146** (1984), no. 5, 363-366, doi:10.1016/0370-2693(84)91715-5.
- **[BGM85]** B. Baumgartner, H. Grosse, A. Martin, *Order of levels in potential models*, Nucl. Phys. B **254** (1985), 528-542, doi:10.1016/0550-3213(85)90231-7.
- **[BL06]** R. D. Benguria, H. Linde, *A second eigenvalue bound for the Dirichlet Schrödinger operator*, Commun. Math. Phys. **267** (2006), 741-755, doi:10.1007/s00220-006-0041-1, arXiv:math-ph/0511032.
- **[BL76]** H. J. Brascamp, E. H. Lieb, *On extensions of the Brunn-Minkowski and Prékopa-Leindler theorems, including inequalities for log concave functions, and with an application to the diffusion equation*, J. Funct. Anal. **22** (1976), no. 4, 366-389, doi:10.1016/0022-1236(76)90004-5.
- **[Lav94]** R. B. Lavine, *The eigenvalue gap for one-dimensional convex potentials*, Proc. Amer. Math. Soc. **121** (1994), no. 3, 815-821, doi:10.1090/s0002-9939-1994-1185270-4.
