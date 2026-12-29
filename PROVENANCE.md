# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI)
Priority auditor model family: ChatGPT (OpenAI)
Writing reviewer model family: Qwen (Alibaba)

## Commit log

| Date (UTC) | Milestone |
|---|---|
| 2026-12-29 | Milestone 1: Zero-libm C99 directed-rounding interval ODE solver (`code/cert_convex_cone.c`, `code/replay.sh`), dual-compiler GCC 15.2.0 / GCC 13.3.0 machine-code and 3-way `-O0 == -O2 == ASan+UBSan` verification, paired 6/6 sabotage suite (`results/cert_sabotage.txt`), independent high-precision `mpmath`/SymPy cross-checks (`code/mpmath_crosscheck.py`, `results/mpmath_crosscheck.txt`), adversarial boundary-hypothesis scan (`results/boundary_scan.txt`), and zero-`sorry` standalone Lean 4.36.0 library (`lean/ConvexWellConicalRatio/`, `lean/AxiomsCheck.lean`, 29 audited declarations, `lake env leanchecker` exit `0`, `results/lean_check.txt`). |
| 2026-12-29 | Milestone 2: Manuscript (`paper.md`), plain-English companion (`intro/intro.md`), three two-panel vector PDF figures (`figures/make_figures.py`), compiled PDFs (`0` errors, `0` overfulls, clean `paper-lint`, `pdf-clean-check`, `bib-check`), dated 2026-12-29 literature and Lean Zulip priority logs, and release packaging metadata. |
| 2026-12-29 | Milestone 3 (Round 2 fixes): Symmetry-qualified title/scope, BGM84/85 & AB88 & BL06 priority citations, Horvath-Kiss 2005/2006 separation, Lemma 2.2 Schauder + $1/|\mathbb{S}^{d-1}|$ + cutoff Rayleigh-Ritz precision, Lemmas 3.2-3.3 flat-bottom $H_t^-(s_t) > 0$ closure, direct scaling virial proof for large-$d$ asymptotics, C99 MXCSR/FTZ/DAZ and `g_bad` hardening, entire-series $(R, N)$-stability `mpmath` cross-check, and Lean `IntervalAudit.lean` disjoint monotonicity (`upper(d+1) < lower(d)`) + hex-receipt-generated rational bounds. |

## Authorship

- Idea and mathematical direction: Michaël Perreault (ORCID 0009-0003-0017-7658).
- AI assistance: disclosed in the `Use of AI` sections of `paper.md` and `intro/intro.md` using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Qwen (Alibaba)`).

## Cross-Family Adversarial Priority Audit

Priority auditor model family: ChatGPT (OpenAI)

- Scope checked: Inspected proof bodies, theorem statements, hypotheses, and intermediate estimates of accessible classical and 2024-2026 literature (not merely title/abstract keyword searches), including Baumgartner, Grosse, and Martin (1984, 1985), Ashbaugh and Benguria (1988, 1989, 1993), Benguria and Linde (2006), Horvath and Kiss (2005, 2006), Brascamp and Lieb (1976), Lavine (1994), Andrews and Clutterbuck (2011), Ling and Lu (2010), and the inspected arXiv/Hexagon/Zenodo records archived in the dated 2026-12-29 literature and Lean Zulip priority records (with Zenodo records 24797643 and 24801521 assessed via indexed metadata due to direct Zenodo access failure, Crossref 429 supplemented by web searches, and two Zulip API queries capped at 100 messages).
- Finding: Classical BGM / Ashbaugh-Benguria ordering covers the $\lambda_{0,1} < \lambda_{1,0}$ comparison for smooth central potentials with $\Delta V \ge 0$ or $(rV)'' \ge 0$; Theorem 2(a) is framed transparently as a self-contained proof covering all finite radial confining convex potentials (including nonsmooth corners and $d = 2$). No prior statement or proof of the sharp conical lower bounds and equality rigidity in Theorems 1 and 2(b), or the large-$d$ asymptotic Theorem 2(c), was found among the inspected sources.

## Unformalized-Prose Lemma Inventory

Within the layered verification boundary, Lean 4.36.0 (`lean/ConvexWellConicalRatio/`, 29 declarations audited in `lean/AxiomsCheck.lean`, 0 `sorry`, 0 `native_decide`, `lake env leanchecker` exit 0, standard axioms `{propext, Classical.choice, Quot.sound}` only) formalizes the ordered-field prelude (`Basic.lean`), the single-crossing sign logic, monotone-crossing virial kernel nonnegativity, virial sign theorem, and homotopy bounds (`FluxAndVirial.lean`), the linear-cone characterization, convex slope monotonicity, scaling invariance, and Liouville-Airy and effective-potential algebraic identities (`ConeAlgebra.lean`), and the interval division enclosure and rational separation audits (`upper(d+1) < lower(d)` monotonicity and benchmark separations) for `C_d^cone` across `d = 1..12` and benchmark wells (`IntervalAudit.lean`).

The following analytic continuum steps are proved in full in prose in `paper.md` (Sections 2 through 4) rather than inside the standalone zero-Mathlib Lean 4 kernel, with concrete dimensional constants and benchmark separations certified authoritatively in `code/cert_convex_cone.c` and independently cross-checked at high precision in `code/mpmath_crosscheck.py`:

| Lemma / Result | Exact Proof Location in `paper.md` | Status (`new` or `cited`) | Checked by Referee Family | Why not in Lean |
|---|---|---|---|---|
| Quadratic form domain $\mathcal{D}(Q_V)$, Rellich compact resolvent, 1D Sturm-Liouville simplicity and nodal ordering | Section 2 (Lemma 2.1) | cited + new deduction | ChatGPT (OpenAI) | Sobolev form domains and Sturm-Liouville oscillation theory outside standalone zero-Mathlib Lean kernel |
| Elliptic bootstrapping + Schauder $C^2$ regularity, Brascamp-Lieb ground-state log-concavity ($f'' \ge 0$), Wronskian positivity $\phi > 0$, cutoff dipole Rayleigh-Ritz, and $\lambda_{0,1} < \lambda_{1,0}$ | Section 2 (Lemma 2.2) | cited [BL76; BGM84; AB88] + new deduction | ChatGPT (OpenAI) | Elliptic regularity, Prékopa-Leindler heat-kernel log-concavity, and Sobolev cutoff limits outside standalone Lean kernel |
| Weighted Wronskian flux identity, $H^1$ flux integrability at infinity, and strict monotonicity $R_t' > 0$ | Section 3 (Lemma 3.1) | new | ChatGPT (OpenAI) | Differentiability of eigenmodes and $H^1$-integrability flux decay outside standalone Lean kernel |
| Dilation-virial identity $\int w(2 U_t + r U_t') F_t \, dr = 0$ along $R_n \to \infty$, $K_t \ge 0$ exterior positivity, and unique crossing $s_t$ | Section 3 (Lemma 3.2) | new | ChatGPT (OpenAI) | Lebesgue integration by parts, monotone convergence, and a.e. convex derivatives outside standalone Lean kernel |
| $H_V$-form-boundedness of $r$, Kato type `(a)`/`(B)` analyticity, $H_t^-(s_t) > 0$ positivity, Feynman-Hellmann derivative $\frac{d}{dt}\ln(b_t/a_t) \le 0$, and $t \to \infty$ rescaled sector convergence | Section 3 (Lemmas 3.3 and 3.4) | cited [Kat95] + new deduction | ChatGPT (OpenAI) | Kato analytic perturbation theory and $C_c^\infty$ form-domain approximation outside standalone Lean kernel |
| Exact 1D Airy solutions, $d = 3$ Airy identity $\mu_{0,0}^{(3)} = |a_1|$, Gaussian trial bound, scaling virial $\langle r \rangle_\nu = \frac{2}{3}\mu(\nu)$, $k\langle r^{-2} \rangle_\nu \le \frac{1}{3}\mu(\nu)$ + Jensen bound, and large-$d$ asymptotic $C_d^{\mathrm{cone}} = 1 + \frac{4}{3}d^{-1} + O(d^{-2})$ | Section 4 (Theorem 2(c)) | new | ChatGPT (OpenAI) | Special functions ($\mathrm{Ai}$), spectral expectation integrals, and ODE asymptotics outside standalone Lean kernel (algebraic identities formalized in `ConeAlgebra.lean`) |
