---
title: "Sharp Conical Lower Bounds for the Fundamental Eigenvalue Ratio of Symmetric Confining Convex Potentials in All Dimensions"
author: "Michaël Perreault"
description: "Universal sharp lower bounds on the fundamental eigenvalue ratio lambda_2(V)/lambda_1(V) of even (d = 1) and radial (d >= 2) confining convex Schrödinger operators -Delta + V on R^d in all dimensions, proved via Brascamp-Lieb log-concavity, conjugated radial-to-angular operator comparison, and a direct dilation-virial homotopy with exact equality characterization V(x) = c|x|."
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
    \usepackage{needspace}
    \numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We establish sharp universal lower bounds for the fundamental eigenvalue ratio $\lambda_2(V)/\lambda_1(V)$ of symmetric confining convex Schrödinger operators $H_V = -\Delta + V$ on $L^2(\mathbb{R}^d)$ across all dimensions $d \ge 1$. First, in dimension $d = 1$, for every even, non-constant, confining convex potential $V : \mathbb{R} \to [0, \infty)$ with $V(0) = 0$ (finite everywhere on $\mathbb{R}$), we prove $\lambda_2(V)/\lambda_1(V) \ge |a_1|/|a_1'| = 2.2949779548\ldots$, where $-a_1' < 0$ and $-a_1 < 0$ denote the first zeros of $\mathrm{Ai}'$ and $\mathrm{Ai}$, with equality if and only if $V(x) = c|x|$ for some $c > 0$. Second, in every dimension $d \ge 2$, for every radial, non-constant, confining convex potential $V(x) = v(|x|) \ge 0$ with $v(0) = 0$, we give a self-contained proof (extending classical level-ordering results of Baumgartner, Grosse, and Martin and of Ashbaugh and Benguria to all finite radial convex wells, including nonsmooth corners and $d = 2$) that the first excited eigenvalue $\lambda_2(V)$ occurs exclusively in the dipole ($\ell = 1$) angular sector strictly below the first radial ($\ell = 0$) overtone ($\lambda_{0,0}(V) < \lambda_{0,1}(V) < \lambda_{1,0}(V)$), and we prove the sharp lower bound $\lambda_2(V)/\lambda_1(V) \ge C_d^{\mathrm{cone}} := \mu_{0,1}^{(d)}/\mu_{0,0}^{(d)}$, with equality if and only if $V(x) = c|x|$ for some $c > 0$. Here $\mu_{0,\ell}^{(d)}$ is the ground eigenvalue in angular sector $\ell$ of the radial cone $-\Delta + |x|$ (with $\mu_{0,0}^{(3)} = |a_1|$). We prove the large-dimension asymptotic $C_d^{\mathrm{cone}} = 1 + \frac{4}{3} d^{-1} + O(d^{-2})$ as $d \to \infty$, certify $C_d^{\mathrm{cone}}$ for $1 \le d \le 12$ via an authoritative zero-libm directed-rounding C99 interval ODE solver with independent high-precision numerical cross-checks, and formalize the core algebraic homotopy, monotonicity, and Liouville-virial steps in a standalone sorry-free Lean 4.36.0 library.

**Keywords.** Schrödinger operator, convex potential, eigenvalue ratio, Airy function, conical potential, Brascamp-Lieb log-concavity, dilation virial identity, Lean 4.

**MSC 2020.** 35P15 (primary); 35J10, 34L15, 81Q10 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25774926](https://doi.org/10.5281/zenodo.25774926). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

Comparing the lowest eigenvalues $\lambda_1(V) < \lambda_2(V) \le \dots$ of the Schrödinger operator $H_V = -\Delta + V$ with convex or single-well potentials $V$ has a long history in spectral geometry and mathematical physics. Classical works of Ashbaugh and Benguria established lower bounds on the symmetric single-well gap via density comparison [AB89] and sharp *upper* bounds on the eigenvalue ratio $\lambda_2/\lambda_1$ for regular Dirichlet Sturm-Liouville problems [AB93], while Horváth and Kiss obtained sharp upper-ratio bounds for confining single wells on the real line [HK05] and on Dirichlet intervals [HK06]. For central potentials in three and higher dimensions, the classical Baumgartner-Grosse-Martin (BGM) ordering theorems [BGM84; BGM85] and their log-concavity proofs by Ashbaugh and Benguria [AB88] (see also Benguria and Linde [BL06] on balls) govern the ordering between angular and radial excitations when $\Delta V \ge 0$ or $(rV)'' \ge 0$. A parallel line of research initiated by Brascamp and Lieb [BL76] and Lavine [Lav94], culminating in Andrews and Clutterbuck's proof of the fundamental gap conjecture [AC11] (see also the survey [LL10]), governs the *additive* spectral gap $\lambda_2 - \lambda_1$ under fixed geometric diameter or convexity modulus normalization.

Neither an additive fundamental gap bound on bounded domains nor an upper bound on $\lambda_2/\lambda_1$ resolves the opposite scale-invariant extremal question on the entire space $\mathbb{R}^d$: among all even ($d = 1$) or radial ($d \ge 2$) confining convex potentials $V \ge 0$ normalized by $\min V = V(0) = 0$, what is the sharp *lower* bound on the fundamental eigenvalue ratio $\lambda_2(V)/\lambda_1(V)$? Symmetry is essential in $d \ge 2$: for an anisotropic harmonic oscillator $V(x) = \sum_{i=1}^d \omega_i^2 x_i^2$, the ratio is $\lambda_2/\lambda_1 = 1 + 2\min_i \omega_i / \sum_{i=1}^d \omega_i$, which approaches $1$ when one frequency is small relative to the sum. Because multiplying $V$ by a scalar $c > 0$ rescales the spectrum of the cone $c|x|$ uniformly by $c^{2/3}$, the ratio $\lambda_2(V)/\lambda_1(V)$ is completely invariant under both amplitude rescaling of a linear cone and coordinate dilations $V(x) \mapsto \alpha^2 V(\alpha x)$. On $\mathbb{R}^d$, the flat potential $V \equiv 0$ is excluded by confinement, while steep convex powers $V(x) = |x|^{2k}$ ($k \ge 1$) approach the Dirichlet ball limit or exceed the isotropic harmonic oscillator ratios $3$ ($d=1$) and $(d+2)/d$ ($d \ge 2$). The sharp cone $V(x) = c|x|$ ($c > 0$) forms an extremal ray under positive scalar multiplication inside the symmetric class of confining convex potentials vanishing at the origin.

In this paper, we prove that the linear cone $V(x) = c|x|$ uniquely minimizes $\lambda_2(V)/\lambda_1(V)$ across all even confining convex potentials in one dimension and across all radial confining convex potentials in every dimension $d \ge 2$. Crucially, our proof avoids variational compactness arguments over convex functions (such as Helly selection, which can degenerate to hard-wall Dirichlet limits or lose spectral continuity without delicate domain controls) and instead uses a direct one-parameter dilation-virial homotopy $U_t(r) = V(r) + t r$ ($t \ge 0$) combined with weighted Wronskian flux monotonicity, Feynman-Hellmann analyticity, and rescaled convergence as $t \to \infty$. While the sector ordering $\lambda_{0,1}(V) < \lambda_{1,0}(V)$ in Theorem \ref{thm.hd}(a) fits squarely within the classical BGM and Ashbaugh-Benguria ordering lineage [BGM84; BGM85; AB88], we include a self-contained proof covering all finite radial confining convex potentials (including nonsmooth piecewise-linear corners and dimension $d = 2$); the primary new contributions of this work are the sharp conical lower bounds and unique equality rigidity in Theorems \ref{thm.1d} and \ref{thm.hd}(b), together with the large-dimension asymptotic in Theorem \ref{thm.hd}(c).

## Main theorems {#sec.theorems}

Throughout, a confining convex potential on $\mathbb{R}$ (resp. $\mathbb{R}^d$) is a convex function $V : \mathbb{R}^d \to [0, \infty)$ that is finite everywhere on $\mathbb{R}^d$ (hence continuous and locally Lipschitz) with $V(0) = 0$, $V \not\equiv 0$, and $\lim_{|x|\to\infty} V(x) = +\infty$. Since $V \ge 0$ is locally bounded and confining, $H_V = -\Delta + V$ defined via its quadratic form has compact resolvent and purely discrete spectrum $\lambda_1(V) < \lambda_2(V) \le \lambda_3(V) \le \cdots \to +\infty$.

```{=latex}
\begin{theorem}[1D even confining convex wells: sharp Airy lower ratio]\label{thm.1d}
For every even, non-constant, confining convex potential $V : \mathbb{R} \to [0, \infty)$ with $V(0) = 0$, the fundamental eigenvalue ratio of $H_V = -\frac{d^2}{dx^2} + V(x)$ on $L^2(\mathbb{R})$ satisfies
\[\frac{\lambda_2(V)}{\lambda_1(V)} \ge C_1^{\mathrm{cone}} := \frac{|a_1|}{|a_1'|} = 2.2949779548\ldots,\]
where $-a_1' = -1.0187929716\ldots$ and $-a_1 = -2.3381074104\ldots$ are the first negative zeros of $\mathrm{Ai}'$ and $\mathrm{Ai}$, respectively. Equality holds if and only if $V(x) = c|x|$ for some $c > 0$.
\end{theorem}
```

<!-- statement
id: thm-1d
label: PROVED
certificate: [results/cert_convex_cone.txt, results/cert_sabotage.txt]
-->

In dimensions $d \ge 2$, rotational symmetry of a radial potential $V(x) = v(|x|)$ decomposes $H_V$ across spherical harmonic angular momentum sectors $\ell \in \mathbb{Z}_{\ge 0}$, with eigenvalues $\lambda_{n,\ell}(V)$ ($n \ge 0$ counting radial nodes). Our second theorem simultaneously determines the exact spectral ordering of the lowest excited level and establishes the sharp conical ratio floor in every dimension $d \ge 2$.

```{=latex}
\begin{theorem}[All-dimension radial confining convex wells: ordering, sharp bound, and asymptotics]\label{thm.hd}
Let $d \ge 2$ and let $V(x) = v(|x|) \ge 0$ be a radial, non-constant, confining convex potential on $\mathbb{R}^d$ with $v(0) = 0$.
\begin{enumerate}[label=(\alph*)]
\item \textbf{Strict sector ordering.} The first excited eigenvalue $\lambda_2(V)$ of $H_V = -\Delta + V$ on $L^2(\mathbb{R}^d)$ is achieved exclusively in the dipole ($\ell = 1$) angular momentum sector (with multiplicity $d$), strictly below the first radial ($\ell = 0$) overtone:
\[\lambda_1(V) = \lambda_{0,0}(V) < \lambda_2(V) = \lambda_{0,1}(V) < \lambda_{1,0}(V).\]
\item \textbf{Sharp conical lower bound.} Let $\mu_{0,\ell}^{(d)}$ denote the ground eigenvalue in angular sector $\ell$ of the radial linear cone $H_{\mathrm{cone}}^{(d)} = -\Delta + |x|$ on $L^2(\mathbb{R}^d)$. Then
\[\frac{\lambda_2(V)}{\lambda_1(V)} = \frac{\lambda_{0,1}(V)}{\lambda_{0,0}(V)} \ge C_d^{\mathrm{cone}} := \frac{\mu_{0,1}^{(d)}}{\mu_{0,0}^{(d)}},\]
with equality if and only if $V(x) = c|x|$ for some $c > 0$. In particular, for $d = 3$ the radial ground eigenvalue equals $\mu_{0,0}^{(3)} = |a_1|$ (approximately $2.3381074105$).
\item \textbf{Large-dimension asymptotics.} As $d \to \infty$, the sharp conical ratio satisfies
\[C_d^{\mathrm{cone}} = 1 + \frac{4}{3} d^{-1} + O(d^{-2}).\]
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-hd
label: PROVED
certificate: [results/cert_convex_cone.txt, results/cert_sabotage.txt]
-->

Figure \ref{fig.overview} summarizes the certified conical bounds $C_d^{\mathrm{cone}}$ across dimensions $1 \le d \le 12$ relative to representative non-conical convex benchmarks ($|x|^2$, $|x|^4$, $|x| + |x|^2$, and $\max(0, |x|-1)$) and displays the numerical values of $d(C_d^{\mathrm{cone}} - 1)$ across $2 \le d \le 80$ alongside the exact asymptotic limit $4/3$ of Theorem \ref{thm.hd}(c) and a two-term comparison curve.

![Sharp conical lower bounds and large-dimension asymptotics. Panel (a) displays the certified sharp bound $C_d^{\mathrm{cone}}$ across dimensions $1 \le d \le 12$ together with four strictly larger convex benchmark families: harmonic $|x|^2$, quartic $|x|^4$, flat-bottom $\max(0, |x|-1)$, and perturbed cone $|x| + |x|^2$. Panel (b) plots the numerical values of the scaled shift $d(C_d^{\mathrm{cone}} - 1)$ across 14 sampled dimensions $2 \le d \le 80$ (observed numerically to approach $4/3$ from below), together with the exact asymptotic limit $4/3$ and an empirical two-term comparison curve.](figures/fig1_conical_ratio_and_asymptotic.pdf){#fig.overview}

<!-- audio-description
Two-panel vector plot. Panel (a) plots eigenvalue ratios lambda_2/lambda_1 across dimensions d=1..12: the solid blue curve C_d^cone descends from 2.2950 at d=1 to 1.1106 at d=12, with the forbidden region below shaded peach; above it lie harmonic |x|^2 (green dashed), perturbed cone |x|+|x|^2 (black triangles), flat-bottom max(0,|x|-1) (purple dash-dot), and quartic |x|^4 (orange dotted). Panel (b) plots d*(C_d^cone - 1) across 14 sampled dimensions from d=2 (1.3065) to d=80 (1.33226), approaching the dashed vermilion line at 4/3 = 1.3333... alongside the comparison curve 4/3 + (20/9 - 4/sqrt(3))/d.
-->

As shown in Figure \ref{fig.overview}, every benchmark convex potential sits strictly above the conical floor $C_d^{\mathrm{cone}}$, while the sampled values of $d(C_d^{\mathrm{cone}} - 1)$ are observed numerically to approach $4/3$ monotonically from below (reaching $1.33226$ by $d = 80$). Note that the coefficient $4/3$ rather than $2/3$ reflects the Liouville angular shift $\nu_{d,\ell} = \ell + d/2 - 1$: incrementing $\ell = 0 \to 1$ shifts $\nu$ by $1$ relative to $\nu \sim d/2$, giving relative leading shift $\frac{2}{3} \cdot \frac{1}{d/2} = \frac{4}{3d}$.

# Spectral preliminaries and strict sector ordering {#sec.ordering}

Let $V : \mathbb{R}^d \to [0, \infty)$ be convex, finite everywhere on $\mathbb{R}^d$, non-constant, and satisfy $V(0) = 0$ and $\lim_{|x|\to\infty} V(x) = +\infty$. By convexity and finiteness on all of $\mathbb{R}^d$, $V$ is locally Lipschitz on $\mathbb{R}^d$ (hence differentiable almost everywhere with locally bounded weak gradient), and for any $r_0 > 0$ with $V(r_0) > 0$, convexity on the ray $[0, \infty)$ yields $V(r) \ge \frac{V(r_0)}{r_0} r$ for all $r \ge r_0$ (in particular, $V$ is at least linearly confining at infinity). Notice also that for a radial function $V(x) = v(|x|)$ with $v(0) = 0$, $V$ is convex on $\mathbb{R}^d$ if and only if $v : [0, \infty) \to [0, \infty)$ is convex and nondecreasing; since $v \ge 0$ is convex with $v(0) = 0$, $v$ is automatically nondecreasing and satisfies $v'_-(r) \le v'_+(r)$ at every $r > 0$ with $v(r)/r$ nondecreasing.

The Schrödinger operator $H_V = -\Delta + V$ is defined as the unique self-adjoint operator associated with the closed, nonnegative quadratic form
$$Q_V(\psi) := \int_{\mathbb{R}^d} \bigl(|\nabla \psi(x)|^2 + V(x) |\psi(x)|^2\bigr)\,dx$$
on the form domain $\mathcal{D}(Q_V) := \{\psi \in H^1(\mathbb{R}^d) : \int_{\mathbb{R}^d} V(x)|\psi(x)|^2\,dx < \infty\}$. Because $V(x) \to +\infty$ as $|x| \to \infty$, Rellich's compactness criterion ensures that $\mathcal{D}(Q_V)$ embeds compactly into $L^2(\mathbb{R}^d)$, so $H_V$ has purely discrete spectrum $\lambda_1(V) < \lambda_2(V) \le \lambda_3(V) \le \cdots \to +\infty$.

## 1D even-odd spectral ordering {#sec.1d-order}

```{=latex}
\begin{lemma}[1D even-odd ordering]\label{lem.1d-order}
Let $V : \mathbb{R} \to [0, \infty)$ be even, non-constant, and confining convex with $V(0) = 0$. Then all eigenvalues of $H_V = -\frac{d^2}{dx^2} + V$ on $L^2(\mathbb{R})$ are simple, $\lambda_1(V) = \lambda_0^{\mathrm{even}}(V)$ corresponds to a strictly positive even eigenfunction $\psi_1$, and $\lambda_2(V) = \lambda_0^{\mathrm{odd}}(V) < \lambda_1^{\mathrm{even}}(V)$ corresponds to an odd eigenfunction $\psi_2$ positive on $(0, \infty)$ with $\psi_2(0) = 0$.
\end{lemma}
```

<!-- statement
id: lem-1d-order
label: PROVED
-->

*Proof of Lemma \ref{lem.1d-order}.* Because $V$ is even, $L^2(\mathbb{R})$ decomposes orthogonally into even functions (Neumann condition $u'(0) = 0$ on $(0, \infty)$) and odd functions (Dirichlet condition $v(0) = 0$ on $(0, \infty)$). On $\mathbb{R}$, every eigenvalue of $-y'' + (V - E)y = 0$ is simple because at most one linearly independent solution can be square-integrable as $x \to +\infty$. By Sturm-Liouville oscillation theory on $\mathbb{R}$, the $k$-th eigenfunction $\psi_k$ has exactly $k - 1$ simple zeros. Since $V$ is even and $\lambda_k$ is simple, $\psi_k(-x) = \pm \psi_k(x)$. An even eigenfunction has an even number of zeros (zeros away from $0$ pair as $\pm x_0$, and $\psi_k(0) = \psi_k'(0) = 0$ forces $\psi_k \equiv 0$ by ODE uniqueness), while an odd eigenfunction vanishes at $0$ and therefore has an odd number of zeros. Hence $\psi_1$ (0 zeros) is even and positive on $\mathbb{R}$, while $\psi_2$ (1 zero) must be odd with unique zero at $x = 0$, giving $\lambda_1(V) = \lambda_0^{\mathrm{even}}(V) < \lambda_2(V) = \lambda_0^{\mathrm{odd}}(V) < \lambda_1^{\mathrm{even}}(V)$. Choosing the sign of $\psi_2$ yields $\psi_2 > 0$ on $(0, \infty)$. $\square$

## Ground-state log-concavity and strict sector ordering in $d \ge 2$ {#sec.hd-order}

In $d \ge 2$, spherical separation $L^2(\mathbb{R}^d) = \bigoplus_{\ell=0}^\infty L^2((0, \infty), r^{d-1}\,dr) \otimes \mathcal{H}_\ell(\mathbb{S}^{d-1})$ decomposes $H_V$ into the radial sector operators
$$H_{V,\ell} := -\frac{d^2}{dr^2} - \frac{d - 1}{r}\frac{d}{dr} + \frac{\ell(\ell + d - 2)}{r^2} + v(r) \qquad (\ell \in \mathbb{Z}_{\ge 0})$$
on $L^2((0, \infty), r^{d-1}\,dr)$, where $\mathcal{H}_\ell(\mathbb{S}^{d-1})$ has dimension $\binom{\ell+d-1}{d-1} - \binom{\ell+d-3}{d-1}$ (understanding the second binomial coefficient as $0$ for $\ell < 2$, giving $1$ for $\ell = 0$ and $d$ for $\ell = 1$). Writing $\lambda_{n,\ell}(V)$ for the eigenvalues of $H_{V,\ell}$ ($n \ge 0$), strict monotonicity of $\ell(\ell + d - 2)$ immediately yields $\lambda_{0,0}(V) < \lambda_{0,1}(V) < \lambda_{0,2}(V) < \cdots$. It remains to rule out the first radial excitation $\lambda_{1,0}(V)$ falling at or below $\lambda_{0,1}(V)$.

```{=latex}
\begin{lemma}[Strict dipole-below-radial ordering in $d \ge 2$]\label{lem.hd-order}
For every $d \ge 2$ and every radial, non-constant, confining convex potential $V(x) = v(|x|) \ge 0$ on $\mathbb{R}^d$ with $v(0) = 0$,
\[\lambda_{0,0}(V) < \lambda_{0,1}(V) < \lambda_{1,0}(V).\]
Consequently, $\lambda_1(V) = \lambda_{0,0}(V)$ (simple) and $\lambda_2(V) = \lambda_{0,1}(V)$ (multiplicity $d$).
\end{lemma}
```

<!-- statement
id: lem-hd-order
label: PROVED
-->

*Proof of Lemma \ref{lem.hd-order}.* The inequality $\lambda_{0,1} < \lambda_{1,0}$ proves in this class the classical Baumgartner-Grosse-Martin (2P below 2S) ordering theorem [BGM84; BGM85; AB88; BL06]; we give a direct self-contained proof valid for every finite radial confining convex potential, including nonsmooth corners and dimension $d = 2$. Let $u_0(|x|) > 0$ be the normalized ground state of $H_V$ in $\ell = 0$ with eigenvalue $\lambda_{0,0}$, and let $u_1(|x|)$ be the first radial excitation in $\ell = 0$ with eigenvalue $\lambda_{1,0} > \lambda_{0,0}$ (so $u_1$ has exactly one radial node $r_0 \in (0, \infty)$; fix the sign of $u_1$ so that $u_1 < 0$ on $[0, r_0)$ and $u_1 > 0$ on $(r_0, \infty)$). Because $v$ is continuous and locally Lipschitz on $[0, \infty)$, local elliptic bootstrapping on $\mathbb{R}^d$ gives $u_0, u_1 \in W^{2,p}_{\mathrm{loc}}(\mathbb{R}^d)$ for all $p < \infty$, hence $u_0, u_1 \in C^{1,\alpha}_{\mathrm{loc}}(\mathbb{R}^d)$ by Morrey's embedding. Since $V$ is locally Lipschitz (hence locally Hölder) and $u_j \in C^{1,\alpha}_{\mathrm{loc}}(\mathbb{R}^d)$, the right-hand side $(\lambda_{j,0} - V) u_j$ of $-\Delta u_j = (\lambda_{j,0} - V) u_j$ is locally Hölder continuous, so interior Schauder regularity yields $u_0, u_1 \in C^2(\mathbb{R}^d)$, hence $u_0, u_1 \in C^2([0, \infty))$ radially with $u_0'(0) = u_1'(0) = 0$ and $u_0, u_1 \in W^{3,\infty}_{\mathrm{loc}}((0, \infty))$ by the radial ODE.

By the log-concavity theorem of Brascamp and Lieb [BL76] (for any finite convex $V$, Gaussian convolution and multiplication by $\exp(-t V / n)$ preserve log-concavity via Prékopa-Leindler; passing to the semigroup $e^{-t H_V}$ via Trotter product and projecting onto the ground state via $e^{t \lambda_{0,0}} e^{-t H_V}$ as $t \to \infty$ preserves log-concavity under pointwise limits of the continuous positive representative $u_0$), the ground state $u_0(|x|)$ is log-concave on $\mathbb{R}^d$. Setting $f(r) := -\ln u_0(r) \in C^2([0, \infty)) \cap W^{3,\infty}_{\mathrm{loc}}((0, \infty))$, convexity of $x \mapsto f(|x|)$ implies $f''(r) \ge 0$ for all $r \ge 0$ and $f'(0) = 0$. Moreover, $f''$ cannot vanish identically on $(0, \infty)$, since $f'' \equiv 0$ with $f'(0) = 0$ would force $u_0$ to be constant, contradicting $u_0 \in L^2(\mathbb{R}^d)$.

Consider the ratio $\psi(r) := u_1(r) / u_0(r)$ and its derivative $\phi(r) := \psi'(r)$. Because $u_0, u_1 \in C^2([0, \infty))$ with $u_0'(0) = u_1'(0) = 0$ and $u_0(0) > 0$, we have $\psi(r) = \psi(0) + \frac{1}{2}\psi''(0) r^2 + o(r^2)$ as $r \to 0^+$, so $\phi(r) = O(r)$ and $\phi'(r) = O(1)$ near $r = 0$. To determine the sign of $\phi$, examine the weighted Wronskian
$$W(r) := r^{d-1} u_0(r)^2 \phi(r) = r^{d-1}\bigl(u_0(r) u_1'(r) - u_1(r) u_0'(r)\bigr).$$
Near $0$, $W(0) = 0$. Differentiating gives $W'(r) = (\lambda_{0,0} - \lambda_{1,0}) r^{d-1} u_0(r) u_1(r)$. On $(0, r_0)$, $u_1 < 0$ and $\lambda_{0,0} - \lambda_{1,0} < 0$, so $W'(r) > 0$ and hence $W(r) > 0$ on $(0, r_0]$. On $(r_0, \infty)$, $u_1 > 0$ gives $W'(r) < 0$, so $W$ is strictly decreasing. Since $u_0, u_1 \in H^1(\mathbb{R}^d)$, Cauchy-Schwarz in the weighted radial norm yields $\int_0^\infty |W(r)|\,dr \le \frac{1}{|\mathbb{S}^{d-1}|}\bigl(\|u_0\|_{L^2(\mathbb{R}^d)}\|\nabla u_1\|_{L^2(\mathbb{R}^d)} + \|u_1\|_{L^2(\mathbb{R}^d)}\|\nabla u_0\|_{L^2(\mathbb{R}^d)}\bigr) < \infty$ (orthogonality $\int_0^\infty r^{d-1} u_0 u_1\,dr = 0$ also yields $W(\infty) = 0$ directly upon integrating $W'$); an integrable function that is strictly decreasing on $(r_0, \infty)$ must tend to $0$ as $r \to \infty$, forcing $W(r) > 0$ and therefore $\phi(r) > 0$ for all $r \in (0, \infty)$.

Next, ground-state conjugation of $H_{V,0}$ gives
$$-\psi'' + \left(2f' - \frac{d - 1}{r}\right)\psi' = (\lambda_{1,0} - \lambda_{0,0}) \psi.$$
In addition, for any smooth radial cutoff $\chi_R(r) = \chi(r/R)$ ($0 \le \chi \le 1$, $\chi$ nonincreasing, $\chi = 1$ on $[0, 1]$, $\chi = 0$ on $[2, \infty)$, $|\chi'| \le 2$), since $u_0$ is strictly positive and bounded away from zero on each compact support, $\eta = \psi \chi_R \in H^1_{\mathrm{loc}}(\mathbb{R}^d)$ with $u_0 \eta = u_1 \chi_R$, and integrating $\nabla u_0 \cdot \nabla(u_0 \eta^2) + (V - \lambda_{0,0}) u_0^2 \eta^2 = 0$ on $\mathbb{R}^d$ yields the exact identity
$$\int_{\mathbb{R}^d} u_0^2 |\nabla(\psi \chi_R)|^2\,dx = \int_{\mathbb{R}^d} \bigl(|\nabla(u_1 \chi_R)|^2 + (V - \lambda_{0,0}) u_1^2 \chi_R^2\bigr)\,dx.$$
As $R \to \infty$, $u_1 \in \mathcal{D}(Q_V)$ ensures the right-hand side converges to $(\lambda_{1,0} - \lambda_{0,0})\|u_1\|_{L^2(\mathbb{R}^d)}^2$, while $u_0 \psi \nabla \chi_R = u_1 \nabla \chi_R \to 0$ in $L^2(\mathbb{R}^d)$. Monotone convergence therefore gives
$$\int_0^\infty r^{d-1} u_0(r)^2 \phi(r)^2\,dr = \frac{\lambda_{1,0} - \lambda_{0,0}}{|\mathbb{S}^{d-1}|} \|u_1\|_{L^2(\mathbb{R}^d)}^2 < \infty.$$

Now differentiate the conjugated $\ell = 0$ equation a.e. on $(0, \infty)$ (valid since $\psi \in W^{3,\infty}_{\mathrm{loc}}((0, \infty))$):
$$-\left(r^{d-1} u_0^2 \phi'\right)' + r^{d-1} u_0^2 \left(2 f'' + \frac{d - 1}{r^2}\right)\phi = (\lambda_{1,0} - \lambda_{0,0}) r^{d-1} u_0^2 \phi.$$
Multiply by $\chi_R^2 \phi$ and integrate by parts on $[0, \infty)$ (the boundary term at $r = 0$ vanishes since $r^{d-1}\phi\phi' = O(r^d) \to 0$):
$$\int_0^\infty r^{d-1} u_0^2 \chi_R^2 \left((\phi')^2 + \left(2f'' + \frac{d - 1}{r^2}\right)\phi^2\right)\,dr = (\lambda_{1,0} - \lambda_{0,0}) \int_0^\infty r^{d-1} u_0^2 \chi_R^2 \phi^2\,dr - 2 \int_0^\infty r^{d-1} u_0^2 \chi_R \chi_R' \phi \phi'\,dr.$$
By Young's inequality $|2 \chi_R \chi_R' \phi \phi'| \le \frac{1}{2}\chi_R^2 (\phi')^2 + 2 (\chi_R')^2 \phi^2$, the integral $\int_0^\infty r^{d-1} u_0^2 \bigl((\phi')^2 + \frac{d-1}{r^2}\phi^2\bigr)\,dr$ is uniformly bounded and finite, and the mixed term $-2\int_0^\infty r^{d-1} u_0^2 \chi_R \chi_R' \phi \phi'\,dr \to 0$ as $R \to \infty$ by Cauchy-Schwarz. Moreover, for every finite $R > 0$, the cutoff dipole $u_0 \chi_R \phi Y_1$ (for any normalized degree-1 spherical harmonic $Y_1$) belongs to $\mathcal{D}(Q_V)$ even at $r = 0$, because $\phi(r) = O(r)$ and $\phi'(r) = O(1)$ make $|\nabla(u_0 \chi_R \phi Y_1)|^2$ bounded near $0$ and compactly supported. Applying the Rayleigh-Ritz variational principle to $\chi_R \phi$ in the conjugated $\ell = 1$ quadratic form
$$Q_1(\eta) = \int_0^\infty r^{d-1} u_0^2 \left((\eta')^2 + \frac{d - 1}{r^2}\eta^2\right)\,dr$$
on $L^2((0, \infty), r^{d-1} u_0^2\,dr)$ (whose ground eigenvalue is $\lambda_{0,1} - \lambda_{0,0}$) gives
$$(\lambda_{0,1} - \lambda_{0,0}) \int_0^\infty r^{d-1} u_0^2 (\chi_R \phi)^2\,dr \le \int_0^\infty r^{d-1} u_0^2 \left[\bigl((\chi_R\phi)'\bigr)^2 + \frac{d - 1}{r^2}(\chi_R \phi)^2\right]\,dr.$$
Expanding $((\chi_R\phi)')^2 = \chi_R^2 (\phi')^2 + 2\chi_R \chi_R' \phi \phi' + (\chi_R')^2 \phi^2$, substituting the cutoff identity above, and passing to the limit $R \to \infty$ gives
$$(\lambda_{0,1} - \lambda_{0,0}) \int_0^\infty r^{d-1} u_0^2 \phi^2\,dr \le (\lambda_{1,0} - \lambda_{0,0}) \int_0^\infty r^{d-1} u_0^2 \phi^2\,dr - 2 \int_0^\infty r^{d-1} u_0^2 f'' \phi^2\,dr.$$
Because $u_0 > 0$, $\phi > 0$ on $(0, \infty)$, and $f'' \ge 0$ is strictly positive on a set of positive measure, the last integral is strictly positive. Hence $\lambda_{0,1}(V) < \lambda_{1,0}(V)$. $\square$

# Weighted Wronskian flux and dilation-virial homotopy {#sec.homotopy}

To prove Theorems \ref{thm.1d} and \ref{thm.hd}(b) simultaneously without Helly compactness gaps, introduce for $t \ge 0$ the one-parameter convex homotopy
$$U_t(r) := V(r) + t r \qquad (r \ge 0),$$
where $V(r)$ denotes the even potential $V(|x|)$ in $d = 1$ and the radial profile $v(r)$ in $d \ge 2$. Let $w(r) := 1$ and $L := 0$ when $d = 1$, and $w(r) := r^{d-1}$ and $L := d - 1$ when $d \ge 2$. For each $t \ge 0$, let $u_t > 0$ and $v_t > 0$ denote the normalized ground-sector radial profiles on $(0, \infty)$ satisfying $\int_0^\infty w(r) u_t(r)^2\,dr = \int_0^\infty w(r) v_t(r)^2\,dr = 1$, solving
$$-(w u_t')' + w U_t u_t = a_t w u_t, \qquad -(w v_t')' + w \left(\frac{L}{r^2} + U_t\right) v_t = b_t w v_t,$$
with boundary conditions $u_t'(0) = v_t(0) = 0$ in $d = 1$ (where $a_t = \lambda_1(U_t)$ and $b_t = \lambda_2(U_t)$) and $u_t'(0) = v_t(0) = 0$ with $v_t(r) = O(r)$ as $r \to 0^+$ in $d \ge 2$ (where $a_t = \lambda_{0,0}(U_t)$ and $b_t = \lambda_{0,1}(U_t)$). By Lemmas \ref{lem.1d-order} and \ref{lem.hd-order}, $0 < a_t < b_t$ for every $t \ge 0$.

```{=latex}
\begin{lemma}[Weighted flux monotonicity of $R_t = v_t/u_t$]\label{lem.flux}
For every $d \ge 1$ and every $t \ge 0$, the ratio $R_t(r) := v_t(r)/u_t(r)$ satisfies $R_t(0) = 0$ and $R_t'(r) > 0$ for all $r \in (0, \infty)$.
\end{lemma}
```

<!-- statement
id: lem-flux
label: PROVED
-->

*Proof of Lemma \ref{lem.flux}.* Since $u_t(0) > 0$ and $v_t(0) = 0$, $R_t(0) = 0$. A direct differentiation using the eigenvalue equations for $u_t$ and $v_t$ gives the exact weighted Wronskian flux identity
$$\left(w u_t^2 R_t'\right)' = \left(w(u_t v_t' - v_t u_t')\right)' = w u_t v_t \left[\frac{L}{r^2} - (b_t - a_t)\right] \qquad (r > 0).$$
Moreover, because $u_t, v_t \in \mathcal{D}(Q_{U_t}) \subset H^1(\mathbb{R}^d)$, Cauchy-Schwarz yields
$$\int_0^\infty w(r) \bigl|u_t(r) v_t'(r) - v_t(r) u_t'(r)\bigr|\,dr \le \|u_t\|_{L^2(w)}\|v_t'\|_{L^2(w)} + \|v_t\|_{L^2(w)}\|u_t'\|_{L^2(w)} < \infty.$$
For $r > \sqrt{L / (b_t - a_t)}$, the right-hand side of the flux identity is strictly negative, so $w u_t^2 R_t'$ is strictly decreasing on $(\sqrt{L/(b_t - a_t)}, \infty)$. Because it is integrable on $(0, \infty)$, it must tend to $0$ as $r \to \infty$.

In $d = 1$ ($L = 0, w = 1$), $(u_t^2 R_t')' = -(b_t - a_t) u_t v_t < 0$ on all of $(0, \infty)$, so $u_t^2 R_t'$ strictly decreases to $0$ as $r \to \infty$ and hence $u_t^2 R_t'(r) > 0$ for all $r \ge 0$. In $d \ge 2$ ($L = d - 1 > 0$), $u_t(r) \sim u_t(0) > 0$, $u_t'(r) = O(r)$, and $v_t(r) = O(r)$ near $r = 0$, so $w u_t^2 R_t'(r) = O(r^{d-1}) \to 0$ as $r \to 0^+$. Putting $r_c := \sqrt{(d - 1)/(b_t - a_t)} > 0$, the flux derivative $(w u_t^2 R_t')'$ is strictly positive on $(0, r_c)$ and strictly negative on $(r_c, \infty)$. Thus $w u_t^2 R_t'(r)$ increases from $0$ to a positive maximum on $(0, r_c]$ and then decreases strictly to $0$ as $r \to \infty$, remaining strictly positive on all of $(0, \infty)$. Dividing by $w u_t^2 > 0$ proves $R_t'(r) > 0$ everywhere on $(0, \infty)$. $\square$

Note that $R_t$ is strictly increasing on $(0, \infty)$ regardless of whether $\lim_{r\to\infty} R_t(r)$ is finite or $+\infty$ (for instance, for quartic potentials $V(r) = r^4$, the local momentum difference $\sqrt{U_t(r) - a_t} - \sqrt{U_t(r) - b_t}$ is $O(r^{-2})$ with $O(r^{-1})$ tail integral, yet Lemma \ref{lem.flux} needs no asymptotic limit assumption on $R_t(\infty)$). The next lemma establishes the dilation-virial identity without assuming $C^1$ smoothness of $V$ and forces the normalized density difference $F_t$ to cross zero at a unique radius even when $R_t(\infty) < \infty$.

```{=latex}
\begin{lemma}[Dilation-virial identity and unique crossing]\label{lem.virial}
For every $d \ge 1$ and every $t \ge 0$, define
\[F_t(r) := \frac{v_t(r)^2}{b_t} - \frac{u_t(r)^2}{a_t} \qquad (r > 0),\]
and let $U_t'(r)$ denote the a.e.-defined derivative of the convex function $U_t$. Then $w r U_t' u_t^2, w r U_t' v_t^2 \in L^1(0, \infty)$ and
\[\int_0^\infty w(r) \bigl(2 U_t(r) + r U_t'(r)\bigr) F_t(r)\,dr = 0.\]
Consequently, for every $t > 0$ (and for $t = 0$ since $V$ is non-constant), $F_t$ changes sign from strictly negative to strictly positive at a unique radius $s_t \in (0, \infty)$, with $F_t(r) < 0$ on $(0, s_t)$ and $F_t(r) > 0$ on $(s_t, \infty)$.
\end{lemma}
```

<!-- statement
id: lem-virial
label: PROVED
-->

*Proof of Lemma \ref{lem.virial}.* Let $\phi \in \{u_t, v_t\}$ with eigenvalue $E \in \{a_t, b_t\}$ and centrifugal coefficient $L_\phi \in \{0, L\}$. Because $U_t$ is locally Lipschitz on $[0, \infty)$, $\phi \in W^{2,\infty}_{\mathrm{loc}}((0, \infty))$ satisfies $-(w \phi')' + w(L_\phi/r^2 + U_t - E)\phi = 0$ a.e. Multiplying by $2 r \phi'$ and using $r w' - w = (d - 2)w$ together with $(w r)' = d w$, we obtain a.e. on $(0, \infty)$:
$$\left[w r \left((\phi')^2 - \left(\frac{L_\phi}{r^2} + U_t - E\right)\phi^2\right)\right]' = -(d - 2) w (\phi')^2 - w \left[(d - 2)\frac{L_\phi}{r^2} + d(U_t - E) + r U_t'\right]\phi^2.$$
Integrate over $[\varepsilon, R]$ for $0 < \varepsilon < R < \infty$. As $\varepsilon \to 0^+$, the boundary term at $\varepsilon$ vanishes in both $d = 1$ (since $\phi \in C^1([0, \infty))$) and $d \ge 2$ (since $w(\varepsilon)\varepsilon = \varepsilon^d$, $\phi(\varepsilon) = O(1)$, $\phi'(\varepsilon) = O(1)$, and $L_\phi \phi(\varepsilon)^2 / \varepsilon^2 = O(1)$). At $R$, the magnitude of the boundary term is at most $R\,g_\phi(R)$, where
$$g_\phi(R) := w(R)\left[(\phi'(R))^2 + \left(\frac{L_\phi}{R^2} + U_t(R) + |E|\right)\phi(R)^2\right].$$
Because $\phi \in \mathcal{D}(Q_{U_t})$, we have $g_\phi \in L^1(0, \infty)$. Since $\int_1^\infty R^{-1}\,dR = \infty$, there exists a sequence $R_n \to \infty$ along which $R_n g_\phi(R_n) \to 0$ (chosen separately for each state). Moreover, $U_t'(r) \ge 0$ a.e. on $(0, \infty)$, so by monotone convergence $w r U_t' \phi^2 \in L^1(0, \infty)$ and sending $R = R_n \to \infty$ yields
$$(d - 2)\int_0^\infty w\left[(\phi')^2 + \frac{L_\phi}{r^2}\phi^2\right]\,dr + d \int_0^\infty w (U_t - E) \phi^2\,dr + \int_0^\infty w r U_t' \phi^2\,dr = 0.$$
Writing $T := \int_0^\infty w\bigl[(\phi')^2 + \frac{L_\phi}{r^2}\phi^2\bigr]\,dr = \int_0^\infty w (E - U_t)\phi^2\,dr$, the first two integrals sum to $(d - 2)T - d T = -2T$, giving $\int_0^\infty w r U_t' \phi^2\,dr = 2T = 2 \int_0^\infty w (E - U_t)\phi^2\,dr$ and hence
$$\int_0^\infty w (2 U_t + r U_t')\frac{\phi^2}{E}\,dr = 2 \int_0^\infty w \phi^2\,dr = 2.$$
Subtracting this identity for $\phi = u_t$ ($E = a_t$) from that for $\phi = v_t$ ($E = b_t$) proves $\int_0^\infty w(2 U_t + r U_t') F_t\,dr = 0$.

For the crossing property, set $K_t(r) := 2 U_t(r) + r U_t'(r)$ and write $F_t(r) = \frac{u_t(r)^2}{b_t}\bigl(R_t(r)^2 - \frac{b_t}{a_t}\bigr)$. Near $r = 0$, $R_t(0) = 0 < \sqrt{b_t/a_t}$, so $F_t < 0$ near $0$. Because $U_t \ge 0$ is convex with $U_t(0) = 0$, we have $U_t'(r) \ge 0$ a.e., so $K_t(r) \ge 0$ a.e. on $(0, \infty)$; furthermore, since $V$ is non-constant, picking $r_0 > 0$ with $V(r_0) > 0$ gives $U_t(r) \ge \frac{V(r_0)}{r_0} r + t r > 0$ and hence $K_t(r) > 0$ a.e. on the unbounded exterior interval $[r_0, \infty)$ for every $t \ge 0$ (even if $V$ has a flat zero plateau near $0$, as in $\max(0, r - 1)$). If $F_t \le 0$ everywhere on $(0, \infty)$, strict increase of $R_t$ (Lemma \ref{lem.flux}) would force $F_t(r) < 0$ strictly at every finite $r > 0$, contradicting $\int_0^\infty w K_t F_t\,dr = 0$. Therefore $\sup_{r>0} R_t(r) > \sqrt{b_t/a_t}$. By continuity and strict monotonicity of $R_t$ (Lemma \ref{lem.flux}), there is a unique radius $s_t \in (0, \infty)$ such that $R_t(s_t) = \sqrt{b_t/a_t}$, whence $F_t < 0$ on $(0, s_t)$, $F_t(s_t) = 0$, and $F_t > 0$ on $(s_t, \infty)$ (formalized over ordered fields in Lean 4 as `flux_single_crossing_lt`, `flux_single_crossing_eq`, `flux_single_crossing_gt`). $\square$

```{=latex}
\begin{lemma}[Feynman-Hellmann monotonicity and linear-cone characterization]\label{lem.fh}
For every $d \ge 1$ and every confining convex potential $V$ satisfying the hypotheses of Theorem \ref{thm.1d} or \ref{thm.hd}:
\begin{enumerate}[label=(\alph*)]
\item The sector eigenvalues $a_t$ and $b_t$ extend real-analytically to $[0, \infty)$ (and in fact to a neighborhood of $0$), with
\[\frac{d}{dt}\ln\frac{b_t}{a_t} = \int_0^\infty w(r) r F_t(r)\,dr \le 0 \qquad \text{for all } t \ge 0.\]
\item If $V(r)$ is not of the form $c r$ on $[0, \infty)$, then $\frac{d}{dt}\ln\frac{b_t}{a_t} < 0$ strictly for every $t \ge 0$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-fh
label: PROVED
-->

*Proof of Lemma \ref{lem.fh}.* Pick $r_0 > 0$ with $V(r_0) > 0$. By convexity and $V(0) = 0$, $V(r) \ge \frac{V(r_0)}{r_0} r$ for all $r \ge r_0$, so $0 \le r \le r_0 + \frac{r_0}{V(r_0)} V(r)$ on $[0, \infty)$. Consequently the perturbation $r$ is $H_V$-form-bounded, making $Q_{U_t}$ a Kato type `(a)` analytic family of forms and the associated sector operators a Kato type `(B)` analytic family for $\mathrm{Re}\,t > -V(r_0)/r_0$ [Kat95, Chapter VII]. Restricting $b_t$ in $d \ge 2$ to a single fixed degree-$1$ spherical harmonic $Y_1$ for simplicity, $a_t$ and $b_t$ are simple eigenvalues of their respective sector operators, so both $t \mapsto a_t$ and $t \mapsto b_t$ are real-analytic on $[0, \infty)$ with Feynman-Hellmann derivatives $a_t' = \int_0^\infty w r u_t^2\,dr$ and $b_t' = \int_0^\infty w r v_t^2\,dr$, giving $\frac{d}{dt}\ln(b_t/a_t) = \int_0^\infty w r F_t\,dr$.

For the sign of this integral, define on $(0, \infty)$ the one-sided limits
$$H_t^\pm(r) := \frac{2 U_t(r)}{r} + U_t'(r_\pm) = 3t + \frac{2 V(r)}{r} + V'(r_\pm).$$
Because $V$ is convex with $V(0) = 0$, both $V(r)/r$ and the left/right derivatives $V'(r_-) \le V'(r_+)$ are nonnegative and nondecreasing on $(0, \infty)$, and $H_t^-(r) = H_t^+(r) = 2 U_t(r)/r + U_t'(r)$ a.e. At the unique crossing $s_t \in (0, \infty)$ of Lemma \ref{lem.virial}, we necessarily have $H_t^-(s_t) > 0$: indeed, if $H_t^-(s_t) = 0$, monotonicity and nonnegativity would force $H_t(r) = 0$ a.e. on $(0, s_t)$, reducing Lemma \ref{lem.virial} to $\int_{s_t}^\infty w r H_t(r) F_t(r)\,dr = 0$; since $F_t > 0$ on $(s_t, \infty)$ and $H_t > 0$ a.e. on $[r_0, \infty)$ (for $r_0$ with $V(r_0) > 0$), the right tail would be strictly positive with no negative contribution, a contradiction (which at $t = 0$, or inside a zero plateau of $U_t$, rules out a crossing inside or at the right endpoint of a zero plateau). Thus $0 < H_t^-(s_t) \le H_t^+(s_t)$; choose any $h_t \in [H_t^-(s_t), H_t^+(s_t)]$ (so $h_t > 0$). Multiplying $r F_t$ by $h_t$ and subtracting from Lemma \ref{lem.virial} yields the exact decomposition
$$0 = h_t \int_0^\infty w r F_t\,dr + \int_0^\infty w r \bigl(H_t(r) - h_t\bigr) F_t(r)\,dr,$$
where $H_t(r) = 2 U_t(r)/r + U_t'(r)$ a.e. (each integral is finite because $w r |F_t| \in L^1$ since $r$ is $H_V$-form-bounded, and $w r H_t F_t \in L^1$ by Lemma \ref{lem.virial}). By monotonicity, $H_t(r) \le h_t$ a.e. on $(0, s_t)$ (where $F_t < 0$) and $H_t(r) \ge h_t$ a.e. on $(s_t, \infty)$ (where $F_t > 0$), so $(H_t(r) - h_t) F_t(r) \ge 0$ a.e. on $(0, \infty)$ (Lean 4 `virial_kernel_nonneg_left`, `virial_kernel_nonneg_right`). Since $h_t > 0$, dividing by $h_t$ shows $\int_0^\infty w r F_t\,dr \le 0$ (Lean 4 `virial_sign_nonpos`).

Finally, if $\int_0^\infty w r F_t\,dr = 0$, then $\int_0^\infty w r (H_t - h_t) F_t\,dr = 0$, forcing $(H_t(r) - h_t) F_t(r) = 0$ a.e. Because $F_t(r) \ne 0$ for all $r \ne s_t$, we must have $H_t(r) = h_t$ a.e. on $(0, \infty)$, i.e., $2 V(r)/r + V'(r) = 3c$ a.e. where $3c := h_t - 3t$. Multiplying by $r^2$ gives $(r^2 V(r))' = 3c r^2$ a.e.; since $V$ is locally Lipschitz with $V(0) = 0$, integrating from $0$ to $r$ gives $r^2 V(r) = c r^3$ and hence $V(r) = c r$ for all $r \ge 0$ (with $c > 0$ since $V$ is non-constant and nonnegative; Lean 4 `linear_cone_of_integrated_ode`). Conversely, if $V$ is not of the form $c r$, then $(H_t - h_t) F_t > 0$ on a set of positive measure, giving $\frac{d}{dt}\ln(b_t/a_t) < 0$ (Lean 4 `virial_sign_strict_neg`). $\square$

```{=latex}
\begin{lemma}[Rescaled limit as $t \to \infty$]\label{lem.limit}
For every $d \ge 1$ and every even ($d = 1$) or radial ($d \ge 2$), non-constant, confining convex potential $V \ge 0$ with $V(0) = 0$,
\[\lim_{t \to \infty} t^{-2/3} a_t = \mu_{0,0}^{(d)}, \qquad \lim_{t \to \infty} t^{-2/3} b_t = \mu_{0,1}^{(d)}\]
(where in $d = 1$, $\mu_{0,0}^{(1)} = |a_1'|$ and $\mu_{0,1}^{(1)} = |a_1|$). Consequently, $\lim_{t\to\infty} b_t / a_t = C_d^{\mathrm{cone}}$.
\end{lemma}
```

<!-- statement
id: lem-limit
label: PROVED
-->

*Proof of Lemma \ref{lem.limit}.* Under the unitary dilation $\psi(x) \mapsto t^{d/6} \psi(t^{1/3} x)$ ($y = t^{1/3} x$), the rescaled operator $t^{-2/3} H_{U_t}$ is unitarily equivalent to
$$\widetilde{H}_t := -\Delta_y + |y| + t^{-2/3} V(t^{-1/3} y).$$
Because $V \ge 0$ everywhere, quadratic form comparison gives $\widetilde{H}_t \ge H_{\mathrm{cone}}^{(d)}$ on every sector, whence $t^{-2/3} a_t \ge \mu_{0,0}^{(d)}$ and $t^{-2/3} b_t \ge \mu_{0,1}^{(d)}$ for all $t > 0$.

For the reverse inequality, fix $\varepsilon > 0$. By density of $C_c^\infty(\mathbb{R}^d)$ in the form domain of $H_{\mathrm{cone}}^{(d)}$ in each parity or angular sector (and away from $0$ in the odd/dipole sector), pick a normalized compactly supported trial function $\eta_\ell$ in sector $\ell$ with $\langle \eta_\ell, H_{\mathrm{cone}}^{(d)} \eta_\ell \rangle \le \mu_{0,\ell}^{(d)} + \varepsilon$. Since $\mathrm{supp}(\eta_\ell) \subset \{|y| \le M\}$ for some $M < \infty$ and $V$ is continuous with $V(0) = 0$, we have $\sup_{|y| \le M} t^{-2/3} V(t^{-1/3} y) \to 0$ as $t \to \infty$. Rayleigh-Ritz therefore yields $\limsup_{t\to\infty} t^{-2/3} a_t \le \mu_{0,0}^{(d)} + \varepsilon$ and $\limsup_{t\to\infty} t^{-2/3} b_t \le \mu_{0,1}^{(d)} + \varepsilon$. Since $\varepsilon > 0$ is arbitrary, the limits follow. $\square$

*Proof of Theorem \ref{thm.1d} and Theorem \ref{thm.hd}(a)-(b).* Part (a) of Theorem \ref{thm.hd} is Lemma \ref{lem.hd-order}, and Lemma \ref{lem.1d-order} identifies $\lambda_1(V), \lambda_2(V)$ with $a_0, b_0$ in $d = 1$. By Lemma \ref{lem.fh}(a), $t \mapsto \ln(b_t/a_t)$ is continuous on $[0, \infty)$ and nonincreasing, so Lemma \ref{lem.limit} yields
$$\frac{\lambda_2(V)}{\lambda_1(V)} = \frac{b_0}{a_0} \ge \lim_{t\to\infty} \frac{b_t}{a_t} = C_d^{\mathrm{cone}}$$
(Lean 4 `homotopy_lower_bound`). If $V(x) = c|x|$ ($c > 0$), then scaling $y = c^{1/3} x$ gives $\lambda_j(c|x|) = c^{2/3} \lambda_j(|x|)$, so equality holds (Lean 4 `scaling_invariance_ratio`). Conversely, if $V$ is not of the form $c|x|$, then Lemma \ref{lem.fh}(b) implies $\frac{d}{dt}\ln(b_t/a_t) < 0$ on $[0, 1]$, whence $b_0/a_0 > b_1/a_1 \ge C_d^{\mathrm{cone}}$ strictly (Lean 4 `homotopy_strict_lower_bound`). $\square$

Figure \ref{fig.homotopy} illustrates the strict homotopy descent toward the conical floor and the single-crossing mechanism in dimension three. Specifically, panel (a) tracks $\lambda_{0,1}(U_t)/\lambda_{0,0}(U_t)$ toward $C_3^{\mathrm{cone}}$ while panel (b) displays the single crossing of $w F_0(r)$ and global nonnegativity of $w(H_0(r) - h_0) F_0(r)$ for the quartic potential $V(r) = r^4$.

![Dilation-virial homotopy and single-crossing virial kernel in dimension 3. Panel (a) tracks the monotone descent of $\lambda_{0,1}(U_t)/\lambda_{0,0}(U_t)$ along $U_t(r) = V(r) + tr$ from $t = 0$ toward the conical floor $C_3^{\mathrm{cone}} = 1.437596\ldots$ for both $V(r) = r^4$ and $V(r) = r^2$. Panel (b) displays the weighted density difference $w F_0(r)$ for $V(r) = r^4$ ($t = 0$), crossing zero uniquely at $s_0 \approx 1.351$, alongside the scaled profile $0.05\,w(H_0(r) - h_0)F_0(r) \ge 0$ (differing from the integrated virial remainder integrand $w r (H_0(r) - h_0) F_0(r)$ by the positive factor $r$, so both share the exact same sign everywhere on $(0, \infty)$).](figures/fig2_homotopy_and_benchmarks.pdf){#fig.homotopy}

<!-- audio-description
Two-panel vector plot. Panel (a) shows two curves descending monotonically on a log horizontal axis t+0.1 toward a dashed blue horizontal line at C_3^cone = 1.4376: orange triangles for V(r)=r^4 starting at 1.8708 and green squares for V(r)=r^2 starting at 5/3. Panel (b) shows the radial profile for d=3, V(r)=r^4: the blue curve w*F_0(r) starts negative and crosses zero once at s_0 = 1.351 (vertical dashed line), while the orange curve 0.05*w*(H_0(r)-h_0)*F_0(r) touches zero at s_0 and stays strictly nonnegative everywhere else.
-->

As visible in Figure \ref{fig.homotopy}, the monotonicity of $H_0(r)$ aligns the sign change of $H_0(r) - h_0$ at $s_0$ with the unique crossing of $F_0(r)$, rendering both $w(H_0(r) - h_0) F_0(r)$ and the virial remainder integrand $w r (H_0(r) - h_0) F_0(r)$ nonnegative everywhere and driving the homotopy ratio strictly downward toward $C_3^{\mathrm{cone}}$.

# Exact reductions, certified constants, and large-$d$ asymptotics {#sec.asymptotics}

## Exact Airy reductions and sector shift identity {#sec.airy}

In dimension $d = 1$ with $V(x) = |x|$, both the even ground state $\psi_1(x) = \mathrm{Ai}(|x| - \mu_0)$ and the odd first excited state $\psi_2(x) = \mathrm{sgn}(x)\,\mathrm{Ai}(|x| - \mu_1)$ solve $-y'' + (x - \mu)y = 0$ on $(0, \infty)$ and decay as $x \to \infty$. The even boundary condition $\psi_1'(0) = 0$ gives $\mathrm{Ai}'(-\mu_0) = 0$, so $\mu_0 = |a_1'| = 1.0187929716\ldots$, while the odd condition $\psi_2(0) = 0$ gives $\mathrm{Ai}(-\mu_1) = 0$, so $\mu_1 = |a_1| = 2.3381074104\ldots$, yielding $C_1^{\mathrm{cone}} = |a_1|/|a_1'|$ (approximately $2.2949779548$).

In dimensions $d \ge 2$, substituting $R(r) = r^\ell y(r)$ into $H_{\mathrm{cone}}^{(d)} (R Y_\ell) = \mu R Y_\ell$ removes the $r^{-2}$ centrifugal singularity and gives the radial equation
$$-y'' - \frac{m - 1}{r} y' + r y = \mu y, \qquad m := d + 2\ell,$$
which retains a regular singular point at $r = 0$, with the regular Friedrichs solution selected by $y(0) = 1, y'(0) = 0$. Because the equation depends on $(d, \ell)$ solely through $m = d + 2\ell$, we have the exact dimension-shift identity
$$\mu_{0,1}^{(d)} = \mu_{0,0}^{(d + 2)} \qquad \text{for all } d \ge 2,$$
so $C_d^{\mathrm{cone}} = \mu_{0,0}^{(d+2)} / \mu_{0,0}^{(d)}$. Moreover, applying the Liouville substitution $\phi(r) = r^{(m-1)/2} y(r)$ yields $-\phi'' + \bigl(\frac{\nu_{d,\ell}^2 - 1/4}{r^2} + r\bigr)\phi = \mu \phi$, where $\nu_{d,\ell} = \ell + \frac{d}{2} - 1$ (Lean 4 `liouville_centrifugal_id`). At $d = 3, \ell = 0$ ($m = 3$), $\nu_{3,0} = 1/2$ makes $\nu_{3,0}^2 - 1/4 = 0$ identically (Lean 4 `d3_airy_reduction`), reducing the radial equation to $-\phi'' + r \phi = \mu \phi$ with $\phi(0) = 0$ and giving the exact identity $\mu_{0,0}^{(3)} = |a_1|$ (approximately $2.3381074105$).

## Proof of Theorem 2(c): large-dimension asymptotics {#sec.large-d}

*Proof of Theorem \ref{thm.hd}(c).* For continuous $\nu \ge 1$ (covering $m \ge 4$, hence $d \ge 4$), set $k := \nu^2 - 1/4 > 0$ and consider the Liouville operator
$$H_\nu := -\frac{d^2}{dr^2} + V_{\mathrm{eff}}(r), \qquad V_{\mathrm{eff}}(r) := \frac{k}{r^2} + r$$
on $L^2((0, \infty))$ with Friedrichs condition at $r = 0$, ground eigenvalue $\mu(\nu) > 0$, and normalized positive eigenfunction $\phi_\nu$. Note that $\mu_{0,0}^{(d)} = \mu(\nu_0)$ with $\nu_0 = \frac{d}{2} - 1$ and $\mu_{0,1}^{(d)} = \mu(\nu_1)$ with $\nu_1 = \frac{d}{2}$.

The effective potential $V_{\mathrm{eff}}(r)$ achieves its unique global minimum at $r_* := (2k)^{1/3} = 2^{1/3}\nu^{2/3}(1 + O(\nu^{-2}))$, where $V_{\mathrm{eff}}(r_*) = \frac{3}{2} r_* = \frac{3}{2^{2/3}} \nu^{2/3} + O(\nu^{-4/3})$ and satisfies the exact algebraic factorization (Lean 4 `veff_exact_factorization`)
$$V_{\mathrm{eff}}(r) - V_{\mathrm{eff}}(r_*) = \frac{(r - r_*)^2(2r + r_*)}{2 r^2} \qquad (r > 0).$$
First, testing $H_\nu$ against a smooth compactly supported Gaussian $\psi(r) = c_\nu \chi(r/r_*) \exp(-\alpha (r - r_*)^2)$ with $\alpha = \frac{1}{2}\sqrt{3/(2 r_*)}$ (where $\chi \in C_c^\infty((1/2, 2))$ equals $1$ on $[3/4, 3/2]$) gives the upper bound $\mu(\nu) \le V_{\mathrm{eff}}(r_*) + C_1 \nu^{-1/3}$ for a uniform constant $C_1 > 0$. Since $H_\nu \ge V_{\mathrm{eff}}(r_*)$, we have
$$0 \le \mu(\nu) - V_{\mathrm{eff}}(r_*) \le C_1 \nu^{-1/3}, \qquad \mu(\nu) = \frac{3}{2^{2/3}} \nu^{2/3} + O(\nu^{-1/3}).$$

Second, to establish the exact radial virial identity without invoking Lemma \ref{lem.virial} at the singular endpoint $r = 0$, test the normalized positive ground state $\phi_\nu \in \mathcal{D}(H_\nu)$ against the dilated $L^2$-normalized family $\phi_{\nu,s}(r) := s^{1/2}\phi_\nu(s r)$ ($s > 0$). Its Rayleigh quotient equals
$$\langle \phi_{\nu,s}, H_\nu \phi_{\nu,s} \rangle = s^2 A + s^{-1} B, \qquad A := \langle -\partial_r^2 + k r^{-2}\rangle_\nu, \quad B := \langle r \rangle_\nu,$$
where both $A$ and $B$ are finite since $A + B = \mu(\nu) < \infty$. Because $s = 1$ minimizes this smooth function on $(0, \infty)$, differentiating at $s = 1$ yields $2A - B = 0$, hence $A = \frac{1}{3}\mu(\nu)$ and
$$\langle r \rangle_\nu = B = \frac{2}{3} \mu(\nu), \qquad \text{whence} \qquad \langle r - r_* \rangle_\nu = \frac{2}{3}\bigl(\mu(\nu) - V_{\mathrm{eff}}(r_*)\bigr) = O(\nu^{-1/3}).$$

Third, we bound $\langle r^{-2} \rangle_\nu$ from both sides to relative order $O(\nu^{-1})$. By Jensen's inequality applied to the convex map $r \mapsto r^{-2}$ on $(0, \infty)$,
$$\langle r^{-2} \rangle_\nu \ge \frac{1}{\langle r \rangle_\nu^2} = \frac{9}{4 \mu(\nu)^2} = r_*^{-2}\bigl(1 + O(\nu^{-1})\bigr).$$
For the upper bound, since $\langle -\partial_r^2 \rangle_\nu \ge 0$, we immediately have $k \langle r^{-2} \rangle_\nu \le A = \frac{1}{3}\mu(\nu)$, giving
$$\langle r^{-2} \rangle_\nu \le \frac{\mu(\nu)}{3 k} = \frac{\frac{3}{2^{2/3}} \nu^{2/3}\bigl(1 + O(\nu^{-1})\bigr)}{3\bigl(\nu^2 - \frac{1}{4}\bigr)} = r_*^{-2}\bigl(1 + O(\nu^{-1})\bigr).$$

Finally, for $\nu \ge 1$ the positive centrifugal coefficient $k = \nu^2 - 1/4 > 0$ gives a common Friedrichs form domain for $H_\nu$. Differentiating the simple ground eigenvalue $\mu(\nu)$ by Feynman-Hellmann over $\nu \in [\nu_0, \nu_1]$ yields
$$\frac{d}{d\nu}\ln \mu(\nu) = \frac{2\nu}{\mu(\nu)} \langle r^{-2} \rangle_\nu = \frac{2\nu}{\frac{3}{2^{2/3}} \nu^{2/3}\bigl(1 + O(\nu^{-1})\bigr)} \cdot \frac{1 + O(\nu^{-1})}{2^{2/3} \nu^{4/3}} = \frac{2}{3\nu}\bigl(1 + O(\nu^{-1})\bigr).$$
Integrating from $\nu_0 = \frac{d}{2} - 1$ to $\nu_1 = \frac{d}{2}$ gives $\ln C_d^{\mathrm{cone}} = \frac{2}{3\nu_0} + O(\nu_0^{-2}) = \frac{4}{3 d} + O(d^{-2})$, and exponentiating proves $C_d^{\mathrm{cone}} = 1 + \frac{4}{3} d^{-1} + O(d^{-2})$. $\square$

## Certified enclosures and strict-inequality benchmarks {#sec.tables}

Table 1 lists the authoritative zero-libm C99 interval enclosures ($[\underline{C}_d, \overline{C}_d]$) for $C_d^{\mathrm{cone}}$ across $1 \le d \le 12$, independently cross-checked numerically via entire-series $(R, N)$-stability in `results/mpmath_crosscheck.txt` (stability delta $\le 1.4 \times 10^{-89}$ for $m = 1..14$, distinct from the rigorous C99 certification). Table 2 reports the certified strict-inequality margins $\lambda_2/\lambda_1 > C_d^{\mathrm{cone}}$ across four non-conical convex benchmark families: the harmonic oscillator $|x|^2$, the quartic well $|x|^4$, the perturbed cone $|x| + |x|^2$, and the flat-bottom piecewise-linear well $\max(0, |x| - 1)$. In Table 1, the printed decimal energy columns $\mu_{0,0}^{(d)}$ and $\mu_{0,1}^{(d)}$ are 9-digit approximations, while $\underline{C}_d$ and $\overline{C}_d$ are outward-rounded 12-digit displays of the exact IEEE-754 binary64 hexadecimal interval endpoints archived in `results/cert_convex_cone.txt`. In Table 2, exact harmonic ratios are shown symbolically, the non-harmonic benchmark ratios $\underline{r}(V), \overline{r}(V)$ and all margins are outward-rounded 9-digit displays, and the $\overline{C}_d$ column repeats the outward-rounded 12-digit upper cone bounds; all strict margins and Lean 4 rational audits are evaluated directly on the unrounded hexadecimal endpoints.

| $d$ | $\mu_{0,0}^{(d)}$ | $\mu_{0,1}^{(d)}$ | $\underline{C}_d$ | $\overline{C}_d$ |
|---:|---:|---:|---:|---:|
| $1$ | $1.018792972$ | $2.338107410$ | $2.294977954822$ | $2.294977954824$ |
| $2$ | $1.737217791$ | $2.872097737$ | $1.653274421066$ | $1.653274421069$ |
| $3$ | $2.338107410$ | $3.361254523$ | $1.437596283189$ | $1.437596283191$ |
| $4$ | $2.872097737$ | $3.817507937$ | $1.329170622438$ | $1.329170622440$ |
| $5$ | $3.361254523$ | $4.248182257$ | $1.263868067150$ | $1.263868067151$ |
| $6$ | $3.817507937$ | $4.658166959$ | $1.220211466590$ | $1.220211466592$ |
| $7$ | $4.248182257$ | $5.050925635$ | $1.188961614445$ | $1.188961614447$ |
| $8$ | $4.658166959$ | $5.429022688$ | $1.165484778724$ | $1.165484778725$ |
| $9$ | $5.050925635$ | $5.794422802$ | $1.147200180945$ | $1.147200180947$ |
| $10$ | $5.429022688$ | $6.148672739$ | $1.132556095875$ | $1.132556095876$ |
| $11$ | $5.794422802$ | $6.493017554$ | $1.120563302867$ | $1.120563302868$ |
| $12$ | $6.148672739$ | $6.828478083$ | $1.110561315007$ | $1.110561315009$ |

: Certified zero-libm C99 interval enclosures $[\underline{C}_d, \overline{C}_d]$ (via `code/cert_convex_cone.c`, `results/cert_convex_cone.txt`) for the sharp ratio bounds $C_d^{\mathrm{cone}}$ across $1 \le d \le 12$, with 9-digit approximations of $\mu_{0,0}^{(d)}$ and $\mu_{0,1}^{(d)}$ (for $d = 1$, $\mu_{0,0}^{(1)} = |a_1'|$ and $\mu_{0,1}^{(1)} = |a_1|$).

Every certified interval enclosure in Table 1 achieves at least 11 decimal digits of guaranteed precision, yields disjoint monotone enclosures $\overline{C}_{d+1} < \underline{C}_d$ across $1 \le d \le 11$, and agrees with the independent high-precision `mpmath` cross-check in `results/mpmath_crosscheck.txt`. Table 2 summarizes the certified strict separations above $C_d^{\mathrm{cone}}$ on four non-conical convex wells.

| Potential $V(x)$ | $d$ | $\underline{r}(V)$ | $\overline{r}(V)$ | $\overline{C}_d$ | Margin ($\ge$) |
|--------------------|----:|--------------:|--------------:|---------------:|-------------:|
| $|x|^2$ (harmonic) | $1$ | $3$ (exact) | $3$ (exact) | $2.294977954824$ | $0.705022045$ |
| $|x|^2$ (harmonic) | $2$ | $2$ (exact) | $2$ (exact) | $1.653274421069$ | $0.346725578$ |
| $|x|^2$ (harmonic) | $3$ | $5/3$ (exact) | $5/3$ (exact) | $1.437596283191$ | $0.229070383$ |
| $|x|^2$ (harmonic) | $4$ | $3/2$ (exact) | $3/2$ (exact) | $1.329170622440$ | $0.170829377$ |
| $|x|^4$ (quartic) | $1$ | $3.583373136$ | $3.583373137$ | $2.294977954824$ | $1.288395181$ |
| $|x|^4$ (quartic) | $2$ | $2.300477773$ | $2.300477774$ | $1.653274421069$ | $0.647203352$ |
| $|x|^4$ (quartic) | $3$ | $1.870804175$ | $1.870804176$ | $1.437596283191$ | $0.433207891$ |
| $|x|^4$ (quartic) | $4$ | $1.655117948$ | $1.655117949$ | $1.329170622440$ | $0.325947326$ |
| $|x| + |x|^2$ | $1$ | $2.669492354$ | $2.669492355$ | $2.294977954824$ | $0.374514399$ |
| $|x| + |x|^2$ | $2$ | $1.857764421$ | $1.857764422$ | $1.653274421069$ | $0.204490000$ |
| $|x| + |x|^2$ | $3$ | $1.581620395$ | $1.581620396$ | $1.437596283191$ | $0.144024111$ |
| $|x| + |x|^2$ | $4$ | $1.441462514$ | $1.441462515$ | $1.329170622440$ | $0.112291892$ |
| $\max(0, |x|-1)$ | $1$ | $3.360585114$ | $3.360585115$ | $2.294977954824$ | $1.065607159$ |
| $\max(0, |x|-1)$ | $2$ | $2.110808620$ | $2.110808621$ | $1.653274421069$ | $0.457534199$ |
| $\max(0, |x|-1)$ | $3$ | $1.693917144$ | $1.693917145$ | $1.437596283191$ | $0.256320860$ |

: Certified strict lower-bound ratio enclosures $[\underline{r}(V), \overline{r}(V)]$ and margins $\underline{r}(V) - \overline{C}_d > 0$ on benchmark non-conical convex wells (`results/cert_convex_cone.txt`, cross-checked in Lean 4 `harmonic_strict_above_cone_1_to_12` and `benchmarks_strict_above_cone`).

The certified ratios in Table 2 satisfy strict separation above the corresponding upper cone bounds $\overline{C}_d$ across every tested family and dimension, with the harmonic separation formalized in Lean 4 through dimension 12 (`harmonic_strict_above_cone_1_to_12`).

# Verification, Lean 4 formalization, and open extensions {#sec.verify}

## Lean 4 formalization and zero-libm C99 certification {#sec.cert}

All abstract algebraic steps of the dilation-virial homotopy and Liouville reductions are formalized without `sorry` in the standalone Lean 4.36.0 library `lean/ConvexWellConicalRatio/` (zero Mathlib dependencies, zero `native_decide`), compiled and audited with `lake build`, `lake env lean AxiomsCheck.lean`, and `lake env leanchecker ConvexWellConicalRatio` (`results/lean_check.txt`, exit code 0). All 29 audited declarations depend exclusively on the three standard Lean axioms `[propext, Classical.choice, Quot.sound]` (with the three exact natural-number inequality certificates depending on zero axioms):

- `Basic.lean`: ordered-field class `OF` and positivity/division helpers (`sq_nonneg`, `sq_pos`, `mul_nonneg`, `mul_pos`, `inv_pos`, `div_pos`).
- `FluxAndVirial.lean`: single-crossing lemmas (`flux_single_crossing_lt`, `flux_single_crossing_eq`, `flux_single_crossing_gt`), virial-kernel sign lemmas (`virial_kernel_nonneg_left`, `virial_kernel_nonneg_right`, `virial_kernel_strict_left`, `virial_kernel_strict_right`), virial sign theorems (`virial_sign_nonpos`, `virial_sign_strict_neg`), and homotopy bounds (`homotopy_lower_bound`, `homotopy_strict_lower_bound`).
- `ConeAlgebra.lean`: linear-cone identities (`linear_cone_virial_const`, `linear_cone_of_integrated_ode`, `convex_slope_mono`), scaling invariance (`scaling_invariance_ratio`), and Liouville-Airy identities (`liouville_centrifugal_id`, `d3_airy_reduction`, `veff_exact_factorization`).
- `IntervalAudit.lean`: `cone_constants_strictly_decreasing_1_to_12` (establishing $\overline{C}_{d+1} < \underline{C}_d$ for $1 \le d \le 11$), `interval_div_enclosure`, `ratio_strict_gt_of_enclosures`, `harmonic_strict_above_cone_1_to_12`, and `benchmarks_strict_above_cone` using exact scaled-$10^{12}$ rational bounds generated from the hexadecimal C99 receipt.

The zero-libm C99 directed-rounding interval ODE solver `code/cert_convex_cone.c` implements MXCSR outward-rounded IEEE-754 binary64 arithmetic (with runtime verification of rounding control and FTZ/DAZ off) with Frobenius series initialization at $r_0 = 2^{-2}$ (making $r_0^{(m-1)/2} = 2^{-(m-1)}$ exact without square roots), $2 \times 2$ fundamental-matrix Taylor-16 propagation with rigorous Picard-Lindelöf remainder bounds, and finite-interval Sturm-barrier termination. Machine-code and symbol audits (`code/replay.sh`) verify `FMA=0`, `hwsqrt=0`, `x87=0`, `libm=0`, and byte-identical output across `-O0`, `-O2`, and `-fsanitize=undefined,address` on both GCC 15.2.0 and GCC 13.3.0, together with 6/6 paired positive/negative sabotage checks (`results/cert_sabotage.txt`). Independent high-precision numerical cross-checks (`code/mpmath_crosscheck.py`, `results/mpmath_crosscheck.txt`, distinct from C99 interval certification) confirm agreement across $1 \le d \le 12$ via entire-series $(R, N)$-stability (stability delta $\le 1.4 \times 10^{-89}$ across $m = 1..14$, matching `mpmath.findroot` Airy roots at $d = 1$ to $< 10^{-60}$), check sampled large-$d$ ($d \in \{20, 40, 80, 160\}$) and benchmark ratios to 22 printed digits (successive energy stability delta $\le 10^{-26}$ for $d \in \{20, 40, 80, 160\}$, $\le 10^{-38}$ for polynomial benchmarks, and $\le 10^{-34}$ for flat-bottom wells), and verify strict membership inside every conical and benchmark ratio enclosure in `results/cert_convex_cone.txt`. All continuum spectral steps (Brascamp-Lieb log-concavity, conjugated Sobolev regularity, dilation-virial integration along $R_n \to \infty$, Kato analyticity, rescaled $t \to \infty$ convergence, and large-$d$ Feynman-Hellmann asymptotics) are proved in prose in Sections \ref{sec.ordering}-\ref{sec.asymptotics} and inventoried in `PROVENANCE.md`.

## Questions not resolved here {#sec.open}

Theorems \ref{thm.1d} and \ref{thm.hd} resolve the sharp conical lower bound for even one-dimensional and radial higher-dimensional confining convex potentials. Three related questions are not resolved here:

1. **Fundamental gap ratio in 1D even convex wells:** Whether the dimensionless gap ratio $g(V) := (\lambda_3(V) - \lambda_2(V))/(\lambda_2(V) - \lambda_1(V))$ is minimized among even confining convex potentials by $V(x) = c|x|$ is not resolved here. Under the homotopy $U_t = V + t|x|$, for normalized eigenfunctions the logarithmic variation kernel is proportional to $u_3^2 - (1 + g) u_2^2 + g u_1^2$; this kernel integrates to zero, is positive at $x = 0$ by parity, and becomes positive again in the tail of the linear cone where the third Airy state dominates by the shifted exponential, ruling out a single-crossing virial argument without settling minimality.
2. **Asymmetric 1D convex potentials:** Removing the evenness hypothesis eliminates the common central node at $x = 0$ and decouples the left and right slopes of any supporting cone $c_- x_- + c_+ x_+$. The symmetric lower bound $|a_1|/|a_1'| \approx 2.2949779548$ fails in general without symmetry: holding one slope fixed and sending the other to $+\infty$ yields the half-line Dirichlet Airy ratio $|a_2|/|a_1| \approx 1.748 < 2.2950$ via monotone form convergence (with compactness from a fixed confining lower comparison). Determining the optimal asymmetric floor remains unresolved here; while the signed eigenfunction ratio $\psi_2/\psi_1$ (with suitable sign) is strictly increasing by the one-node Wronskian argument, its square changes monotonicity at the zero, preventing direct use of the virial-crossing proof.
3. **Radial overtone ratio in $d \ge 2$:** For the ratio $\lambda_{1,0}(V)/\lambda_{0,0}(V)$ between the first radial ($\ell = 0$) excitation and the ground state, the presence of a radial node does not by itself preclude a single crossing of $F_0$ in every case: for example, for $V(r) = r^2$ in $d = 3$, the normalized density ratio $(u_{1,0}/u_{0,0})^2 = (r^2 - 3/2)^2/(3/2)$ starts at $3/2 < 7/3 = \lambda_{1,0}/\lambda_{0,0}$ at $r = 0$, decreases to $0$, and increases without bound so $F_0$ crosses once, whereas in $d = 5$ its value $5/2 > 9/5$ at $r = 0$ yields two crossings. The obstruction to the homotopy proof here is the lack of a uniform initial sign for $F_t(0)$ across dimensions and potentials (and in $d = 3$, the $\ell = 0$ radial reduction corresponds to half-line Dirichlet boundary conditions rather than the 1D even-versus-odd comparison).

Each of these three extensions lies outside the single-crossing virial-homotopy mechanism proved in Sections \ref{sec.ordering}-\ref{sec.asymptotics} and is left for future work.

# Code and data availability {#sec.data}

The code and data are archived at https://github.com/mik-tf/convex-well-conical-eigenvalue-ratio-lower-bound (DOI: 10.5281/zenodo.25774926). All C99 and Python verification scripts (`code/cert_convex_cone.c`, `code/replay.sh`, `code/mpmath_crosscheck.py`), figure generation scripts (`figures/make_figures.py`), standalone Lean 4.36.0 files (`lean/`), archived check outputs (`results/`), and the plain-language companion introduction (`intro/intro.md`) accompany this manuscript in the repository.

# Acknowledgements {#sec.ack}

We are grateful to Baumgartner, Grosse, and Martin [BGM84; BGM85], Ashbaugh and Benguria [AB88; AB89; AB93], Brascamp and Lieb [BL76], Lavine [Lav94], Kato [Kat95], Horváth and Kiss [HK05; HK06], Benguria and Linde [BL06], and Andrews and Clutterbuck [AC11], whose spectral comparison, log-concavity, and eigenvalue-gap theory laid the foundations on which this work builds.

# Use of AI {#sec.ai}

Gemini (Google), ChatGPT (OpenAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for mathematical drafting, Lean 4 formalization, C99 interval certifier design, figures and independent verification.

# References {#sec.references}

- **[AB88]** M. S. Ashbaugh, R. D. Benguria, *Log-concavity of the ground state of Schrödinger operators: A new proof of the Baumgartner-Grosse-Martin inequality*, Phys. Lett. A **131** (1988), no. 4-5, 273-276, doi:10.1016/0375-9601(88)90026-6.
- **[AB89]** M. S. Ashbaugh, R. D. Benguria, *Optimal lower bound for the gap between the first two eigenvalues of one-dimensional Schrödinger operators with symmetric single-well potentials*, Proc. Amer. Math. Soc. **105** (1989), no. 2, 419-424, doi:10.2307/2046959.
- **[AB93]** M. S. Ashbaugh, R. D. Benguria, *Eigenvalue ratios for Sturm-Liouville operators*, J. Differential Equations **103** (1993), no. 1, 205-219, doi:10.1006/jdeq.1993.1047.
- **[AC11]** B. Andrews, J. Clutterbuck, *Proof of the fundamental gap conjecture*, J. Amer. Math. Soc. **24** (2011), no. 3, 899-916, doi:10.1090/s0894-0347-2011-00699-1, arXiv:1006.1686.
- **[BGM84]** B. Baumgartner, H. Grosse, A. Martin, *The Laplacian of the potential and the order of energy levels*, Phys. Lett. B **146** (1984), no. 5, 363-366, doi:10.1016/0370-2693(84)91715-5.
- **[BGM85]** B. Baumgartner, H. Grosse, A. Martin, *Order of levels in potential models*, Nucl. Phys. B **254** (1985), 528-542, doi:10.1016/0550-3213(85)90231-7.
- **[BL06]** R. D. Benguria, H. Linde, *A second eigenvalue bound for the Dirichlet Schrödinger operator*, Commun. Math. Phys. **267** (2006), 741-755, doi:10.1007/s00220-006-0041-1, arXiv:math-ph/0511032.
- **[BL76]** H. J. Brascamp, E. H. Lieb, *On extensions of the Brunn-Minkowski and Prékopa-Leindler theorems, including inequalities for log concave functions, and with an application to the diffusion equation*, J. Funct. Anal. **22** (1976), no. 4, 366-389, doi:10.1016/0022-1236(76)90004-5.
- **[HK05]** M. Horváth, M. Kiss, *A bound for ratios of eigenvalues of Schrödinger operators on the real line*, Discrete Contin. Dyn. Syst. Suppl. (2005), 403-409.
- **[HK06]** M. Horváth, M. Kiss, *A bound for ratios of eigenvalues of Schrödinger operators with single-well potentials*, Proc. Amer. Math. Soc. **134** (2006), no. 5, 1425-1434, doi:10.1090/S0002-9939-05-08100-1.
- **[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, Springer-Verlag, Berlin, 1995.
- **[Lav94]** R. B. Lavine, *The eigenvalue gap for one-dimensional convex potentials*, Proc. Amer. Math. Soc. **121** (1994), no. 3, 815-821, doi:10.1090/s0002-9939-1994-1185270-4.
- **[LL10]** J. Ling, Z. Lu, *Bounds of eigenvalues on Riemannian manifolds*, in Trends in Partial Differential Equations, ALM 10, International Press (2010), 241-264.
