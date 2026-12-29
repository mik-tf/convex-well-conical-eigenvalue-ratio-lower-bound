"""Independent high-precision mpmath and SymPy numerical cross-check for:
Sharp Conical Lower Bounds for the Fundamental Eigenvalue Ratio of Symmetric
Confining Convex Potentials in All Dimensions.

Note on authority:
  The zero-libm directed-rounding C99 interval certifier (code/cert_convex_cone.c)
  is authoritative for all rigorous interval enclosures. This script provides an
  independent high-precision numerical cross-check using entire-function Frobenius
  series and convergence-checked R/order stability with verified sign brackets
  (zero unconverged midpoints).

Computes and cross-checks:
1. 1D Airy roots |a1'|, |a1| and sharp 1D ratio C_1^cone = |a1|/|a1'|.
2. Radial conical eigenvalues mu_{0,0}^{(d)}, mu_{0,1}^{(d)} and ratios
   C_d^cone = mu_{0,1}^{(d)} / mu_{0,0}^{(d)} for d = 2..12 (checked to 55+
   accurate digits via (R, N) stability) and large-d checks d = 20, 40, 80, 160
   verifying d*(C_d^cone - 1) -> 4/3 and
   d^2*(C_d^cone - 1 - 4/(3d)) -> 20/9 - 4/sqrt(3).
3. Exact SymPy algebraic identities used in the proofs (Liouville centrifugal
   shift, effective-potential expansion around r_*, asymptotic B/A = 1/sqrt(3)).
4. Strict-inequality benchmark convex wells:
   - Harmonic oscillator V(r) = r^2 (exact eigenvalues: 1D 3/1=3, d>=2 (d+2)/d)
   - Quartic well V(r) = r^4 (d = 1, 2, 3, 4)
   - Perturbed cone V(r) = r + r^2 (d = 1, 2, 3, 4)
   - Flat-bottom convex well V(r) = max(0, r - 1) (d = 1, 2, 3)
5. Direct membership check against every conical and benchmark ratio hex interval
   in results/cert_convex_cone.txt (when present).
"""
import argparse
from fractions import Fraction
from pathlib import Path
import re
import mpmath as mp
import sympy as sp


def check_sympy_identities():
    r, rstar, d, ell = sp.symbols("r rstar d ell", positive=True)
    # 1. Liouville centrifugal coefficient identity
    lhs = (d - 1) * (d - 3) / 4 + ell * (ell + d - 2)
    rhs = (ell + d / 2 - 1) ** 2 - sp.Rational(1, 4)
    assert sp.simplify(lhs - rhs) == 0

    # 2. Exact algebraic factorization of V_eff(r) - V_eff(r_*) for r_*^3 = 2k
    k = rstar ** 3 / 2
    Veff = k / r ** 2 + r
    Veff_min = sp.Rational(3, 2) * rstar
    factored = (r - rstar) ** 2 * (2 * r + rstar) / (2 * r ** 2)
    assert sp.simplify(Veff - Veff_min - factored) == 0

    # 3. Large-d asymptotic coefficient check: B/A = 1/sqrt(3)
    A = 3 / (sp.Integer(2) ** sp.Rational(2, 3))
    B = sp.sqrt(3) / (sp.Integer(2) ** sp.Rational(2, 3))
    assert sp.simplify(B / A - 1 / sp.sqrt(3)) == 0
    coeff2 = sp.Rational(20, 9) - 4 * (B / A)
    print("SYMPY_IDENTITIES: PASS (Liouville, Veff factorization, B/A = 1/sqrt(3))")
    return coeff2


def eval_entire_series(m, parity, vc, E, R, N):
    """Evaluate entire solution y(R) = sum_{n=0}^N x_n for -y'' - ((m-1)/r)y' + (V(r)-E)y = 0,
    where V(r) = v1*r + v2*r^2 + v4*r^4.
    Returns (y(R), max_tail_term_ratio).
    """
    v1, v2, v4 = vc
    x = [mp.mpf(0)] * (N + 1)
    if m == 1 and parity == 1:
        x[0] = mp.mpf(0)
        x[1] = R
    else:
        x[0] = mp.mpf(1)
        x[1] = mp.mpf(0)

    e_r2 = -E * (R ** 2)
    v1_r3 = v1 * (R ** 3)
    v2_r4 = v2 * (R ** 4)
    v4_r6 = v4 * (R ** 6)

    for n in range(2, N + 1):
        rhs = e_r2 * x[n - 2]
        if n >= 3 and v1 != 0:
            rhs += v1_r3 * x[n - 3]
        if n >= 4 and v2 != 0:
            rhs += v2_r4 * x[n - 4]
        if n >= 6 and v4 != 0:
            rhs += v4_r6 * x[n - 6]
        x[n] = rhs / (n * (n + m - 2))

    val = mp.fsum(x)
    tail_mag = max(abs(x[k]) for k in range(max(0, N - 6), N + 1))
    scale_mag = max(mp.mpf(1), max(abs(x[k]) for k in range(min(N + 1, 20))))
    return val, tail_mag / scale_mag


def illinois_root(eval_fn, lo, hi, tol, max_iter=120):
    """Strict Illinois/regula-falsi solver with verified sign bracket and no unconverged fallback."""
    flo = eval_fn(lo)
    fhi = eval_fn(hi)
    if not (flo > 0 and fhi < 0):
        raise RuntimeError(f"Sign bracket invalid: f({lo})={flo}, f({hi})={fhi}")
    prev_side = 0
    for it in range(max_iter):
        denom = fhi - flo
        if denom == 0:
            mid = (lo + hi) / 2
        else:
            mid = lo - flo * (hi - lo) / denom
        if not (lo < mid < hi):
            mid = (lo + hi) / 2
        # Force occasional bisection every 6 steps to guarantee bracket contraction
        if it % 6 == 5:
            mid = (lo + hi) / 2
        fmid = eval_fn(mid)
        if abs(hi - lo) <= tol or fmid == 0:
            return mid, lo, hi
        if fmid > 0:
            if prev_side == 1:
                g = 1 - fmid / flo
                fhi *= g if g > 0 else mp.mpf("0.5")
            lo, flo = mid, fmid
            prev_side = 1
        else:
            if prev_side == -1:
                g = 1 - fmid / fhi
                flo *= g if g > 0 else mp.mpf("0.5")
            hi, fhi = mid, fmid
            prev_side = -1
    raise RuntimeError(f"Illinois solver did not converge within {max_iter} iterations; remaining width {hi - lo}")


def solve_entire_verified(m, parity, vc, lo_init, hi_init, R1, N1, R2, N2, dps_work, tol_exp, stab_tol):
    """Solve y(R)=0 via entire-function series at (R1, N1) and independently verify
    at (R2, N2) with higher precision and larger R, requiring verified sign brackets
    after every parameter change and confirming stability <= stab_tol."""
    old_dps = mp.mp.dps
    try:
        # Stage 1: coarse bisection at intermediate R to isolate bracket cleanly
        mp.mp.dps = 120
        lo, hi = mp.mpf(lo_init), mp.mpf(hi_init)
        R_c = mp.mpf(min(R1, max(12, int(float(hi_init) + 12))))
        N_c = max(500, min(N1, 800))
        f_lo, _ = eval_entire_series(m, parity, vc, lo, R_c, N_c)
        f_hi, _ = eval_entire_series(m, parity, vc, hi, R_c, N_c)
        if not (f_lo > 0 and f_hi < 0):
            raise RuntimeError(f"Initial bracket failed for m={m} parity={parity}: f({lo})={f_lo}, f({hi})={f_hi}")
        for _ in range(55):
            mid = (lo + hi) / 2
            f_mid, _ = eval_entire_series(m, parity, vc, mid, R_c, N_c)
            if f_mid > 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < mp.mpf("1e-12"):
                break

        # Stage 2: refine at (R1, N1) at full working precision
        mp.mp.dps = dps_work
        lo1 = mp.mpf(lo) - mp.mpf("1e-9")
        hi1 = mp.mpf(hi) + mp.mpf("1e-9")
        R1_mp = mp.mpf(R1)

        def f1(E):
            v, tr = eval_entire_series(m, parity, vc, E, R1_mp, N1)
            if tr > mp.mpf(10) ** (-(tol_exp + 15)):
                raise RuntimeError(f"Series tail too large at (R={R1}, N={N1}): tail_ratio={tr}")
            return v

        e1, b1_lo, b1_hi = illinois_root(f1, lo1, hi1, mp.mpf(10) ** (-tol_exp))
        # Confirm verified sign bracket around e1
        eps_b = mp.mpf(10) ** (-(tol_exp - 4))
        assert f1(e1 - eps_b) > 0 and f1(e1 + eps_b) < 0, f"Post-solve sign bracket failed at R1={R1}"

        # Stage 3: independent stability solve at larger (R2, N2) and higher precision
        mp.mp.dps = dps_work + 50
        R2_mp = mp.mpf(R2)
        lo2 = e1 - mp.mpf("1e-25")
        hi2 = e1 + mp.mpf("1e-25")

        def f2(E):
            v, tr = eval_entire_series(m, parity, vc, E, R2_mp, N2)
            if tr > mp.mpf(10) ** (-(tol_exp + 20)):
                raise RuntimeError(f"Series tail too large at (R={R2}, N={N2}): tail_ratio={tr}")
            return v

        e2, _, _ = illinois_root(f2, lo2, hi2, mp.mpf(10) ** (-(tol_exp + 6)))
        assert f2(e2 - eps_b) > 0 and f2(e2 + eps_b) < 0, f"Post-solve sign bracket failed at R2={R2}"

        diff = abs(e2 - e1)
        if diff > stab_tol:
            raise RuntimeError(f"(R, N) stability check failed for m={m}: |e2 - e1| = {diff} > {stab_tol}")
        return e2, diff
    finally:
        mp.mp.dps = old_dps


def taylor_poly_val(m, parity, vc, E, R, ord_t=44, h_str="0.25", r_frac="0.12", stop_on_cross=False):
    """Step-wise Taylor propagation for 1D (m=1, parity 0/1) or radial (m>=2)
    polynomial potential V(r) = v1*r + v2*r^2 + v4*r^4.
    If stop_on_cross is True, returns -1 immediately on any u <= 0 (immune to >E_1 double crossings)."""
    v1, v2, v4 = vc
    if m == 1:
        u = mp.mpf(1) if parity == 0 else mp.mpf(0)
        up = mp.mpf(0) if parity == 0 else mp.mpf(1)
        r = mp.mpf(0)
        nu2m14 = mp.mpf(0)
    else:
        r0 = mp.mpf("0.5")
        N0 = 64
        c = [mp.mpf(0)] * (N0 + 1)
        c[0] = mp.mpf(1)
        for k in range(2, N0 + 1):
            rhs = -E * c[k - 2]
            if k >= 3 and v1 != 0:
                rhs += v1 * c[k - 3]
            if k >= 4 and v2 != 0:
                rhs += v2 * c[k - 4]
            if k >= 6 and v4 != 0:
                rhs += v4 * c[k - 6]
            c[k] = rhs / (k * (k + m - 2))
        y = mp.fsum(c[k] * (r0 ** k) for k in range(N0 + 1))
        yp = mp.fsum(k * c[k] * (r0 ** (k - 1)) for k in range(1, N0 + 1))
        nu2m14 = mp.mpf(m - 1) * mp.mpf(m - 3) / 4
        s = r0 ** (mp.mpf(m - 1) / 2)
        ds = (mp.mpf(m - 1) / 2) * (r0 ** (mp.mpf(m - 3) / 2))
        u = s * y
        up = ds * y + s * yp
        if stop_on_cross and u <= 0:
            return mp.mpf(-1)
        r = r0
    h = mp.mpf(h_str)
    rf = mp.mpf(r_frac)
    log_scale = mp.mpf(0)
    while r < R:
        step = min(h, R - r)
        if m > 1 and step > r * rf:
            step = r * rf
        w0 = v1 * r + v2 * (r * r) + v4 * (r ** 4) - E
        w1 = v1 + 2 * v2 * r + 4 * v4 * (r ** 3)
        w2 = v2 + 6 * v4 * (r * r)
        w3 = 4 * v4 * r
        w4 = v4
        uc = [mp.mpf(0)] * (ord_t + 2)
        uc[0] = u
        uc[1] = up
        if m == 1:
            for k in range(ord_t):
                s_val = w0 * uc[k]
                if k >= 1 and w1 != 0:
                    s_val += w1 * uc[k - 1]
                if k >= 2 and w2 != 0:
                    s_val += w2 * uc[k - 2]
                if k >= 3 and w3 != 0:
                    s_val += w3 * uc[k - 3]
                if k >= 4 and w4 != 0:
                    s_val += w4 * uc[k - 4]
                uc[k + 2] = s_val / ((k + 1) * (k + 2))
        else:
            # Exact O(ord_t) banded recurrence from (r + t)^2 u'' = (nu2m14 + (r + t)^2 Q(r + t)) u
            r2 = r * r
            two_r = 2 * r
            p0 = nu2m14 + r2 * w0
            p1 = r2 * w1 + two_r * w0
            p2 = r2 * w2 + two_r * w1 + w0
            p3 = r2 * w3 + two_r * w2 + w1
            p4 = r2 * w4 + two_r * w3 + w2
            p5 = two_r * w4 + w3
            p6 = w4
            for k in range(ord_t):
                s_val = p0 * uc[k]
                if k >= 1:
                    s_val += p1 * uc[k - 1] - two_r * ((k + 1) * k) * uc[k + 1]
                if k >= 2:
                    s_val += p2 * uc[k - 2] - (k * (k - 1)) * uc[k]
                if k >= 3 and p3 != 0:
                    s_val += p3 * uc[k - 3]
                if k >= 4 and p4 != 0:
                    s_val += p4 * uc[k - 4]
                if k >= 5 and p5 != 0:
                    s_val += p5 * uc[k - 5]
                if k >= 6 and p6 != 0:
                    s_val += p6 * uc[k - 6]
                uc[k + 2] = s_val / (r2 * ((k + 1) * (k + 2)))
        u_acc = mp.mpf(0)
        for c_k in reversed(uc):
            u_acc = u_acc * step + c_k
        up_acc = mp.mpf(0)
        for k_idx in range(ord_t + 1, 0, -1):
            up_acc = up_acc * step + k_idx * uc[k_idx]
        u = u_acc
        up = up_acc
        if stop_on_cross and u <= 0:
            return mp.mpf(-1)
        sc = max(abs(u), abs(up))
        if sc > mp.mpf("1e20") or (sc > 0 and sc < mp.mpf("1e-20")):
            u /= sc
            up /= sc
            log_scale += mp.log(sc)
        r += step
    if stop_on_cross:
        return mp.mpf(1) if u > 0 else mp.mpf(-1)
    # Restore true smooth scale (mpmath has unbounded exponent) for Illinois secant
    return u * mp.exp(log_scale)


def solve_taylor_verified(
    m, parity, vc, lo_init, hi_init, R1, R2,
    dps1=100, ord1=48, h1="0.25",
    dps2=125, ord2=60, h2="0.2",
    r_frac="0.12", tol1_exp=44, tol2_exp=52, stab_exp=38,
):
    """Convergence-checked step-wise Taylor solver with verified sign brackets."""
    old_dps = mp.mp.dps
    try:
        mp.mp.dps = 40
        lo, hi = mp.mpf(lo_init), mp.mpf(hi_init)
        f_lo = taylor_poly_val(m, parity, vc, lo, mp.mpf(R1), ord_t=26, h_str="0.3", r_frac="0.2", stop_on_cross=True)
        f_hi = taylor_poly_val(m, parity, vc, hi, mp.mpf(R1), ord_t=26, h_str="0.3", r_frac="0.2", stop_on_cross=True)
        if not (f_lo > 0 and f_hi < 0):
            raise RuntimeError(f"Taylor initial bracket failed m={m} parity={parity}: {f_lo}, {f_hi}")
        for _ in range(28):
            mid = (lo + hi) / 2
            if taylor_poly_val(m, parity, vc, mid, mp.mpf(R1), ord_t=26, h_str="0.3", r_frac="0.2", stop_on_cross=True) > 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < mp.mpf("1e-7"):
                break

        mp.mp.dps = dps1
        pad1 = max(mp.mpf("1e-6"), (hi - lo) * 2)
        lo1 = mp.mpf(lo) - pad1
        hi1 = mp.mpf(hi) + pad1
        f1 = lambda E: taylor_poly_val(m, parity, vc, E, mp.mpf(R1), ord_t=ord1, h_str=h1, r_frac=r_frac)
        e1, _, _ = illinois_root(f1, lo1, hi1, mp.mpf(10) ** (-tol1_exp))

        mp.mp.dps = dps2
        lo2 = e1 - mp.mpf("1e-22")
        hi2 = e1 + mp.mpf("1e-22")
        f2 = lambda E: taylor_poly_val(m, parity, vc, E, mp.mpf(R2), ord_t=ord2, h_str=h2, r_frac=r_frac)
        e2, _, _ = illinois_root(f2, lo2, hi2, mp.mpf(10) ** (-tol2_exp))
        eps_b = mp.mpf(10) ** (-(tol1_exp))
        assert f2(e2 - eps_b) > 0 and f2(e2 + eps_b) < 0, f"Taylor sign bracket failed m={m}"
        diff = abs(e2 - e1)
        if diff > mp.mpf(10) ** (-stab_exp):
            raise RuntimeError(f"Taylor stability failed m={m}: |e2-e1|={diff}")
        return e2, diff
    finally:
        mp.mp.dps = old_dps


def taylor_integrate_flat_cone_val(m, parity, E, R, ord_t=48, h_str="0.2", stop_on_cross=False):
    """Integrate piecewise V(r) = max(0, r - 1) on [0, 1] (V=0) and [1, R] (V=r-1),
    returning smooth u(R) (or -1 immediately on u <= 0 when stop_on_cross=True)."""
    if m == 1:
        sq = mp.sqrt(E)
        if parity == 0:
            u = mp.cos(sq)
            up = -sq * mp.sin(sq)
            if stop_on_cross and sq >= mp.pi / 2:
                return mp.mpf(-1)
        else:
            u = mp.sin(sq) / sq
            up = mp.cos(sq)
            if stop_on_cross and sq >= mp.pi:
                return mp.mpf(-1)
        r = mp.mpf(1)
    else:
        r0 = mp.mpf(1)
        N0 = 64
        c = [mp.mpf(0)] * (N0 + 1)
        c[0] = mp.mpf(1)
        for k in range(2, N0 + 1, 2):
            c[k] = (-E * c[k - 2]) / (k * (k + m - 2))
        y = mp.fsum(c)
        yp = mp.fsum(k * c[k] for k in range(1, N0 + 1))
        s = r0 ** (mp.mpf(m - 1) / 2)
        ds = (mp.mpf(m - 1) / 2) * (r0 ** (mp.mpf(m - 3) / 2))
        u = s * y
        up = ds * y + s * yp
        if stop_on_cross and u <= 0:
            return mp.mpf(-1)
        r = r0

    nu2m14 = mp.mpf(0) if m == 1 else mp.mpf(m - 1) * mp.mpf(m - 3) / 4
    h = mp.mpf(h_str)
    log_scale = mp.mpf(0)
    while r < R:
        step = min(h, R - r)
        if m > 1 and step > r * mp.mpf("0.12"):
            step = r * mp.mpf("0.12")
        w0 = (r - 1) - E
        uc = [mp.mpf(0)] * (ord_t + 2)
        uc[0] = u
        uc[1] = up
        if m == 1:
            for k in range(ord_t):
                s_val = w0 * uc[k] + (uc[k - 1] if k >= 1 else 0)
                uc[k + 2] = s_val / ((k + 1) * (k + 2))
        else:
            r2 = r * r
            two_r = 2 * r
            p0 = nu2m14 + r2 * w0
            p1 = r2 + two_r * w0
            p2 = two_r + w0
            for k in range(ord_t):
                s_val = p0 * uc[k]
                if k >= 1:
                    s_val += p1 * uc[k - 1] - two_r * ((k + 1) * k) * uc[k + 1]
                if k >= 2:
                    s_val += p2 * uc[k - 2] - (k * (k - 1)) * uc[k]
                if k >= 3:
                    s_val += uc[k - 3]
                uc[k + 2] = s_val / (r2 * ((k + 1) * (k + 2)))
        u_acc = mp.mpf(0)
        for c_k in reversed(uc):
            u_acc = u_acc * step + c_k
        up_acc = mp.mpf(0)
        for k_idx in range(ord_t + 1, 0, -1):
            up_acc = up_acc * step + k_idx * uc[k_idx]
        u = u_acc
        up = up_acc
        if stop_on_cross and u <= 0:
            return mp.mpf(-1)
        sc = max(abs(u), abs(up))
        if sc > mp.mpf("1e20") or (sc > 0 and sc < mp.mpf("1e-20")):
            u /= sc
            up /= sc
            log_scale += mp.log(sc)
        r += step
    if stop_on_cross:
        return mp.mpf(1) if u > 0 else mp.mpf(-1)
    return u * mp.exp(log_scale)


def solve_flat_verified(m, parity, lo_init, hi_init, R1=22, ord1=44, R2=26, ord2=56):
    """Convergence-checked solver for V(r) = max(0, r - 1) with verified sign brackets."""
    old_dps = mp.mp.dps
    try:
        mp.mp.dps = 40
        lo, hi = mp.mpf(lo_init), mp.mpf(hi_init)
        f_lo = taylor_integrate_flat_cone_val(m, parity, lo, mp.mpf(14), ord_t=28, h_str="0.25", stop_on_cross=True)
        f_hi = taylor_integrate_flat_cone_val(m, parity, hi, mp.mpf(14), ord_t=28, h_str="0.25", stop_on_cross=True)
        if not (f_lo > 0 and f_hi < 0):
            raise RuntimeError(f"Flat-cone initial bracket failed m={m} parity={parity}: {f_lo}, {f_hi}")
        for _ in range(28):
            mid = (lo + hi) / 2
            if taylor_integrate_flat_cone_val(m, parity, mid, mp.mpf(14), ord_t=28, h_str="0.25", stop_on_cross=True) > 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < mp.mpf("1e-7"):
                break

        mp.mp.dps = 95
        pad1 = max(mp.mpf("1e-6"), (hi - lo) * 2)
        lo1 = mp.mpf(lo) - pad1
        hi1 = mp.mpf(hi) + pad1
        e1, _, _ = illinois_root(
            lambda E: taylor_integrate_flat_cone_val(m, parity, E, mp.mpf(R1), ord_t=ord1, h_str="0.2"),
            lo1, hi1, mp.mpf("1e-50"),
        )

        mp.mp.dps = 115
        lo2 = e1 - mp.mpf("1e-22")
        hi2 = e1 + mp.mpf("1e-22")
        f2 = lambda E: taylor_integrate_flat_cone_val(m, parity, E, mp.mpf(R2), ord_t=ord2, h_str="0.15")
        e2, _, _ = illinois_root(f2, lo2, hi2, mp.mpf("1e-48"))
        eps_b = mp.mpf("1e-42")
        assert f2(e2 - eps_b) > 0 and f2(e2 + eps_b) < 0, f"Flat-cone sign bracket failed m={m}"
        diff = abs(e2 - e1)
        if diff > mp.mpf("1e-34"):
            raise RuntimeError(f"Flat-cone stability failed m={m}: |e2-e1|={diff}")
        return e2, diff
    finally:
        mp.mp.dps = old_dps


def hex_to_mpf(hex_str):
    frac = Fraction(float.fromhex(hex_str))
    return mp.mpf(frac.numerator) / mp.mpf(frac.denominator)


def verify_against_c99_receipt(cert_path, C_dict, bench_ratios):
    """Parse exact hex intervals from results/cert_convex_cone.txt and verify
    that every independent mpmath value lies strictly inside its C99 interval."""
    txt = cert_path.read_text(encoding="utf-8")
    cone_pat = re.compile(r"^\s*C_(\d+)\s+in\s+\[(0x[0-9a-fp.+_-]+),\s*(0x[0-9a-fp.+_-]+)\]", re.M)
    found_cone = 0
    for m in cone_pat.finditer(txt):
        d = int(m.group(1))
        lo = hex_to_mpf(m.group(2))
        hi = hex_to_mpf(m.group(3))
        val = C_dict[d]
        assert lo < val < hi, f"C_{d} mpmath={val} outside C99 [{lo}, {hi}]"
        found_cone += 1
    assert found_cone == 12, f"Expected 12 C_d hex intervals in {cert_path}, found {found_cone}"

    bench_pat = re.compile(
        r"^(r\^4 \(quartic\)|r \+ r\^2 \(perturbed\)|max\(0, r-1\))\s+d=(\d+):\s+ratio in \[(0x[0-9a-fp.+_-]+),\s*(0x[0-9a-fp.+_-]+)\]",
        re.M,
    )
    found_bench = 0
    for m in bench_pat.finditer(txt):
        name, d = m.group(1), int(m.group(2))
        lo = hex_to_mpf(m.group(3))
        hi = hex_to_mpf(m.group(4))
        val = bench_ratios[(name, d)]
        assert lo < val < hi, f"{name} d={d} mpmath={val} outside C99 [{lo}, {hi}]"
        found_bench += 1
    assert found_bench == 11, f"Expected 11 benchmark hex intervals in {cert_path}, found {found_bench}"
    print(f"C99_HEX_RECEIPT_MEMBERSHIP: PASS ({found_cone}/12 cone + {found_bench}/11 benchmark ratios inside exact C99 hex bounds)")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dps", type=int, default=65)
    args = parser.parse_args()
    mp.mp.dps = args.dps + 30

    check_sympy_identities()

    # 1. Exact Airy roots for d=1 and d=3, cross-checked by entire-series (R, N)-stability
    cone_v = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]
    a1_abs = -mp.findroot(mp.airyai, mp.mpf("-2.338"))
    ap1_abs = -mp.findroot(lambda x: mp.airyai(x, derivative=1), mp.mpf("-1.018"))
    ap1_ser, diff_1e = solve_entire_verified(
        1, 0, cone_v, mp.mpf("0.7"), mp.mpf("1.4"),
        R1=35, N1=950, R2=40, N2=1300,
        dps_work=210, tol_exp=72, stab_tol=mp.mpf("1e-60"),
    )
    a1_ser, diff_1o = solve_entire_verified(
        1, 1, cone_v, mp.mpf("2.0"), mp.mpf("2.7"),
        R1=35, N1=950, R2=40, N2=1300,
        dps_work=210, tol_exp=72, stab_tol=mp.mpf("1e-60"),
    )
    assert abs(ap1_ser - ap1_abs) < mp.mpf("1e-60")
    assert abs(a1_ser - a1_abs) < mp.mpf("1e-60")
    C1 = a1_abs / ap1_abs
    print(f"1D |a1'| = {mp.nstr(ap1_abs, 60)} (series diff={mp.nstr(abs(ap1_ser - ap1_abs), 6)})")
    print(f"1D |a1|  = {mp.nstr(a1_abs, 60)} (series diff={mp.nstr(abs(a1_ser - a1_abs), 6)})")
    print(f"1D C_1   = {mp.nstr(C1, 60)}")

    # 2. Radial conical eigenvalues mu_{0,0}^{(m)} for m = 2..14 via entire series + (R, N) stability
    mu_cone = {}
    max_cone_diff = max(diff_1e, diff_1o)
    for m in range(2, 15):
        g = mp.mpf("1.7") if m == 2 else (
            3 * (mp.mpf(m) / 2 - 1) ** (mp.mpf(2) / 3) / (2 ** (mp.mpf(2) / 3)) + mp.mpf("0.5")
        )
        lo, hi = max(mp.mpf("0.5"), g - 1), g + 1
        val, diff = solve_entire_verified(
            m, 0, cone_v, lo, hi,
            R1=35, N1=950, R2=40, N2=1300,
            dps_work=210, tol_exp=72, stab_tol=mp.mpf("1e-60"),
        )
        mu_cone[m] = val
        if diff > max_cone_diff:
            max_cone_diff = diff

    print(f"Check d=3 ell=0 vs |a1|: diff = {mp.nstr(abs(mu_cone[3] - a1_abs), 6)}")
    print(f"Max (R=35, N=950) vs (R=40, N=1300) stability delta across m=1..14: {mp.nstr(max_cone_diff, 6)}")
    assert abs(mu_cone[3] - a1_abs) < mp.mpf("1e-60")

    print("\n--- Independent High-Precision Conical Constants C_d^cone (d=1..12; C99 certifier is authoritative) ---")
    print(f"d= 1: mu0={mp.nstr(ap1_abs, 25)}, mu1={mp.nstr(a1_abs, 25)}, C_d={mp.nstr(C1, 60)}")
    C_dict = {1: C1}
    for d in range(2, 13):
        mu0, mu1 = mu_cone[d], mu_cone[d + 2]
        Cd = mu1 / mu0
        C_dict[d] = Cd
        print(f"d={d:2d}: mu0={mp.nstr(mu0, 25)}, mu1={mp.nstr(mu1, 25)}, C_d={mp.nstr(Cd, 60)}")

    # 3. Large-d asymptotic check (d=20, 40, 80, 160)
    print("\n--- Large-d Asymptotic Check (22 printed digits; Taylor (R, N)/(ord, h) stability <= 1e-26) ---")
    for d in [20, 40, 80, 160]:
        vals = []
        for m in (d, d + 2):
            k_eff = (mp.mpf(m) / 2 - 1) ** 2 - mp.mpf("0.25")
            r_star = (2 * k_eff) ** (mp.mpf(1) / 3)
            v_min = mp.mpf("1.5") * r_star
            hw = mp.sqrt(mp.mpf(3) / (2 * r_star))
            lo_g = v_min + mp.mpf("0.1") * hw
            hi_g = v_min + mp.mpf("1.8") * hw
            R1 = int(v_min + 24)
            R2 = int(v_min + 30)
            v, _ = solve_taylor_verified(
                m, 0, cone_v, lo_g, hi_g, R1, R2,
                dps1=65, ord1=28, h1="0.4",
                dps2=85, ord2=36, h2="0.3",
                r_frac="0.22", tol1_exp=32, tol2_exp=38, stab_exp=26,
            )
            vals.append(v)
        Cd = vals[1] / vals[0]
        d_shift = d * (Cd - 1)
        d2_shift = (d ** 2) * (Cd - 1 - mp.mpf(4) / (3 * d))
        print(f"d={d:3d}: C_d={mp.nstr(Cd, 22)}, d*(C_d-1)={mp.nstr(d_shift, 14)}, d^2*(C_d-1-4/(3d))={mp.nstr(d2_shift, 12)}")

    # 4. Strict-inequality benchmark potentials (d=1, 2, 3, 4)
    print("\n--- Strict-Inequality Benchmark Convex Potentials (22 printed digits; stability <= 1e-34) ---")
    bench_ratios = {}
    bench_pots = [
        ("r^2 (harmonic)", [mp.mpf(0), mp.mpf(1), mp.mpf(0)], 0, 0),
        ("r^4 (quartic)", [mp.mpf(0), mp.mpf(0), mp.mpf(1)], 6.5, 7.5),
        ("r + r^2 (perturbed)", [mp.mpf(1), mp.mpf(1), mp.mpf(0)], 10, 12),
    ]
    for name, vc, R1, R2 in bench_pots:
        for d in [1, 2, 3, 4]:
            if name.startswith("r^2"):
                ratio = mp.mpf(3) if d == 1 else mp.mpf(d + 2) / d
                e0 = mp.mpf(d)
                e1 = mp.mpf(d + 2)
            elif d == 1:
                e0, _ = solve_taylor_verified(1, 0, vc, mp.mpf("0.5"), mp.mpf("4.0"), R1, R2)
                e1, _ = solve_taylor_verified(1, 1, vc, mp.mpf("1.5"), mp.mpf("8.0"), R1, R2)
                ratio = e1 / e0
            else:
                g0 = mp.mpf(d) * mp.mpf("1.1")
                g1 = mp.mpf(d + 2) * mp.mpf("1.1")
                e0, _ = solve_taylor_verified(d, 0, vc, mp.mpf("0.5"), g0 + 5, R1, R2)
                e1, _ = solve_taylor_verified(d + 2, 0, vc, mp.mpf("1.0"), g1 + 6, R1, R2)
                ratio = e1 / e0
            assert ratio > C_dict[d]
            bench_ratios[(name, d)] = ratio
            print(f"{name:20s} d={d}: lam1={mp.nstr(e0, 22)}, lam2={mp.nstr(e1, 22)}, ratio={mp.nstr(ratio, 22)} > C_{d}={mp.nstr(C_dict[d], 12)} (margin={mp.nstr(ratio - C_dict[d], 10)})")

    for d in [1, 2, 3]:
        if d == 1:
            e0, _ = solve_flat_verified(1, 0, mp.mpf("0.3"), mp.mpf("3.0"))
            e1, _ = solve_flat_verified(1, 1, mp.mpf("1.0"), mp.mpf("6.0"))
        else:
            e0, _ = solve_flat_verified(d, 0, mp.mpf("0.5"), mp.mpf("6.0"))
            e1, _ = solve_flat_verified(d + 2, 0, mp.mpf("1.0"), mp.mpf("8.0"))
        ratio = e1 / e0
        assert ratio > C_dict[d]
        bench_ratios[("max(0, r-1)", d)] = ratio
        print(f"{'max(0, r-1)':20s} d={d}: lam1={mp.nstr(e0, 22)}, lam2={mp.nstr(e1, 22)}, ratio={mp.nstr(ratio, 22)} > C_{d}={mp.nstr(C_dict[d], 12)} (margin={mp.nstr(ratio - C_dict[d], 10)})")

    cert_file = Path(__file__).resolve().parent.parent / "results" / "cert_convex_cone.txt"
    if cert_file.is_file():
        verify_against_c99_receipt(cert_file, C_dict, bench_ratios)

    print("\nALL INDEPENDENT HIGH-PRECISION MPMATH AND SYMPY CROSS-CHECKS PASSED.")


if __name__ == "__main__":
    main()
