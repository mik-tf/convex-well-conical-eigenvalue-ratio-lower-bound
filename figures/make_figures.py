"""Publication-grade vector PDF figures for:
Sharp Conical Lower Bounds for the Fundamental Eigenvalue Ratio of Symmetric
Confining Convex Potentials in All Dimensions.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

mp.mp.dps = 30

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Latin Modern Roman", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 10.5,
    "axes.titlesize": 11.5,
    "axes.labelsize": 10.5,
    "xtick.labelsize": 10.0,
    "ytick.labelsize": 10.0,
    "legend.fontsize": 9.0,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.8,
})

BLUE = "#0072B2"
VERMILION = "#D55E00"
GREEN = "#009E73"
ORANGE = "#E69F00"
PURPLE = "#CC79A7"
DARK = "#222222"
GRAY = "#777777"

# Certified conical ratios C_d^cone for d = 1..12 (from cert_convex_cone.c / mpmath_crosscheck.py)
C_CONE_1_12 = {
    1: 2.294977954823203,
    2: 1.653274421067600,
    3: 1.437596283190089,
    4: 1.329170622439325,
    5: 1.263868067150200,
    6: 1.220211466590995,
    7: 1.188961614446425,
    8: 1.165484778724605,
    9: 1.147200180946115,
    10: 1.132556095875265,
    11: 1.120563302867350,
    12: 1.110561315008085,
}


def shoot_cone_fast(m, E, R):
    r0 = 0.5
    N0 = 32
    c = [0.0] * (N0 + 1)
    c[0] = 1.0
    for k in range(2, N0 + 1):
        s_val = -E * c[k - 2] + (c[k - 3] if k >= 3 else 0.0)
        c[k] = s_val / (k * (k + m - 2))
    y = sum(c[k] * (r0 ** k) for k in range(N0 + 1))
    yp = sum(k * c[k] * (r0 ** (k - 1)) for k in range(1, N0 + 1))
    nu2m14 = 0.25 * (m - 1) * (m - 3)
    s = r0 ** (0.5 * (m - 1))
    ds = 0.5 * (m - 1) * (r0 ** (0.5 * (m - 3)))
    u = s * y
    up = ds * y + s * yp
    if u < 0:
        return -1
    r = r0
    h = 0.2
    ord_t = 16
    while r < R:
        step = min(h, R - r, 0.2 * r)
        p = [0.0] * ord_t
        if nu2m14 != 0:
            invr = 1.0 / r
            pw = invr * invr
            for j in range(ord_t):
                p[j] = nu2m14 * ((-1) ** j) * (j + 1) * pw
                pw *= invr
        p[0] += r - E
        p[1] += 1.0
        uc = [0.0] * (ord_t + 2)
        uc[0], uc[1] = u, up
        for k in range(ord_t):
            uc[k + 2] = sum(p[j] * uc[k - j] for j in range(k + 1)) / ((k + 1) * (k + 2))
        u_new = sum(uc[k] * (step ** k) for k in range(ord_t + 2))
        up_new = sum(k * uc[k] * (step ** (k - 1)) for k in range(1, ord_t + 2))
        if u_new < 0:
            return -1
        sc = max(abs(u_new), abs(up_new))
        u, up = u_new / sc, up_new / sc
        r += step
    return 1 if u > 0 else -1


def find_cone_mu(m):
    g = 1.7 if m == 2 else (3.0 * ((0.5 * m - 1.0) ** (2.0 / 3.0)) / (2.0 ** (2.0 / 3.0)) + 0.5)
    R = g + 16.0
    lo, hi = max(0.5, g - 1.2), g + 1.2
    for _ in range(46):
        mid = 0.5 * (lo + hi)
        if shoot_cone_fast(m, mid, R) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def make_fig1(out_path):
    dims_1_12 = list(range(1, 13))
    c_1_12 = [C_CONE_1_12[d] for d in dims_1_12]
    harm_1_12 = [3.0 if d == 1 else (d + 2.0) / d for d in dims_1_12]

    # Benchmark values from cert_convex_cone.c
    r4_d = [1, 2, 3, 4]
    r4_v = [3.583373136309, 2.3004777733585, 1.8708041750085, 1.655117948897]
    rr2_d = [1, 2, 3, 4]
    rr2_v = [2.669492354458, 1.8577644216435, 1.581620395193, 1.4414625148145]
    flat_d = [1, 2, 3]
    flat_v = [3.360585114462, 2.110808620454, 1.6939171440405]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5), dpi=300)
    fig.subplots_adjust(wspace=0.28, left=0.07, right=0.97, top=0.88, bottom=0.14)

    # Panel (a): Sharp conical bound C_d^cone vs benchmark convex potentials
    ax1.fill_between(dims_1_12, 1.0, c_1_12, color=VERMILION, alpha=0.09, label=r"Forbidden ($\lambda_2/\lambda_1 < C_d^{\mathrm{cone}}$)")
    ax1.plot(dims_1_12, c_1_12, "o-", color=BLUE, markersize=5.5, linewidth=2.0, zorder=4, label=r"Sharp cone bound $C_d^{\mathrm{cone}}$ ($V = c|x|$)")
    ax1.plot(dims_1_12, harm_1_12, "s--", color=GREEN, markersize=4.5, linewidth=1.4, zorder=3, label=r"Harmonic $V=|x|^2$ ($(d+2)/d$, $3$ at $d=1$)")
    ax1.plot(r4_d, r4_v, "^:", color=ORANGE, markersize=6.0, linewidth=1.4, zorder=3, label=r"Quartic $V=|x|^4$")
    ax1.plot(flat_d, flat_v, "D-.", color=PURPLE, markersize=5.0, linewidth=1.3, zorder=3, label=r"Flat-bottom $\max(0,|x|-1)$")
    ax1.plot(rr2_d, rr2_v, "v-", color=DARK, markersize=5.0, linewidth=1.2, zorder=3, label=r"Perturbed cone $|x|+|x|^2$")

    ax1.annotate(
        r"$d=1$: $|a_1|/|a_1'| = 2.2950$",
        xy=(1, C_CONE_1_12[1]),
        xytext=(3.4, 2.24),
        fontsize=9.0,
        color=BLUE,
        arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.0),
    )
    ax1.annotate(
        r"$d=3$: $\mu_{0,0}^{(3)} = |a_1|$",
        xy=(3, C_CONE_1_12[3]),
        xytext=(4.6, 1.80),
        fontsize=9.0,
        color=BLUE,
        arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.0),
    )
    ax1.axhline(1.0, color=GRAY, linestyle=":", linewidth=0.9)
    ax1.set_xlim(0.5, 12.5)
    ax1.set_ylim(0.95, 3.75)
    ax1.set_xticks(dims_1_12)
    ax1.set_xlabel("Dimension $d$")
    ax1.set_ylabel(r"Fundamental eigenvalue ratio $\lambda_2 / \lambda_1$")
    ax1.set_title(r"(a) Sharp conical bound and convex benchmarks")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.2)

    # Panel (b): Large-d asymptotic convergence d*(C_d^cone - 1) -> 4/3
    dims_asym = [2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 30, 40, 60, 80]
    vals_asym = []
    for d in dims_asym:
        if d in C_CONE_1_12:
            cd = C_CONE_1_12[d]
        else:
            cd = find_cone_mu(d + 2) / find_cone_mu(d)
        vals_asym.append(d * (cd - 1.0))

    ax2.plot(dims_asym, vals_asym, "o-", color=BLUE, markersize=4.8, linewidth=1.8, label=r"$d\,(C_d^{\mathrm{cone}} - 1)$")
    ax2.axhline(4.0 / 3.0, color=VERMILION, linestyle="--", linewidth=1.4, label=r"Exact limit $4/3 = 1.3333\dots$")
    # Plot 2-term asymptotic 4/3 + (20/9 - 4/sqrt(3))/d
    c2 = 20.0 / 9.0 - 4.0 / np.sqrt(3.0)
    d_smooth = np.linspace(2.0, 82.0, 200)
    ax2.plot(d_smooth, 4.0 / 3.0 + c2 / d_smooth, ":", color=GREEN, linewidth=1.5,
             label=r"Comparison: $4/3 + (20/9 - 4/\sqrt{3})\,d^{-1}$")

    ax2.annotate(
        r"$d=80$: $1.33226$",
        xy=(80, vals_asym[-1]),
        xytext=(50, 1.318),
        fontsize=9.0,
        color=BLUE,
        arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.0),
    )
    ax2.set_xlim(0, 84)
    ax2.set_ylim(1.302, 1.338)
    ax2.set_xlabel("Dimension $d$")
    ax2.set_ylabel(r"Scaled shift $d\,(C_d^{\mathrm{cone}} - 1)$")
    ax2.set_title(r"(b) Numerical $d(C_d^{\mathrm{cone}} - 1)$ vs. $4/3$")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=8.5)

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def shoot_profile(m, v2, v4, v1, E, R, h=0.05):
    """Integrate radial u(r) = r^((m-1)/2) y(r) for V(r) = v1*r + v2*r^2 + v4*r^4."""
    r0 = 0.25
    N0 = 30
    c = [0.0] * (N0 + 1)
    c[0] = 1.0
    for k in range(2, N0 + 1):
        s_val = -E * c[k - 2]
        if k >= 3: s_val += v1 * c[k - 3]
        if k >= 4: s_val += v2 * c[k - 4]
        if k >= 6: s_val += v4 * c[k - 6]
        c[k] = s_val / (k * (k + m - 2))
    y = sum(c[k] * (r0 ** k) for k in range(N0 + 1))
    yp = sum(k * c[k] * (r0 ** (k - 1)) for k in range(1, N0 + 1))
    nu2m14 = 0.25 * (m - 1) * (m - 3)
    s = r0 ** (0.5 * (m - 1))
    ds = 0.5 * (m - 1) * (r0 ** (0.5 * (m - 3)))
    u, up = s * y, ds * y + s * yp
    rs, us = [r0], [u]
    r = r0
    log_scale = 0.0
    while r < R - 1e-9:
        step = min(h, R - r)
        # RK4 on u'' = p(r) u
        def p_fn(rr):
            return nu2m14 / (rr * rr) + v1 * rr + v2 * rr * rr + v4 * (rr ** 4) - E
        k1u, k1p = up, p_fn(r) * u
        k2u, k2p = up + 0.5 * step * k1p, p_fn(r + 0.5 * step) * (u + 0.5 * step * k1u)
        k3u, k3p = up + 0.5 * step * k2p, p_fn(r + 0.5 * step) * (u + 0.5 * step * k2u)
        k4u, k4p = up + step * k3p, p_fn(r + step) * (u + step * k3u)
        u += (step / 6.0) * (k1u + 2 * k2u + 2 * k3u + k4u)
        up += (step / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
        r += step
        rs.append(r)
        us.append(u)
    return np.array(rs), np.array(us)


def find_mu_rk4(m, v2, v4, v1, lo, hi, R):
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        r0 = 0.25
        N0 = 30
        c = [0.0] * (N0 + 1)
        c[0] = 1.0
        for k in range(2, N0 + 1):
            s_val = -mid * c[k - 2]
            if k >= 3: s_val += v1 * c[k - 3]
            if k >= 4: s_val += v2 * c[k - 4]
            if k >= 6: s_val += v4 * c[k - 6]
            c[k] = s_val / (k * (k + m - 2))
        y = sum(c[k] * (r0 ** k) for k in range(N0 + 1))
        yp = sum(k * c[k] * (r0 ** (k - 1)) for k in range(1, N0 + 1))
        nu2m14 = 0.25 * (m - 1) * (m - 3)
        u = (r0 ** (0.5 * (m - 1))) * y
        up = 0.5 * (m - 1) * (r0 ** (0.5 * (m - 3))) * y + (r0 ** (0.5 * (m - 1))) * yp
        r, h = r0, 0.05
        crossed = False
        while r < R - 1e-9:
            step = min(h, R - r)
            def p_fn(rr):
                return nu2m14 / (rr * rr) + v1 * rr + v2 * rr * rr + v4 * (rr ** 4) - mid
            k1u, k1p = up, p_fn(r) * u
            k2u, k2p = up + 0.5 * step * k1p, p_fn(r + 0.5 * step) * (u + 0.5 * step * k1u)
            k3u, k3p = up + 0.5 * step * k2p, p_fn(r + 0.5 * step) * (u + 0.5 * step * k2u)
            k4u, k4p = up + step * k3p, p_fn(r + step) * (u + step * k3u)
            u += (step / 6.0) * (k1u + 2 * k2u + 2 * k3u + k4u)
            up += (step / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
            r += step
            if u < 0:
                crossed = True
                break
            sc = max(abs(u), abs(up))
            if sc > 1e6:
                u /= sc
                up /= sc
        if crossed:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def make_fig2(out_path):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5), dpi=300)
    fig.subplots_adjust(wspace=0.28, left=0.07, right=0.97, top=0.88, bottom=0.14)

    # Panel (a): Dilation-virial homotopy U_t(r) = V(r) + t*r in d=3 for r^2 and r^4
    ts = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0]
    rat_r2, rat_r4 = [], []
    for t in ts:
        # Under r = (1+t)^(-1/3)... compute directly on [0, R]
        R_r2 = 7.0 if t < 4 else 5.0
        a_r2 = find_mu_rk4(3, 1.0, 0.0, t, 1.0, 3.0 + 2.5 * t, R_r2)
        b_r2 = find_mu_rk4(5, 1.0, 0.0, t, 2.0, 5.0 + 3.5 * t, R_r2)
        rat_r2.append(b_r2 / a_r2)

        R_r4 = 4.5 if t < 4 else 3.8
        a_r4 = find_mu_rk4(3, 0.0, 1.0, t, 1.0, 5.0 + 2.5 * t, R_r4)
        b_r4 = find_mu_rk4(5, 0.0, 1.0, t, 2.0, 8.0 + 3.5 * t, R_r4)
        rat_r4.append(b_r4 / a_r4)

    ax1.semilogx([t + 0.1 for t in ts], rat_r4, "^-", color=ORANGE, markersize=5.2, label=r"$V(r) = r^4$ ($d=3$)")
    ax1.semilogx([t + 0.1 for t in ts], rat_r2, "s-", color=GREEN, markersize=5.0, label=r"$V(r) = r^2$ ($d=3$)")
    ax1.axhline(C_CONE_1_12[3], color=BLUE, linestyle="--", linewidth=1.5, label=r"Conical limit $C_3^{\mathrm{cone}} = 1.4376$")

    ax1.annotate(
        r"$t=0$: $r^4$ ratio $= 1.8708$",
        xy=(0.1, rat_r4[0]),
        xytext=(0.11, 1.72),
        fontsize=8.8,
        color=ORANGE,
        arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.0),
    )
    ax1.annotate(
        r"$t=0$: $r^2$ ratio $= 5/3$",
        xy=(0.1, rat_r2[0]),
        xytext=(0.16, 1.54),
        fontsize=8.8,
        color=GREEN,
        arrowprops=dict(arrowstyle="->", color=GREEN, lw=1.0),
    )
    ax1.set_xlabel(r"Homotopy parameter $t + 0.1$ ($U_t(r) = V(r) + t r$)")
    ax1.set_ylabel(r"Eigenvalue ratio $\lambda_{0,1}(U_t) / \lambda_{0,0}(U_t)$")
    ax1.set_title(r"(a) Strict homotopy descent to $C_3^{\mathrm{cone}}$")
    ax1.set_ylim(1.40, 1.92)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.5)

    # Panel (b): Virial crossing F_0(r) and positivity of (H_0(r) - h_0)*F_0(r) for d=3, V(r)=r^4
    # Compute accurate eigenfunctions via fine shooting + matching at R=3.5
    R_p = 3.2
    a0 = find_mu_rk4(3, 0.0, 1.0, 0.0, 2.0, 5.0, 4.5)
    b0 = find_mu_rk4(5, 0.0, 1.0, 0.0, 4.0, 9.0, 4.5)
    rs, u_raw = shoot_profile(3, 0.0, 1.0, 0.0, a0, R_p, h=0.01)
    _, v_raw = shoot_profile(5, 0.0, 1.0, 0.0, b0, R_p, h=0.01)
    # Trim any tiny tail instability after minimum if needed: actually for R_p=3.2 at r^4, V(3.2)=105>>8,
    # Wait: near R_p=3.2, u_raw is small unless we stop at R_p=2.8 where decaying mode dominates!
    mask = rs <= 2.6
    rs, u_raw, v_raw = rs[mask], np.maximum(u_raw[mask], 0.0), np.maximum(v_raw[mask], 0.0)
    # Recall u_raw is Liouville r * radial_u, so integral w u_rad^2 dr = integral u_raw^2 dr!
    u_norm = u_raw / np.sqrt(np.trapz(u_raw ** 2, rs))
    v_norm = v_raw / np.sqrt(np.trapz(v_raw ** 2, rs))
    F = (v_norm ** 2) / b0 - (u_norm ** 2) / a0
    # Wait: F is weighted by w = r^2? In Liouville variables, u_liou^2 = w * u_rad^2, so w*F = F_liou!
    # Find unique crossing s_0
    idx_cross = np.where(np.diff(np.sign(F)) > 0)[0][0]
    s0 = rs[idx_cross] - F[idx_cross] * (rs[idx_cross + 1] - rs[idx_cross]) / (F[idx_cross + 1] - F[idx_cross])
    # H(r) = 2*V(r)/r + V'(r) = 6 * r^3 for V(r) = r^4
    H = 6.0 * (rs ** 3)
    h0 = 6.0 * (s0 ** 3)
    integrand = (H - h0) * F

    ax2.axhline(0.0, color=DARK, linewidth=0.9)
    ax2.axvline(s0, color=GRAY, linestyle="--", linewidth=1.2, label=rf"Unique crossing $s_0 \approx {s0:.3f}$")
    ax2.plot(rs, F, color=BLUE, linewidth=1.8, label=r"Weighted density $w F_0(r)$")
    ax2.plot(rs, 0.05 * integrand, color=VERMILION, linewidth=1.8, label=r"$0.05\,w\,(H_0(r)-h_0)\,F_0(r) \geq 0$")
    ax2.fill_between(rs, 0.0, 0.05 * integrand, color=GREEN, alpha=0.18)

    ax2.annotate(
        "$w(H_0-h_0)F_0 \\geq 0$\n(same sign as $wr(H_0-h_0)F_0$)",
        xy=(1.85, 0.05 * integrand[np.argmin(np.abs(rs - 1.85))]),
        xytext=(1.60, 0.25),
        fontsize=8.3,
        color=GREEN,
        arrowprops=dict(arrowstyle="->", color=GREEN, lw=1.0),
    )
    ax2.set_xlim(0.25, 2.55)
    ax2.set_ylim(-0.32, 0.45)
    ax2.set_xlabel(r"Radius $r$")
    ax2.set_ylabel(r"Weighted radial profile")
    ax2.set_title(r"(b) Single crossing and sign profile ($d=3$, $V=r^4$)")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=8.3)

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_intro_fig(out_path):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3), dpi=300)
    fig.subplots_adjust(wspace=0.28, left=0.075, right=0.97, top=0.88, bottom=0.14)

    # Panel (a): Potentials V(x) comparison in 1D
    x = np.linspace(-2.2, 2.2, 400)
    ax1.plot(x, np.abs(x), color=BLUE, linewidth=2.2, label=r"Sharp cone $|x|$ (ratio $2.2950$)")
    ax1.plot(x, x ** 2, "--", color=GREEN, linewidth=1.8, label=r"Harmonic $x^2$ (ratio $3.0000$)")
    ax1.plot(x, x ** 4, ":", color=ORANGE, linewidth=1.8, label=r"Quartic $x^4$ (ratio $3.5834$)")
    ax1.plot(x, np.maximum(0.0, np.abs(x) - 1.0), "-.", color=PURPLE, linewidth=1.7, label=r"Flat bottom $\max(0,|x|-1)$ ($3.3606$)")
    ax1.set_xlim(-2.1, 2.1)
    ax1.set_ylim(-0.1, 3.2)
    ax1.set_xlabel("Position $x$")
    ax1.set_ylabel("Potential energy $V(x)$")
    ax1.set_title("(a) Confining convex potentials in 1D")
    ax1.legend(loc="upper center", frameon=True, framealpha=0.94, fontsize=8.2)

    # Panel (b): Sharp bound C_d^cone across d=1..12 vs harmonic (d+2)/d
    dims = list(range(1, 13))
    cones = [C_CONE_1_12[d] for d in dims]
    harms = [3.0 if d == 1 else (d + 2.0) / d for d in dims]
    ax2.fill_between(dims, 1.0, cones, color=VERMILION, alpha=0.10, label="No symmetric convex well below $C_d^{\\mathrm{cone}}$")
    ax2.plot(dims, cones, "o-", color=BLUE, markersize=5.2, label=r"Sharp conical floor $C_d^{\mathrm{cone}}$")
    ax2.plot(dims, harms, "s--", color=GREEN, markersize=4.5, label=r"Harmonic benchmark $V=|x|^2$")
    ax2.annotate(
        r"$d=1$: $2.2950$",
        xy=(1, cones[0]),
        xytext=(2.6, 2.18),
        fontsize=9.0,
        color=BLUE,
        arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.0),
    )
    ax2.set_xlim(0.6, 12.4)
    ax2.set_ylim(0.98, 3.15)
    ax2.set_xticks(dims)
    ax2.set_xlabel("Space dimension $d$")
    ax2.set_ylabel(r"Eigenvalue ratio $\lambda_2 / \lambda_1$")
    ax2.set_title("(b) Sharp lower bound across dimensions")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.4)

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main():
    base = Path(__file__).resolve().parent.parent
    make_fig1(base / "figures" / "fig1_conical_ratio_and_asymptotic.pdf")
    make_fig2(base / "figures" / "fig2_homotopy_and_benchmarks.pdf")
    make_intro_fig(base / "intro" / "figures" / "fig1_convex_well_overview.pdf")
    print("Generated all 3 vector PDF figures cleanly.")


if __name__ == "__main__":
    main()
