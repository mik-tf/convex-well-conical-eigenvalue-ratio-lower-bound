/* cert_convex_cone.c
 *
 * Zero-libm, zero-FMA, zero-hwsqrt, zero-x87 C99 directed-rounding interval
 * certifier for:
 *   "Sharp Conical Lower Bounds for the Fundamental Eigenvalue Ratio of
 *    Confining Convex Potentials in All Dimensions"
 *
 * Method:
 *   Uses MXCSR outward-rounded IEEE-754 binary64 interval arithmetic with
 *   exact Frobenius power series at r=0 (for d >= 2, r0 = 1/4 = 2^-2 so
 *   r0^((m-1)/2) is an exact power of 2) and adaptive power-of-2 Taylor-16
 *   ODE propagation with rigorous Picard-Lindelof remainder bounds for
 *   u'' = p(r) u on [r0, R].
 *
 *   Rigorous Sturm-Barrier certificates:
 *   - Lower bound (mu < mu_0): verify q(r) > 0 for all r >= R, u(r) > 0 on
 *     all of (0, R], and u'(R) > 0. By Wronskian comparison with the L^2
 *     ground state phi_0 (which has phi_0'(R) < 0), this proves mu < mu_0.
 *   - Upper bound (mu > mu_0): verify u(r) < 0 at some finite r <= R.
 *     By Wronskian / Dirichlet domain monotonicity, this proves mu > mu_0.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static unsigned int get_mxcsr(void) {
    unsigned int m = 0;
    __asm__ volatile ("stmxcsr %0" : "=m"(m));
    return m;
}

static void set_mxcsr(unsigned int m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m));
}

static int g_bad = 0;

static int verify_mxcsr_round_up(void) {
    unsigned int m = get_mxcsr();
    return ((m & 0x6000u) == 0x4000u) && ((m & 0x8040u) == 0u);
}

static int verify_mxcsr_round_near(void) {
    unsigned int m = get_mxcsr();
    return ((m & 0x6000u) == 0x0000u) && ((m & 0x8040u) == 0u);
}

static __attribute__((noinline)) void set_round_up(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~0x6000u) | 0x4000u; /* RC = +inf */
    set_mxcsr(m);
    if (!verify_mxcsr_round_up()) g_bad = 1;
}

static __attribute__((noinline)) void set_round_near(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~0x6000u); /* RC = nearest-even */
    set_mxcsr(m);
    if (!verify_mxcsr_round_near()) g_bad = 1;
}

/* ==================== Directed-Rounding Interval Arithmetic ==================== */

typedef struct { double n, h; } I; /* represents [-n, h] under RC = +inf */

static double dmax(double a, double b) { return a > b ? a : b; }
static double dabs(double a) { return a < 0.0 ? -a : a; }

static I ipt(double x) {
    I r; r.n = -x; r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_bad = 1;
    return r;
}

static I iiv(double a, double b) {
    I r; r.n = -a; r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_bad = 1;
    return r;
}

static double ilo(I a) { return -a.n; }
static double ihi(I a) { return a.h; }
static double imag(I a) { return dmax(dabs(a.n), dabs(a.h)); }

static __attribute__((noinline)) double imid(I a) {
    double m;
    set_round_near();
    m = 0.5 * (a.h - a.n);
    set_round_up();
    return m;
}

static I iadd(I a, I b) {
    I r; r.n = a.n + b.n; r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I isub(I a, I b) { return iadd(a, ineg(b)); }

static I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = dmax(dmax(an * bn, ah * bh), dmax((-an) * bh, ah * (-bn)));
    r.n = dmax(dmax(an * (-bn), (-ah) * bh), dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_bad = 1; r.n = r.h = 1e300; return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I idiv(I a, I b) { return imul(a, iinv(b)); }
static I isym(double r) { return iiv(-r, r); }

static double pow2_double(int exp2) {
    uint64_t bits;
    double out = 0.0;
    if (exp2 < -1000 || exp2 > 1000) { g_bad = 1; return 1.0; }
    bits = ((uint64_t)(1023 + exp2)) << 52;
    memcpy(&out, &bits, sizeof(out));
    return out;
}

static I iscale_pow2(I a, int exp2) {
    double s = pow2_double(exp2);
    I r;
    r.n = a.n * s;
    r.h = a.h * s;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

/* ==================== Potential Specification ==================== */

typedef struct {
    int is_1d;       /* 1 for 1D half-line, 0 for radial d >= 2 */
    int parity;      /* for 1D: 0 = even (u(0)=1,u'(0)=0), 1 = odd (u(0)=0,u'(0)=1) */
    int m;           /* for radial: effective dimension m = d + 2*ell */
    int is_flat;     /* 1 for V(r) = max(0, r - 1), 0 for polynomial */
    double v1, v2, v4; /* V(r) = v1*r + v2*r^2 + v4*r^4 when is_flat == 0 */
    double R_max;    /* integration ceiling */
} PotSpec;

/* ==================== Exact Frobenius Series + Taylor-16 ODE ==================== */

#define N0_SER 56
#define ORD_P 16

typedef struct {
    int ok_lower;   /* 1 => proved E < mu_0 */
    int ok_upper;   /* 1 => proved E > mu_0 */
} CertResult;

/* Solve u'' = p(r) u on [0, h] for point initial data (u0_pt, up0_pt),
 * returning enclosures of u(h), u'(h), and u([0, h]) (or u'([0, h]) if check_up). */
static void step_basis_solution(const I *p, double rem_p, double pmax, double h,
                                double u0_pt, double up0_pt,
                                I *u_h, I *up_h, I *u_box_out, I *up_box_out, int *bad) {
    I uc[ORD_P + 1];
    int k, j;
    uc[0] = ipt(u0_pt);
    uc[1] = ipt(up0_pt);
    for (k = 0; k <= ORD_P - 2; k++) {
        I s = ipt(0.0);
        for (j = 0; j <= k; j++) {
            s = iadd(s, imul(p[j], uc[k - j]));
        }
        uc[k + 2] = idiv(s, ipt((double)(k + 1) * (double)(k + 2)));
    }

    I h_i = ipt(h);
    I h_pows[2 * ORD_P + 1];
    h_pows[0] = ipt(1.0);
    for (k = 1; k <= 2 * ORD_P; k++) h_pows[k] = imul(h_pows[k - 1], h_i);

    double D_max = 0.0;
    for (k = 0; k <= 2 * ORD_P - 2; k++) {
        I qk = ipt(0.0);
        int jmax = k < ORD_P - 1 ? k : ORD_P - 2;
        for (j = 0; j <= jmax; j++) {
            if (k - j <= ORD_P) {
                qk = iadd(qk, imul(p[j], uc[k - j]));
            }
        }
        if (k <= ORD_P - 2) {
            I u2k = imul(ipt((double)(k + 1) * (double)(k + 2)), uc[k + 2]);
            qk = isub(qk, u2k);
        }
        D_max += ihi(imul(ipt(imag(qk)), h_pows[k]));
    }
    if (rem_p > 0.0) {
        double uT_abs = 0.0;
        for (k = 0; k <= ORD_P; k++) {
            uT_abs += ihi(imul(ipt(imag(uc[k])), h_pows[k]));
        }
        D_max += ihi(imul(ipt(rem_p * uT_abs), h_pows[ORD_P - 1]));
    }

    I den = isub(ipt(1.0), imul(ipt(0.5), imul(h_pows[2], ipt(pmax))));
    if (ilo(den) <= 0.0) { *bad = 1; return; }
    I eps_R_i = idiv(imul(ipt(0.5 * D_max), h_pows[2]), den);
    I eps_Rp_i = imul(h_i, iadd(imul(ipt(pmax), eps_R_i), ipt(D_max)));
    double eps_R = ihi(eps_R_i);
    double eps_Rp = ihi(eps_Rp_i);

    I h_box = iiv(0.0, h);
    I u_box = uc[ORD_P];
    for (k = ORD_P - 1; k >= 0; k--) {
        u_box = iadd(uc[k], imul(h_box, u_box));
    }
    *u_box_out = iadd(u_box, isym(eps_R));

    I up_box = imul(ipt((double)ORD_P), uc[ORD_P]);
    for (k = ORD_P - 1; k >= 1; k--) {
        up_box = iadd(imul(ipt((double)k), uc[k]), imul(h_box, up_box));
    }
    *up_box_out = iadd(up_box, isym(eps_Rp));

    I u_new = uc[ORD_P];
    for (k = ORD_P - 1; k >= 0; k--) {
        u_new = iadd(uc[k], imul(h_i, u_new));
    }
    I up_new = imul(ipt((double)ORD_P), uc[ORD_P]);
    for (k = ORD_P - 1; k >= 1; k--) {
        up_new = iadd(imul(ipt((double)k), uc[k]), imul(h_i, up_new));
    }
    *u_h = iadd(u_new, isym(eps_R));
    *up_h = iadd(up_new, isym(eps_Rp));
}

static void eval_V_taylor(const PotSpec *spec, double rc, double h,
                          I *p, double *rem_p, double *p_max_out) {
    int j;
    double kc = 0.0;
    double rc_hi = rc + h;
    double v0_val = 0.0, v1_val = 0.0, v2_val = 0.0, v3_val = 0.0, v4_val = 0.0;
    double pbox = 0.0;

    for (j = 0; j < ORD_P; j++) p[j] = ipt(0.0);
    *rem_p = 0.0;

    if (!spec->is_1d) {
        kc = 0.25 * (double)(spec->m - 1) * (double)(spec->m - 3);
        I invr = iinv(ipt(rc));
        I invr2 = imul(invr, invr);
        I pw = imul(ipt(kc), invr2);
        for (j = 0; j < ORD_P - 1; j++) {
            p[j] = imul(pw, ipt((double)(j + 1)));
            pw = imul(pw, ineg(invr));
        }
        /* Taylor remainder of kc/r^2 at order ORD_P-1 on [rc, rc+h]:
         * |d^(ORD_P-1)/dr^(ORD_P-1) (kc/r^2)| / (ORD_P-1)! = ORD_P * |kc| / xi^(ORD_P+1)
         * <= ORD_P * |kc| / rc^(ORD_P+1) */
        I invr_p1 = ipt(1.0);
        for (j = 0; j < ORD_P + 1; j++) invr_p1 = imul(invr_p1, invr);
        I rem_i = imul(ipt((double)ORD_P * dabs(kc)), invr_p1);
        *rem_p = ihi(rem_i);
        pbox += ihi(imul(ipt(dabs(kc)), invr2));
    }

    if (spec->is_flat) {
        if (rc + h <= 1.0) {
            /* V(r) = 0 on [rc, rc+h] */
            v0_val = 0.0;
        } else {
            /* V(r) = r - 1 on [rc, rc+h] (grid aligns at r = 1.0) */
            v0_val = rc - 1.0;
            v1_val = 1.0;
            pbox += dabs(rc_hi - 1.0) + dabs(rc - 1.0);
        }
    } else {
        I rc_i = ipt(rc);
        I rc2_i = imul(rc_i, rc_i);
        I rc3_i = imul(rc2_i, rc_i);
        I rc4_i = imul(rc2_i, rc2_i);
        I c0 = iadd(imul(ipt(spec->v1), rc_i),
               iadd(imul(ipt(spec->v2), rc2_i), imul(ipt(spec->v4), rc4_i)));
        I c1 = iadd(ipt(spec->v1),
               iadd(imul(ipt(2.0 * spec->v2), rc_i), imul(ipt(4.0 * spec->v4), rc3_i)));
        I c2 = iadd(ipt(spec->v2), imul(ipt(6.0 * spec->v4), rc2_i));
        I c3 = imul(ipt(4.0 * spec->v4), rc_i);
        I c4 = ipt(spec->v4);
        p[0] = iadd(p[0], c0);
        p[1] = iadd(p[1], c1);
        p[2] = iadd(p[2], c2);
        p[3] = iadd(p[3], c3);
        p[4] = iadd(p[4], c4);
        I rh = ipt(rc_hi);
        I rh2 = imul(rh, rh);
        I rh4 = imul(rh2, rh2);
        pbox += ihi(iadd(imul(ipt(dabs(spec->v1)), rh),
                    iadd(imul(ipt(dabs(spec->v2)), rh2),
                         imul(ipt(dabs(spec->v4)), rh4))));
    }
    (void)v0_val; (void)v1_val; (void)v2_val; (void)v3_val; (void)v4_val;
    if (spec->is_flat) {
        p[0] = iadd(p[0], ipt(v0_val));
        p[1] = iadd(p[1], ipt(v1_val));
    }
    *p_max_out = pbox;
}

static CertResult run_sturm_barrier(const PotSpec *spec, double E) {
    CertResult res = {0, 0};
    I u, up;
    double r = 0.0;
    int crossed_zero = 0;

    g_bad = 0;
    set_round_up();

    if (spec->is_1d) {
        u = ipt(spec->parity == 0 ? 1.0 : 0.0);
        up = ipt(spec->parity == 0 ? 0.0 : 1.0);
        r = 0.0;
    } else {
        /* Radial d >= 2: Frobenius series on [0, r0] with r0 = 0.25 = 2^-2 */
        double r0 = 0.25;
        I c[N0_SER + 1];
        I r0_i = ipt(r0);
        int k;
        double v1 = spec->is_flat ? 0.0 : spec->v1;
        double v2 = spec->is_flat ? 0.0 : spec->v2;
        double v4 = spec->is_flat ? 0.0 : spec->v4;

        for (k = 0; k <= N0_SER; k++) c[k] = ipt(0.0);
        c[0] = ipt(1.0);
        for (k = 2; k <= N0_SER; k++) {
            I rhs = imul(ipt(-E), c[k - 2]);
            if (k >= 3 && v1 != 0.0) rhs = iadd(rhs, imul(ipt(v1), c[k - 3]));
            if (k >= 4 && v2 != 0.0) rhs = iadd(rhs, imul(ipt(v2), c[k - 4]));
            if (k >= 6 && v4 != 0.0) rhs = iadd(rhs, imul(ipt(v4), c[k - 6]));
            c[k] = idiv(rhs, ipt((double)k * (double)(k + spec->m - 2)));
        }

        /* Verify geometric tail induction with rho = 1 at K0 = N0_SER - 5 */
        int K0 = N0_SER - 5;
        double B = dabs(E) + dabs(v1) + dabs(v2) + dabs(v4);
        if ((double)K0 * (double)(K0 + spec->m - 2) < 2.0 * B) {
            g_bad = 1;
            return res;
        }
        double M = 0.0;
        for (k = N0_SER - 5; k <= N0_SER; k++) {
            double mg = imag(c[k]);
            if (mg > M) M = mg;
        }
        /* tail_y <= M * r0^(N0+1) / (1 - r0) */
        double r0_pow_N = pow2_double(-2 * N0_SER);
        double r0_pow_Np1 = 0.25 * r0_pow_N;
        I tail_y_i = idiv(imul(ipt(M), ipt(r0_pow_Np1)), ipt(0.75));
        I tail_yp_i = idiv(imul(ipt(M * r0_pow_N), ipt((double)(N0_SER + 1) - 0.25 * (double)N0_SER)),
                           ipt(0.75 * 0.75));
        double tail_y = ihi(tail_y_i);
        double tail_yp = ihi(tail_yp_i);

        /* Evaluate y(r0), y'(r0) and check y(r) > 0 on all [0, r0] */
        I y = ipt(0.0), yp = ipt(0.0), pw = ipt(1.0);
        double abs_sum = 0.0;
        for (k = 0; k <= N0_SER; k++) {
            y = iadd(y, imul(c[k], pw));
            if (k >= 1) {
                /* k * c[k] * r0^(k-1) */
                I pw_prev = ipt(pow2_double(-2 * (k - 1)));
                yp = iadd(yp, imul(ipt((double)k), imul(c[k], pw_prev)));
                abs_sum += ihi(imul(ipt(imag(c[k])), pw));
            }
            pw = imul(pw, r0_i);
        }
        /* Test upward-rounded sum < 1 instead of upward subtraction */
        double dev_hi = ihi(iadd(ipt(abs_sum), ipt(tail_y)));
        if (g_bad || !(dev_hi < 1.0)) {
            crossed_zero = 1;
        }
        y = iadd(y, isym(tail_y));
        yp = iadd(yp, isym(tail_yp));

        /* Liouville u = r0^((m-1)/2) * y, u' = (m-1)/2 * r0^((m-3)/2) * y + r0^((m-1)/2) * y'
         * With r0 = 2^-2: r0^((m-1)/2) = 2^(-(m-1)), r0^((m-3)/2) = 2^(-(m-3)) (exact!). */
        I s1 = iscale_pow2(y, -(spec->m - 1));
        I s2 = iscale_pow2(y, -(spec->m - 3));
        u = s1;
        up = iadd(imul(ipt(0.5 * (double)(spec->m - 1)), s2),
                  iscale_pow2(yp, -(spec->m - 1)));
        r = r0;
    }

    while (r < spec->R_max - 1e-12 && !g_bad) {
        double h = 0.0625; /* 1/16 */
        if (!spec->is_1d && h > 0.0625 * r) {
            while (h > 0.0625 * r && h > 1e-6) h *= 0.5;
        }
        if (spec->is_flat && r < 1.0 && r + h > 1.0) {
            h = 1.0 - r;
        }
        if (r + h > spec->R_max) {
            h = spec->R_max - r;
        }
        if (h <= 0.0) break;

        I p[ORD_P];
        double rem_p = 0.0, pbox_v = 0.0;
        for (;;) {
            eval_V_taylor(spec, r, h, p, &rem_p, &pbox_v);
            double pmax = pbox_v + dabs(E);
            double pic = 0.5 * h * h * pmax;
            if (pic < 0.05 || h <= 1e-6) break;
            h *= 0.5;
        }
        p[0] = iadd(p[0], ipt(-E));
        double pmax = pbox_v + dabs(E);
        double pic = 0.5 * h * h * pmax;
        if (pic >= 0.5) { g_bad = 1; break; }

        I m00, m10, phi1_box, dphi1_box;
        I m01, m11, phi2_box, dphi2_box;
        step_basis_solution(p, rem_p, pmax, h, 1.0, 0.0, &m00, &m10, &phi1_box, &dphi1_box, &g_bad);
        step_basis_solution(p, rem_p, pmax, h, 0.0, 1.0, &m01, &m11, &phi2_box, &dphi2_box, &g_bad);
        if (g_bad) break;

        /* Check minimum of u(r + delta) across delta in [0, h] */
        if (r == 0.0 && spec->is_1d && spec->parity == 1) {
            I up_box = iadd(imul(dphi1_box, u), imul(dphi2_box, up));
            if (ilo(up_box) <= 0.0) {
                crossed_zero = 1;
            }
        } else {
            I u_box = iadd(imul(phi1_box, u), imul(phi2_box, up));
            if (ilo(u_box) <= 0.0) {
                crossed_zero = 1;
            }
        }

        I u_new = iadd(imul(m00, u), imul(m01, up));
        I up_new = iadd(imul(m10, u), imul(m11, up));
        u = u_new;
        up = up_new;
        if (g_bad) break;

        if (ihi(u) < 0.0) {
            res.ok_upper = 1;
            break;
        }

        /* Exact power-of-2 rescaling to prevent overflow/underflow */
        double mg = dmax(imag(u), imag(up));
        if (mg > 65536.0) {
            u = iscale_pow2(u, -16);
            up = iscale_pow2(up, -16);
        } else if (mg > 0.0 && mg < 1.0 / 65536.0) {
            u = iscale_pow2(u, 16);
            up = iscale_pow2(up, 16);
        }
        if (g_bad) break;
        r += h;
    }

    if (!g_bad && !res.ok_upper) {
        /* Check tail barrier at r = R_max: q(r) > 0 for all r >= R_max */
        double v_at_R = 0.0;
        if (spec->is_flat) {
            v_at_R = (r >= 1.0) ? (r - 1.0) : 0.0;
        } else {
            I ri = ipt(r);
            I r2 = imul(ri, ri);
            I r4 = imul(r2, r2);
            I vi = iadd(imul(ipt(spec->v1), ri),
                   iadd(imul(ipt(spec->v2), r2), imul(ipt(spec->v4), r4)));
            v_at_R = ilo(vi);
        }
        double min_cent = 0.0;
        if (!spec->is_1d && spec->m == 2) {
            /* m = 2 => nu^2 - 1/4 = -1/4 < 0; worst at r = R_max */
            min_cent = ilo(idiv(ipt(-0.25), imul(ipt(r), ipt(r))));
        }
        double q_tail_lo = ilo(iadd(ipt(v_at_R), iadd(ipt(min_cent), ipt(-E))));
        if (!g_bad && !crossed_zero && ilo(u) > 0.0 && ilo(up) > 0.0 && q_tail_lo > 0.0) {
            res.ok_lower = 1;
        }
    }

    set_round_near();
    if (g_bad) {
        res.ok_lower = 0;
        res.ok_upper = 0;
    }

    return res;
}

typedef struct {
    double lo, hi;
} Bracket;

static Bracket certify_eigenvalue(const PotSpec *spec, double init_lo, double init_hi) {
    double lo = init_lo, hi = init_hi;
    CertResult r_lo = run_sturm_barrier(spec, lo);
    CertResult r_hi = run_sturm_barrier(spec, hi);
    if (!r_lo.ok_lower || !r_hi.ok_upper) {
        fprintf(stderr, "Initial bracket failed for m=%d parity=%d [%g, %g]\n",
                spec->m, spec->parity, init_lo, init_hi);
        exit(2);
    }
    int iter;
    for (iter = 0; iter < 56; iter++) {
        set_round_up();
        double mid = imid(iiv(lo, hi));
        set_round_near();
        if (mid <= lo || mid >= hi) break;
        CertResult r_mid = run_sturm_barrier(spec, mid);
        if (r_mid.ok_lower) {
            lo = mid;
        } else if (r_mid.ok_upper) {
            hi = mid;
        } else {
            break;
        }
    }
    /* Final explicit re-certification of endpoints */
    if (!run_sturm_barrier(spec, lo).ok_lower || !run_sturm_barrier(spec, hi).ok_upper) {
        fprintf(stderr, "Final endpoint re-certification failed!\n");
        exit(3);
    }
    Bracket b = {lo, hi};
    return b;
}

static Bracket interval_ratio(Bracket num, Bracket den) {
    g_bad = 0;
    set_round_up();
    I n_i = iiv(num.lo, num.hi);
    I d_i = iiv(den.lo, den.hi);
    I q = idiv(n_i, d_i);
    set_round_near();
    if (g_bad) {
        fprintf(stderr, "interval_ratio failed (g_bad set)\n");
        exit(8);
    }
    Bracket out = {ilo(q), ihi(q)};
    return out;
}

static int run_sabotage_suite(const Bracket *cone_mu, const Bracket *C_cone,
                              const Bracket *a1p, const Bracket *a1) {
    int passed = 0;
    printf("\n=== Paired Sabotage Suite (6 Targets) ===\n");

    /* Test 1: Swapped lower/upper endpoint at d=1 even |a1'| */
    {
        PotSpec s = {1, 0, 1, 0, 1.0, 0.0, 0.0, 10.0};
        int ctrl = run_sturm_barrier(&s, a1p->lo).ok_lower;
        int sab = run_sturm_barrier(&s, a1p->hi).ok_lower;
        printf("  Test 1 (1D |a1'| upper endpoint passed to lower barrier): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", (!sab) ? "REJECTED (OK)" : "UNEXPECTED PASS");
        if (ctrl && !sab) passed++;
    }
    /* Test 2: Swapped lower/upper endpoint at d=3 ell=0 |a1| */
    {
        PotSpec s = {0, 0, 3, 0, 1.0, 0.0, 0.0, 12.0};
        int ctrl = run_sturm_barrier(&s, a1->hi).ok_upper;
        int sab = run_sturm_barrier(&s, a1->lo).ok_upper;
        printf("  Test 2 (d=3 ell=0 lower endpoint passed to upper barrier): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", (!sab) ? "REJECTED (OK)" : "UNEXPECTED PASS");
        if (ctrl && !sab) passed++;
    }
    /* Test 3: Wrong angular sector m=3 instead of m=5 for d=3 dipole */
    {
        PotSpec s_true = {0, 0, 5, 0, 1.0, 0.0, 0.0, 14.0};
        PotSpec s_fake = {0, 0, 3, 0, 1.0, 0.0, 0.0, 14.0};
        int ctrl = run_sturm_barrier(&s_true, cone_mu[5].lo).ok_lower &&
                   run_sturm_barrier(&s_true, cone_mu[5].hi).ok_upper;
        int sab = run_sturm_barrier(&s_fake, cone_mu[5].lo).ok_lower;
        printf("  Test 3 (wrong sector m=3 claimed as d=3 dipole lower): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", (!sab) ? "REJECTED (OK)" : "UNEXPECTED PASS");
        if (ctrl && !sab) passed++;
    }
    /* Test 4: False claim that 1D harmonic oscillator r^2 odd energy <= C_1^cone */
    {
        PotSpec s1_harm = {1, 1, 1, 0, 0.0, 1.0, 0.0, 8.0};
        set_round_up();
        double e_claim = ihi(ipt(C_cone[1].hi));
        set_round_near();
        int ctrl = run_sturm_barrier(&s1_harm, 4.0).ok_upper;
        int sab = run_sturm_barrier(&s1_harm, e_claim).ok_upper;
        printf("  Test 4 (false claim 1D harmonic odd energy <= C_1^cone): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", (!sab) ? "REJECTED (OK)" : "UNEXPECTED PASS");
        if (ctrl && !sab) passed++;
    }
    /* Test 5: False claim that 3D quartic r^4 dipole <= e0.hi * C_3^cone */
    {
        PotSpec s0 = {0, 0, 3, 0, 0.0, 0.0, 1.0, 6.0};
        PotSpec s1 = {0, 0, 5, 0, 0.0, 0.0, 1.0, 6.0};
        Bracket e0 = certify_eigenvalue(&s0, 2.0, 6.0);
        set_round_up();
        double e_claim = ihi(imul(ipt(e0.hi), ipt(C_cone[3].hi)));
        set_round_near();
        int ctrl = run_sturm_barrier(&s1, 8.0).ok_upper;
        int sab = run_sturm_barrier(&s1, e_claim).ok_upper;
        printf("  Test 5 (false claim 3D quartic r^4 dipole <= e0.hi * C_3^cone): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", (!sab) ? "REJECTED (OK)" : "UNEXPECTED PASS");
        if (ctrl && !sab) passed++;
    }
    /* Test 6: Too-small R_max fails barrier tail check */
    {
        PotSpec s_ok = {0, 0, 6, 0, 1.0, 0.0, 0.0, 16.0};
        PotSpec s_short = {0, 0, 6, 0, 1.0, 0.0, 0.0, 2.0};
        int ctrl = run_sturm_barrier(&s_ok, cone_mu[6].lo).ok_lower;
        int sab = run_sturm_barrier(&s_short, cone_mu[6].lo).ok_lower;
        printf("  Test 6 (truncated R_max=2.0 fails tail barrier check): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL", (!sab) ? "REJECTED (OK)" : "UNEXPECTED PASS");
        if (ctrl && !sab) passed++;
    }

    printf("ALL %d/6 SABOTAGE TARGETS CLEANLY REJECTED [%s]\n",
           passed, passed == 6 ? "PASS" : "FAIL");
    return passed == 6 ? 0 : 1;
}

int main(int argc, char **argv) {
    int only_sabotage = 0;
    int i;
    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--sabotage") == 0) only_sabotage = 1;
    }

    /* Verify MXCSR rounding control and FTZ=0 / DAZ=0 at startup */
    {
        volatile double one = 1.0, tiny = 1e-17;
        g_bad = 0;
        set_round_up();
        if (g_bad || !((one + tiny) > 1.0)) {
            fprintf(stderr, "MXCSR upward rounding / FTZ=0 / DAZ=0 verification failed\n");
            return 9;
        }
        set_round_near();
        if (g_bad || ((one + tiny) > 1.0)) {
            fprintf(stderr, "MXCSR nearest rounding restoration failed\n");
            return 9;
        }
    }

    /* 1. Certify 1D linear cone |a1'| (even) and |a1| (odd) */
    PotSpec s1_even = {1, 0, 1, 0, 1.0, 0.0, 0.0, 10.0};
    PotSpec s1_odd  = {1, 1, 1, 0, 1.0, 0.0, 0.0, 12.0};
    Bracket a1p = certify_eigenvalue(&s1_even, 0.5, 2.0);
    Bracket a1  = certify_eigenvalue(&s1_odd,  1.5, 3.5);

    /* 2. Certify radial cone mu_{0,0}^{(m)} for m = 2..14 */
    Bracket cone_mu[15];
    for (int m = 2; m <= 14; m++) {
        double rmax = 12.0 + 1.0 * (double)m;
        double hi_g = 2.5 + 0.8 * (double)m;
        PotSpec sm = {0, 0, m, 0, 1.0, 0.0, 0.0, rmax};
        cone_mu[m] = certify_eigenvalue(&sm, 1.0, hi_g);
    }

    /* Verify d=3 ell=0 matches 1D odd |a1| */
    if (cone_mu[3].hi < a1.lo || a1.hi < cone_mu[3].lo) {
        fprintf(stderr, "d=3 ell=0 enclosure disjoint from 1D |a1|!\n");
        return 4;
    }

    Bracket C_cone[13];
    C_cone[1] = interval_ratio(a1, a1p);
    for (int d = 2; d <= 12; d++) {
        C_cone[d] = interval_ratio(cone_mu[d + 2], cone_mu[d]);
    }

    if (only_sabotage) {
        return run_sabotage_suite(cone_mu, C_cone, &a1p, &a1);
    }

    printf("=== Certified Zero-libm Interval Enclosures: Linear Cone C_d^cone (d=1..12) ===\n");
    printf("d= 1: |a1'| in [%a, %a] ([%.15f, %.15f])\n", a1p.lo, a1p.hi, a1p.lo, a1p.hi);
    printf("      |a1|  in [%a, %a] ([%.15f, %.15f])\n", a1.lo, a1.hi, a1.lo, a1.hi);
    printf("      C_1   in [%a, %a] ([%.15f, %.15f])\n", C_cone[1].lo, C_cone[1].hi, C_cone[1].lo, C_cone[1].hi);
    for (int d = 2; d <= 12; d++) {
        printf("d=%2d: mu0   in [%a, %a] ([%.13f, %.13f])\n",
               d, cone_mu[d].lo, cone_mu[d].hi, cone_mu[d].lo, cone_mu[d].hi);
        printf("      mu1   in [%a, %a] ([%.13f, %.13f])\n",
               d + 2, cone_mu[d + 2].lo, cone_mu[d + 2].hi, cone_mu[d + 2].lo, cone_mu[d + 2].hi);
        printf("      C_%-2d  in [%a, %a] ([%.14f, %.14f])\n",
               d, C_cone[d].lo, C_cone[d].hi, C_cone[d].lo, C_cone[d].hi);
    }

    /* 3. Certify strict inequality on benchmark non-conical convex wells */
    printf("\n=== Certified Benchmark Convex Wells (Strict Inequality lambda2/lambda1 > C_d^cone) ===\n");
    for (int d = 1; d <= 4; d++) {
        static const char *exact_lbl[5] = {"", "3", "2", "5/3", "3/2"};
        set_round_up();
        I r2_iv = (d == 1) ? ipt(3.0) : idiv(ipt((double)(d + 2)), ipt((double)d));
        double r2_lo = ilo(r2_iv);
        double margin_lo = ilo(iadd(ipt(r2_lo), ipt(-C_cone[d].hi)));
        set_round_near();
        if (g_bad || !(r2_lo > C_cone[d].hi)) {
            fprintf(stderr, "Benchmark r^2 failed at d=%d\n", d);
            return 5;
        }
        printf("r^2 (harmonic) d=%d: exact %s (ratio_lo=%a) > C_%d.hi=%a (margin_lo=%a, approx %.12f) [PASS]\n",
               d, exact_lbl[d], r2_lo, d, C_cone[d].hi, margin_lo, margin_lo);
    }

    /* Quartic r^4 and perturbed cone r + r^2 for d=1..4 */
    for (int kind = 0; kind < 2; kind++) {
        const char *label = (kind == 0) ? "r^4 (quartic)" : "r + r^2 (perturbed)";
        double v1 = (kind == 0) ? 0.0 : 1.0;
        double v2 = (kind == 0) ? 0.0 : 1.0;
        double v4 = (kind == 0) ? 1.0 : 0.0;
        double rmax = (kind == 0) ? 6.0 : 8.0;
        for (int d = 1; d <= 4; d++) {
            Bracket e0, e1;
            if (d == 1) {
                PotSpec s0 = {1, 0, 1, 0, v1, v2, v4, rmax};
                PotSpec s1 = {1, 1, 1, 0, v1, v2, v4, rmax};
                e0 = certify_eigenvalue(&s0, 0.5, 4.0);
                e1 = certify_eigenvalue(&s1, 1.5, 8.0);
            } else {
                PotSpec s0 = {0, 0, d,     0, v1, v2, v4, rmax};
                PotSpec s1 = {0, 0, d + 2, 0, v1, v2, v4, rmax};
                e0 = certify_eigenvalue(&s0, 0.5, 10.0);
                e1 = certify_eigenvalue(&s1, 1.0, 14.0);
            }
            Bracket rq = interval_ratio(e1, e0);
            if (!(rq.lo > C_cone[d].hi)) {
                fprintf(stderr, "Benchmark %s failed at d=%d\n", label, d);
                return 6;
            }
            printf("%-20s d=%d: ratio in [%a, %a] ([%.12f, %.12f]) > C_%d.hi = %.12f [PASS]\n",
                   label, d, rq.lo, rq.hi, rq.lo, rq.hi, d, C_cone[d].hi);
        }
    }

    /* Flat-bottom convex well V(r) = max(0, r - 1) for d=1..3 */
    for (int d = 1; d <= 3; d++) {
        Bracket e0, e1;
        if (d == 1) {
            PotSpec s0 = {1, 0, 1, 1, 0.0, 0.0, 0.0, 14.0};
            PotSpec s1 = {1, 1, 1, 1, 0.0, 0.0, 0.0, 14.0};
            e0 = certify_eigenvalue(&s0, 0.2, 3.0);
            e1 = certify_eigenvalue(&s1, 0.8, 5.0);
        } else {
            PotSpec s0 = {0, 0, d,     1, 0.0, 0.0, 0.0, 14.0};
            PotSpec s1 = {0, 0, d + 2, 1, 0.0, 0.0, 0.0, 14.0};
            e0 = certify_eigenvalue(&s0, 0.5, 5.0);
            e1 = certify_eigenvalue(&s1, 1.0, 7.0);
        }
        Bracket rq = interval_ratio(e1, e0);
        if (!(rq.lo > C_cone[d].hi)) {
            fprintf(stderr, "Benchmark max(0, r-1) failed at d=%d\n", d);
            return 7;
        }
        printf("%-20s d=%d: ratio in [%a, %a] ([%.12f, %.12f]) > C_%d.hi = %.12f [PASS]\n",
               "max(0, r-1)", d, rq.lo, rq.hi, rq.lo, rq.hi, d, C_cone[d].hi);
    }

    printf("\nALL CERTIFICATIONS PASSED\n");
    return 0;
}
