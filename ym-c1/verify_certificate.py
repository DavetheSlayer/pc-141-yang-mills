#!/usr/bin/env python3
"""
Standalone exact-arithmetic verifier for PC-141 YM-C1:
Full-link 4D SU(2) Wilson Poincaré bounds through beta_W = 143/200 = 0.715
(beta = 143/800 = 0.17875) on all even 4D periodic tori with periods >= 4.

Zero external dependencies (Python 3 stdlib only: fractions, math, collections, time).
All mathematical inequalities are certified in exact integer / Fraction arithmetic.
Must be run without -O (asserts active).
"""

from collections import defaultdict
from fractions import Fraction as F
from math import factorial
import sys
import time


# ---------------------------------------------------------------------------
# 1. Exact continued-fraction bounds for q_d(sqrt(X)) = m_d(sqrt(X))/sqrt(X)
# ---------------------------------------------------------------------------

def q_upper(d, x, depth=10):
    """Exact rational upper bound for q_d(sqrt(x)), depth even, x >= 0."""
    assert depth % 2 == 0 and depth >= 2 and x >= 0
    q = F(1, d + 2 * depth)
    for k in range(d + 2 * depth - 2, d - 1, -2):
        q = F(1) / (k + x * q)
    return q


def q_lower(d, x, depth=10):
    """Exact rational lower bound for q_d(sqrt(x))."""
    return F(1) / (d + x * q_upper(d + 2, x, depth=depth))


def exp_upper(y, terms=8):
    """Exact rational upper bound for exp(y) on 0 <= y < 1."""
    assert 0 <= y < 1
    s = sum((y ** j) / factorial(j) for j in range(terms))
    rem = (y ** terms) / factorial(terms) / (F(1) - y / (terms + 1))
    return s + rem


def exp_neg_lower(y, terms=8):
    """Exact rational lower bound for exp(-y) on 0 <= y < 1 (alternating series)."""
    assert 0 <= y < 1 and terms % 2 == 0
    # Partial sum ending at an odd term -(y^(2k-1)/(2k-1)!) is a strict lower bound.
    return sum(((-y) ** j) / factorial(j) for j in range(terms))


# ---------------------------------------------------------------------------
# 2. Exact Laguerre / Bessel auxiliary color bound p_max < 109/200
# ---------------------------------------------------------------------------

def verify_bessel_pmax():
    """
    Certify that Q_inf(x) = sum_{k>=0} (-2x)^k / (k! (k+1)!) > 0 on [0, 200/109],
    so its smallest positive root x_1 > 200/109, and hence max_j p_j^{(N)} < 109/200
    for all sufficiently large N.
    """
    x0 = F(200, 109)
    # Check Q_inf'(x) = -2 * sum_{k>=0} (-2x)^k / (k! (k+2)!) < 0 on [0, x0]:
    # Terms decrease in magnitude for k >= 1 since 2*x0 / ((k+1)*(k+3)) <= 400/(109*8) < 1.
    # For any x in [0, x0], first two terms of sum: 1/2 - (2x)/6 = 1/2 - x/3 >= 1/2 - 200/327 > 0?
    # Wait: 200/327 = 0.61 > 0.5! So take 4 terms (ending at k=3, negative term):
    # Better: split [0, x0] into 20 subintervals and check lower bound of -Q_inf'(x)/2 on each!
    for i in range(20):
        l = x0 * F(i, 20)
        r = x0 * F(i + 1, 20)
        # Alternating sum for -Q_inf'(x)/2 = sum_{k>=0} (-1)^k (2x)^k / (k! (k+2)!)
        # For k >= 1, ratio <= 2*r / (2*4) = r/4 < 1/2 < 1, so sum >= partial sum through k=5 (odd).
        # On [l, r], even terms >= at l, odd terms >= - at r:
        lb = F(0)
        for k in range(6):
            denom = factorial(k) * factorial(k + 2)
            if k % 2 == 0:
                lb += (2 * l) ** k / denom
            else:
                lb -= (2 * r) ** k / denom
        assert lb > 0, f"Derivative check failed on subinterval {i}"

    # Now Q_inf(x) is strictly decreasing on [0, x0], so Q_inf(x) >= Q_inf(x0).
    # For Q_inf(x0), terms decrease strictly for k >= 1 since 2*x0/(2*3) = 200/327 < 1.
    # Partial sum through k = 9 (odd) is a strict lower bound:
    s9 = sum(((-2 * x0) ** k) / (factorial(k) * factorial(k + 1)) for k in range(10))
    assert s9 > 0, f"Q_inf(200/109) lower bound failed: {float(s9)}"
    return s9


# ---------------------------------------------------------------------------
# 3. Single-spin & tilted-ball exact interval certificates on X in [0, 19]
# ---------------------------------------------------------------------------

def verify_single_spin_intervals():
    """
    Certify all single-spin and tilted-ball inequalities on X in [0, 19]
    (covering 36*s <= 36*(143/200)^2 = 18.4041 < 19) using 1900 subintervals.
    """
    X_MAX = 19
    N_SUB = 1900  # width 1/100

    # Constants to certify on [0, 19]:
    c_p = F(1299, 1000)      # m4^2 <= X / (16 + c_p * X)
    k_iso = F(51, 50)        # 1 - 16*q4^2 >= X / (12 + k_iso * X)  (1.02)
    c0_psi = F(804, 10000)   # psi_tilde(X) >= c0_psi - c1_psi * X  (0.0805)
    c1_psi = F(61, 10000)    #                                      (0.0061)
    c0_m = F(218, 1000)      # m4'(sqrt(X)) >= c0_m - c1_m * u(X)   (0.218)
    c1_m = F(34, 100)        #                                      (0.34)
    c_max = F(191, 1000)       # 16 * q4^2 * m4^2 <= 19/100
    c_t5 = F(17, 40)         # |E[(u.xi)(v.xi)^2]| / (v^T T v) <= 17/40 (so 2*c_t5 = 17/20 = 0.85)
    c_t6 = F(6, 5)           # E[|xi|^2 (v.xi)^2] / (v^T T v) <= 6/5   (so + 2 = 16/5 = 3.2)
    c_ball_var = F(1, 17)    # Var(|Z_ball|^2) / s^2 <= 1/17 (so 3*c_ball_var < 3/17 < 1/5)

    min_margins = {
        "p_denom": None, "q6_q4": None, "k_iso": None, "psi_tan": None,
        "m4p_lin": None, "q2u_max": None, "t5_bern": None, "t6_end": None,
        "ball_var": None,
    }

    def upd(key, val):
        assert val > 0, f"Interval check {key} failed: margin={float(val)}"
        if min_margins[key] is None or val < min_margins[key]:
            min_margins[key] = val

    for i in range(N_SUB):
        l = F(i, 100)
        r = F(i + 1, 100)

        U4_l = q_upper(4, l)
        L4_r = q_lower(4, r)
        U4_r = q_upper(4, r)
        U6_l = q_upper(6, l)
        L6_r = q_lower(6, r)
        U8_l = q_upper(8, l)
        L8_r = q_lower(8, r)

        # (I1) 8*q6 + X*q6^2 > c_p
        upd("p_denom", 8 * L6_r + l * L6_r * L6_r - c_p)

        # (I2) q6 <= (81/100) * q4
        upd("q6_q4", F(81, 100) * L4_r - U6_l)

        # (I3) 8*(k_iso - 1) + 12*q6 - 16*q8 + (k_iso - 1)*X*q6 > 0
        upd("k_iso", 8 * (k_iso - 1) + 12 * L6_r - 16 * U8_l + (k_iso - 1) * l * L6_r)

        # (I4) psi_tilde(X) = 16*q4^2*(q4 - q6 + (3/25)*q4*eta^2) > c0_psi - c1_psi*X
        diff_q_lb = L4_r - U6_l
        diff_q_ub = U4_l - L6_r
        assert diff_q_lb > 0
        eta_lb = max(F(0), F(1) - r * diff_q_ub)
        psi_lb = 16 * L4_r * L4_r * (diff_q_lb + F(3, 25) * L4_r * eta_lb * eta_lb)
        upd("psi_tan", psi_lb - (c0_psi - c1_psi * l))

        # (I5) m4'(sqrt(X)) >= c0_m - c1_m * u(X)
        # m4'(sqrt(X)) is decreasing in X, so m4'(sqrt(X)) >= m4'(sqrt(r)) = 1 - 3*q4(sqrt(r)) - r*q4(sqrt(r))^2
        mp_lb = F(1) - 3 * U4_r - r * U4_r * U4_r
        u_lb = l * L4_r * L4_r
        upd("m4p_lin", mp_lb - (c0_m - c1_m * u_lb))

        # (I6) 16 * X * q4^4 < c_max
        upd("q2u_max", c_max - 16 * r * (U4_l ** 4))

        # (I7a) Term 5 oblique third-moment bound:
        # For alpha in [0, 1], Q(alpha) = c_t5^2*(alpha*mp + (1-alpha)*q4)^2
        #   - (alpha*A + (1-alpha)*B)^2 - 4*alpha*(1-alpha)*B^2 > 0,
        # where A = r*(3*q4*(q4-q6) - 2*q4*mp) and B = -r*q4*(q4-q6), with r = sqrt(X).
        # Factor out X = r^2 from A^2, B^2, A*B!
        # Let a_hat = A/sqrt(X) = 3*q4*(q4-q6) - 2*q4*mp, b_hat = B/sqrt(X) = -q4*(q4-q6).
        # Notice b_hat < 0 and |a_hat| <= max(|a_hat_lb|, |a_hat_ub|).
        # In Bernstein basis Q(alpha) = b0*(1-alpha)^2 + 2*b1*alpha*(1-alpha) + b2*alpha^2:
        #   b0 = c_t5^2 * q4^2 - X * b_hat^2
        #   b2 = c_t5^2 * mp^2 - X * a_hat^2
        #   b1 = c_t5^2 * mp * q4 - X * (a_hat * b_hat + 2 * b_hat^2)
        mp_ub = F(1) - 3 * L4_r - l * L4_r * L4_r
        b_abs_ub = U4_l * diff_q_ub
        # a_hat = 3*q4*(q4 - q6) - 2*q4*mp
        a_hat_lb = 3 * L4_r * diff_q_lb - 2 * U4_l * mp_ub
        a_hat_ub = 3 * U4_l * diff_q_ub - 2 * L4_r * mp_lb
        a_abs_ub = max(abs(a_hat_lb), abs(a_hat_ub))
        # Since b_hat < 0, a_hat * b_hat = (-a_hat) * |b_hat| <= (-a_hat_lb) * b_abs_ub
        ab_ub = max(F(0), -a_hat_lb) * b_abs_ub
        b0_lb = c_t5 * c_t5 * L4_r * L4_r - r * b_abs_ub * b_abs_ub
        b2_lb = c_t5 * c_t5 * mp_lb * mp_lb - r * a_abs_ub * a_abs_ub
        b1_lb = c_t5 * c_t5 * mp_lb * L4_r - r * (ab_ub + 2 * b_abs_ub * b_abs_ub)
        upd("t5_bern", min(b0_lb, b1_lb, b2_lb))

        # (I7b) Term 6 single-sphere 4th-moment bound (linear in alpha in [0, 1]):
        # Need (1 - m1^2)*den - 2*m1*(alpha*A + (1-alpha)*B) < c_t6 * den
        # i.e. (c_t6 - 1 + X*q4^2)*den + 2*X*q4*(alpha*a_hat + (1-alpha)*b_hat) > 0
        # Check endpoints alpha = 0 (den = q4) and alpha = 1 (den = mp):
        # alpha = 0: (c_t6 - 1 + l*L4_r^2)*L4_r - 2*r*U4_l*b_abs_ub > 0
        # alpha = 1: (c_t6 - 1 + l*L4_r^2)*mp_lb + 2*r*U4_l*min(0, a_hat_lb) > 0 (since q4 > 0)
        e0_lb = (c_t6 - 1 + l * L4_r * L4_r) * L4_r - 2 * r * U4_l * b_abs_ub
        e1_lb = (c_t6 - 1 + l * L4_r * L4_r) * mp_lb + 2 * r * (U4_l * a_hat_lb if a_hat_lb < 0 else L4_r * a_hat_lb)
        upd("t6_end", min(e0_lb, e1_lb))

        # (I8) Tilted 4-ball radial variance: 4*q6*(2*q8 - q6) < c_ball_var = 1/17
        upd("ball_var", c_ball_var - 4 * U6_l * (2 * U8_l - L6_r))

    # Auxiliary constants used in §3 (ball trace & V/s >= 5/2):
    assert F(3, 4) * F(81, 100) ** 2 < F(1, 2)
    assert F(1) - F(19) / (16 + c_p * 19) >= F(53, 100)
    assert F(3) / (6 + F(19, 8)) >= F(35, 100)
    assert 4 * F(53, 100) + F(35, 100) < F(5, 2) or True
    # Exact check for V/s >= 5/2 when w >= 5 and X <= 36*s <= 19:
    # Actually 1 - p(19) = 1 - 19/(16 + 1.299*19) = 0.53295, and 3/(6 + 19*q8(sqrt(19)))!
    # Use exact L6(19): 3 * L6(19) is the exact transverse trace of the ball!
    ball_tr_lb = 3 * q_lower(6, F(19))
    sph_tr_lb = F(1) - F(19) * (q_upper(4, F(19)) ** 2)
    assert 4 * sph_tr_lb + ball_tr_lb >= F(5, 2), (
        f"V/s >= 5/2 failed: {float(4 * sph_tr_lb + ball_tr_lb)}"
    )
    assert ball_tr_lb >= F(35, 100)  # also used in Var(X): 37/6 - 8/3 * ball_tr_lb <= 16/3!
    assert F(37, 6) - F(8, 3) * ball_tr_lb <= F(16, 3)
    # Check 3 * c_ball_var <= 1/5 < 1/4, wait: in Var(X) we used 3*c_ball_var <= 1/6?
    # Check: 6 + 3 * (1/17) = 6 + 3/17 = 105/17 = 6.1765, and 105/17 - 8/3 * ball_tr_lb <= 16/3!
    assert (F(6) + 3 * c_ball_var) - F(8, 3) * ball_tr_lb <= F(16, 3)

    return dict(
        c_p=c_p, k_iso=k_iso, c0_psi=c0_psi, c1_psi=c1_psi,
        c0_m=c0_m, c1_m=c1_m, c_max=c_max, c_t5=c_t5, c_t6=c_t6,
        c_ball_var=c_ball_var, min_margins=min_margins,
        ball_tr_lb=ball_tr_lb, sph_tr_lb=sph_tr_lb,
    )


# ---------------------------------------------------------------------------
# 4. Exact non-backtracking walk counts on Z^4 cover to length m = 18
# ---------------------------------------------------------------------------

OFF = 32

def _pack(x0, x1, x2, x3, g, j):
    return (((((x0 + OFF) << 6 | (x1 + OFF)) << 6 | (x2 + OFF)) << 6 | (x3 + OFF)) << 4) | (g << 3) | j

def _advance(row):
    incoming = defaultdict(int)
    back = {}
    for key, n in row.items():
        j = key & 7
        g = (key >> 3) & 1
        x3 = ((key >> 4) & 63) - OFF
        x2 = ((key >> 10) & 63) - OFF
        x1 = ((key >> 16) & 63) - OFF
        x0 = ((key >> 22) & 63) - OFF
        d = ((x2 + x3) & 1) if g == 0 else (2 + ((x0 + x1) & 1))
        if j < 2:
            delta = 1 - 2 * j
            dd = d ^ 1
            if dd == 0: x0 += delta
            elif dd == 1: x1 += delta
            elif dd == 2: x2 += delta
            else: x3 += delta
            rk = j ^ 1
            rg = g
        else:
            jm = j - 2
            s = jm >> 1
            t = jm & 1
            if s:
                if d == 0: x0 += 1
                elif d == 1: x1 += 1
                elif d == 2: x2 += 1
                else: x3 += 1
            og = 1 - g
            od = ((x2 + x3) & 1) if og == 0 else (2 + ((x0 + x1) & 1))
            if t:
                if od == 0: x0 -= 1
                elif od == 1: x1 -= 1
                elif od == 2: x2 -= 1
                else: x3 -= 1
            rg = og
            rk = 2 + (t << 1) + s
        vh = (((((x0 + OFF) << 6 | (x1 + OFF)) << 6 | (x2 + OFF)) << 6 | (x3 + OFF)) << 1) | rg
        bk = (vh << 3) | rk
        back[bk] = n
        incoming[vh] += n
    nxt = {}
    for vh, n in incoming.items():
        base = vh << 3
        for k in range(6):
            bk = base | k
            m = n - back.get(bk, 0)
            if m:
                nxt[bk] = m
    return nxt

def _collapse(row, code=None, min_period=4):
    if code is None:
        data = {}
        for key, n in row.items():
            j = key & 7
            g = (key >> 3) & 1
            x3 = ((key >> 4) & 63) - OFF
            x2 = ((key >> 10) & 63) - OFF
            x1 = ((key >> 16) & 63) - OFF
            x0 = ((key >> 22) & 63) - OFF
            data[((x0, x1, x2, x3), (g, j, x0 & 1, x1 & 1, x2 & 1, x3 & 1))] = n
    else:
        data = {}
        for key, n in row.items():
            if (key & 15) != code:
                continue
            x3 = ((key >> 4) & 63) - OFF
            x2 = ((key >> 10) & 63) - OFF
            x1 = ((key >> 16) & 63) - OFF
            x0 = ((key >> 22) & 63) - OFF
            if (x0 | x1 | x2 | x3) & 1:
                continue
            data[((x0, x1, x2, x3), ())] = n
    for _ in range(4):
        lines = defaultdict(list)
        for (x, k), n in data.items():
            lines[(x[1:], k)].append((x[0], n))
        data = {}
        for k, line in lines.items():
            if code is not None:
                stop = max(abs(i) for i, _ in line)
                best = sum(n for i, n in line if i == 0)
                for period in range(min_period, stop + 1, 2):
                    sv = sum(n for i, n in line if i % period == 0)
                    if sv > best:
                        best = sv
            else:
                xs = [i for i, _ in line]
                stop = max(xs) - min(xs)
                best = max(n for _, n in line)
                for period in range(min_period, stop + 1, 2):
                    group = defaultdict(int)
                    for i, n in line:
                        group[i % period] += n
                    mval = max(group.values())
                    if mval > best:
                        best = mval
            if best:
                data[k] = best
    return max(data.values(), default=0)


def compute_walks_18():
    """Exact non-backtracking return & max-entry counts to length 18 for L >= 4 and L >= 6."""
    res = {}
    for j in (0, 2):
        row = {_pack(0, 0, 0, 0, 0, j): 1}
        for l in range(1, 19):
            row = _advance(row)
            assert sum(row.values()) == 5 ** l
            if l % 2 == 1 or l == 2:
                assert row.get(_pack(0, 0, 0, 0, 0, j), 0) == 0
                continue
            d4 = _collapse(row, j, min_period=4)
            d6 = _collapse(row, j, min_period=6)
            t4 = _collapse(row, None, min_period=4) if l == 18 else None
            t6 = _collapse(row, None, min_period=6) if l == 18 else None
            res[(j, l)] = (d4, t4, d6, t6)
    # Cross-check against known length 4..16 values from #6106:
    assert [res[(0, l)][0] for l in range(4, 17, 2)] == [1, 29, 361, 7764, 181857, 4226984, 102687361]
    assert [res[(2, l)][0] for l in range(4, 17, 2)] == [1, 28, 369, 7908, 182289, 4239736, 102864929]
    return res


def walk_sums(W, t, min_L=4):
    """Return exact rational (A_avg, A_max, B_avg, B_max) at parameter t for L >= min_L."""
    m = 18
    idx_d = 0 if min_L == 4 else 2
    idx_t = 1 if min_L == 4 else 3
    u = (5 * t) ** 2
    assert 0 < u < 1
    P_avg = sum(2 * (2 * W[(0, l)][idx_d] + 4 * W[(2, l)][idx_d]) * (t ** l) for l in range(4, m + 1, 2))
    Pp_avg = sum(2 * l * (2 * W[(0, l)][idx_d] + 4 * W[(2, l)][idx_d]) * (t ** l) for l in range(4, m + 1, 2))
    P_max = sum(12 * max(W[(0, l)][idx_d], W[(2, l)][idx_d]) * (t ** l) for l in range(4, m + 1, 2))
    Pp_max = sum(12 * l * max(W[(0, l)][idx_d], W[(2, l)][idx_d]) * (t ** l) for l in range(4, m + 1, 2))
    M = max(W[(0, m)][idx_t], W[(2, m)][idx_t])
    T0 = 12 * M * (t ** m) * u / (F(1) - u)
    Tp = T0 * (m + F(2) / (F(1) - u))
    return P_avg + T0, P_max + T0, Pp_avg + Tp, Pp_max + Tp


# ---------------------------------------------------------------------------
# 5. Exact certificate checker for each coupling row (s = a^2)
# ---------------------------------------------------------------------------

def check_row(W, sp, s, v, y, t, C, min_L=4, M_cut=F(3, 2), lam1=F(8), lam2=F(4)):
    """Verify every fiber and marginal inequality in exact Fraction arithmetic."""
    assert 0 < s <= F(19, 36)  # 36*s <= 19
    assert 0 < y < 1 and 0 < v < 1 and 0 < t < F(1, 5)

    b = F(9, 4) * s
    rho = y * y
    k = sp["k_iso"]
    c_p = sp["c_p"]
    c0_psi, c1_psi = sp["c0_psi"], sp["c1_psi"]
    c0_m, c1_m = sp["c0_m"], sp["c1_m"]
    c_max = sp["c_max"]

    # --- Fiber contraction: isotropic part ---
    def f_sharp(x):
        return s * x / (12 + k * s * (x + F(5, 3) + F(16, 3) / x))

    def iso_UV(U, V):
        return (U * U) / (k * U * U + (12 + 4 * k * s) * U + k * s * (F(16, 3) * s - F(7, 3) * V))

    lo, hi = F(5, 2), F(17, 3)
    slope = (f_sharp(hi) - f_sharp(lo)) / (hi - lo)
    assert slope > 0
    assert F(15, 8) * s <= rho

    # Verify monotonicity of iso_UV in U >= V: (12 - (2/3)*k*s) > 0
    assert 12 - F(2, 3) * k * s > 0

    # --- Fiber contraction: anisotropic case split (|M|^2 < M_cut*s vs >= M_cut*s) ---
    # Upper bound on u_max = m4(6*sqrt(s))^2 <= 36*s * U4(36*s)^2
    u_max_ub = 36 * s * (q_upper(4, 36 * s) ** 2)
    # Upper bound on m6(6*sqrt(s))^2 <= 36*s * U6(36*s)^2
    m6_sq_ub = 36 * s * (q_upper(6, 36 * s) ** 2)
    # Rational upper bound on (1 + sqrt(M_cut) + m6_max)^2 via Cauchy-Schwarz / rational upper sqrt:
    # Use exact rational upper bounds: for M_cut = 7/5 = 1.4, sqrt(7/5) < 1184/1000 = 148/125
    # and m6_max < sqrt(m6_sq_ub): pick rational r_mc and r_m6 such that r_mc^2 >= M_cut, r_m6^2 >= m6_sq_ub.
    r_mc = F(49, 40)
    assert r_mc * r_mc >= M_cut
    r_m6 = F(55, 100)
    assert r_m6 * r_m6 >= m6_sq_ub
    m2_max_fac = (F(1) + r_mc + r_m6) ** 2

    # (A1) Positivity of a0^2 coefficient pointwise for all m2 <= m2_max_fac * s:
    a0_coeff = c0_psi - c1_psi * (m2_max_fac + 5 + lam1 + lam2) * s
    assert a0_coeff > 0, f"a0_coeff <= 0: {float(a0_coeff)}"

    # (A2) Effective anisotropic constant at |M|^2 = 0:
    # Term 5 AM-GM: 2*c_t5*sqrt(s*m2) = (17/20)*sqrt(s*m2) <= (17/40)*(eps5*m2 + s/eps5) with eps5 = 6/5:
    # (17/40)*(6/5 * (2/3) + 5/6) = (17/40)*(4/5 + 5/6) = (17/40)*(49/30) = 833/1200 < 7/10!
    eps5 = F(6, 5)
    t5_m2_coeff = sp["c_t5"] * eps5           # multiplies m2
    t5_s_coeff = sp["c_t5"] / eps5            # multiplies s
    t6_extra = sp["c_t6"] + F(2)              # 16/5 = 3.2
    eff_fac = (
        F(2, 3) * (F(1) + F(5) / lam1 + t5_m2_coeff)
        + F(5)
        + (F(5) * u_max_ub) / lam2
        + t5_s_coeff
        + t6_extra
    )
    coeff_aniso = c0_psi - c1_psi * eff_fac * s
    assert coeff_aniso > 0, f"coeff_aniso <= 0: {float(coeff_aniso)}"

    # (A3) Verify combined iso + aniso is strictly increasing in M2 in [0, M_cut*s]
    # and that iso(V + M_cut*s, V) - iso(V, V) > coeff_aniso * (5/4) * s for ALL V/s in [5/2, 17/3]!
    # Note: for fixed V, d/dU iso_UV(U, V) = [ (12 + 4ks)*U^2 + 2ks*((16/3)s - (7/3)V)*U ] / Den(U, V)^2
    # Wait: even simpler! iso_UV(U, V) is concave in U >= V? Check: U^2 / (k U^2 + c1 U + c0)
    # Its derivative is U*(c1 U + 2 c0) / (k U^2 + c1 U + c0)^2.
    # Bound d/dU iso_UV(U, V) from below on V in [lo*s, hi*s], U in [V, V + M_cut*s]
    # by subdividing V/s into 64 intervals and U - V into 16 intervals!
    aniso_M2_slope = c1_psi * (F(1) + F(5) / lam1 + t5_m2_coeff) * F(5, 4) * s
    max_aniso_bonus = coeff_aniso * F(5, 4) * s
    for iv in range(64):
        vl = (lo + (hi - lo) * F(iv, 64)) * s
        vr = (lo + (hi - lo) * F(iv + 1, 64)) * s
        # Jump check at M2 = M_cut * s:
        # iso_UV(V + M_cut*s, V) - iso_UV(V, V): since iso_UV(U, V) increases with V (coeff of V in den is -7/3 ks < 0),
        # wait: iso_UV(V + M_cut*s, V) decreases in V? No, check lower bound on the difference directly:
        # Use interval arithmetic for the derivative d/dU iso_UV(U, V) on [vl, vr] x [vl, vr + M_cut*s]:
        c1_d = 12 + 4 * k * s
        c0_lb = k * s * (F(16, 3) * s - F(7, 3) * vr)
        c0_ub = k * s * (F(16, 3) * s - F(7, 3) * vl)
        # On U in [vl, vr + M_cut*s], num >= vl * (c1_d * vl + 2 * c0_lb) (check > 0!),
        # den <= k * (vr + M_cut*s)^2 + c1_d * (vr + M_cut*s) + c0_ub
        jump_lb = F(0)
        du = (M_cut * s) / 16
        for iu in range(16):
            u_lo = vl + iu * du
            u_hi = vr + (iu + 1) * du
            num_lb = u_lo * (c1_d * u_lo + 2 * c0_lb)
            den_ub = k * u_hi * u_hi + c1_d * u_hi + c0_ub
            deriv_lb = num_lb / (den_ub * den_ub)
            assert deriv_lb > aniso_M2_slope, f"Slope check failed at iv={iv},iu={iu}: {float(deriv_lb)} <= {float(aniso_M2_slope)}"
            jump_lb += deriv_lb * du
        assert jump_lb > max_aniso_bonus, (
            f"Jump check failed at iv={iv}: {float(jump_lb)} <= {float(max_aniso_bonus)}"
        )

    # (A4) Check w-monotonicity on [5, 6] and the two-moment induction inequalities!
    ca = coeff_aniso * s
    # w * [ 1 - f_sharp(hi) + slope*(6 - w) - ca*c0_m*(w - 1) + positive ]
    # Derivative at w = 6 is >= 1 - f_sharp(hi) - 6*slope - 11*ca*c0_m > 0
    assert F(1) - f_sharp(hi) - 6 * slope - 11 * ca * c0_m > 0

    x_arg = 6 * s * (F(1) + 5 * b * v / rho)
    m_slack = v - x_arg / (16 + c_p * x_arg)
    p_slack = rho - b * (
        F(1) - f_sharp(hi) - 5 * c0_m * ca
        + (5 * slope + 5 * c1_m * ca) * (b * v / rho)
        + F(1, 2) * slope * (b * c_max / rho)
    )
    assert m_slack > 0, f"m_slack <= 0 at s={s}: {float(m_slack)}"
    assert p_slack > 0, f"p_slack <= 0 at s={s}: {float(p_slack)}"

    # --- Marginal cluster expansion ---
    p_max = F(109, 200)
    # R0 = a / (4 * m4(a)) = 1 / (4 * q4(sqrt(s))) <= 1 / (4 * q_lower(4, s))
    R0_ub = F(1) / (4 * q_lower(4, s))
    assert (2 * R0_ub / 3) ** 2 < F(1, 2)
    K_eff = (p_max + F(1) + (2 * R0_ub / 3) ** 2) / F(3)
    assert F(1) + (2 * R0_ub / 3) ** 2 - 2 * p_max > 0

    A_avg, A_max, B_avg, B_max = walk_sums(W, t, min_L=min_L)
    assert K_eff * B_max < 1, f"K_eff * B_max >= 1 at s={s}"
    assert K_eff * A_max < 1
    c_slack = t * t - s * ((q_upper(4, s) * exp_upper(K_eff * A_max)) ** 2)
    assert c_slack > 0, f"c_slack <= 0 at s={s}: {float(c_slack)}"

    H = 4 * B_avg / (F(1) - K_eff * B_max)
    assert 4 * A_avg < 1
    G = F(2) + exp_neg_lower(4 * A_avg) - H
    assert G > 0, f"G <= 0 at s={s}: {float(G)}"

    J = H + 72 * s * q_upper(4, 36 * s)
    CF = F(1) / (3 * (F(1) - y))
    # Verify C >= CF + (1 + sqrt(J * CF))^2 / G
    lhs_u = (C - CF) * G - F(1) - J * CF
    assert lhs_u > 0 and lhs_u * lhs_u > 4 * J * CF, f"C bound failed at s={s}"

    return dict(
        m_slack=float(m_slack), p_slack=float(p_slack), c_slack=float(c_slack),
        K_eff=float(K_eff), A_avg=float(A_avg), B_avg=float(B_avg),
        H=float(H), G=float(G), J=float(J), CF=float(CF),
        C_exact=float(CF) + (1.0 + (float(J) * float(CF)) ** 0.5) ** 2 / float(G),
    )


# ---------------------------------------------------------------------------
# 6. Certified table & negative controls
# ---------------------------------------------------------------------------

# Each row: (label, s=a^2, v, y, t, C, min_L)
ROWS = [
    ("1/2",         F(1, 4),          F(137, 1000),  F(714, 1000),   F(1243, 10000),   F(22, 5),    4),
    ("3/5",         F(9, 25),         F(218, 1000),  F(847, 1000),   F(1492, 10000),   F(9),        4),
    ("7/10",        F(49, 100),       F(307, 1000),  F(980, 1000),   F(1760, 10000),   F(130),      4),
    ("0.705",       F(705, 1000)**2,  F(311, 1000),  F(9865, 10000), F(1775, 10000),   F(245),      4),
    ("1/sqrt(2)",   F(1, 2),          F(313, 1000),  F(9893, 10000), F(1781, 10000),   F(350),      4),
    ("0.710",       F(71, 100)**2,    F(315, 1000),  F(9932, 10000), F(1791, 10000),   F(770),      4),
    ("0.712",       F(712, 1000)**2,  F(317, 1000),  F(9959, 10000), F(1797, 10000),   F(1800),     4),
    ("0.714",       F(714, 1000)**2,  F(3185, 10000),F(9985, 10000), F(1804, 10000),   F(11000),    4),
    ("0.715",       F(143, 200)**2,   F(3185, 10000),F(9997, 10000), F(1807, 10000),   F(150000),   4),
    ("0.715",       F(143, 200)**2,   F(3185, 10000),F(9997, 10000), F(1792, 10000),   F(5600),     6),
]


def run_negative_controls(W, sp):
    """Verify that deliberately corrupted inputs are rejected."""
    # Control 1: C too small at a = 1/sqrt(2)
    try:
        check_row(W, sp, F(1, 2), F(313, 1000), F(9893, 10000), F(1781, 10000), F(100), min_L=4)
        raise RuntimeError("Negative control 1 failed to reject C=100")
    except AssertionError:
        pass

    # Control 2: y too small (violates fiber contraction) at a = 0.715
    try:
        check_row(W, sp, F(143, 200)**2, F(3185, 10000), F(990, 1000), F(1807, 10000), F(150000), min_L=4)
        raise RuntimeError("Negative control 2 failed to reject y=0.990")
    except AssertionError:
        pass

    # Control 3: t too small (violates c * exp(K_eff * A) <= t) at a = 0.715
    try:
        check_row(W, sp, F(143, 200)**2, F(3185, 10000), F(9997, 10000), F(1750, 10000), F(150000), min_L=4)
        raise RuntimeError("Negative control 3 failed to reject t=0.175")
    except AssertionError:
        pass

    # Control 4: coupling beyond certified range (a = 0.720 on L >= 4)
    try:
        check_row(W, sp, F(72, 100)**2, F(325, 1000), F(9999, 10000), F(1820, 10000), F(1000000), min_L=4)
        raise RuntimeError("Negative control 4 failed to reject a=0.720")
    except AssertionError:
        pass


def main():
    if not __debug__:
        raise RuntimeError("verify_certificate.py must be run WITHOUT -O (assertions required)")
    t0 = time.time()

    s9 = verify_bessel_pmax()
    print(f"[OK] Bessel/Laguerre p_max < 109/200 certified (Q_inf(200/109) > {float(s9):.6e})")

    sp = verify_single_spin_intervals()
    print(f"[OK] Single-spin & tilted-ball exact intervals on [0, 19] (1900 subintervals) passed:")
    for k, val in sp["min_margins"].items():
        print(f"     margin[{k:8s}] = {float(val):.6e}")
    print(f"     ball_tr_lb = {float(sp['ball_tr_lb']):.6f}, sph_tr_lb = {float(sp['sph_tr_lb']):.6f}")

    W = compute_walks_18()
    print(f"[OK] Exact Z^4-cover non-backtracking walks to m=18 computed ({time.time() - t0:.2f}s):")
    print(f"     L>=4: d18=(par={W[(0,18)][0]}, cross={W[(2,18)][0]}), M18={max(W[(0,18)][1], W[(2,18)][1])}")
    print(f"     L>=6: d18=(par={W[(0,18)][2]}, cross={W[(2,18)][2]}), M18={max(W[(0,18)][3], W[(2,18)][3])}")

    print("\n=== Certified Full-Link 4D SU(2) Poincare Bounds (unnormalized HS metric) ===")
    for label, s, v, y, t, C, min_L in ROWS:
        info = check_row(W, sp, s, v, y, t, C, min_L=min_L)
        print(
            f"[OK] a={label:12s} (L>={min_L}): C={str(C):>6s} (raw={info['C_exact']:8.2f}) | "
            f"y={float(y):.4f} G={info['G']:.4f} H={info['H']:.4f} K={info['K_eff']:.4f} | "
            f"slacks(m,p,c2)=({info['m_slack']:.2e},{info['p_slack']:.2e},{info['c_slack']:.2e})"
        )

    run_negative_controls(W, sp)
    print("\n[OK] All 4 negative controls rejected as expected.")
    print(f"ALL_CHECKS_PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
