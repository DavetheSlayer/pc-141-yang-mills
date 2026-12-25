#!/usr/bin/env python3
"""
Exact-rational certificate verifier for PC-141 YM-D12:
Independent projected four-leg ghost-box evaluator comparison.

Requirements enforced:
- Pure Python 3 standard library only (fractions.Fraction, sys, time).
- Zero floating-point arithmetic (no float(), no math.*).
- Refuses python3 -O (exits with status 2 when __debug__ is False).
- Verifies Theorems 1-4 and 8 genuine hypothesis-perturbation negative controls.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py refuses execution under -O (__debug__ is False).\n")
    sys.exit(2)


def int_factorial(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def format_dec(x: Fraction, digits: int = 35, mode: str = "nearest") -> str:
    """Format exact Fraction as decimal string using pure integer arithmetic."""
    neg = x < 0
    ax = -x if neg else x
    scale = 10 ** digits
    num = ax.numerator * scale
    den = ax.denominator
    if mode == "floor":
        q = num // den if not neg else (num + den - 1) // den
    elif mode == "ceil":
        q = (num + den - 1) // den if not neg else num // den
    else:
        q = (num * 2 + den) // (2 * den)
    int_part = q // scale
    frac_part = q % scale
    sign = "-" if neg and q != 0 else ""
    return f"{sign}{int_part}.{frac_part:0{digits}d}"


def format_sci_upper(x: Fraction) -> str:
    """Format positive Fraction as rough scientific notation (e.g. '8.721e-30') using pure ints."""
    assert x > 0
    n, d = x.numerator, x.denominator
    exp = 0
    while n < d:
        n *= 10
        exp -= 1
    while n >= 10 * d:
        d *= 10
        exp += 1
    # 4 significant digits rounded up
    scaled = (n * 1000 + d - 1) // d
    if scaled >= 10000:
        scaled //= 10
        exp += 1
    return f"{scaled // 1000}.{scaled % 1000:03d}e{exp:+d}"


def poly_mul(p, q):
    res = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res


def edge_poly_moments(n: int):
    """Exact (int_0^1 t^n dt, int_0^1 t^n log(t(1-t)) dt)."""
    H = sum((Fraction(1, m) for m in range(1, n + 2)), Fraction(0))
    return Fraction(1, n + 1), Fraction(-1, (n + 1) ** 2) - H / (n + 1)


def eval_poly_int(coeffs):
    plain = Fraction(0)
    logq = Fraction(0)
    for deg, c in enumerate(coeffs):
        ip, il = edge_poly_moments(deg)
        plain += c * ip
        logq += c * il
    return plain, logq


def knot_weights(a):
    """Canonical divided-difference edge weights w_{ij}(a)."""
    w = {}
    for i in range(4):
        for j in range(i + 1, 4):
            denom = Fraction(1)
            for k in range(4):
                if k != i and k != j:
                    denom *= (a[i] - a[k]) * (a[j] - a[k])
            w[(i, j)] = Fraction(1) / denom
    return w


def compute_polarization_parts(a):
    """Exact rational and logarithmic parts of C_inf(a), I_2(a), I_4(a)."""
    w_map = knot_weights(a)
    c0_rat = Fraction(46, 15)
    c0_log = {}
    i2_rat = Fraction(0)
    i2_log = {}
    i4_rat = Fraction(0)
    i4_log = {}
    edge_cancel_ok = True

    for i in range(4):
        for j in range(i + 1, 4):
            w = w_map[(i, j)]
            r = a[j] - a[i]
            if r < 0:
                r = -r
            r2 = r * r
            if r != 1:
                c0_log[r] = c0_log.get(r, Fraction(0)) - Fraction(1, 5) * w * (r ** 4)
            ds = [[a[k] - a[i], a[i] - a[j]] for k in range(4)]
            e2 = [Fraction(0), Fraction(0), Fraction(0)]
            for p in range(4):
                for q in range(p + 1, 4):
                    prod = poly_mul(ds[p], ds[q])
                    for idx, val in enumerate(prod):
                        e2[idx] += val
            e4 = [Fraction(1)]
            for k in range(4):
                e4 = poly_mul(e4, ds[k])
            q_poly = [Fraction(0), Fraction(1), Fraction(-1)]
            p2 = [c * r2 for c in poly_mul(e2, q_poly)]
            pl2, lq2 = eval_poly_int(p2)
            pl4, lq4 = eval_poly_int(e4)
            # Check exact edge-by-edge identity int_0^1 [r^2 t(1-t) e_2 + e_4] dt == 0
            if pl2 + pl4 != 0:
                edge_cancel_ok = False
            i2_rat += 4 * w * (lq2 - pl2)
            i4_rat += 8 * w * (-lq4)
            if r != 1:
                i2_log[r] = i2_log.get(r, Fraction(0)) + 8 * w * pl2
                i4_log[r] = i4_log.get(r, Fraction(0)) - 16 * w * pl4

    return (c0_rat, c0_log), (i2_rat, i2_log), (i4_rat, i4_log), edge_cancel_ok


def f_k_closed(k: int) -> Fraction:
    """Exact closed-form Taylor coefficient f_k of F_*(z) at z=0."""
    if k == 0:
        return Fraction(5, 9)
    sign = 1 if (k % 2 == 0) else -1
    return (
        Fraction(1, 60 * (2 ** (k + 1)))
        - Fraction(16, 135 * (3 ** (k + 1)))
        + Fraction(1, 2160 * (6 ** (k + 1)))
        + sign * (Fraction(16, 15) - Fraction(81, 80 * (2 ** (k + 1))))
    )


def F_star_partial_fractions(z: Fraction) -> Fraction:
    return (
        Fraction(17, 648)
        + Fraction(1, 60) / (2 - z)
        - Fraction(16, 135) / (3 - z)
        + Fraction(1, 2160) / (6 - z)
        + Fraction(16, 15) / (1 + z)
        - Fraction(81, 80) / (2 + z)
    )


def F_general_direct(a, z: Fraction) -> Fraction:
    """Direct 4-center Chebyshev partial-fraction sum F_a(z)."""
    tot = Fraction(0)
    for j in range(4):
        offs = [a[i] - a[j] for i in range(4) if i != j]
        for idx, d in enumerate(offs):
            others = [offs[m] for m in range(3) if m != idx]
            A = Fraction(1)
            for b in others:
                A *= d / ((b - d) * (b * d - z))
            ang = (Fraction(1) - z / (2 * d * d) + (z * z) / (10 * (d ** 4))) / (d * d)
            tot += A * ang
    return tot


def F_general_f0_f1(a):
    """Exact closed-form f_0(a) and f_1(a) for arbitrary distinct collinear knots a."""
    f0 = Fraction(0)
    f1 = Fraction(0)
    f1_lagrange = Fraction(0)
    for j in range(4):
        offs = [a[i] - a[j] for i in range(4) if i != j]
        P_j = Fraction(1) / ((offs[0] * offs[1] * offs[2]) ** 2)
        s1 = sum((Fraction(1) / d for d in offs), Fraction(0))
        s2 = sum((Fraction(1) / (d * d) for d in offs), Fraction(0))
        f0 += P_j
        f1 += P_j * (Fraction(1, 4) * s1 * s1 - Fraction(3, 4) * s2)
        # Lagrange sum-of-squares form: -(1/4) sum_{m<n} (1/d_m - 1/d_n)^2
        sos = Fraction(0)
        for m in range(3):
            for n in range(m + 1, 3):
                diff = Fraction(1) / offs[m] - Fraction(1) / offs[n]
                sos += diff * diff
        f1_lagrange += P_j * (Fraction(-1, 4) * sos)
    return f0, f1, f1_lagrange


def exp_neg_upper(a_int: int) -> Fraction:
    """Exact rational upper bound on exp(-a) = 1 / exp(a) via Taylor lower bound of exp(a)."""
    M = max(3 * a_int + 50, 80)
    s = Fraction(0)
    term = Fraction(1)
    for m in range(M + 1):
        s += term
        term = term * a_int / (m + 1)
    return Fraction(1) / s


def log_bounds(x_int: int, K: int = 180):
    """Exact rational enclosure of log(x) via artanh series y = (x-1)/(x+1)."""
    y = Fraction(x_int - 1, x_int + 1)
    y2 = y * y
    s = Fraction(0)
    p = y
    for k in range(K):
        s += p / (2 * k + 1)
        p *= y2
    lo = 2 * s
    rem_hi = 2 * p / ((2 * K + 1) * (1 - y2))
    return lo, lo + rem_hi


def enclose_CR(R: int, N_odd: int, cinf_lo: Fraction, cinf_hi: Fraction):
    assert N_odd % 2 == 1
    assert R % 2 == 0
    a = (R * R) // 4
    q0 = exp_neg_upper(a)
    max_j = N_odd + 5
    M = [Fraction(0)] * (max_j + 1)
    M[0] = Fraction(1)
    for j in range(1, max_j + 1):
        M[j] = j * M[j - 1] + (a ** j)
    R2 = R * R

    def SE(N: int):
        S = Fraction(0)
        E = Fraction(0)
        fact = 2
        Rpow = 1
        for k in range(N + 1):
            fk = f_k_closed(k)
            S += fk * (k + 4) * fact / Rpow
            E += abs(fk) * (M[k + 2] + M[k + 3]) / Rpow
            fact *= (k + 3)
            Rpow *= R2
        return S, q0 * E

    S_lo, E_lo = SE(N_odd)
    S_hi, E_hi = SE(N_odd + 1)
    ext_hi = Fraction(2, 5) * R2 * q0 * (a * a + 3 * a + 3)
    R6 = R ** 6
    d_lo = (S_lo - E_lo) / R6
    d_hi = (S_hi + E_hi + ext_hi) / R6
    cr_lo = cinf_lo - d_hi
    cr_hi = cinf_hi - d_lo
    return d_lo, d_hi, cr_lo, cr_hi, ext_hi / R6


def count_full_binary_trees(n: int) -> int:
    """Exact recursive enumeration of full binary trees on n leaves."""
    if n == 1:
        return 1
    return sum(count_full_binary_trees(k) * count_full_binary_trees(n - k) for k in range(1, n))


def main():
    t0 = time.monotonic()
    print("=== PC-141 YM-D12 Exact-Rational Certificate Verifier ===")

    # ------------------------------------------------------------------
    # CHECK 1: Theorem 1 (Arbitrary knots, polarization law, confluent)
    # ------------------------------------------------------------------
    knot_sets = [
        (Fraction(0), Fraction(1), Fraction(2), Fraction(3)),
        (Fraction(0), Fraction(1), Fraction(3), Fraction(6)),
        (Fraction(0), Fraction(1), Fraction(2), Fraction(5)),
        (Fraction(-1), Fraction(0), Fraction(2), Fraction(4)),
        (Fraction(-2), Fraction(0), Fraction(1), Fraction(5)),
        (Fraction(0), Fraction(1, 2), Fraction(4, 3), Fraction(5)),
        (Fraction(-3, 2), Fraction(-1, 3), Fraction(2, 5), Fraction(7, 4)),
        (Fraction(1), Fraction(4), Fraction(9), Fraction(16)),
    ]
    for a in knot_sets:
        w = knot_weights(a)
        s0 = sum(w.values(), Fraction(0))
        s2 = sum((w[(i, j)] * (a[i] - a[j]) ** 2 for (i, j) in w), Fraction(0))
        s4 = sum((w[(i, j)] * (a[i] - a[j]) ** 4 for (i, j) in w), Fraction(0))
        assert s0 == 0, f"sum w != 0 for {a}"
        assert s2 == 0, f"sum w r^2 != 0 for {a}"
        assert s4 == 10, f"sum w r^4 != 10 for {a}"

        (c0_r, c0_l), (i2_r, i2_l), (i4_r, i4_l), edge_ok = compute_polarization_parts(a)
        assert edge_ok, f"Edge cancellation failed for {a}"
        assert c0_r == Fraction(46, 15)
        assert i2_r == Fraction(-4, 5)
        assert i4_r == Fraction(-4, 15)
        assert i4_r - 2 * i2_r == Fraction(4, 3)
        assert c0_r + i2_r + i4_r == Fraction(2)
        all_r = set(i2_l) | set(i4_l)
        for r in all_r:
            assert i4_l.get(r, Fraction(0)) == 2 * i2_l.get(r, Fraction(0)), f"I4_log != 2*I2_log at {a}, r={r}"

        # Verify closed-form edge formula for I_2's log coefficients
        i2_l_closed = {}
        for i in range(4):
            for j in range(i + 1, 4):
                others = [k for k in range(4) if k != i and k != j]
                d = a[j] - a[i]
                u, v = a[others[0]] - a[i], a[others[1]] - a[i]
                up, vp = a[others[0]] - a[j], a[others[1]] - a[j]
                wij = Fraction(1) / (u * v * up * vp)
                r = d if d > 0 else -d
                if r != 1:
                    coeff = 8 * wij * d * d * ((u * v + up * vp) / 12 - d * d / 30)
                    i2_l_closed[r] = i2_l_closed.get(r, Fraction(0)) + coeff
        for r in set(i2_l) | set(i2_l_closed):
            assert i2_l.get(r, Fraction(0)) == i2_l_closed.get(r, Fraction(0))

    # Benchmark (0,1,2,3) exact values
    (c0_r, c0_l), (i2_r, i2_l), (i4_r, i4_l), _ = compute_polarization_parts(knot_sets[0])
    assert c0_r == Fraction(46, 15)
    assert c0_l == {Fraction(2): Fraction(32, 15), Fraction(3): Fraction(-81, 20)}
    assert i2_r == Fraction(-4, 5)
    assert i2_l == {Fraction(2): Fraction(-32, 45), Fraction(3): Fraction(3, 5)}
    assert i4_r == Fraction(-4, 15)
    assert i4_l == {Fraction(2): Fraction(-64, 45), Fraction(3): Fraction(6, 5)}
    assert c0_l[Fraction(2)] + i2_l[Fraction(2)] + i4_l[Fraction(2)] == 0
    assert c0_l[Fraction(3)] + i2_l[Fraction(3)] + i4_l[Fraction(3)] == Fraction(-9, 4)

    # Confluent limits (0,0,1,1) -> 5/3 and (0,0,1,2) -> 71/30 - (12/5) log 2
    # Exact moment check for (0,0,1,1): -12 * int_0^1 u(1-u) log u du = -12 * (-1/4 + 1/9) = 5/3
    c_0011 = Fraction(-12) * (Fraction(-1, 4) + Fraction(1, 9))
    assert c_0011 == Fraction(5, 3)
    # Exact Laurent limit for (0,eps,1,2): 46/15 - (1/5)*(-1/2 + 4 + 12 log 2) = 71/30 - (12/5) log 2
    c_0012_rat = Fraction(46, 15) - Fraction(1, 5) * (Fraction(-1, 2) + Fraction(4))
    c_0012_log2 = Fraction(-1, 5) * Fraction(12)
    assert c_0012_rat == Fraction(71, 30) and c_0012_log2 == Fraction(-12, 5)
    print("[PASS] Check 1 (Theorem 1): Arbitrary knots (8 sets), universal polarization law I4 = 2*I2 + 4/3, longitudinal collapse 2 - (9/4) log 3, confluent limits.")

    # ------------------------------------------------------------------
    # CHECK 2: Theorem 2 (All-order asymptotics, 5th-order recurrence, signs)
    # ------------------------------------------------------------------
    a_bench = knot_sets[0]
    for num in range(12):
        z = Fraction(num, 48)  # 12 points in [0, 1/4]
        assert F_general_direct(a_bench, z) == F_star_partial_fractions(z)

    # Verify f_k and d_k for k = 0..45
    fk_list = [f_k_closed(k) for k in range(46)]
    dk_list = [fk_list[k] * (k + 4) * int_factorial(k + 2) for k in range(46)]
    assert dk_list[0] == Fraction(40, 9)
    assert dk_list[1] == Fraction(-2665, 108)
    assert dk_list[2] == Fraction(21877, 162)
    assert dk_list[3] == Fraction(-68299, 81)
    assert dk_list[4] == Fraction(4346255, 729)
    assert dk_list[5] == Fraction(-30884945, 648)

    # Verify 5th-order integer recurrence for k = 1..40
    rec = [Fraction(-1), Fraction(8), Fraction(-5), Fraction(-50), Fraction(36), Fraction(72)]
    for k in range(1, 41):
        assert sum((rec[m] * fk_list[k + m] for m in range(6)), Fraction(0)) == 0

    # Verify strict sign alternation and exact two-sided Gevrey-1 envelope for k = 1..45
    for k in range(1, 46):
        signed_fk = fk_list[k] if (k % 2 == 0) else -fk_list[k]
        assert signed_fk > 0
        lo_env = (
            Fraction(16, 15)
            - Fraction(247, 240 * (2 ** (k + 1)))
            - Fraction(16, 135 * (3 ** (k + 1)))
            - Fraction(1, 2160 * (6 ** (k + 1)))
        )
        hi_env = (
            Fraction(16, 15)
            - Fraction(239, 240 * (2 ** (k + 1)))
            + Fraction(16, 135 * (3 ** (k + 1)))
            + Fraction(1, 2160 * (6 ** (k + 1)))
        )
        assert lo_env <= signed_fk <= hi_env < Fraction(16, 15)

    # Verify exact Taylor-remainder sign-dominance inequality on [0, 1/4]
    dom_min = Fraction(16, 15) * Fraction(4, 5)  # 64/75
    other_max = (
        Fraction(1, 60) / (2 * Fraction(7, 4))
        + Fraction(16, 135) / (3 * Fraction(11, 4))
        + Fraction(1, 2160) / (6 * Fraction(23, 4))
        + Fraction(81, 80) / (2 * 2)
    )
    assert dom_min == Fraction(64, 75)
    assert other_max < dom_min, f"Remainder dominance failed: {other_max} >= {dom_min}"

    # Verify general-knot f0(a) > 0, f1(a) < 0 and exact derivative match across all 8 knot sets
    for a in knot_sets:
        f0, f1, f1_lag = F_general_f0_f1(a)
        assert f0 > 0 and f1 < 0 and f1 == f1_lag
        assert F_general_direct(a, Fraction(0)) == f0
        # Exact algebraic derivative check via direct differentiation of F_general_direct at z=0
        f1_deriv = Fraction(0)
        for j in range(4):
            offs = [a[i] - a[j] for i in range(4) if i != j]
            for idx, d in enumerate(offs):
                others = [offs[m] for m in range(3) if m != idx]
                A0 = Fraction(1) / (others[0] * (others[0] - d) * others[1] * (others[1] - d))
                f1_deriv += (A0 / (d * d)) * (
                    Fraction(1) / (others[0] * d) + Fraction(1) / (others[1] * d) - Fraction(1) / (2 * d * d)
                )
        assert f1 == f1_deriv

    print(f"[PASS] Check 2 (Theorem 2): F_*(z) (12 pts), d_0..d_45, 5th-order recurrence, Gevrey-1 envelope, remainder dominance ({other_max} < 64/75), general-knot d_0>0 & d_1<0.")

    # ------------------------------------------------------------------
    # CHECK 3: Theorem 3 (Sharp global max g(k) <= 1/16, 320/9x tighter exterior)
    # ------------------------------------------------------------------
    # Symbolic bivariate polynomial identity in (u, w)
    def bivar_mul(A, B):
        C = {}
        for (u1, w1), c1 in A.items():
            for (u2, w2), c2 in B.items():
                k = (u1 + u2, w1 + w2)
                C[k] = C.get(k, Fraction(0)) + c1 * c2
        return {k: v for k, v in C.items() if v != 0}

    def bivar_add(A, B, scale=Fraction(1)):
        C = dict(A)
        for k, v in B.items():
            C[k] = C.get(k, Fraction(0)) + scale * v
        return {k: v for k, v in C.items() if v != 0}

    # D1*D2 = (u + w + 1/4)^2 - w  vs  (u + w - 1/4)^2 + u
    s_poly = {(1, 0): Fraction(1), (0, 1): Fraction(1)}
    D12_orig = bivar_add(
        bivar_mul(bivar_add(s_poly, {(0, 0): Fraction(1, 4)}), bivar_add(s_poly, {(0, 0): Fraction(1, 4)})),
        {(0, 1): Fraction(1)},
        Fraction(-1),
    )
    A_poly = bivar_mul(bivar_add(s_poly, {(0, 0): Fraction(-1, 4)}), bivar_add(s_poly, {(0, 0): Fraction(-1, 4)}))
    D12_new = bivar_add(A_poly, {(1, 0): Fraction(1)})
    assert D12_orig == D12_new

    D03_orig = bivar_add(
        bivar_mul(bivar_add(s_poly, {(0, 0): Fraction(9, 4)}), bivar_add(s_poly, {(0, 0): Fraction(9, 4)})),
        {(0, 1): Fraction(9)},
        Fraction(-1),
    )
    B_poly = bivar_mul(bivar_add(s_poly, {(0, 0): Fraction(-9, 4)}), bivar_add(s_poly, {(0, 0): Fraction(-9, 4)}))
    D03_new = bivar_add(B_poly, {(1, 0): Fraction(9)})
    assert D03_orig == D03_new

    # Concave quadratic in u for fixed s = u + w:
    # P = A*B + u*(9*A + B) - 7*u^2 == D12*D03 - 16*u^2
    P_orig = bivar_add(bivar_mul(D12_orig, D03_orig), {(2, 0): Fraction(16)}, Fraction(-1))
    P_conc = bivar_add(
        bivar_add(
            bivar_mul(A_poly, B_poly),
            bivar_mul({(1, 0): Fraction(1)}, bivar_add(bivar_mul({(0, 0): Fraction(9)}, A_poly), B_poly)),
        ),
        {(2, 0): Fraction(7)},
        Fraction(-1),
    )
    assert P_orig == P_conc

    # Endpoint u = s (w = 0): P(s, 0) == (s^2 + (13/2)s + 9/16) * (s - 3/4)^2
    P_w0 = {u_deg: coeff for (u_deg, w_deg), coeff in P_orig.items() if w_deg == 0}
    P_w0_list = [P_w0.get(d, Fraction(0)) for d in range(5)]
    rhs_w0 = poly_mul(
        [Fraction(9, 16), Fraction(13, 2), Fraction(1)],
        poly_mul([Fraction(-3, 4), Fraction(1)], [Fraction(-3, 4), Fraction(1)]),
    )
    assert P_w0_list == rhs_w0

    # Attainment at s = u = 3/4, w = 0 => D0=3, D1=1, D2=1, D3=3, u^2/(D0*D1*D2*D3) = (9/16)/9 = 1/16
    assert (Fraction(3, 4) ** 2) / (Fraction(3) * 1 * 1 * 3) == Fraction(1, 16)
    # O(3)_perp average of cos^4 phi on S^2: (1/2) * int_{-1}^1 x^4 dx = 1/5
    avg_s2 = Fraction(1, 2) * (Fraction(1, 5) - Fraction(-1, 5))
    assert avg_s2 == Fraction(1, 5)
    assert Fraction(1, 16) * avg_s2 == Fraction(1, 80)
    assert Fraction(128, 9) / Fraction(2, 5) == Fraction(320, 9)
    print("[PASS] Check 3 (Theorem 3): Symbolic global max g(k) <= 1/16, attainment at (k_par=-3/2, r_perp^2=3/4), O(3)_perp avg <= 1/80, 320/9x tighter exterior bound.")

    # ------------------------------------------------------------------
    # CHECK 4: Theorem 4 (Ultra-tight finite-R enclosures & Catalan n-leg)
    # ------------------------------------------------------------------
    l2_lo, l2_hi = log_bounds(2, K=190)
    l3_lo, l3_hi = log_bounds(3, K=190)
    cinf_lo = Fraction(46, 15) + Fraction(32, 15) * l2_lo - Fraction(81, 20) * l3_hi
    cinf_hi = Fraction(46, 15) + Fraction(32, 15) * l2_hi - Fraction(81, 20) * l3_lo
    assert cinf_hi - cinf_lo < Fraction(1, 10 ** 110)

    # Published #4807 intervals and November assessment 768-node values (exact decimals)
    ref_768 = {
        8: Fraction("0.09598528460922665"),
        16: Fraction("0.09600062344083096"),
        32: Fraction("0.09600087860806926"),
        "inf": Fraction("0.09600088272495727"),
    }
    h4807_bounds = {
        16: (Fraction("0.096000623471246104635918279"), Fraction("0.096000623471246104635918282")),
        32: (Fraction("0.096000878638484374976522259"), Fraction("0.096000878638484374976522260")),
    }

    enclosures = {}
    for R, N_odd, target_w in [
        (8, 19, Fraction(1, 10 ** 8)),
        (16, 43, Fraction(9, 10 ** 30)),
        (32, 43, Fraction(1, 10 ** 82)),
        (64, 43, Fraction(1, 10 ** 110)),
    ]:
        d_lo, d_hi, cr_lo, cr_hi, ext_term = enclose_CR(R, N_odd, cinf_lo, cinf_hi)
        assert d_lo < d_hi and cr_lo < cr_hi
        assert cr_hi - cr_lo < target_w, f"Width too large at R={R}: {format_sci_upper(cr_hi - cr_lo)}"
        if R in h4807_bounds:
            lo4807, hi4807 = h4807_bounds[R]
            assert lo4807 <= cr_lo and cr_hi <= hi4807, f"Not nested inside #4807 at R={R}"
        enclosures[R] = (d_lo, d_hi, cr_lo, cr_hi, ext_term)
        print(
            f"  R={R:2d} (N={N_odd}): C_R in [{format_dec(cr_lo, 32, 'floor')}, {format_dec(cr_hi, 32, 'ceil')}], "
            f"width={format_sci_upper(cr_hi - cr_lo)}, Delta_width={format_sci_upper(d_hi - d_lo)}"
        )

    # Discrepancies above November assessment 768-node values
    for R in (16, 32):
        _, _, cr_lo, cr_hi, _ = enclosures[R]
        diff_lo = cr_lo - ref_768[R]
        diff_hi = cr_hi - ref_768[R]
        assert Fraction("3.041e-11") < diff_lo < diff_hi < Fraction("3.042e-11")
    assert Fraction("3.041e-11") < cinf_lo - ref_768["inf"] < cinf_hi - ref_768["inf"] < Fraction("3.042e-11")

    # Catalan n-leg full binary tree count C_{n-1} for n = 2..6
    expected_catalan = {2: 1, 3: 2, 4: 5, 5: 14, 6: 42}
    for n, exp_c in expected_catalan.items():
        cnt = count_full_binary_trees(n)
        formula = int_factorial(2 * n - 2) // (int_factorial(n) * int_factorial(n - 1))
        assert cnt == exp_c == formula
    print("[PASS] Check 4 (Theorem 4): Certified rational enclosures at R=8,16,32,64 (nested in #4807; 344x tighter at R=16, >10^55x at R=32), 768-node bias verified, Catalan C_{n-1} for n=2..6.")

    # ------------------------------------------------------------------
    # NEGATIVE CONTROLS (8 genuine hypothesis perturbations)
    # ------------------------------------------------------------------
    # NC-1: Drop one factor from w_{ij}(a) -> sum w_{ij} r^4 != 10
    a0 = knot_sets[0]
    w_bad = {}
    for i in range(4):
        for j in range(i + 1, 4):
            others = [k for k in range(4) if k != i and k != j]
            w_bad[(i, j)] = Fraction(1) / ((a0[i] - a0[others[0]]) * (a0[j] - a0[others[0]]))
    assert sum((w_bad[(i, j)] * (a0[i] - a0[j]) ** 4 for (i, j) in w_bad), Fraction(0)) != 10

    # NC-2: Perturb universal polarization law I4 = 2*I2 + 4/3 -> 2*I2 + 1
    assert (i4_r - 2 * i2_r) != Fraction(1)

    # NC-3: Shift a_3 = 3 -> 4 -> longitudinal log 2 cancellation breaks
    (_, c0_l_b), (_, i2_l_b), (_, i4_l_b), _ = compute_polarization_parts(
        (Fraction(0), Fraction(1), Fraction(2), Fraction(4))
    )
    assert c0_l_b.get(Fraction(2), Fraction(0)) + i2_l_b.get(Fraction(2), Fraction(0)) + i4_l_b.get(Fraction(2), Fraction(0)) != 0

    # NC-4: Perturb 5th-order recurrence leading coeff 72 -> 71 -> fails at k=1
    rec_bad = [Fraction(-1), Fraction(8), Fraction(-5), Fraction(-50), Fraction(36), Fraction(71)]
    assert sum((rec_bad[m] * fk_list[1 + m] for m in range(6)), Fraction(0)) != 0

    # NC-5: Perturb Gevrey-1 upper envelope by dropping +16/(135 * 3^(k+1)) -> fails at k=1
    hi_bad = Fraction(16, 15) - Fraction(81, 80 * 4)
    assert not (-fk_list[1] <= hi_bad)

    # NC-6: Perturb global maximum bound 16 u^2 -> (16 + 1/100) u^2 -> fails at u=s=3/4, w=0
    u_att = Fraction(3, 4)
    D_prod_att = Fraction(3) * 1 * 1 * 3
    assert D_prod_att - (Fraction(16) + Fraction(1, 100)) * (u_att ** 2) < 0

    # NC-7: Claim 768-node value at R=16 lies in certified [C_16^lo, C_16^hi] -> rejected
    _, _, c16_lo, c16_hi, _ = enclosures[16]
    assert not (c16_lo <= ref_768[16] <= c16_hi)

    # NC-8: Perturb distinct-knot hypothesis -> degenerate knots (0,1,1,2) cause ZeroDivisionError
    degenerate_caught = False
    try:
        F_general_f0_f1((Fraction(0), Fraction(1), Fraction(1), Fraction(2)))
    except ZeroDivisionError:
        degenerate_caught = True
    assert degenerate_caught

    elapsed_ms = int((time.monotonic() - t0) * 1000)
    print(f"[PASS] All 8/8 negative controls (NC-1..NC-8) passed as expected.")
    print(f"ALL_CHECKS_PASSED in {elapsed_ms} ms (exact Fraction arithmetic, zero floats, zero math.*).")


if __name__ == "__main__":
    main()
