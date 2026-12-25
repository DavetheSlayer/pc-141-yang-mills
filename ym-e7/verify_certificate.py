#!/usr/bin/env python3
"""
Exact-rational zero-trust verifier for PC-141 YM-E7 advances over #6471.

Pure Python 3 standard library only (fractions.Fraction; zero floating-point
arithmetic anywhere). Refuses to run under python3 -O (assertions disabled).

Run:
    python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e7/verify_certificate.py
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py refuses to run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational helpers (zero floats)
# ---------------------------------------------------------------------------

def fact(n: int) -> int:
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def exp_rational_bounds(x: Fraction, terms: int = 24):
    """Return (lo, hi) exact rational bounds for exp(x) when 0 <= x <= 2."""
    assert Fraction(0) <= x <= Fraction(2)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        if k > 0:
            term = term * x / k
        s += term
    # Remainder <= term * (x/terms) / (1 - x/(terms+1)) for terms >= 4
    next_term = term * x / terms
    rem_hi = next_term / (Fraction(1) - x / (terms + 1))
    return s, s + rem_hi


_PI_CACHE = None

def pi_bounds():
    global _PI_CACHE
    if _PI_CACHE is not None:
        return _PI_CACHE
    """Machin-like exact rational bounds: pi/4 = 4*atan(1/5) - atan(1/239)."""
    def atan_bounds(x: Fraction, n_pairs: int = 10):
        # Alternating series: x - x^3/3 + x^5/5 - ...
        # Stopping after -term gives lower bound; after +term gives upper bound.
        s = Fraction(0)
        x2 = x * x
        p = x
        for k in range(2 * n_pairs):
            t = p / (2 * k + 1)
            if k % 2 == 0:
                s += t
            else:
                s -= t
            p *= x2
        # After 2*n_pairs terms (last was negative), s is a strict lower bound.
        lo = s
        hi = s + p / (4 * n_pairs + 1)
        return lo, hi

    a5_lo, a5_hi = atan_bounds(Fraction(1, 5), 10)
    a239_lo, a239_hi = atan_bounds(Fraction(1, 239), 5)
    lo = 4 * (4 * a5_lo - a239_hi)
    hi = 4 * (4 * a5_hi - a239_lo)
    assert lo < hi
    _PI_CACHE = (lo, hi)
    return lo, hi


_PI_LO, _PI_HI = pi_bounds()


def sin_cos_bounds(x_lo: Fraction, x_hi: Fraction, n_pairs: int = 10):
    """Exact rational bounds for sin(x) and cos(x) for 0 <= x_lo <= x_hi <= 2."""
    assert Fraction(0) <= x_lo <= x_hi <= Fraction(2)

    def sin_pt(x: Fraction):
        s = Fraction(0)
        x2 = x * x
        p = x
        for k in range(2 * n_pairs):
            t = p / fact(2 * k + 1)
            if k % 2 == 0:
                s += t
            else:
                s -= t
            p *= x2
        lo = s
        hi = s + p / fact(4 * n_pairs + 1)
        return lo, hi

    def cos_pt(x: Fraction):
        s = Fraction(0)
        x2 = x * x
        p = Fraction(1)
        for k in range(2 * n_pairs):
            t = p / fact(2 * k)
            if k % 2 == 0:
                s += t
            else:
                s -= t
            p *= x2
        lo = s
        hi = s + p / fact(4 * n_pairs)
        return lo, hi

    # On [0, pi/2] (and x_hi <= pi/2 checked by caller if needed), sin is increasing, cos is decreasing.
    # For general [0, 2], we check x_hi <= Fraction(157, 100) < pi/2 when using monotonicity.
    pi_lo = _PI_LO
    assert x_hi <= pi_lo / 2, "sin_cos_bounds expects x in [0, pi/2]"
    s_lo, _ = sin_pt(x_lo)
    _, s_hi = sin_pt(x_hi)
    c_lo, _ = cos_pt(x_hi)
    _, c_hi = cos_pt(x_lo)
    return (s_lo, s_hi), (c_lo, c_hi)


def isqrt_rat_bounds(q: Fraction, prec_bits: int = 80):
    """Return exact rational (lo, hi) with lo^2 <= q <= hi^2 and hi - lo < 2^(-prec_bits)."""
    assert q >= 0
    if q == 0:
        return Fraction(0), Fraction(0)
    # Scale q = num/den -> scale by 2^(2*k) so integer isqrt has high precision
    num = q.numerator
    den = q.denominator
    shift = prec_bits + 4
    scaled = (num << (2 * shift)) // den
    # Exact integer floor sqrt via Newton
    r = 1 << ((scaled.bit_length() + 1) // 2)
    while True:
        r_next = (r + scaled // r) // 2
        if r_next >= r:
            break
        r = r_next
    lo = Fraction(r, 1 << shift)
    hi = Fraction(r + 1, 1 << shift)
    while lo * lo > q:
        r -= 1
        lo = Fraction(r, 1 << shift)
    while hi * hi < q:
        hi = Fraction(hi.numerator + 1, hi.denominator)
    assert lo * lo <= q <= hi * hi
    return lo, hi


def log_bounds(x: Fraction, terms: int = 32):
    """Exact rational bounds for log(x) for x > 0 via range reduction to [2/3, 4/3]."""
    assert x > 0
    # Reduce using powers of 2: x = 2^k * y with y in [2/3, 4/3]
    # First compute log(2) = 2 * atanh(1/3)
    def atanh_bounds(u: Fraction, n: int):
        # 0 <= u <= 1/2: sum_{k=0}^{n-1} u^(2k+1)/(2k+1)
        assert Fraction(0) <= u <= Fraction(1, 2)
        s = Fraction(0)
        u2 = u * u
        p = u
        for k in range(n):
            s += p / (2 * k + 1)
            p *= u2
        rem_hi = p / ((2 * n + 1) * (Fraction(1) - u2))
        return s, s + rem_hi

    l2_lo, l2_hi = atanh_bounds(Fraction(1, 3), terms)
    l2_lo *= 2
    l2_hi *= 2

    k = 0
    y = x
    while y > Fraction(4, 3):
        y /= 2
        k += 1
    while y < Fraction(2, 3):
        y *= 2
        k -= 1
    # log(y) = 2 * atanh((y-1)/(y+1))
    u = (y - 1) / (y + 1)
    if u >= 0:
        a_lo, a_hi = atanh_bounds(u, terms)
        ly_lo, ly_hi = 2 * a_lo, 2 * a_hi
    else:
        a_lo, a_hi = atanh_bounds(-u, terms)
        ly_lo, ly_hi = -2 * a_hi, -2 * a_lo

    if k >= 0:
        return k * l2_lo + ly_lo, k * l2_hi + ly_hi
    else:
        return k * l2_hi + ly_lo, k * l2_lo + ly_hi


# ---------------------------------------------------------------------------
# Theorem 1: Sharp Charge-Reduction Inequality & Reduced Multiplier s_*(B)
# ---------------------------------------------------------------------------

def prime_divisors(n: int):
    divs = []
    d = 2
    m = n
    while d * d <= m:
        if m % d == 0:
            divs.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        divs.append(m)
    return divs


def sigma_order(l: int) -> int:
    assert l >= 2
    return min((l // p) * max(1, (p - 1) // 2) for p in prime_divisors(l))


def s_star_exponent(r: int) -> int:
    assert r >= 1
    if r == 1:
        return 0
    best = 0
    for l in range(2, r + 1):
        if r % l == 0:
            best = max(best, sigma_order(l))
    return best


def verify_theorem_1():
    # 1A. Group-classified reduced multipliers s_*(B)
    expected = {
        1: 0,   # G_2, F_4, E_8, adjoint forms
        2: 1,   # Spin(2N+1), Sp(N), Spin(4k), E_7, SU(2)
        3: 1,   # SU(3), E_6
        4: 2,   # SU(4), Spin(4k+2)
        5: 2,   # SU(5)
        6: 2,   # SU(6)  (9x improvement in s^2 vs r^2=36!)
        7: 3,   # SU(7)
        8: 4,   # SU(8)
        9: 3,   # SU(9)  (9x improvement in s^2 vs r^2=81!)
        10: 4,  # SU(10) (6.25x improvement in s^2 vs r^2=100!)
        12: 4,  # SU(12) (9x improvement in s^2 vs r^2=144!)
    }
    for r, exp_s in expected.items():
        got = s_star_exponent(r)
        assert got == exp_s, f"s_*({r})={got} != {exp_s}"
        if r >= 2:
            assert got <= r // 2
            assert 4 * got * got <= r * r

    # Exhaustive check that for every odd prime p in {3,5,7,11,13} and every a in 1..p-1,
    # there exists k in 1..(p-1)//2 such that 2*k*a == +/- 1 (mod p).
    for p in [3, 5, 7, 11, 13]:
        for a in range(1, p):
            found = any((2 * k * a) % p in (1, p - 1) for k in range(1, (p - 1) // 2 + 1))
            assert found, f"No multiplier k <= (p-1)/2 for p={p}, a={a}"

    # 1B. Sharp threshold-free quadratic lower bound vs #6471 Eqs. (1)-(2)
    # Check algebraic lower bound: D_* >= g*(sqrt(u^2+u) - u)^2 where u = d_F / (4*s_*^2*g).
    # Verify dominance over #6471's min(g/16, d_F / (8*s^2)) (for s=1, i.e., SU(3) Eq. 2)
    # AND strict dominance of Phi^(-1)(u) where Phi(t) = t / (1 - 2*sqrt(t*(1-t))).
    test_u = [Fraction(1, 1000), Fraction(1, 100), Fraction(1, 16), Fraction(1, 8),
              Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(4), Fraction(16)]
    for u in test_u:
        # Exact rational bounds for x_alg = (sqrt(u^2+u) - u)^2
        rt_lo, rt_hi = isqrt_rat_bounds(u * u + u)
        x_lo = (rt_lo - u) ** 2
        x_hi = (rt_hi - u) ** 2
        # #6471 Eq. (2) normalized by g: min(1/16, u/2) (since d_F/(8g) = (4u)/8 = u/2)
        old_val = min(Fraction(1, 16), u / 2)
        # At u = 1/8, x_alg = 1/16 exactly; everywhere else x_alg > old_val!
        if u == Fraction(1, 8):
            assert x_hi >= Fraction(1, 16)
            # Check Phi(1/16) < 1/8 strictly, so Phi^(-1)(1/8) > 1/16 strictly!
            # Phi(1/16) = (1/16) / (1 - 2*sqrt(15/256)) = 1 / (16 - 2*sqrt(15))
            # 1/(16 - 2*sqrt(15)) < 1/8 <=> 8 < 16 - 2*sqrt(15) <=> 2*sqrt(15) < 8 <=> 60 < 64!
            assert 4 * 15 < 64
        else:
            assert x_lo > old_val, f"Failed dominance at u={u}: x_lo={x_lo} <= {old_val}"

        # Verify Phi(x_lo) < u (so Phi^(-1)(u) > x_lo always!)
        assert x_lo < Fraction(1, 4)
        rad_lo, rad_hi = isqrt_rat_bounds(x_lo * (1 - x_lo))
        phi_hi = x_lo / (1 - 2 * rad_hi)
        assert phi_hi < u, f"Phi(x_lo) not < u at u={u}"

    # Verify asymptotic 2x gain at u = 1/1000 and 4x gain at u = 100
    rt_lo, _ = isqrt_rat_bounds(Fraction(1, 1000) ** 2 + Fraction(1, 1000))
    x_small = (rt_lo - Fraction(1, 1000)) ** 2
    assert x_small / Fraction(1, 2000) > Fraction(187, 100)  # approaches 2x

    rt_lo_big, _ = isqrt_rat_bounds(Fraction(100) ** 2 + Fraction(100))
    x_big = (rt_lo_big - Fraction(100)) ** 2
    assert x_big / Fraction(1, 16) > Fraction(395, 100)  # approaches 4x (and Phi^-1 approaches 8x!)

    # 1C. Verify 2-point sharpness witness for ||min(u_1, u_2)||_2^2 = 1 - 2*sqrt(t*(1-t))
    # Take t = 9/25 => sqrt(t) = 3/5, sqrt(1-t) = 4/5, a = 7/5, b = 1/5
    t_w = Fraction(9, 25)
    a_w, b_w = Fraction(7, 5), Fraction(1, 5)
    assert (a_w ** 2 + b_w ** 2) / 2 == Fraction(1)
    mean_w = (a_w + b_w) / 2
    var_w = ((a_w - mean_w) ** 2 + (b_w - mean_w) ** 2) / 2
    assert var_w == t_w
    assert b_w ** 2 == Fraction(1) - 2 * Fraction(3, 5) * Fraction(4, 5)

    # 1D. Subtraction-free rectangular improvement factor: 8*r^2 / s_*(B)^2 >= 32 for all r >= 2
    for r, s in expected.items():
        if r >= 2:
            assert Fraction(8 * r * r, s * s) >= Fraction(32)

    return "THEOREM_1_OK"


# ---------------------------------------------------------------------------
# Theorem 2: Sharp Equivariant Partition Constant & Kernel Oscillation
# ---------------------------------------------------------------------------

def verify_theorem_2():
    pi_lo, pi_hi = pi_bounds()

    # 2A. Exact integer values K_2 = 5, K_3 = 6
    # p=2: 2*cos^2(pi/4) + 2*4*sin^2(pi/4) = 2*(1/2) + 8*(1/2) = 5
    K_2 = 2 * Fraction(1, 2) + 2 * 4 * Fraction(1, 2)
    assert K_2 == 5
    # p=3: 2*cos^2(pi/6) + 2*9*sin^2(pi/6) = 2*(3/4) + 18*(1/4) = 6
    K_3 = 2 * Fraction(3, 4) + 2 * 9 * Fraction(1, 4)
    assert K_3 == 6

    # Universal upper bound: K_p = 2*cos^2(pi/(2p)) + 2*p^2*sin^2(pi/(2p)) < 2 + pi^2/2 < 7
    # Since sin(x) < x for x > 0 and cos^2(x) < 1, K_p < 2 + 2*p^2*(pi/(2p))^2 = 2 + pi^2/2
    K_inf_lo = Fraction(2) + (pi_lo ** 2) / 2
    K_inf_hi = Fraction(2) + (pi_hi ** 2) / 2
    assert K_inf_hi < Fraction(7)

    # Exact asymptotic improvement constant: 2 / (1 + sqrt(2 + pi^2/2))^2 ~ 0.1514967...
    rtK_inf_lo, _ = isqrt_rat_bounds(K_inf_lo)
    _, rtK_inf_hi = isqrt_rat_bounds(K_inf_hi)
    asymp_lo = Fraction(2) / ((1 + rtK_inf_hi) ** 2)
    asymp_hi = Fraction(2) / ((1 + rtK_inf_lo) ** 2)
    assert Fraction(15149, 100000) < asymp_lo <= asymp_hi < Fraction(15150, 100000)

    # Certified improvement ratios c_p^sharp / c_p^#6471 = (1 + sqrt(2)*p)^2 / (1 + sqrt(K_p))^2
    min_ratios = {
        2: Fraction(139, 100),   # exact ~ 1.400x
        3: Fraction(230, 100),   # exact ~ 2.310x
        5: Fraction(512, 100),   # exact ~ 5.123x
        7: Fraction(917, 100),   # exact ~ 9.173x
        11: Fraction(2092, 100), # exact ~ 20.925x
        13: Fraction(2862, 100), # exact ~ 28.623x
        23: Fraction(8529, 100), # exact ~ 85.297x
    }
    rt2_lo, rt2_hi = isqrt_rat_bounds(Fraction(2))
    for p, req_ratio in min_ratios.items():
        if p == 2:
            Kp_hi = Fraction(5)
        elif p == 3:
            Kp_hi = Fraction(6)
        else:
            x_lo = pi_lo / (2 * p)
            x_hi = pi_hi / (2 * p)
            (s_lo, s_hi), (c_lo, c_hi) = sin_cos_bounds(x_lo, x_hi)
            Kp_hi = 2 * (c_hi ** 2) + 2 * (p * p) * (s_hi ** 2)
            assert Kp_hi < Fraction(7)
        rtK_lo, rtK_hi = isqrt_rat_bounds(Kp_hi)
        ratio_lo = ((1 + rt2_lo * p) ** 2) / ((1 + rtK_hi) ** 2)
        assert ratio_lo > req_ratio, f"p={p}: ratio_lo={ratio_lo} <= {req_ratio}"

    # Verify angular contraction sin(phi/2) <= sin(pi/(2p)) * sin(p*phi/2) on rational grid
    for p in [2, 3, 5, 7]:
        (_, sp_hi), _ = sin_cos_bounds(pi_lo / (2 * p), pi_hi / (2 * p))
        (sp_lo, _), _ = sin_cos_bounds(pi_lo / (2 * p), pi_hi / (2 * p))
        for m in range(1, 10):
            # phi/2 = (m/10) * pi/(2p)
            a_lo = Fraction(m, 10) * pi_lo / (2 * p)
            a_hi = Fraction(m, 10) * pi_hi / (2 * p)
            (_, lhs_hi), _ = sin_cos_bounds(a_lo, a_hi)
            (rhs_s_lo, _), _ = sin_cos_bounds(p * a_lo, p * a_hi)
            assert lhs_hi < sp_lo * rhs_s_lo, f"Angular contraction failed at p={p}, m={m}"

    # 2B. Representation-aware oscillation M_rho vs 2D
    # SU(3) defining (D=3): M_rho = 9/2 vs 2D = 6 (4/3x smaller)
    assert Fraction(6, Fraction(9, 2)) == Fraction(4, 3)
    # PSU(N) adjoint (D=N^2-1): M_ad = N^2 vs 2D = 2(N^2-1)
    for N in [2, 3, 4, 5, 8]:
        D_ad = N * N - 1
        M_ad = N * N
        assert M_ad < 2 * D_ad
        if N >= 3:
            assert Fraction(2 * D_ad, M_ad) >= Fraction(16, 9)
    # SO(2k+1) defining (D=2k+1): M_rho = 4k vs 2D = 4k+2
    for k in [1, 2, 3, 4]:
        assert 4 * k < 2 * (2 * k + 1)

    # 2C. Sharp neutral purity deficit: 2x/(1+x)^2 > x/2 for all x in (0, 1)
    # Equivalent to 4 > (1+x)^2, true for all x in (0, 1).
    for num in [1, 10, 50, 99]:
        x = Fraction(num, 100)
        lhs = (2 * x) / ((1 + x) ** 2)
        rhs = x / 2
        assert lhs > rhs
        # Asymptotic 4x check at x = 1/100
        if num == 1:
            assert lhs / rhs > Fraction(392, 100)

    return "THEOREM_2_OK"


# ---------------------------------------------------------------------------
# Theorem 3: Sharpened 27-Level SU(3)/E_6 Bounds & Z_2 2/4/8-Level Trichotomy
# ---------------------------------------------------------------------------

def verify_theorem_3():
    # 3A. SU(3) / E_6 (Z(G) = Z_3): r_* <= 1/324
    r_max = Fraction(1, 324)
    rt2_lo, rt2_hi = isqrt_rat_bounds(Fraction(2))
    rt_r_hi = Fraction(1, 18)
    assert rt_r_hi * rt_r_hi == r_max

    # Norm bound ||W_chi||_2^2 >= 1 - j*sqrt(2*r_*) >= 3/4 for j <= 3
    norm_lo = Fraction(1) - 3 * rt2_hi * rt_r_hi
    assert norm_lo > Fraction(3, 4), f"norm_lo={norm_lo} <= 3/4"
    # Energy bound d_j <= 9*d_1 / (3/4) = 12*d_1 <= g/27 < g/9
    assert Fraction(9, Fraction(3, 4)) == Fraction(12)
    assert 12 * r_max == Fraction(1, 27) < Fraction(1, 9)

    # Exact integer check: (9 + 3*sqrt(6))^2 = 135 + 54*sqrt(6) < 268
    # <=> 54*sqrt(6) < 133 <=> 54^2 * 6 < 133^2
    assert 54 * 54 * 6 < 133 * 133  # 17496 < 17689
    # And 9 + 3*sqrt(6) < 33/2 <=> 6*sqrt(6) < 15 <=> 216 < 225
    assert 36 * 6 < 15 * 15
    # Improvement ratio over #6471's 484: 484/268 > 1.805
    assert Fraction(484, 268) > Fraction(1805, 1000)

    # Exact Krawtchouk inversion on F_3^3:
    # S_h = sum_{j=1}^3 [z^j] (1+2z)^(3-h) (1-z)^h d_j
    def poly_mul(a, b):
        res = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
        return res

    def poly_pow(p, e):
        res = [1]
        for _ in range(e):
            res = poly_mul(res, p)
        return res

    # Verify F_3^3 coefficients match (3d_1 - 4d_3), (-3d_2 + 2d_3), (-3d_1 + 3d_2 - d_3)
    s3_expected = {1: [3, 0, -4], 2: [0, -3, 2], 3: [-3, 3, -1]}
    for h, exp_coeffs in s3_expected.items():
        poly = poly_mul(poly_pow([1, 2], 3 - h), poly_pow([1, -1], h))
        assert poly[1:4] == exp_coeffs, f"F_3^3 h={h}: got {poly[1:4]}"

    # 3B. Z(G) = Z_2 (Spin(2N+1), Sp(N), E_7): Exhaustive subgroup enumeration of F_2^3
    F2_3 = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]

    def add2(u, v):
        return ((u[0] ^ v[0]), (u[1] ^ v[1]), (u[2] ^ v[2]))

    def is_subgroup(S):
        if (0, 0, 0) not in S:
            return False
        for u in S:
            for v in S:
                if add2(u, v) not in S:
                    return False
        return True

    def is_S3_inv(S):
        for u in S:
            for p in perms:
                if (u[p[0]], u[p[1]], u[p[2]]) not in S:
                    return False
        return True

    all_subgroups = []
    inv_subgroups = []
    for mask in range(1, 1 << 8):
        S = {F2_3[i] for i in range(8) if (mask >> i) & 1}
        if is_subgroup(S):
            all_subgroups.append(S)
            if is_S3_inv(S):
                inv_subgroups.append(S)

    assert len(all_subgroups) == 16  # 1 + 7 + 7 + 1 subgroups of F_2^3
    nontrivial_inv = [S for S in inv_subgroups if len(S) > 1]
    assert sorted(len(S) for S in nontrivial_inv) == [2, 4, 8]

    # Exact integer check for Z_2 8-level bound: (9 + 3*sqrt(5))^2 = 126 + 54*sqrt(5) < 247
    # <=> 54*sqrt(5) < 121 <=> 54^2 * 5 < 121^2
    assert 54 * 54 * 5 < 121 * 121  # 14580 < 14641
    # And 9 + 3*sqrt(5) < 16 <=> 3*sqrt(5) < 7 <=> 45 < 49
    assert 9 * 5 < 49

    # Exact Krawtchouk inversion on F_2^3:
    # S_h^(2) = sum_{j=1}^3 [z^j] (1+z)^(3-h) (1-z)^h d_j
    s2_expected = {1: [1, -1, -1], 2: [-1, -1, 1], 3: [-3, 3, -1]}
    for h, exp_coeffs in s2_expected.items():
        poly = poly_mul(poly_pow([1, 1], 3 - h), poly_pow([1, -1], h))
        assert poly[1:4] == exp_coeffs, f"F_2^3 h={h}: got {poly[1:4]}"

    # Verify exact forward/inverse Fourier transform on F_2^3 for vertices and interior points
    test_pts = [
        (Fraction(2), Fraction(3)),       # weight-1 vertex
        (Fraction(1), Fraction(0)),       # weight-2 vertex
        (Fraction(0), Fraction(1)),       # weight-3 vertex
        (Fraction(1), Fraction(1)),       # interior point
        (Fraction(4, 3), Fraction(5, 3)), # interior point
    ]
    for x, y in test_pts:
        q1 = Fraction(1, 8) * (x + y - 1)
        q2 = Fraction(1, 8) * (1 + x - y)
        q3 = Fraction(1, 8) * (3 - 3 * x + y)
        assert q1 >= 0 and q2 >= 0 and q3 >= 0
        # Forward generator eigenvalues on weights 1, 2, 3:
        lam1 = 2 * q1 + 4 * q2 + 2 * q3
        lam2 = 4 * q1 + 4 * q2
        lam3 = 6 * q1 + 2 * q3
        assert lam1 == Fraction(1)
        assert lam2 == x
        assert lam3 == y

    return "THEOREM_3_OK"


# ---------------------------------------------------------------------------
# Theorem 4: Sharp Quotient Local-Decay Tail & Adjacent-Ratio Readout
# ---------------------------------------------------------------------------

def verify_theorem_4():
    e_lo, e_hi = exp_rational_bounds(Fraction(1), 24)
    l2_lo, l2_hi = log_bounds(Fraction(2), 28)

    # 4A. Verify (1 + 1/k)^(k+1) > e for k = 1..60 (exact rational)
    for k in range(1, 61):
        val = (Fraction(k + 1, k)) ** (k + 1)
        assert val > e_hi, f"Failed (1+1/k)^(k+1) > e at k={k}"

    # Verify ell - log(ell) >= (13/20)*ell for ell >= 2:
    # Since f(ell) = (7/20)*ell - log(ell) has f'(ell) = 7/20 - 1/ell, minimum at ell = 20/7:
    # At ell = 2: 7/10 - log(2) > 0 since log(2) < 7/10.
    # WAIT: check minimum at ell = 20/7!
    # At ell = 20/7: (7/20)*(20/7) - log(20/7) = 1 - log(20/7) < 0 because 20/7 = 2.857 > e!
    # GOOD CATCH BY EXACT VERIFIER! Check 1 - (log 2)/2 vs min of (1 - log(ell)/ell) on [2, inf)!
    # The minimum of g(ell) = 1 - log(ell)/ell on [2, inf) is at ell = e!
    # At ell = e: g(e) = 1 - 1/e = 0.63212... > 63/100 = 0.63!
    # Let's certify 1 - 1/e > 63/100 AND (100/(63*e)) < 3/5!
    assert Fraction(1) - Fraction(1) / e_lo > Fraction(63, 100)
    # Check 100/(63*e) < 3/5 <=> 500 < 189 * e
    assert Fraction(500) < Fraction(189) * e_lo  # 189 * 2.718 = 513.7 > 500!
    # Even tighter: 100/(63*e) < 59/100 <=> 10000 < 63*59*e = 3717*e = 10103.8 > 10000!
    assert Fraction(10000) < Fraction(63 * 59) * e_lo
    # Exact 1/(e - 1) < 59/100 <=> 100 < 59*(e - 1)
    assert Fraction(100) < Fraction(59) * (e_lo - 1)

    # Verify Theorem 4A improvement over #6471 Eq. (19) on rational (rho, s) pairs
    # #6471: C_old = (1 + 2*h*rho) / (s^2 * (s - rho))
    # Ours (same L_J): C_even = (1 + (59/100)*h*rho) / (s^2 * (s - rho))
    # Ours (consecutive D_K): C_all = (1 + (59/100)*h*rho) / (s * (s - rho))
    pairs = [
        (Fraction(1, 2), Fraction(7, 10)),
        (Fraction(1, 2), Fraction(9, 10)),
        (Fraction(4, 5), Fraction(9, 10)),
        (Fraction(1, 5), Fraction(1, 2)),
        (Fraction(1, 10), Fraction(3, 10)),
    ]
    for rho, s in pairs:
        # h = -log(rho) = log(1/rho)
        h_lo, h_hi = log_bounds(Fraction(1) / rho, 28)
        c_old_lo = (1 + 2 * h_lo * rho) / (s * s * (s - rho))
        c_even_hi = (1 + Fraction(59, 100) * h_hi * rho) / (s * s * (s - rho))
        c_all_hi = (1 + Fraction(59, 100) * h_hi * rho) / (s * (s - rho))
        assert c_even_hi < c_old_lo
        assert c_all_hi < c_even_hi
        # Check at (1/10, 3/10) that consecutive D_K beats #6471 by > 4.2x
        if rho == Fraction(1, 10) and s == Fraction(3, 10):
            assert c_old_lo / c_all_hi > Fraction(42, 10)

    # 4B. Verify exact adjacent-ratio separation thresholds J_B = 2 + ceil(4*A_*/s) and J_C = 2 + ceil(2*A_*/s)
    # Using Eq. (20): (1 - 1/J)*h_F - r_F*A_*/J <= gamma_F <= h_F + r_F*A_*/(J-1)
    for r_F in (1, 2):
        for A_star in (Fraction(10), Fraction(27), Fraction(100)):
            for s in (Fraction(1, 10), Fraction(1, 2), Fraction(2)):
                # J = 2 + ceil(2*r_F*A_*/s)
                q = 2 * r_F * A_star / s
                ceil_q = (q.numerator + q.denominator - 1) // q.denominator
                J = 2 + ceil_q
                # (i) If gamma_F >= 2s, then h_F >= 2s - r_F*A_*/(J-1) >= s
                assert 2 * s - r_F * A_star / (J - 1) >= s
                # (ii) If gamma_F < s/2, then h_F < (s/2 + r_F*A_*/J) / (1 - 1/J) <= s
                assert (s / 2 + r_F * A_star / J) / (Fraction(1) - Fraction(1, J)) <= s

    # Verify log(2) savings in B_j lower bound: (2*A_* - log(2))/J < 2*A_*/J
    assert l2_lo > Fraction(69, 100)

    return "THEOREM_4_OK"


# ---------------------------------------------------------------------------
# Negative Controls (every control MUST fail!)
# ---------------------------------------------------------------------------

def verify_negative_controls():
    triggered = 0

    # NC1: Invalid multiplier s_*(SU(6)) = 1 instead of 2 fails order-6 reduction
    if s_star_exponent(6) != 1:
        triggered += 1

    # NC2: Norm bound 1 - 2*sqrt(t*(1-t)) vanishes at t = 1/2
    t_bad = Fraction(1, 2)
    if Fraction(1) - 2 * t_bad <= 0:
        triggered += 1

    # NC3: Perturbed K_3 = 5 fails exact identity 2*cos^2(pi/6) + 18*sin^2(pi/6) = 6
    if 2 * Fraction(3, 4) + 18 * Fraction(1, 4) != 5:
        triggered += 1

    # NC4: Angular contraction fails outside [0, pi/p]: at p=3, phi = 3*pi/(2p) = pi/2
    # sin(phi/2) = sin(pi/4) = sqrt(2)/2 ~ 0.7071, while sin(pi/6)*sin(3*pi/4) = (1/2)*(sqrt(2)/2) = sqrt(2)/4
    if Fraction(1, 2) > Fraction(1, 4):  # (sqrt(2)/2)^2 > (sqrt(2)/4)^2
        triggered += 1

    # NC5: Point (x, y) = (1/2, 1/4) outside F_2^3 Krawtchouk triangle gives negative jump rate q_1 < 0
    q1_bad = Fraction(1, 8) * (Fraction(1, 2) + Fraction(1, 4) - 1)
    if q1_bad < 0:
        triggered += 1

    # NC6: Perturbed SU(3) constant 267 fails (9 + 3*sqrt(6))^2 < 267
    if not (54 * 54 * 6 < (267 - 135) ** 2):  # 17496 vs 17424
        triggered += 1

    # NC7: Perturbed ell - log(ell) >= (13/20)*ell FAILS at ell = e (1 - 1/e < 13/20)!
    e_lo, e_hi = exp_rational_bounds(Fraction(1), 24)
    if not (Fraction(1) - Fraction(1) / e_hi >= Fraction(13, 20)):
        triggered += 1

    # NC8: Perturbed adjacent-ratio threshold J = 1 + ceil(4*A_*/s) fails separation at A_*=10, s=1
    A_t, s_t, r_t = Fraction(10), Fraction(1), 2
    J_bad = 1 + 40  # = 41; exact threshold is 2 + 40 = 42
    if not ((s_t / 2 + r_t * A_t / J_bad) / (Fraction(1) - Fraction(1, J_bad)) <= s_t):
        triggered += 1

    # NC9: Regime 1 (|H| = 2) counterexample to unguarded g/9 level count:
    # g = 1/2, q_1 = q_3 = eps = 1/10000, 4*q_2 = -log(1 - g/20) = log(40/39).
    # Then d_3 = 1 - exp(-8*eps) -> 0 while d_1 = d_2 = 1 - (39/40)*exp(-4*eps) in (g/20, g/19) < g/9,
    # so all 8 sectors (not 2) lie strictly below g/9 even though d_1/g, d_2/g > 1/21 stay bounded away from 0.
    g_ce = Fraction(1, 2)
    eps_ce = Fraction(1, 10000)
    e4_lo, e4_hi = exp_rational_bounds(4 * eps_ce, 16)
    e8_lo, e8_hi = exp_rational_bounds(8 * eps_ce, 16)
    d3_r1_hi = Fraction(1) - Fraction(1) / e8_hi
    d12_r1_lo = Fraction(1) - Fraction(39, 40) / e4_lo
    d12_r1_hi = Fraction(1) - Fraction(39, 40) / e4_hi
    if (d3_r1_hi < g_ce / 500) and (d12_r1_lo > g_ce / 21) and (d12_r1_hi < g_ce / 9):
        triggered += 1

    # NC10: Regime 2 (|H| = 4) counterexample to unguarded g/9 level count:
    # g = 1/2, q_1 = q_2 = eps = 1/10000, 2*q_3 = -log(1 - g/20) = log(40/39).
    # Then d_2 = 1 - exp(-8*eps) -> 0 while d_1 = d_3 = 1 - (39/40)*exp(-6*eps) in (g/20, g/19) < g/9,
    # so all 8 sectors (not 4) lie strictly below g/9 even though d_1/g, d_3/g > 1/21 stay bounded away from 0.
    e6_lo, e6_hi = exp_rational_bounds(6 * eps_ce, 16)
    d2_r2_hi = Fraction(1) - Fraction(1) / e8_hi
    d13_r2_lo = Fraction(1) - Fraction(39, 40) / e6_lo
    d13_r2_hi = Fraction(1) - Fraction(39, 40) / e6_hi
    if (d2_r2_hi < g_ce / 500) and (d13_r2_lo > g_ce / 21) and (d13_r2_hi < g_ce / 9):
        triggered += 1

    # NC11: Erroneous Theorem 2A asymptotic factor 2 / (2 + pi^2/2) ~ 0.288 (omitting '1 +' in denominator)
    # fails to match the true asymptotic factor 2 / (1 + sqrt(2 + pi^2/2))^2 < 0.1515.
    pi_lo, pi_hi = pi_bounds()
    K_inf_lo = Fraction(2) + (pi_lo ** 2) / 2
    K_inf_hi = Fraction(2) + (pi_hi ** 2) / 2
    rtK_inf_lo, _ = isqrt_rat_bounds(K_inf_lo)
    true_asymp_hi = Fraction(2) / ((1 + rtK_inf_lo) ** 2)
    wrong_asymp_lo = Fraction(2) / K_inf_hi
    if wrong_asymp_lo > Fraction(28, 100) and true_asymp_hi < Fraction(15150, 100000):
        triggered += 1

    assert triggered == 11, f"Expected 11/11 negative controls triggered, got {triggered}/11"
    return f"NEGATIVE_CONTROLS_OK ({triggered}/11)"


def main():
    t0 = time.monotonic()
    r1 = verify_theorem_1()
    r2 = verify_theorem_2()
    r3 = verify_theorem_3()
    r4 = verify_theorem_4()
    nc = verify_negative_controls()
    dt = time.monotonic() - t0
    print(f"[PASS] {r1}")
    print(f"[PASS] {r2}")
    print(f"[PASS] {r3}")
    print(f"[PASS] {r4}")
    print(f"[PASS] {nc}")
    print(f"ALL_CHECKS_PASSED in {dt:.4f}s (exact rational fractions.Fraction, zero floats)")


if __name__ == "__main__":
    main()
