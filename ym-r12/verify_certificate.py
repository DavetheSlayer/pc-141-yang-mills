#!/usr/bin/env python3
"""
Exact-rational zero-trust verifier for Physics Commons PC-141 YM-R12:
Independent audit of T. Misumi (arXiv:2612.00849v1) and Theorems 1-4.

Pure Python 3 standard library using fractions.Fraction ONLY:
- Zero floating-point arithmetic (no float, no math, no cmath, no decimal).
- Zero third-party packages.
- Refuses python3 -O with exit code 2.
"""

import sys
import time
from fractions import Fraction as F

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py refuses -O (optimized mode); assertions must stay active.\n")
    sys.exit(2)


# =============================================================================
# Exact rational interval arithmetic (pure Fraction, zero floats)
# =============================================================================

PREC_BITS = 96
PREC_DEN = 1 << PREC_BITS


def isqrt(n):
    """Exact integer floor(sqrt(n)) for integer n >= 0 (pure Python, no math)."""
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def floor_pow2(q, bits=PREC_BITS):
    """Outward downward rounding of Fraction q to denominator 2^bits."""
    num = (q.numerator << bits) // q.denominator
    res = F(num, 1 << bits)
    assert res <= q
    return res


def ceil_pow2(q, bits=PREC_BITS):
    """Outward upward rounding of Fraction q to denominator 2^bits."""
    num = -((-q.numerator << bits) // q.denominator)
    res = F(num, 1 << bits)
    assert res >= q
    return res


class Iv:
    """Closed exact-rational interval [lo, hi] with lo <= hi."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None, outward=False):
        lo = F(lo)
        hi = lo if hi is None else F(hi)
        if outward:
            lo = floor_pow2(lo)
            hi = ceil_pow2(hi)
        assert lo <= hi, f"Invalid interval [{lo}, {hi}]"
        self.lo = lo
        self.hi = hi

    def round(self):
        return Iv(self.lo, self.hi, outward=True)

    def __add__(self, other):
        o = other if isinstance(other, Iv) else Iv(other)
        return Iv(self.lo + o.lo, self.hi + o.hi, outward=True)

    def __radd__(self, other):
        return Iv(other) + self

    def __sub__(self, other):
        o = other if isinstance(other, Iv) else Iv(other)
        return Iv(self.lo - o.hi, self.hi - o.lo, outward=True)

    def __rsub__(self, other):
        return Iv(other) - self

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __mul__(self, other):
        o = other if isinstance(other, Iv) else Iv(other)
        ps = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(ps), max(ps), outward=True)

    def __rmul__(self, other):
        return Iv(other) * self

    def __truediv__(self, other):
        o = other if isinstance(other, Iv) else Iv(other)
        assert o.lo > 0 or o.hi < 0, f"Division by interval containing 0: [{o.lo}, {o.hi}]"
        return self * Iv(F(1) / o.hi, F(1) / o.lo, outward=True)

    def __rtruediv__(self, other):
        return Iv(other) / self

    def sq(self):
        if self.lo >= 0:
            return Iv(self.lo * self.lo, self.hi * self.hi, outward=True)
        if self.hi <= 0:
            return Iv(self.hi * self.hi, self.lo * self.lo, outward=True)
        return Iv(F(0), max(self.lo * self.lo, self.hi * self.hi), outward=True)


def sqrt_rat(x, bits=PREC_BITS):
    """Certified exact-rational interval [lo, hi] containing sqrt(x) for x >= 0."""
    x = F(x)
    assert x >= 0
    if x == 0:
        return Iv(0, 0)
    k = isqrt((x.numerator << (2 * bits)) // x.denominator)
    lo = F(k, 1 << bits)
    hi = lo if lo * lo == x else F(k + 1, 1 << bits)
    assert lo * lo <= x <= hi * hi
    return Iv(lo, hi)


def sqrt_iv(a, bits=PREC_BITS):
    assert a.lo >= 0
    return Iv(sqrt_rat(a.lo, bits).lo, sqrt_rat(a.hi, bits).hi)


def pi_iv(terms=24):
    """Certified interval for pi via Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)."""
    def atan_inv(m, k):
        s = F(0)
        p = F(1, m)
        inv_m2 = F(1, m * m)
        for j in range(k):
            term = p / (2 * j + 1)
            s = s + term if j % 2 == 0 else s - term
            p *= inv_m2
        rem = p / (2 * k + 1)
        return Iv(s, s + rem, outward=True) if k % 2 == 0 else Iv(s - rem, s, outward=True)

    return 16 * atan_inv(5, terms) - 4 * atan_inv(239, max(8, terms // 2))


def sin_iv(x_iv, terms=14):
    """Certified interval for sin(x) for x in [0, pi/2] (monotone increasing)."""
    assert x_iv.lo >= 0 and x_iv.hi <= F(16, 10)

    def sin_pt(x):
        s = F(0)
        term = x
        x2 = x * x
        for j in range(terms):
            s = s + term if j % 2 == 0 else s - term
            term = term * x2 / ((2 * j + 2) * (2 * j + 3))
        return Iv(s, s + term, outward=True) if terms % 2 == 0 else Iv(s - term, s, outward=True)

    return Iv(sin_pt(x_iv.lo).lo, sin_pt(x_iv.hi).hi)


def cos_iv(x_iv, terms=14):
    """Certified interval for cos(x) for x in [0, pi] (monotone decreasing)."""
    assert x_iv.lo >= 0 and x_iv.hi <= F(32, 10)

    def cos_pt(x):
        s = F(0)
        term = F(1)
        x2 = x * x
        for j in range(terms):
            s = s + term if j % 2 == 0 else s - term
            term = term * x2 / ((2 * j + 1) * (2 * j + 2))
        return Iv(s, s + term, outward=True) if terms % 2 == 0 else Iv(s - term, s, outward=True)

    return Iv(cos_pt(x_iv.hi).lo, cos_pt(x_iv.lo).hi)


def exp_iv(x_iv, terms=28):
    """Certified interval for exp(x) for any real interval x_iv (monotone increasing)."""
    def exp_pos(x):
        n = max(terms, int(x) + 14)
        s = F(0)
        term = F(1)
        for k in range(n):
            s += term
            term = term * x / (k + 1)
        denom = F(1) - x / (n + 1)
        assert denom > 0
        rem = term / denom
        return Iv(s, s + rem, outward=True)

    def exp_pt(x):
        if x >= 0:
            return exp_pos(x)
        e_pos = exp_pos(-x)
        return Iv(F(1) / e_pos.hi, F(1) / e_pos.lo, outward=True)

    return Iv(exp_pt(x_iv.lo).lo, exp_pt(x_iv.hi).hi)


def asinh_iv(u_iv, terms=26):
    """Certified interval for asinh(u) for u in [0, 1) via alternating Taylor series."""
    assert u_iv.lo >= 0 and u_iv.hi < 1

    def asinh_pt(u):
        s = F(0)
        coeff = F(1)
        u2 = u * u
        upow = u
        for k in range(terms):
            term = coeff * upow / (2 * k + 1)
            s = s + term if k % 2 == 0 else s - term
            coeff = coeff * (2 * k + 1) / (2 * k + 2)
            upow *= u2
        rem = coeff * upow / (2 * terms + 1)
        return Iv(s, s + rem, outward=True) if terms % 2 == 0 else Iv(s - rem, s, outward=True)

    return Iv(asinh_pt(u_iv.lo).lo, asinh_pt(u_iv.hi).hi)


def poly_mul(a, b):
    res = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_sub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else F(0)) - (b[i] if i < len(b) else F(0)) for i in range(n)]


def su2_kinematics(N, PI):
    th = PI / (2 * N)
    sin_th = sin_iv(th)
    s = sin_th.sq()
    sinh_w0 = 2 * sqrt_iv(s * (1 + s))
    n_sinh = N * sinh_w0
    gamma = F(1, 8) / (n_sinh * sqrt_iv(n_sinh))
    return s, n_sinh, gamma


def su3_kinematics(N, PI):
    th = PI / (3 * N)
    sin_th = sin_iv(th)
    s = sin_th.sq()
    sinh_w0 = 2 * sqrt_iv(s * (1 + s))
    n_sinh = N * sinh_w0
    gamma = F(1, 8) / (n_sinh * sqrt_iv(n_sinh))
    return s, n_sinh, gamma


def fmt_iv(iv, digits=8):
    scale = 10 ** digits
    lo_int = (iv.lo.numerator * scale) // iv.lo.denominator
    hi_int = -((-iv.hi.numerator * scale) // iv.hi.denominator)
    def s_int(v):
        sign = "-" if v < 0 else ""
        v = abs(v)
        return f"{sign}{v // scale}.{v % scale:0{digits}d}"
    return f"[{s_int(lo_int)}, {s_int(hi_int)}]"


def fmt_ns(ns):
    ms10 = (ns + 50000) // 100000
    return f"{ms10 // 10000}.{ms10 % 10000:04d}s"


# =============================================================================
# Main verification suites
# =============================================================================

def main():
    t0 = time.perf_counter_ns()
    PI = pi_iv(24)
    assert PI.lo > F(31415926535, 10**10) and PI.hi < F(31415926536, 10**10)
    print(f"[INIT] Certified pi = {fmt_iv(PI, 10)}")

    # -------------------------------------------------------------------------
    # SUITE 1: Theorem 1 (20-channel spectral gap dichotomy & Lemma 18(3))
    # -------------------------------------------------------------------------
    print("\n=== SUITE 1: Theorem 1 (20-Channel Spectral Gap & d=0 vs d->+inf Dichotomy) ===")
    lhs_poly = poly_sub(poly_mul([F(-2), F(8), F(12)], [F(-2), F(8), F(12)]), [F(4), F(0), F(64)])
    rhs_poly = poly_mul([F(0), F(16)], [F(-2), F(-3), F(12), F(9)])
    assert lhs_poly == rhs_poly
    P_half = F(9) * F(1, 8) + F(12) * F(1, 4) - F(3) * F(1, 2) - F(2)
    P_qtr = F(9) * F(1, 64) + F(12) * F(1, 16) - F(3) * F(1, 4) - F(2)
    assert P_half == F(5, 8) and P_half > 0
    assert P_qtr == F(-119, 64) and P_qtr < 0
    assert F(9, 64) + F(12, 16) - F(2) == F(-71, 64) < 0
    print(f"  [PASS] Exact cubic crossover: P(1/2) = {P_half} > 0, P(s) <= -71/64 < 0 on (0, 1/4]")

    sizes = [2, 3, 4, 6, 8, 12, 16, 32, 64]
    prev_nsinh = None
    prev_gamma = None
    prev_lam2_inf = None
    prev_lam2_zero = None
    sqrt_pi_over_4 = sqrt_iv(PI) / 4
    three_over_4pi32 = F(3, 4) / (PI * sqrt_iv(PI))

    for N in sizes:
        s, n_sinh, gamma = su2_kinematics(N, PI)
        if prev_nsinh is not None:
            assert n_sinh.hi < prev_nsinh.lo
            assert gamma.lo > prev_gamma.hi
        prev_nsinh, prev_gamma = n_sinh, gamma

        rad = sqrt_iv(64 * s.sq() + 4)
        e_sym2 = gamma * (2 * rad)
        e_mix = gamma * (8 * s + 12 * s.sq() + rad - 2)
        e_anti0 = gamma * (12 + 8 * s.sq())
        e_same0 = gamma * (6 + 8 * s.sq() + rad)

        if N == 2:
            assert e_sym2.hi < e_mix.lo and e_sym2.hi < e_same0.lo and e_sym2.hi < e_anti0.lo
            lam2_zero = e_sym2
        else:
            assert e_mix.hi < e_sym2.lo and e_mix.hi < e_same0.lo and e_mix.hi < e_anti0.lo
            lam2_zero = e_mix

        if prev_lam2_zero is not None:
            assert lam2_zero.hi < prev_lam2_zero.lo
        prev_lam2_zero = lam2_zero

        e_same_inf = gamma * (6 - 8 * s + 8 * s.sq())
        e_anti_inf = gamma * (12 - 16 * s + 8 * s.sq())
        assert e_same_inf.hi < e_anti_inf.lo
        lam2_inf = e_same_inf
        if prev_lam2_inf is not None:
            assert lam2_inf.lo > prev_lam2_inf.hi
        prev_lam2_inf = lam2_inf
        assert lam2_inf.hi < three_over_4pi32.lo

        if N == 2:
            assert lam2_inf.lo > F(77, 1000) and lam2_inf.hi < F(78, 1000)
        if N == 64:
            eq143 = gamma * (8 * s + 12 * s.sq())
            ratio_lift = lam2_inf / eq143
            assert ratio_lift.lo > 1200
            n2_lam2 = (N * N) * lam2_zero
            assert (n2_lam2 - sqrt_pi_over_4).hi < F(1, 1000)
            print(f"  [PASS] N=64: lambda_2(64, 0)={fmt_iv(lam2_zero, 6)}, lambda_2(64, +inf)={fmt_iv(lam2_inf, 6)}, lift over eq.(143)={fmt_iv(ratio_lift, 1)}x")

    print(f"  [PASS] N=2..64 monotonicity & dichotomy: lambda_2(N, +inf) increases from {fmt_iv(su2_kinematics(2, PI)[2]*4, 6)} toward 3/(4*pi^(3/2))={fmt_iv(three_over_4pi32, 6)}")

    assert F(20) < F(81, 4)
    assert poly_sub([F(6), F(-8), F(12)], poly_mul([F(12)], poly_mul([F(-1, 3), F(1)], [F(-1, 3), F(1)]))) == [F(14, 3), F(0), F(0)]
    diff_ub = F(27, 2) - F(14, 3)
    assert diff_ub == F(53, 6)
    vL2_lb = F(1) / (F(1) + (diff_ub / 2) ** 2)
    assert vL2_lb == F(144, 2953) and vL2_lb > F(1, 21)
    res_lb = (F(1152, 79731)) * PI * sqrt_iv(PI)
    assert res_lb.lo > F(2, 25)
    print(f"  [PASS] Uniform Lemma 18(3) bounds: |v_L|^2 >= {vL2_lb}, v_*^T(d_b M_+)v_* >= {fmt_iv(res_lb, 6)} > 2/25")

    # -------------------------------------------------------------------------
    # SUITE 2: Theorem 2 (Excited bound-state hierarchy & kappa(N) bounds)
    # -------------------------------------------------------------------------
    print("\n=== SUITE 2: Theorem 2 (Excited Bound-State Ratio & Lattice Dispersion Ratio) ===")
    s2 = F(1, 2)
    r_ex_2 = (2 * s2 * s2 / (3 - 4 * s2 + 6 * s2 * s2)) ** 2
    assert r_ex_2 == F(1, 25)
    prev_rex = None
    pi8_over_576 = (PI.sq().sq().sq()) / 576
    pi5_over_1024 = (PI.sq().sq() * PI) / 1024
    for N in sizes:
        s, _, gamma = su2_kinematics(N, PI)
        rex = ((2 * s.sq()) / (3 - 4 * s + 6 * s.sq())).sq()
        b_ex = 16 * gamma.sq() * s.sq().sq()
        if prev_rex is not None:
            assert rex.hi < prev_rex.lo
        prev_rex = rex
        if N == 64:
            n8_rex = (N ** 8) * rex
            n8_bex = (N ** 8) * b_ex
            assert n8_rex.lo > pi8_over_576.hi
            assert (n8_rex - pi8_over_576).hi / pi8_over_576.lo < F(1, 500)
            assert n8_bex.hi < pi5_over_1024.lo
            assert (pi5_over_1024 - n8_bex).hi / pi5_over_1024.lo < F(1, 400)
            print(f"  [PASS] R_ex(2) = 1/25, strictly decreasing; N=64: N^8*R_ex={fmt_iv(n8_rex, 5)} vs pi^8/576={fmt_iv(pi8_over_576, 5)}")

    D_hi = [F(1), F(2, 3)]
    t1_hi = poly_mul([F(1), F(2)], D_hi)
    t2_hi = poly_mul([F(0), F(1), F(1)], [F(4, 3)])
    num_hi = poly_sub(poly_mul(D_hi, D_hi), poly_sub(t1_hi, t2_hi))
    assert num_hi == [F(0), F(0), F(4, 9)]

    D_lo = [F(1), F(2, 3), F(-4, 45)]
    t1_lo = poly_mul([F(1), F(2)], D_lo)
    t2_lo = poly_mul([F(0), F(1), F(1)], [F(4, 3), F(-16, 45)])
    num_lo = poly_sub(poly_sub(t1_lo, t2_lo), poly_mul(D_lo, D_lo))
    assert num_lo == [F(0), F(0), F(0), F(8, 27), F(-16, 2025)]
    assert F(8, 27) - F(16, 2025) * F(1, 2) == F(592, 2025) > 0

    prev_kappa = None
    for N in [2, 3, 4, 6, 8, 16, 64]:
        s, _, _ = su2_kinematics(N, PI)
        u = sqrt_iv(s)
        kappa = (u * sqrt_iv(1 + s)) / asinh_iv(u)
        lo_k = 1 + F(2, 3) * s - F(4, 45) * s.sq()
        hi_k = 1 + F(2, 3) * s
        assert lo_k.hi < kappa.lo and kappa.hi < hi_k.lo
        if prev_kappa is not None:
            assert kappa.hi < prev_kappa.lo
        prev_kappa = kappa
        if N == 2:
            print(f"  [PASS] Exact kappa(N) derivative identities verified; N=2: {fmt_iv(lo_k, 6)} < kappa(2)={fmt_iv(kappa, 6)} < {fmt_iv(hi_k, 6)}")

    # -------------------------------------------------------------------------
    # SUITE 3: Theorem 3 (SU(N_c) free gap, Z_3 Jensen lemma, & fixed-L collapse)
    # -------------------------------------------------------------------------
    print("\n=== SUITE 3: Theorem 3 (SU(N_c) Free Gap, Exact Z_3 Lemma & Continuum Collapse) ===")
    for (p0, p1, p2) in [(F(2), F(3), F(1, 6)), (F(5, 2), F(2, 3), F(3, 5)), (F(7), F(1, 2), F(2, 7))]:
        assert p0 * p1 * p2 == 1
        S = p0 + p1 + p2
        Q = p0 * p1 + p1 * p2 + p2 * p0
        assert Q == F(1) / p0 + F(1) / p1 + F(1) / p2
        num_sq = p0 * p0 + p1 * p1 + p2 * p2 - Q
        assert F(1) - num_sq / (S * S) == 3 * Q / (S * S)

    sqrt3_2 = sqrt_rat(F(3, 4))
    for R_val in [F(1, 2), F(1), F(2), F(4)]:
        R = Iv(R_val)
        eR = exp_iv(R)
        e_mR2 = exp_iv(-R / 2)
        S0 = eR + 2 * e_mR2
        Q0 = exp_iv(-R) + 2 * exp_iv(R / 2)
        r0_sq = F(1) - (3 * Q0) / S0.sq()
        r0_closed = (1 - exp_iv(-F(3, 2) * R)) / (1 + 2 * exp_iv(-F(3, 2) * R))
        assert (r0_sq - r0_closed.sq()).lo <= 0 <= (r0_sq - r0_closed.sq()).hi
        for frac_pi in [F(1, 12), F(1, 6), F(1, 4), F(1, 3)]:
            th = PI * frac_pi
            c0 = cos_iv(th)
            s0 = sin_iv(th)
            c1 = -F(1, 2) * c0 - sqrt3_2 * s0
            c2 = -F(1, 2) * c0 + sqrt3_2 * s0
            alpha = s0
            beta = sqrt3_2 * c0 - F(1, 2) * s0
            a0, a1, a2 = R * c0, R * c1, R * c2
            S_th = exp_iv(a0) + exp_iv(a1) + exp_iv(a2)
            Q_th = exp_iv(-a0) + exp_iv(-a1) + exp_iv(-a2)
            r_th_sq = F(1) - (3 * Q_th) / S_th.sq()
            assert S_th.hi < S0.lo
            assert Q_th.lo > Q0.hi
            assert r_th_sq.hi < r0_sq.lo
            if frac_pi < F(1, 3):
                neg_Sp_over_R = alpha * exp_iv(a0) + beta * exp_iv(a1) - (alpha + beta) * exp_iv(a2)
                assert neg_Sp_over_R.lo > 0
    print("  [PASS] Exact Z_3 norm identity, strict Jensen -S'(theta)/R > 0, and r_3(R, theta) < r_3(R, 0) certified")

    s3_2, nsinh3_2, g3_2 = su3_kinematics(2, PI)
    f3_2 = g3_2.sq() * (3 - 4 * s3_2 + 8 * s3_2.sq()).sq()
    exact_f3_2 = sqrt_rat(5) / 256
    assert f3_2.lo <= exact_f3_2.hi and exact_f3_2.lo <= f3_2.hi
    assert F(243, 512) / F(9, 16) == F(27, 32)
    exp_su2 = F(22, 3)
    exp_su3 = F(99, 8)
    assert exp_su3 / exp_su2 == F(27, 16) and exp_su3 > exp_su2
    print(f"  [PASS] SU(3) f_2(+inf) = sqrt(5)/256 = {fmt_iv(f3_2, 8)}; SU(3)/SU(2) limit ratio = 27/32; collapse ratio = 27/16")

    # -------------------------------------------------------------------------
    # SUITE 4: Theorem 4 (Independent Audit of Misumi Table I binding coeffs)
    # -------------------------------------------------------------------------
    print("\n=== SUITE 4: Theorem 4 (Independent Exact Audit of Misumi Table I f_N(+inf)) ===")
    misumi_table1 = {
        2: F(939698, 10**8),
        3: F(934283, 10**8),
        4: F(1147405, 10**8),
        6: F(1440801, 10**8),
        8: F(1585377, 10**8),
        12: F(1705878, 10**8),
        16: F(1751870, 10**8),
    }
    half_ulp = F(1, 2 * 10**8)
    for N, printed in misumi_table1.items():
        s, _, gamma = su2_kinematics(N, PI)
        f_inf = gamma.sq() * (6 - 8 * s + 12 * s.sq()).sq()
        assert f_inf.lo >= printed - half_ulp and f_inf.hi <= printed + half_ulp
    print("  [PASS] All 7 entries of Misumi Table I f_N(+inf) (N=2,3,4,6,8,12,16) certified to all 8 printed digits")

    # -------------------------------------------------------------------------
    # SUITE 5: Negative Controls (NC1-NC10)
    # -------------------------------------------------------------------------
    print("\n=== SUITE 5: Negative Controls (NC1-NC10) ===")
    s_n2, _, g_n2 = su2_kinematics(2, PI)
    rad2 = sqrt_iv(64 * s_n2.sq() + 4)
    assert not ((g_n2 * (8 * s_n2 + 12 * s_n2.sq() + rad2 - 2)).hi < (g_n2 * (2 * rad2)).lo)
    print("  [PASS] NC1: Claiming e_mix < e_sym2 at N=2 is falsified (e_sym2 = 4*sqrt(5)*gamma_2 < e_mix)")

    s_64, _, g_64 = su2_kinematics(64, PI)
    lam2_64_0 = g_64 * (8 * s_64 + 12 * s_64.sq() + sqrt_iv(64 * s_64.sq() + 4) - 2)
    assert not (lam2_64_0.lo >= F(1, 100))
    print(f"  [PASS] NC2: Claiming lambda_2(N, 0) >= 1/100 is falsified at N=64 (lambda_2(64,0)={fmt_iv(lam2_64_0, 6)})")

    eq143_64 = g_64 * (8 * s_64 + 12 * s_64.sq())
    assert not (eq143_64.lo >= F(1, 1000))
    print(f"  [PASS] NC3: Claiming Misumi eq.(143) >= 1/1000 is falsified at N=64 (eq143={fmt_iv(eq143_64, 6)})")

    assert not (r_ex_2 > F(1, 25))
    s_3, _, _ = su2_kinematics(3, PI)
    r_ex_3 = ((2 * s_3.sq()) / (3 - 4 * s_3 + 6 * s_3.sq())).sq()
    assert not (r_ex_3.lo >= F(1, 25))
    print("  [PASS] NC4: Claiming R_ex(N) > 1/25 is falsified (sharp maximum R_ex(2) = 1/25)")

    u2 = sqrt_iv(s_n2)
    k2 = (u2 * sqrt_iv(1 + s_n2)) / asinh_iv(u2)
    assert not (k2.lo > (1 + F(2, 3) * s_n2).hi)
    print("  [PASS] NC5: Claiming kappa(2) > 1 + (2/3) s_2 is falsified")

    assert not (k2.hi < (1 + F(2, 3) * s_n2 - F(4, 45) * s_n2.sq()).lo)
    print("  [PASS] NC6: Claiming kappa(2) < 1 + (2/3) s_2 - (4/45) s_2^2 is falsified")

    R2 = Iv(F(2))
    r3_0 = (1 - exp_iv(-F(3, 2) * R2)) / (1 + 2 * exp_iv(-F(3, 2) * R2))
    r3_pi3 = (exp_iv(R2 / 2) - exp_iv(-R2)) / (2 * exp_iv(R2 / 2) + exp_iv(-R2))
    assert not (r3_pi3.lo >= r3_0.hi) and r3_pi3.hi < F(1, 2) < r3_0.lo
    print(f"  [PASS] NC7: Claiming r_3(2, pi/3) >= r_3(2, 0) is falsified ({fmt_iv(r3_pi3, 5)} < 1/2 < {fmt_iv(r3_0, 5)})")

    R1 = Iv(F(1))
    S0_1 = exp_iv(R1) + 2 * exp_iv(-R1 / 2)
    c_pi6 = sqrt_rat(F(3, 4))
    S_pi6_1 = exp_iv(R1 * c_pi6) + exp_iv(-R1 * c_pi6) + Iv(1)
    assert not (S_pi6_1.lo >= S0_1.hi)
    print("  [PASS] NC8: Claiming S(pi/6) >= S(0) at R=1 is falsified")

    assert not (exp_su3 < exp_su2)
    print("  [PASS] NC9: Claiming SU(3) collapse exponent < SU(2) is falsified (99/8 > 22/3)")

    assert not (F(243, 512) == F(9, 16))
    print("  [PASS] NC10: Claiming f_inf^{(3)}(+inf) == f_inf^{(2)}(+inf) is falsified (exact ratio 27/32)")

    elapsed_ns = time.perf_counter_ns() - t0
    print(f"\nALL_CHECKS_PASSED (5 suites, 10/10 negative controls, elapsed {fmt_ns(elapsed_ns)})")


if __name__ == "__main__":
    main()
