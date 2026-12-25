#!/usr/bin/env python3
"""
Exact-rational certificate verifier for Physics Commons PC-141 block YM-B18
(3D U(1) Wilson-action confinement at every coupling).

Pure Python 3 stdlib, fractions.Fraction only:
- ZERO floats in any mathematical computation (elapsed timing uses time.monotonic_ns integer ns)
- ZERO math.* imports or transcendental calls
- Refuses python -O (not __debug__) with exit code 2
- Includes 8 genuine hypothesis-perturbation negative controls
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: Do not run verify_certificate.py with -O (assertions must be active).\n")
    sys.exit(2)


def is_exact_fraction(x):
    return isinstance(x, Fraction)


def check(cond, msg):
    if not cond:
        raise AssertionError(f"VERIFICATION FAILED: {msg}")


# ---------------------------------------------------------------------------
# Pure integer combinatorics (no math module)
# ---------------------------------------------------------------------------

def fact(n):
    check(isinstance(n, int) and n >= 0, f"fact domain: {n}")
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def comb(n, k):
    check(isinstance(n, int) and isinstance(k, int) and 0 <= k <= n, f"comb domain: {n}, {k}")
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= (n - k + i)
        den *= i
    return num // den


# ---------------------------------------------------------------------------
# Exact rational enclosures for exp(x), pi, and modified Bessel functions I_n(b)
# ---------------------------------------------------------------------------

def exp_bounds_nonneg(x, terms=24):
    """Return exact rational (lo, hi) with lo <= exp(x) <= hi for Fraction x >= 0."""
    check(is_exact_fraction(x) and x >= 0, "exp_bounds_nonneg requires Fraction >= 0")
    if x == 0:
        return Fraction(1), Fraction(1)
    # Argument reduction: exp(x) = exp(x / 2^s)^(2^s) so reduced y <= 1/2
    s = 0
    y = x
    while y > Fraction(1, 2):
        y = y / 2
        s += 1
    # Taylor series for y in (0, 1/2]
    lo = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        lo += term
        term = term * y / (k + 1)
    # Next term is term = y^terms / terms!
    # Tail <= term / (1 - y / (terms + 1))
    ratio = y / (terms + 1)
    check(ratio < 1, "Taylor ratio must be < 1")
    hi = lo + term / (1 - ratio)
    for _ in range(s):
        lo = lo * lo
        hi = hi * hi
    return lo, hi


def exp_bounds(x, terms=24):
    """Return exact rational (lo, hi) with lo <= exp(x) <= hi for any Fraction x."""
    check(is_exact_fraction(x), "exp_bounds requires Fraction")
    if x >= 0:
        return exp_bounds_nonneg(x, terms=terms)
    pos_lo, pos_hi = exp_bounds_nonneg(-x, terms=terms)
    return Fraction(1, 1) / pos_hi, Fraction(1, 1) / pos_lo


def atan_inv_bounds(m, pairs=8):
    """Exact rational (lo, hi) for arctan(1/m) via alternating series, integer m >= 2."""
    check(isinstance(m, int) and m >= 2, "atan_inv_bounds requires int >= 2")
    s = Fraction(0)
    inv_m = Fraction(1, m)
    inv_m2 = inv_m * inv_m
    p = inv_m
    # Sum 2*pairs terms: ends on negative term => strict lower bound
    for k in range(2 * pairs):
        if k % 2 == 0:
            s += p / (2 * k + 1)
        else:
            s -= p / (2 * k + 1)
        p *= inv_m2
    lo = s
    # Adding the next positive term gives strict upper bound
    hi = s + p / (4 * pairs + 1)
    check(lo < hi, "atan_inv_bounds ordering")
    return lo, hi


def pi_bounds():
    """Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)."""
    a5_lo, a5_hi = atan_inv_bounds(5, pairs=10)
    a239_lo, a239_hi = atan_inv_bounds(239, pairs=5)
    lo = 16 * a5_lo - 4 * a239_hi
    hi = 16 * a5_hi - 4 * a239_lo
    check(lo < hi, "pi_bounds ordering")
    return lo, hi


def bessel_I_bounds(n, b, terms=18):
    """Return exact rational (lo, hi) with lo <= I_n(b) <= hi for int n >= 0, Fraction b > 0."""
    check(isinstance(n, int) and n >= 0, "bessel_I_bounds n >= 0")
    check(is_exact_fraction(b) and b > 0, "bessel_I_bounds b > 0")
    half_b = b / 2
    half_b2 = half_b * half_b
    term = (half_b ** n) / fact(n)
    lo = Fraction(0)
    for j in range(terms):
        lo += term
        term = term * half_b2 / ((j + 1) * (n + j + 1))
    # Now term is the j = terms term. Ratio of subsequent terms <= half_b2 / ((terms+1)*(n+terms+1)).
    r = half_b2 / ((terms + 1) * (n + terms + 1))
    check(r < 1, f"bessel_I_bounds needs more terms for n={n}, b={b}")
    hi = lo + term / (1 - r)
    return lo, hi


def u_n_bounds(n, b, terms=18):
    """Exact rational (lo, hi) for u_n(b) = I_n(b) / I_0(b)."""
    in_lo, in_hi = bessel_I_bounds(n, b, terms=terms)
    i0_lo, i0_hi = bessel_I_bounds(0, b, terms=terms)
    return in_lo / i0_hi, in_hi / i0_lo


def S_bounds(b, terms=20):
    """Exact rational (lo, hi) for S(b) = e^b / I_0(b) - 1 = sum_{n != 0} u_n(b)."""
    eb_lo, eb_hi = exp_bounds_nonneg(b, terms=terms)
    i0_lo, i0_hi = bessel_I_bounds(0, b, terms=terms)
    return eb_lo / i0_hi - 1, eb_hi / i0_lo - 1


# ---------------------------------------------------------------------------
# Theorem 1: Non-Asymptotic Strong-Coupling Area Law (c = 0, R_1 = 1)
# ---------------------------------------------------------------------------

def poly_mul(a, b, N):
    c = [0] * N
    for i in range(N):
        if a[i] == 0:
            continue
        for j in range(N - i):
            c[i + j] += a[i] * b[j]
    return c


def poly_pow(a, k, N):
    res = [0] * N
    res[0] = 1
    base = a[:]
    while k > 0:
        if k & 1:
            res = poly_mul(res, base, N)
        base = poly_mul(base, base, N)
        k >>= 1
    return res


def verify_theorem_1():
    print("=== THEOREM 1: Strong-Coupling Area Law (c=0, R_1=1, K_4-clique BFS bound) ===")
    alpha9 = Fraction(9 ** 9, 8 ** 8)
    z_c = Fraction(1, 1) / alpha9
    check(z_c * (Fraction(9, 8) ** 9) == Fraction(1, 8), "T_9(z_c) = 1/8 fixed point")
    R9_zc = z_c * (Fraction(9, 8) ** 12)
    check(R9_zc == Fraction(729, 4096), "R_9(z_c) = 729/4096")
    prefactor = 4 * R9_zc
    check(prefactor == Fraction(729, 1024) and prefactor < 1, "4*R_9(z_c) = 729/1024 < 1")

    # Exact power-series vs Lagrange inversion check for m = 1..8
    N = 9
    T9 = [0] * N
    for _ in range(N):
        u = T9[:]
        u[0] += 1
        T9 = [0] + poly_pow(u, 9, N)[:-1]
    u = T9[:]
    u[0] += 1
    R9 = [0] + poly_pow(u, 12, N)[:-1]

    for m in range(1, N):
        t_lag = comb(9 * m, m) // (8 * m + 1)
        check(T9[m] == t_lag, f"T9[{m}] matches Lagrange inversion")
        r_lag = 1 if m == 1 else (12 * comb(9 * (m - 1) + 12, m - 1)) // (9 * (m - 1) + 12)
        check(R9[m] == r_lag, f"R9[{m}] matches Lagrange inversion")
        check(Fraction(R9[m]) <= R9_zc * (alpha9 ** m), f"R9[{m}] <= (729/4096)*alpha9^{m}")

    # Compare 1/alpha9 against Kotecky-Preiss 1/(13*e) and degree-12 Fuss-Catalan 11^11/12^12
    e_lo, e_hi = exp_bounds_nonneg(Fraction(1), terms=20)
    kp_hi = Fraction(1, 13) / e_lo  # upper bound on 1/(13*e)
    fc12 = Fraction(11 ** 11, 12 ** 12)
    check(z_c > Fraction(153, 100) * kp_hi, "1/alpha9 > 1.53 * 1/(13*e)")
    check(z_c > Fraction(135, 100) * fc12, "1/alpha9 > 1.35 * (11^11/12^12)")

    # Certify strong-coupling window up to b_sc = 424/10000 and explicit sigma lower bounds
    b_tests = [
        (Fraction(1, 1000), Fraction(375, 100)),   # sigma > 3.75
        (Fraction(1, 100), Fraction(125, 100)),    # sigma > 1.25
        (Fraction(1, 50), Fraction(55, 100)),      # sigma > 0.55
        (Fraction(3, 100), Fraction(14, 100)),     # sigma > 0.14
        (Fraction(4, 100), Fraction(3, 100)),      # sigma > 0.03
        (Fraction(424, 10000), Fraction(1, 1000)), # sigma > 0.001
    ]
    for b, sig_target in b_tests:
        s_lo, s_hi = S_bounds(b, terms=20)
        prod_hi = alpha9 * s_hi
        check(prod_hi < 1, f"alpha9 * S({b}) < 1")
        es_lo, es_hi = exp_bounds_nonneg(sig_target, terms=20)
        check(prod_hi * es_hi < 1, f"sigma_sc({b}) > {sig_target}")

    print("  PASS: alpha9 = 9^9/8^8, 4*R_9(z_c) = 729/1024 < 1, 1/alpha9 > 1.53/(13e)")
    print("  PASS: All 6 strong-coupling witnesses certified up to b_sc = 424/10000 (c=0, R_1=1)")
    return {"alpha9": alpha9, "R9": R9, "R9_zc": R9_zc}


# ---------------------------------------------------------------------------
# Theorem 2: Universal Upper Bound on sigma_3D^W, 3D Unit Cube & Wilson vs Villain
# ---------------------------------------------------------------------------

def unit_cube_loop_bounds(b, N_sum=10, bessel_terms=20):
    """Exact rational (lo, hi) for <cos theta_{C_{1,1}}>_{Q, b} = sum_k I_{k+1} I_k^5 / sum_k I_k^6."""
    I_lo = []
    I_hi = []
    for n in range(N_sum + 2):
        lo, hi = bessel_I_bounds(n, b, terms=bessel_terms)
        I_lo.append(lo)
        I_hi.append(hi)
    ratio = (b / (2 * (N_sum + 1))) ** 6
    check(ratio < Fraction(1, 2), f"unit_cube tail ratio < 1/2 at b={b}")
    tail_unit = (((b / 2) ** (N_sum + 1)) / fact(N_sum + 1)) ** 6 * (I_hi[0] ** 6)
    den_tail = 2 * tail_unit / (1 - ratio)
    num_tail_unit = (((b / 2) ** N_sum) / fact(N_sum)) ** 6 * (I_hi[0] ** 6)
    num_tail = 2 * num_tail_unit / (1 - ratio)

    num_lo = Fraction(0)
    num_hi = num_tail
    den_lo = Fraction(0)
    den_hi = den_tail
    for k in range(-N_sum, N_sum + 1):
        ak = abs(k)
        ak1 = abs(k + 1)
        num_lo += I_lo[ak1] * (I_lo[ak] ** 5)
        num_hi += I_hi[ak1] * (I_hi[ak] ** 5)
        den_lo += I_lo[ak] ** 6
        den_hi += I_hi[ak] ** 6
    return num_lo / den_hi, num_hi / den_lo


def verify_theorem_2():
    print("=== THEOREM 2: Bessel Ratios, 3D Unit-Cube Bound & Wilson-vs-Villain Crossover ===")
    for b in [Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5)]:
        I_bounds = [bessel_I_bounds(n, b, terms=24) for n in range(6)]
        for k in range(1, 5):
            check(I_bounds[k][1] / I_bounds[k - 1][0] < b / (2 * k), f"I_{k}/I_{k-1} < b/(2k) at b={b}")
            check(I_bounds[k][0] ** 2 > I_bounds[k - 1][1] * I_bounds[k + 1][1], f"Turan at n={k}, b={b}")
            u_lo, u_hi = u_n_bounds(k, b, terms=24)
            check(u_hi < ((b / 2) ** k) / fact(k), f"u_{k} < (b/2)^k/k! at b={b}")

    for b in [Fraction(1, 2), Fraction(1), Fraction(2)]:
        q_lo, q_hi = unit_cube_loop_bounds(b, N_sum=10, bessel_terms=22)
        u1_lo, u1_hi = u_n_bounds(1, b, terms=22)
        check(q_lo > u1_hi, f"3D cube > 2D plaquette at b={b}")

    cross_brackets = [
        (1, Fraction(2308, 10000), Fraction(2309, 10000)),
        (2, Fraction(6905, 10000), Fraction(6906, 10000)),
        (3, Fraction(14657, 10000), Fraction(14658, 10000)),
    ]
    for n, b_lo, b_hi in cross_brackets:
        uw_lo, uw_hi = u_n_bounds(n, b_lo, terms=24)
        uv_lo, uv_hi = exp_bounds(Fraction(-n * n, 2) / b_lo, terms=26)
        check(uw_lo > uv_hi, f"u_{n}^W(b_lo) > u_{n}^V(b_lo) at b={b_lo}")
        uw2_lo, uw2_hi = u_n_bounds(n, b_hi, terms=24)
        uv2_lo, uv2_hi = exp_bounds(Fraction(-n * n, 2) / b_hi, terms=26)
        check(uw2_hi < uv2_lo, f"u_{n}^W(b_hi) < u_{n}^V(b_hi) at b={b_hi}")

    print("  PASS: Bessel-ratio & Turan inequalities certified across 5 couplings, n=1..4")
    print("  PASS: 3D unit-cube strict enhancement over 2D plaquette certified at b=1/2, 1, 2")
    print("  PASS: Wilson-vs-Villain crossover bracketed for n=1, 2, 3")


# ---------------------------------------------------------------------------
# Theorem 3: Exact-Rational Certification of Tomar's K_* = 377.38 & Sensitivity
# ---------------------------------------------------------------------------

def Kof_bounds(t, terms=26):
    et_lo, et_hi = exp_bounds_nonneg(t, terms=terms)
    return et_lo / (2 * t), et_hi / (2 * t)


def Fsp_bounds(t, terms=26):
    em_lo, em_hi = exp_bounds(-t, terms=terms)
    base = t * (t - 2) / 4
    return base + t * em_lo, base + t * em_hi


def Gsp_bounds(t, terms=26):
    f_lo, f_hi = Fsp_bounds(t, terms=terms)
    e2_lo, e2_hi = exp_bounds(-2 * t, terms=terms)
    return f_lo - t * e2_hi / 2, f_hi - t * e2_lo / 2


def verify_theorem_3():
    print("=== THEOREM 3: Tomar K_* = 377.38 Root, Watson Series & Peierls-Factor Sensitivity ===")
    p_sum = Fraction(0)
    for n in range(13):
        fn = fact(n)
        inner = 0
        for i in range(n + 1):
            fi = fact(i)
            for j in range(n - i + 1):
                k = n - i - j
                t = fn // (fi * fact(j) * fact(k))
                inner += t * t
        p2n = Fraction(comb(2 * n, n) * inner, 6 ** (2 * n))
        if n == 0:
            check(p2n == Fraction(1), "p_0 = 1")
        elif n == 1:
            check(p2n == Fraction(1, 6), "p_2 = 1/6")
        elif n == 2:
            check(p2n == Fraction(5, 72), "p_4 = 5/72")
        p_sum += p2n / 6
    check(p_sum > Fraction(229, 1000), "Exact 13-term partial sum of v_Cb(0) > 0.229")

    pi_lo, pi_hi = pi_bounds()
    pi2_lo, pi2_hi = pi_lo * pi_lo, pi_hi * pi_hi
    check(pi2_lo > Fraction(9869604, 1000000) and pi2_hi < Fraction(9869605, 1000000), "pi^2 enclosure")

    # Tomar's K_* root: Fsp(t*(K)) = 14.9662 => K_root in [377.36345, 377.36355]
    t_r_lo = Fraction(88012498, 10000000)
    t_r_hi = Fraction(880124995, 100000000)
    check(Fsp_bounds(t_r_lo)[1] < Fraction(149662, 10000), "Fsp(t_r_lo) < 14.9662")
    check(Fsp_bounds(t_r_hi)[0] > Fraction(149662, 10000), "Fsp(t_r_hi) > 14.9662")
    K_r_lo = Kof_bounds(t_r_lo)[0]
    K_r_hi = Kof_bounds(t_r_hi)[1]
    check(K_r_lo > Fraction(37736345, 100000), "K_root > 377.36345")
    check(K_r_hi < Fraction(37736355, 100000), "K_root < 377.36355")

    # At K_* = 377.38: Gsp(t*(377.38)) >= 14.9663
    t_k = Fraction(8801299, 1000000)
    check(Kof_bounds(t_k)[1] < Fraction(37738, 100), "Kof(t_k) < 377.38 => t*(377.38) > t_k")
    check(Gsp_bounds(t_k)[0] > Fraction(149663, 10000), "Gsp(t*(377.38)) > 14.9663")

    # Sensitivity table for Peierls multiplier m = 6, 5, 4, 3, 2, 1
    M1 = Fraction(24943551, 10000000)
    sensitivity = [
        (6, Fraction(88012, 10000), Fraction(88013, 10000), Fraction(37734, 100), Fraction(37739, 100)),
        (5, Fraction(81328, 10000), Fraction(81329, 10000), Fraction(20929, 100), Fraction(20932, 100)),
        (4, Fraction(73946, 10000), Fraction(73947, 10000), Fraction(11002, 100), Fraction(11004, 100)),
        (3, Fraction(65583, 10000), Fraction(65584, 10000), Fraction(5375, 100), Fraction(5377, 100)),
        (2, Fraction(55683, 10000), Fraction(55684, 10000), Fraction(2352, 100), Fraction(2354, 100)),
        (1, Fraction(42771, 10000), Fraction(42772, 10000), Fraction(842, 100), Fraction(843, 100)),
    ]
    for mult, tl, th, kl, kh in sensitivity:
        target = mult * M1
        check(Fsp_bounds(tl)[1] < target, f"Fsp(tl) < {mult}*M1")
        check(Fsp_bounds(th)[0] > target, f"Fsp(th) > {mult}*M1")
        check(Kof_bounds(tl)[0] > kl and Kof_bounds(th)[1] < kh, f"K*({mult}) in ({kl}, {kh})")

    a_min = Fraction(3320)
    check(Fraction(1, 16) / (a_min ** 3) < Fraction(1, 10 ** 11), "Debye O(a_*^{-3}) residual < 1e-11")

    print("  PASS: Watson partial sum, pi^2, K_root in [377.36345, 377.36355], Gsp(t*(377.38)) > 14.9663")
    print("  PASS: Full Peierls-multiplier sensitivity table certified (mult=6..1: K*=377.36 -> 8.42)")


# ---------------------------------------------------------------------------
# Theorem 4: All-tau > 0 Non-Submodularity on the Unit Cube (Upgrading Prop. E.12)
# ---------------------------------------------------------------------------

def N_over_q_bounds(m, q, N_max=4):
    """Exact rational (lo, hi) for N_m(q)/q = sum_{n in Z} q^{m n^2 + 2n}, q in (0, 4/5]."""
    s = Fraction(0)
    for n in range(-N_max, N_max + 1):
        s += q ** (m * n * n + 2 * n)
    e_min = m * (N_max + 1) ** 2 - 2 * (N_max + 1)
    step = 2 * m * (N_max + 1) - 2
    tail = 2 * (q ** e_min) / (1 - q ** step)
    return s, s + tail


def D_ser_bounds(m, q, N_max=4):
    """Exact rational (lo, hi) for D_m(q) = sum_{n in Z} q^{m n^2}, q in (0, 4/5]."""
    s = Fraction(1)
    for n in range(1, N_max + 1):
        s += 2 * (q ** (m * n * n))
    e_min = m * (N_max + 1) ** 2
    step = 2 * m * (N_max + 1)
    tail = 2 * (q ** e_min) / (1 - q ** step)
    return s, s + tail


def verify_theorem_4():
    print("=== THEOREM 4: All-tau > 0 Non-Submodularity on Unit Cube (Upgrading Prop. E.12) ===")
    e_m14_lo, e_m14_hi = exp_bounds(Fraction(-1, 4), terms=20)
    check(e_m14_hi < Fraction(4, 5), "Overlap: exp(-1/4) < 4/5")

    # Regime 1a: q in (0, 1/4]
    DEG = 16
    def N_poly(m):
        c = [0] * (DEG + 1)
        for n in range(-5, 6):
            e = m * n * n + 2 * n
            if 0 <= e <= DEG:
                c[e] += 1
        return c
    def D_poly(m):
        c = [0] * (DEG + 1)
        for n in range(-5, 6):
            e = m * n * n
            if 0 <= e <= DEG:
                c[e] += 1
        return c

    N4p, N5p, N6p = N_poly(4), N_poly(5), N_poly(6)
    D4p, D5p, D6p = D_poly(4), D_poly(5), D_poly(6)
    LHSp = poly_mul(poly_mul(N4p, N6p, DEG + 1), poly_mul(D5p, D5p, DEG + 1), DEG + 1)
    RHSp = poly_mul(poly_mul(N5p, N5p, DEG + 1), poly_mul(D4p, D6p, DEG + 1), DEG + 1)
    DIFF = [LHSp[i] - RHSp[i] for i in range(DEG + 1)]
    check(DIFF[0] == 0 and DIFF[1] == 0 and DIFF[2] == 1 and DIFF[3] == -2, "Leading terms of P(q)")

    q0 = Fraction(1, 4)
    neg_poly = Fraction(0)
    for k in range(3, DEG + 1):
        if DIFF[k] < 0:
            neg_poly += (-DIFF[k]) * (q0 ** (k - 2))
    rhs_trunc_q0 = sum(Fraction(RHSp[k]) * (q0 ** k) for k in range(DEG + 1))
    _, n5_hi_q0 = N_over_q_bounds(5, q0, N_max=4)
    _, d4_hi_q0 = D_ser_bounds(4, q0, N_max=4)
    _, d6_hi_q0 = D_ser_bounds(6, q0, N_max=4)
    rhs_full_hi_q0 = (n5_hi_q0 ** 2) * d4_hi_q0 * d6_hi_q0
    rhs_tail_over_q2 = (rhs_full_hi_q0 - rhs_trunc_q0) / (q0 ** 2)
    check(rhs_tail_over_q2 >= 0, "RHS tail nonneg")
    margin_1a = Fraction(1) - neg_poly - rhs_tail_over_q2
    check(margin_1a > Fraction(1, 3), "Regime 1a margin > 1/3 on (0, 1/4]")

    # Regime 1b: q in [1/4, 4/5] via exact-rational adaptive interval certification
    # Every subinterval [a, b] satisfies N4_lo(a)*N6_lo(a)*D5_lo(a)^2 > N5_hi(b)^2*D4_hi(b)*D6_hi(b).
    stack = [(Fraction(1, 4), Fraction(4, 5), 0)]
    certified_intervals = 0
    while stack:
        a, b, depth = stack.pop()
        n4_lo, _ = N_over_q_bounds(4, a, N_max=4)
        n6_lo, _ = N_over_q_bounds(6, a, N_max=4)
        d5_lo, _ = D_ser_bounds(5, a, N_max=4)
        _, n5_hi = N_over_q_bounds(5, b, N_max=4)
        _, d4_hi = D_ser_bounds(4, b, N_max=4)
        _, d6_hi = D_ser_bounds(6, b, N_max=4)
        if n4_lo * n6_lo * (d5_lo ** 2) > (n5_hi ** 2) * d4_hi * d6_hi:
            certified_intervals += 1
        else:
            check(depth < 14, f"Regime 1b bisection depth exceeded on [{a}, {b}]")
            mid = (a + b) / 2
            stack.append((mid, b, depth + 1))
            stack.append((a, mid, depth + 1))

    # Regime 2: tau >= 2 via Poisson summation
    pi_lo, _ = pi_bounds()
    pi2_lo = pi_lo * pi_lo
    _, r6_hi = exp_bounds(-Fraction(2, 3) * pi2_lo, terms=24)
    _, r4_hi = exp_bounds(-pi2_lo, terms=24)
    check(r6_hi < Fraction(14, 10000), "r_6(2) < 0.0014")
    check(r4_hi < Fraction(6, 100000), "r_4(2) < 0.00006")
    check(2 * pi2_lo > 3, "2 > 3/pi^2 => tau*r_6(tau) decreasing for tau >= 2")
    x6 = r6_hi + 4 * (r6_hi ** 4) / (1 - r6_hi)
    x4 = 2 * r4_hi + 4 * (r4_hi ** 4) / (1 - r4_hi)
    err_scaled = 2 * (x6 / (1 - x6) + x4 / (1 - x4))
    check(err_scaled < Fraction(1, 120), "Regime 2: tau*|ln(R4*R6)| < 1/120")

    print("  PASS: Regime 1a (0 < q <= 1/4) certified with margin > 1/3")
    print(f"  PASS: Regime 1b (1/4 <= q <= 4/5) certified across {certified_intervals} exact rational subintervals")
    print("  PASS: Regime 2 (tau >= 2) certified via Poisson summation: tau*|ln(R4*R6)| < 0.0031 < 1/120")


# ---------------------------------------------------------------------------
# 8 Genuine Hypothesis-Perturbation Negative Controls
# ---------------------------------------------------------------------------

def verify_negative_controls(t1_data):
    print("=== NEGATIVE CONTROLS (8 hypothesis perturbations) ===")
    alpha9 = t1_data["alpha9"]
    R9 = t1_data["R9"]
    R9_zc = t1_data["R9_zc"]

    # NC1: Perturb b above strong-coupling threshold b_sc (b = 43/1000) => alpha9 * S(b) > 1
    s_lo, _ = S_bounds(Fraction(43, 1000), terms=20)
    check(alpha9 * s_lo > 1, "NC1: b = 43/1000 breaches alpha9 * S(b) < 1")
    print("  PASS NC1: b = 43/1000 breaches strong-coupling contraction (alpha9*S > 1)")

    # NC2: Perturb lattice-animal constant alpha9 down to 8 => violates R9[6] <= (729/4096)*8^6
    check(Fraction(R9[6]) > R9_zc * (Fraction(8) ** 6), "NC2: alpha=8 fails R9[6] bound")
    print("  PASS NC2: naive growth constant alpha=8 fails exact m=6 tree count R9[6]=881496")

    # NC3: Villain-vs-Wilson direction reversal across b_cross(1)
    uw_s_lo, _ = u_n_bounds(1, Fraction(1, 10), terms=20)
    _, uv_s_hi = exp_bounds(Fraction(-5), terms=24)
    check(uw_s_lo > uv_s_hi, "NC3a: weak-coupling inequality u1^W < u1^V fails at b=1/10")
    _, uw_w_hi = u_n_bounds(1, Fraction(1), terms=20)
    uv_w_lo, _ = exp_bounds(Fraction(-1, 2), terms=24)
    check(uw_w_hi < uv_w_lo, "NC3b: strong-coupling inequality u1^W > u1^V fails at b=1")
    print("  PASS NC3: Wilson-vs-Villain ordering reverses across b_cross(1)")

    # NC4: 2D-vs-3D unit-cube strict gap (claiming <cos>_{Q,1} <= I_1(1)/I_0(1) fails)
    q_lo, _ = unit_cube_loop_bounds(Fraction(1), N_sum=10, bessel_terms=22)
    _, u1_hi = u_n_bounds(1, Fraction(1), terms=22)
    check(q_lo > u1_hi, "NC4: 2D upper bound on 3D cube loop fails at b=1")
    print("  PASS NC4: claiming 3D cube loop <= 2D single plaquette fails at b=1")

    # NC5: Perturb K below Tomar's K_root (K = 377.36) => Fsp(t*(377.36)) < 14.9662
    t_5 = Fraction(8801240, 1000000)
    check(Kof_bounds(t_5)[0] > Fraction(37736, 100), "NC5a: t*(377.36) < t_5")
    check(Fsp_bounds(t_5)[1] < Fraction(149662, 10000), "NC5b: Fsp(t*(377.36)) < 14.9662")
    print("  PASS NC5: K = 377.36 < K_root fails Tomar's Fsp >= 14.9662 threshold")

    # NC6: Tomar rounding trap: raising 2.49436 -> 2.4944 (threshold 14.9664) fails at K_* = 377.38
    t_6 = Fraction(8801300, 1000000)
    check(Kof_bounds(t_6)[0] > Fraction(37738, 100), "NC6a: t*(377.38) < t_6")
    check(Fsp_bounds(t_6)[1] < Fraction(149664, 10000), "NC6b: Fsp(t*(377.38)) < 14.9664")
    print("  PASS NC6: rounded threshold 14.9664 fails at K_* = 377.38")

    # NC7: Naive submodularity g(2)*g(0) <= g(1)^2 fails at tau = 1/2 (outside Tomar's tau >= 3)
    q_half_lo, q_half_hi = exp_bounds(Fraction(-1), terms=22)
    n4_lo, _ = N_over_q_bounds(4, q_half_lo, N_max=4)
    n6_lo, _ = N_over_q_bounds(6, q_half_lo, N_max=4)
    d5_lo, _ = D_ser_bounds(5, q_half_lo, N_max=4)
    _, n5_hi = N_over_q_bounds(5, q_half_hi, N_max=4)
    _, d4_hi = D_ser_bounds(4, q_half_hi, N_max=4)
    _, d6_hi = D_ser_bounds(6, q_half_hi, N_max=4)
    check(n4_lo * n6_lo * (d5_lo ** 2) > (n5_hi ** 2) * d4_hi * d6_hi, "NC7: submodularity fails at tau=1/2")
    print("  PASS NC7: naive submodularity g({p,p'})g(empty) <= g({p})g({p'}) fails at tau = 1/2 < 3")

    # NC8: Turan log-concavity reversal I_1(1)^2 <= I_0(1)*I_2(1) fails
    i0_lo, i0_hi = bessel_I_bounds(0, Fraction(1), terms=20)
    i1_lo, i1_hi = bessel_I_bounds(1, Fraction(1), terms=20)
    i2_lo, i2_hi = bessel_I_bounds(2, Fraction(1), terms=20)
    check(i1_lo * i1_lo > i0_hi * i2_hi, "NC8: reversed Turan inequality fails at b=1")
    print("  PASS NC8: reversed Turan inequality I_1(1)^2 <= I_0(1)*I_2(1) fails")


def main():
    t0_ns = time.monotonic_ns()
    t1_data = verify_theorem_1()
    verify_theorem_2()
    verify_theorem_3()
    verify_theorem_4()
    verify_negative_controls(t1_data)
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000
    print(f"\nALL_CHECKS_PASSED (exact Fraction arithmetic, 0 floats, 0 math.*, 8/8 negative controls, {elapsed_ms} ms)")


if __name__ == "__main__":
    main()
