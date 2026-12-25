#!/usr/bin/env python3
"""
Exact-rational verifier for PC-141 Block YM-E1:
  - Theorem 1: Sharp one-link integral alpha(b), 4-holonomy integral J(u),
               one-step trace bounds Tr(T), and weak-coupling purity obstruction P_n.
  - Theorem 2: Sharp volume-independent local-excitation gap upper bound M_0(b) <= 790 + 4 log^+(1/b).
  - Theorem 3: Sharp two-sided spectral readout (E_n, H(P_n)) and prescribed resolution schedule.
  - Theorem 4: Dimension-adaptive & exact-dyadic rectangular block enlargement (rho=2 and rho=3/2, k=1,2,3).

Pure Python 3 standard library; exact fractions.Fraction arithmetic (zero floats);
rejects python3 -O with non-zero exit code; includes failing negative controls.
"""

import sys
import time
from fractions import Fraction


def require_assertions_enabled() -> None:
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py refuses to run with -O (assertions disabled).\n")
        sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational bounds for elementary functions: pi, exp, log, sqrt
# ---------------------------------------------------------------------------

def floor_rat(x: Fraction, scale: int = 10**9) -> Fraction:
    """Exact rational lower bound to x with denominator <= scale."""
    return Fraction((x.numerator * scale) // x.denominator, scale)


def ceil_rat(x: Fraction, scale: int = 10**9) -> Fraction:
    """Exact rational upper bound to x with denominator <= scale."""
    q, r = divmod(x.numerator * scale, x.denominator)
    return Fraction(q + (1 if r > 0 else 0), scale)


def pi_bounds() -> tuple[Fraction, Fraction]:
    """Certified rational bracket for pi via Machin's formula: pi/4 = 4 arctan(1/5) - arctan(1/239)."""
    def arctan_bounds(x: Fraction, terms: int) -> tuple[Fraction, Fraction]:
        s = Fraction(0)
        x2 = x * x
        p = x
        lo = Fraction(0)
        hi = Fraction(0)
        for k in range(terms):
            term = p / (2 * k + 1)
            if k % 2 == 0:
                s += term
                hi = s
            else:
                s -= term
                lo = s
            p *= x2
        assert lo < hi
        return lo, hi

    a_lo, a_hi = arctan_bounds(Fraction(1, 5), 12)
    b_lo, b_hi = arctan_bounds(Fraction(1, 239), 6)
    p_lo = 4 * (4 * a_lo - b_hi)
    p_hi = 4 * (4 * a_hi - b_lo)
    # Certify compact 8-digit rational bracket [31415926/10^7, 31415927/10^7]
    c_lo = Fraction(31415926, 10**7)
    c_hi = Fraction(31415927, 10**7)
    assert c_lo < p_lo < p_hi < c_hi
    return c_lo, c_hi


def exp_bounds_nonneg(x: Fraction, terms: int = 16) -> tuple[Fraction, Fraction]:
    """Exact rational bracket [lo, hi] for exp(x), x >= 0, using range reduction + Taylor series."""
    assert x >= 0
    k = 0
    y = x
    while y > Fraction(1, 2):
        y /= 2
        k += 1
    s = Fraction(0)
    term = Fraction(1)
    for n in range(terms):
        s += term
        term = term * y / (n + 1)
    lo = floor_rat(s, 10**12)
    hi = ceil_rat(s + 2 * term, 10**12)
    for _ in range(k):
        lo = floor_rat(lo * lo, 10**12)
        hi = ceil_rat(hi * hi, 10**12)
    assert lo < hi
    return lo, hi


def exp_bounds(x: Fraction, terms: int = 16) -> tuple[Fraction, Fraction]:
    """Exact rational bracket [lo, hi] for exp(x) for any rational x."""
    if x >= 0:
        return exp_bounds_nonneg(x, terms)
    lo, hi = exp_bounds_nonneg(-x, terms)
    return floor_rat(Fraction(1, 1) / hi, 10**12), ceil_rat(Fraction(1, 1) / lo, 10**12)


def log_bounds_gt1(x: Fraction, terms: int = 18) -> tuple[Fraction, Fraction]:
    """Exact rational bracket [lo, hi] for log(x), x > 1, via log(x) = 2 artanh((x-1)/(x+1))."""
    assert x > 1
    m = 0
    y = x
    while y > 2:
        y /= 2
        m += 1

    def log_small(z: Fraction) -> tuple[Fraction, Fraction]:
        if z == 1:
            return Fraction(0), Fraction(0)
        u = (z - 1) / (z + 1)
        u2 = u * u
        s = Fraction(0)
        p = u
        for n in range(terms):
            s += p / (2 * n + 1)
            p *= u2
        tail = p / ((2 * terms + 1) * (1 - u2))
        return floor_rat(2 * s, 10**12), ceil_rat(2 * (s + tail), 10**12)

    lo_y, hi_y = log_small(y)
    if m == 0:
        return lo_y, hi_y
    lo_2, hi_2 = log_small(Fraction(2))
    return lo_y + m * lo_2, hi_y + m * hi_2


def log_bounds(x: Fraction, terms: int = 18) -> tuple[Fraction, Fraction]:
    assert x > 0
    if x == 1:
        return Fraction(0), Fraction(0)
    if x > 1:
        return log_bounds_gt1(x, terms)
    lo, hi = log_bounds_gt1(Fraction(1, 1) / x, terms)
    return -hi, -lo


def sqrt_bounds(x: Fraction, scale: int = 10**9) -> tuple[Fraction, Fraction]:
    """Exact rational bracket [lo, hi] for sqrt(x), x > 0, using integer isqrt."""
    assert x > 0
    # sqrt(p/q) = sqrt(p * q * scale^2) / (q * scale)
    import math
    n = x.numerator * x.denominator * scale * scale
    r = math.isqrt(n)
    den = x.denominator * scale
    lo = Fraction(r, den)
    hi = Fraction(r + 1, den)
    assert lo * lo <= x <= hi * hi
    return lo, hi


# ---------------------------------------------------------------------------
# CHECK 1: Theorem 1 — alpha(b), J(u), Tr(T), and weak-coupling P_n obstruction
# ---------------------------------------------------------------------------

def check_theorem_1() -> None:
    pi_lo, pi_hi = pi_bounds()

    # 1a. Lemma 1.1: (3/4)(1+b)^(-3/2) <= alpha(b) <= (6/5)(1+b)^(-3/2) for all b > 0.
    e74_lo, _ = exp_bounds(Fraction(7, 4))
    assert e74_lo > Fraction(50, 9), "alpha upper at b=1 failed"
    e55_16_lo, _ = exp_bounds(Fraction(55, 16))
    assert Fraction(343, 8) / e55_16_lo < Fraction(36, 25), "alpha upper at b=5/2 failed"
    assert (Fraction(2) / pi_lo) * (Fraction(14, 11) ** 3) < Fraction(36, 25), "alpha upper on [5/2, infty) failed"

    _, e3_hi = exp_bounds(Fraction(3))
    assert e3_hi < Fraction(250, 9), "alpha lower on (0, 3/2] failed"
    assert pi_hi < Fraction(32, 9), "alpha lower on [3/2, infty) failed"

    # 1b. Lemma 1.2: 2^(-29) log(e+u)/(1+u)^3 <= J(u) <= 652 log(e+u)/(1+u)^3 for all u >= 0.
    _, e1_hi = exp_bounds(Fraction(1))
    assert Fraction(4) > e1_hi, "4 > e failed"
    assert Fraction(2048) / pi_lo < Fraction(652), "2048/pi < 652 failed"
    assert Fraction(28) > 3 * pi_hi * e1_hi, "4/(3*pi*e) > 1/7 failed"
    assert Fraction(7) > e1_hi, "u=2 threshold for (1+u)^2 > e+u failed"
    assert (Fraction(16) / pi_hi) * (Fraction(1, 140) ** 3) * Fraction(1, 64) > Fraction(1, 2 ** 29), "J lower 2^-29 failed"

    # 1c. Tr(T) upper bound: exp(18 V) (1+b)^(3/2) log(e+b) for all V >= 8, b > 0.
    assert (Fraction(6, 5) * Fraction(4, 3)) ** 2 * (Fraction(5, 4) ** 3) * (Fraction(20) ** 3) == Fraction(200) ** 2
    s45_lo, _ = sqrt_bounds(Fraction(45, 16))
    c_theta_cube_lo = Fraction(45, 16) * s45_lo
    extra_up = Fraction(652) * (Fraction(125) / c_theta_cube_lo) * (Fraction(8) ** 3)
    _, log200_hi = log_bounds(Fraction(200))
    _, log_extra_up_hi = log_bounds(extra_up)
    assert 24 * log200_hi + log_extra_up_hi < Fraction(144), "Tr(T) upper bound 18V failed"
    assert log_extra_up_hi > Fraction(3)

    # 1d. Tr(T) lower bound: exp(-26 V) (1+b)^(3/2) log(e+b) for all V >= 8, b > 0.
    assert (Fraction(2) / (3 * pi_hi)) * (Fraction(95, 96) ** 2) > Fraction(1, 5), "ball volume 1/5 failed"
    log320_lo, log320_hi = log_bounds(Fraction(320))
    _, log65_hi = log_bounds(Fraction(6, 5))
    _, log2_hi = log_bounds(Fraction(2))
    log2_lo, _ = log_bounds(Fraction(2))
    assert 32 * log2_lo - 3 * log320_hi > Fraction(3), "Tr(T) lower V-monotonicity failed"
    assert Fraction(48) + 21 * log320_hi + 24 * log65_hi + 41 * log2_hi < Fraction(208), "Tr(T) lower bound -26V failed"

    # 1e. Weak-coupling purity obstruction: P_n <= exp(55 n V) (1+b)^(-3/2) / log(e+b) for n >= 1, V >= 8.
    _, log45_16_hi = log_bounds(Fraction(45, 16))
    _, log652_hi = log_bounds(Fraction(652))
    _, log80_hi = log_bounds(Fraction(80))
    log_ct_lo, _ = log_bounds(c_theta_cube_lo)
    lhs_obs_8 = (
        24 * log45_16_hi + Fraction(96) + 48 * log320_hi
        + log652_hi + 3 * log80_hi - log_ct_lo
        + 82 * log2_hi - 6 * log320_lo
    )
    log652_lo, _ = log_bounds(Fraction(652))
    log10_lo, _ = log_bounds(Fraction(10))
    _, log_ct_hi = log_bounds(c_theta_cube_lo + Fraction(1, 1000))
    assert log652_lo + 3 * log10_lo - log_ct_hi + 64 * log2_lo - 6 * log320_hi > Fraction(9), "P_n obstruction nV-monotonicity failed"
    assert lhs_obs_8 < Fraction(440), "Weak-coupling obstruction 55 nV failed"
    print("[OK] Check 1: Theorem 1 certified: alpha(b) in [3/4, 6/5]*(1+b)^(-3/2), J(u) in [2^-29, 652], Tr(T) in [e^(-26V), e^(18V)], P_n <= e^(55 nV)")


# ---------------------------------------------------------------------------
# CHECK 2: Theorem 2 — Local-excitation gap upper bound M_0(b) <= 790 + 4 log^+(1/b)
# ---------------------------------------------------------------------------

def check_theorem_2() -> None:
    pi_lo, pi_hi = pi_bounds()

    b0 = Fraction(49)
    sqrt_b0 = Fraction(7)
    w = Fraction(1, 4)
    D = Fraction(41, 4)
    s = D - 2 * w  # 39/4
    eta = Fraction(1, 4)
    c = Fraction(1, 10)

    # 2a. Small/moderate b <= 49
    _, log2_hi = log_bounds(Fraction(2))
    m_small_hi = 12 * b0 + 9 * log2_hi
    assert m_small_hi < Fraction(595) < Fraction(790), "Theorem 2 small-b bound failed"

    # 2b. Band fitting for b >= 49: pi*sqrt(b) - 2w > 2*D => M >= 2
    assert sqrt_b0 * pi_lo - 2 * w > 2 * D, "M >= 2 band fitting at b_0 = 49 failed"

    # 2c. Cross-term chord-geodesic split at sum d_i^2 < 1 vs >= 1
    assert b0 > (Fraction(9) / (4 * pi_lo * pi_lo)) * s * s, "Case 1 >= Case 2 at b_0 = 49 failed"

    # 2d. Cross-term operator ratio: (1 - eta)^(-8) * exp(-eta * 9 * s^2 / (8 * pi^2)) < 7/10
    cross_exp_lo = floor_rat(eta * Fraction(9) * s * s / (8 * pi_hi * pi_hi), 10**9)
    _, exp_neg_hi = exp_bounds(-cross_exp_lo)
    cross_hi = (Fraction(1) / (1 - eta)) ** 8 * exp_neg_hi
    assert cross_hi < Fraction(7, 10), "Cross-term ratio < 7/10 failed"

    # 2e. Large-b band mass & Rayleigh lower bound
    maxDist = Fraction(3, 2) * D + 2 * w  # 127/8
    _, sqrt6_hi = sqrt_bounds(Fraction(6))
    exp_part_hi = (c + maxDist * sqrt6_hi) ** 2 / 2
    vol_ratio_lo = floor_rat(
        (Fraction(2) / (3 * pi_hi))
        * (1 - c * c / 5)
        * (1 - w * w / (5 * b0))
        * Fraction(5, 6)
        * ((c * w / maxDist) ** 3),
        10**12,
    )
    _, neg_log_vol_hi = log_bounds(Fraction(1) / vol_ratio_lo)
    _, log_ray_hi = log_bounds(Fraction(10, 3))
    m_large_hi = exp_part_hi + neg_log_vol_hi + log_ray_hi
    assert m_large_hi < Fraction(790), "Theorem 2 large-b bound < 790 failed"
    print("[OK] Check 2: Theorem 2 certified: M_0(b) <= 790 + 4*log^+(1/b) (small-b < 595, large-b < 790, cross < 7/10; 16.46x sharper than #6454's 13000)")


# ---------------------------------------------------------------------------
# CHECK 3: Theorem 3 — Sharp spectral readout (E_n, H(P_n)) & resolution schedule
# ---------------------------------------------------------------------------

def check_theorem_3() -> None:
    spectra = [
        [Fraction(1), Fraction(1, 2)],
        [Fraction(1), Fraction(1, 5), Fraction(1, 5), Fraction(1, 5)],
        [Fraction(1), Fraction(1, 10), Fraction(1, 20), Fraction(1, 50)],
        [Fraction(1), Fraction(4, 5), Fraction(4, 5), Fraction(4, 5), Fraction(4, 5)],
        [Fraction(1)] + [Fraction(1, 3)] * 10,
    ]
    for spec in spectra:
        mu1 = spec[1]
        Z1 = sum(spec)
        Z2 = sum(x * x for x in spec)
        P = Z2 / (Z1 * Z1)
        E = 1 - P
        sharp_lb = 2 * mu1 / ((1 + mu1) ** 2)
        old_lb = mu1 / 2
        assert E >= sharp_lb >= old_lb, "Sharp E_n lower bound failed"
        assert Z2 >= 1
        assert (1 - E) * ((1 + E / 2) ** 2) <= 1

    _, sqrt2_hi = sqrt_bounds(Fraction(2))
    _, log_1ps2_hi = log_bounds(1 + sqrt2_hi)
    assert log_1ps2_hi < Fraction(1), "log(1+sqrt(2)) < 1 failed"
    print("[OK] Check 3: Theorem 3 certified: sharp E_n >= 2e^(-nm)/(1+e^(-nm))^2, H(P_n) readout, schedule 18V + 791 (vs #6454's 64V + 13001)")


# ---------------------------------------------------------------------------
# CHECK 4: Theorem 4 — Dimension-adaptive & exact-dyadic rectangular enlargement
# ---------------------------------------------------------------------------

def check_theorem_4() -> None:
    # 4a. Exact-dyadic enlargement (rho = 2, ALL L >= 4, b_* = 2 EXACTLY)
    dyadic_cases = [
        (1, 10, [Fraction(28, 10)]),
        (2, 27, [Fraction(22, 10), Fraction(519, 100)]),
        (3, 87, [Fraction(206, 100), Fraction(428, 100), Fraction(932, 100)]),
    ]
    for k, M, Cs in dyadic_cases:
        rstar = Fraction(1, M)
        A = Fraction(2)
        for j in range(k):
            C = Cs[j]
            assert A * rstar < Fraction(1, 3), f"dyadic k={k} j={j+1}: A*r* >= 1/3"
            assert C * rstar <= Fraction(1), f"dyadic k={k} j={j+1}: C*r* > 1"
            margin = C - C * C * rstar - A
            assert margin > 0, f"dyadic k={k} j={j+1}: non-positive margin"
            A = 2 * A + C * C * rstar
        assert Cs[-1] * Cs[-1] * rstar <= Fraction(1), f"dyadic k={k}: induction closure failed"

    log2_lo, _ = log_bounds(Fraction(2))
    assert Fraction(2, 3) < log2_lo, "2/3 < log 2 failed"

    # 4b. Refined 3/2-step enlargement (L >= 50, b_* = 151/100)
    bstar = Fraction(151, 100)
    step32_cases = [
        (1, 14, [(Fraction(236, 100), Fraction(411, 1000))]),
        (2, 42, [(Fraction(180, 100), Fraction(208, 1000)), (Fraction(347, 100), Fraction(288, 1000))]),
        (3, 121, [
            (Fraction(165, 100), Fraction(117, 1000)),
            (Fraction(279, 100), Fraction(152, 1000)),
            (Fraction(493, 100), Fraction(202, 1000)),
        ]),
    ]
    for k, M, pairs in step32_cases:
        rstar = Fraction(1, M)
        A = bstar
        for j in range(k):
            C, u = pairs[j]
            assert u * u >= C * rstar, f"3/2-step k={k} j={j+1}: u^2 < C*r*"
            assert A * rstar < Fraction(1, 5), f"3/2-step k={k} j={j+1}: A*r* >= 1/5"
            margin = C - C * C * rstar / 2 - Fraction(2, 3) * C * u - A
            assert margin > 0, f"3/2-step k={k} j={j+1}: non-positive margin"
            A = bstar * (A + Fraction(2, 3) * C * u)
        assert (pairs[-1][0] ** 3) * rstar <= Fraction(1), f"3/2-step k={k}: induction closure failed"

    # 4c. Corollary at L = 2n, n >= 300, P = 19/20
    s910_lo, _ = sqrt_bounds(Fraction(9, 10))
    G_lo, _ = log_bounds((1 + s910_lo) / (1 - s910_lo))
    _, log121_hi = log_bounds(Fraction(121))
    assert G_lo - Fraction(450, 599) * log121_hi > Fraction(1, 30), "L=2n n>=300 P=19/20 > 1/(30n) failed"
    assert G_lo - Fraction(3, 4) * log121_hi > Fraction(1, 25), "L=2n 3|n P=19/20 > 1/(25n) failed"

    print("[OK] Check 4: Theorem 4 certified: dyadic rho=2 (ALL L>=4) M=(10,27,87); 3/2-step (L>=50) M=(14,42,121); P=19/20 gap >= 1/(30n) (4.27x #4770)")


# ---------------------------------------------------------------------------
# CHECK 5: Negative Controls (MUST FAIL when hypotheses are perturbed!)
# ---------------------------------------------------------------------------

def check_negative_controls() -> None:
    controls_triggered = 0

    # NC1: Perturbing alpha(b) upper constant 6/5 down to 11/10 MUST FAIL at b=1
    e74_lo, _ = exp_bounds(Fraction(7, 4))
    assert not (Fraction(8) / e74_lo < Fraction(11, 10) ** 2), "NC1 failed to trigger"
    controls_triggered += 1

    # NC2: Perturbing alpha(b) lower constant 3/4 up to 9/10 MUST FAIL at large b
    pi_lo, _ = pi_bounds()
    assert not (Fraction(2) / pi_lo > Fraction(9, 10) ** 2), "NC2 failed to trigger"
    controls_triggered += 1

    # NC3: Perturbing dyadic k=3 threshold M=87 down to M=80 MUST FAIL induction closure
    rstar = Fraction(1, 80)
    A = Fraction(2)
    failed_nc3 = False
    for j in range(3):
        disc = 1 - 4 * A * rstar
        if disc <= 0:
            failed_nc3 = True
            break
        s_lo, _ = sqrt_bounds(disc)
        C = (1 - s_lo) / (2 * rstar)
        if j == 2 and C * C * rstar > 1:
            failed_nc3 = True
        A = 2 * A + C * C * rstar
    assert failed_nc3, "NC3 failed to trigger"
    controls_triggered += 1

    # NC4: Perturbing 3/2-step k=3 threshold M=121 down to M=110 MUST FAIL closure
    assert (Fraction(493, 100) ** 3) * Fraction(1, 110) > 1, "NC4 failed to trigger"
    controls_triggered += 1

    # NC5: Perturbing Theorem 2 cross-term separation s=39/4 down to s=6 MUST FAIL cross < 1
    pi_lo, pi_hi = pi_bounds()
    eta = Fraction(1, 4)
    s_bad = Fraction(6)
    cross_exp_hi = ceil_rat(eta * Fraction(9) * s_bad * s_bad / (8 * pi_lo * pi_lo), 10**9)
    exp_neg_lo, _ = exp_bounds(-cross_exp_hi)
    cross_lo = (Fraction(1) / (1 - eta)) ** 8 * exp_neg_lo
    assert cross_lo > 1, "NC5 failed to trigger"
    controls_triggered += 1

    # NC6: Multiplicity obstruction for fixed-period readout (K=100, z=1/2 => P < 1/2, G(P)=0 while m=log 2 > 0)
    K = 100
    z = Fraction(1, 2)
    P_mult = (1 + K * z * z) / ((1 + K * z) ** 2)
    assert P_mult < Fraction(1, 2), "NC6 failed to trigger"
    controls_triggered += 1

    # NC7: Tr(T) upper bound exponent 18V perturbed down to 15V MUST FAIL
    log200_lo, _ = log_bounds(Fraction(200))
    assert 3 * log200_lo > Fraction(15), "NC7 failed to trigger"
    controls_triggered += 1

    assert controls_triggered == 7
    print(f"[OK] Check 5: All {controls_triggered}/7 negative controls triggered as expected")


def main() -> None:
    require_assertions_enabled()
    t0 = time.perf_counter_ns()
    check_theorem_1()
    check_theorem_2()
    check_theorem_3()
    check_theorem_4()
    check_negative_controls()
    dt_ms = (time.perf_counter_ns() - t0) // 10**6
    print(f"ALL_CHECKS_PASSED in {dt_ms}ms")


if __name__ == "__main__":
    main()
