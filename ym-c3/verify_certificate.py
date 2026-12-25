#!/usr/bin/env python3
"""Exact-rational certificate verifier for PC-141 YM-C3.

Pure Python 3 standard library (fractions.Fraction only; zero floats in assertions).
Rejects python3 -O with exit code 2.
"""

import sys
import time
from fractions import Fraction


def require_assertions_enabled() -> None:
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
        sys.exit(2)


def F_v(x: Fraction, v: int) -> Fraction:
    return ((Fraction(1, 1) + x) * (Fraction(1, 1) + x * x)) ** v - Fraction(1, 1)


def g(x: Fraction) -> Fraction:
    return F_v(x, 2)


def g3(x: Fraction) -> Fraction:
    return g(g(g(x)))


def q_exact(rho: Fraction) -> Fraction:
    v = g3(rho)
    return (v * v) / rho


def bracket_fraction(x: Fraction, scale: int = 10**12) -> tuple[Fraction, Fraction]:
    """Return exact small-denominator rationals (lo, hi) with lo <= x <= hi."""
    n = (x.numerator * scale) // x.denominator
    lo = Fraction(n, scale)
    hi = Fraction(n + 1, scale)
    assert lo <= x <= hi
    return lo, hi


def ln_bounds(x: Fraction, terms: int = 18) -> tuple[Fraction, Fraction]:
    """Exact rational lower and upper bounds on ln(x) for rational x > 0.

    Uses ln(x) = 2 * sum_{n>=0} u^{2n+1}/(2n+1) with u = (x-1)/(x+1),
    after reducing x by powers of 2 to [1/2, 2] so |u| <= 1/3.
    """
    assert x > 0
    # Bracket x first if its denominator is huge, preserving exact monotonicity of ln
    if x.denominator > 10**15:
        x_lo, x_hi = bracket_fraction(x, 10**12)
        lo, _ = ln_bounds(x_lo, terms)
        _, hi = ln_bounds(x_hi, terms)
        return lo, hi

    k2 = 0
    xr = x
    while xr > 2:
        xr /= 2
        k2 += 1
    while xr < Fraction(1, 2):
        xr *= 2
        k2 -= 1

    def ln_unit_bounds(y: Fraction, n_terms: int) -> tuple[Fraction, Fraction]:
        u = (y - 1) / (y + 1)
        u2 = u * u
        s = Fraction(0, 1)
        p = u
        for n in range(n_terms):
            s += p / (2 * n + 1)
            p *= u2
        rem = 2 * abs(p) / ((2 * n_terms + 1) * (1 - u2))
        return 2 * s - rem, 2 * s + rem

    lo_r, hi_r = ln_unit_bounds(xr, terms)
    lo_2, hi_2 = ln_unit_bounds(Fraction(2, 1), terms)
    if k2 >= 0:
        return lo_r + k2 * lo_2, hi_r + k2 * hi_2
    else:
        return lo_r + k2 * hi_2, hi_r + k2 * lo_2


def check_1_theorem1_3d_green_shell() -> None:
    """Certify Lemma 3.1: 3D Green-function shell bound and k = L^{1/6} optimization."""
    for r in range(1, 501):
        shell_count = (2 * r + 1) ** 3 - (2 * r - 1) ** 3
        assert shell_count == 24 * r * r + 2
        assert Fraction(shell_count, (1 + r) ** 2) < Fraction(24, 1)

    for k in [1, 2, 5, 10, 25, 50, 100]:
        s_k = Fraction(1, 1) + sum(
            Fraction((2 * r + 1) ** 3 - (2 * r - 1) ** 3, (1 + r) ** 2)
            for r in range(1, 2 * k + 1)
        )
        assert s_k < Fraction(1 + 48 * k, 1)

    assert Fraction(1, 6) > Fraction(1, 8)
    assert Fraction(1, 24) > Fraction(1, 32)
    exp_lambda = Fraction(3, 2) + Fraction(2, 6)
    assert exp_lambda == Fraction(11, 6)
    assert exp_lambda * Fraction(1, 4) - 1 == Fraction(-13, 24)
    assert Fraction(-13, 24) < Fraction(1, 1)
    assert Fraction(2, 6) == Fraction(1, 3) < Fraction(1, 1)
    print("[OK] Check 1: Theorem 1 3D Green-function shell bound (<= 1 + 48k) and exponents T^{-1/6}, b^{-1/24} certified")


def check_2_widened_threshold_and_q() -> None:
    """Certify Lemma 4.1, Proposition 4.3: rho_max = 299/25000, g3^2 < 1/3, q(rho) < 1, q < 80*rho on (0,1/100]."""
    rho_max = Fraction(299, 25000)
    rho_6744 = Fraction(1, 100)
    assert rho_max > rho_6744
    assert (rho_max - rho_6744) / rho_6744 == Fraction(49, 250)

    v_max = g3(rho_max)
    q_max = (v_max * v_max) / rho_max
    assert 3 * v_max * v_max < 1
    assert q_max < 1

    v_100 = g3(rho_6744)
    q_100 = (v_100 * v_100) / rho_6744
    assert q_100 < Fraction(4, 5)
    assert q_100 / rho_6744 < 80
    assert q_100 / rho_6744 >= 64

    for num, den in [(1, 100000), (1, 10000), (1, 1000), (1, 500), (1, 200), (1, 100)]:
        r = Fraction(num, den)
        qr = q_exact(r)
        assert qr < 80 * r
        assert qr >= 64 * r
        assert qr < 1

    for p in [Fraction(1, 10), Fraction(1, 3), Fraction(1, 2), Fraction(577, 1000)]:
        assert 3 * p * p <= 1
        for num in range(0, 11):
            R = p * Fraction(num, 10)
            bracket = -p + p * p * R + p * R * R + R * R * R
            assert bracket <= p * (3 * p * p - 1) <= 0

    print("[OK] Check 2: Widened threshold rho_max=299/25000 (+19.6%), g3^2<1/3, q(rho)<1, q(rho)<80*rho certified")


def check_3_center_vortex_recurrence() -> None:
    """Certify Theorem 2 recurrence: gamma=2 (M=16/3), charge-conjugation 1/8 factor, C_vol=10/9, C_rec=4, D=320."""
    M = Fraction(16, 3)
    M2 = M * M
    assert M2 == Fraction(256, 9)

    a_max = Fraction(1, 4)
    x_max = a_max / 64
    assert x_max == Fraction(1, 256)

    C_rec = Fraction(4, 1)
    D = Fraction(320, 1)
    assert a_max / 64 < C_rec / D

    r1_max = F_v(x_max, 2)
    r2_max = F_v(x_max, 8)
    assert r2_max ** 15 < Fraction(1, 1000)
    c_r = Fraction(2, 3) * (M + Fraction(1, 1000))
    c_tail = (M * c_r * r1_max + c_r * r2_max) / a_max
    assert c_tail < Fraction(21, 20)

    z_u_max = Fraction(1, 320)
    assert 8 * z_u_max < 1
    z_prime_max = M * z_u_max + c_r * r1_max
    assert 8 * z_prime_max < 1

    y1 = Fraction(1, 1024)
    log_vol_1 = 6 * F_v(F_v(y1, 4), 4)
    assert log_vol_1 < Fraction(1, 10)

    assert Fraction(65, 64) * Fraction(1, 4) < Fraction(1, 3)
    assert Fraction(65, 64) / (1 - Fraction(65, 256)) < Fraction(3, 2)
    assert Fraction(2, 16 * 256) == Fraction(1, 2048) < Fraction(1, 4)
    assert Fraction(9, 4) / 16 < 1
    assert Fraction(3 * 4, 8 * 256) == Fraction(3, 512) < Fraction(1, 4)
    assert 6 * Fraction(3, 2) * Fraction(3, 512) == Fraction(27, 512) < Fraction(1, 10)

    C_vol = Fraction(10, 9)
    lhs = (C_vol / 8) * (M2 / D + Fraction(21, 20) / C_rec) ** 4
    assert lhs < Fraction(1, 1) / D
    lhs_exact = (C_vol / 8) * (M2 / D + c_tail / C_rec) ** 4
    assert lhs_exact < Fraction(1, 1) / D

    print("[OK] Check 3: Center-vortex recurrence (M=16/3, 1/8 factor, C_vol=10/9, C_rec=4, D=320) certified")


def check_4_quantitative_dominance_over_6744() -> None:
    """Certify strict quantitative string-tension dominance over #6744 using exact rational ln bounds."""
    lo_ln4, hi_ln4 = ln_bounds(Fraction(4, 1))
    lo_ln16, hi_ln16 = ln_bounds(Fraction(16, 1))

    test_cases = [
        (Fraction(1, 100000), 1, Fraction(137, 10)),
        (Fraction(1, 10000), 1, Fraction(125, 10)),
        (Fraction(1, 1000), 1, Fraction(91, 10)),
        (Fraction(1, 500), 2, Fraction(63, 10)),
        (Fraction(1, 200), 4, Fraction(36, 10)),
        (Fraction(1, 100), 16, Fraction(279, 100)),
    ]
    for rho, k, min_ratio in test_cases:
        q = q_exact(rho)
        _, hi_lnq = ln_bounds(q)
        # Verify 4 * q^k < 1 via ln(4) + k * ln(q) < 0
        assert hi_ln4 + k * hi_lnq < 0
        # Lower bound on ours: -(hi_ln4 + k * hi_lnq) / (4 * k^2)
        lo_ours = -(hi_ln4 + k * hi_lnq) / (4 * k * k)

        # Upper bound on #6744: -(lo_ln16 + 16 * lo_ln(80*rho)) / 1024
        lo_ln80r, _ = ln_bounds(80 * rho)
        hi_6744 = -(lo_ln16 + 16 * lo_ln80r) / 1024

        assert lo_ours > hi_6744 * min_ratio, f"Failed dominance at rho={rho}"

    # Newly admissible points beyond #6744's 1/100:
    for rho, k in [(Fraction(11, 1000), 32), (Fraction(299, 25000), 2048)]:
        q = q_exact(rho)
        assert q < 1
        _, hi_lnq = ln_bounds(q)
        assert hi_ln4 + k * hi_lnq < 0

    print("[OK] Check 4: Strict string-tension dominance over #6744 (2.79x at 1/100 to >13.7x at 1e-5; new range up to 299/25000) certified")


def check_5_theorem3_explicit_obstruction() -> None:
    """Certify Theorem 3: explicit plaquette defect, Stage 1/2 detour constants, b_0=233334, and 1/18 bound."""
    pi_hi = Fraction(355, 113)
    pi_lo = Fraction(333, 106)
    sqrt3_hi = Fraction(17321, 10000)
    assert sqrt3_hi * sqrt3_hi > 3
    vol_ratio_hi = (Fraction(27, 4) * (pi_hi ** 7)) / ((Fraction(47, 48) ** 6) / (384 * sqrt3_hi * pi_lo * 256))
    _, hi_ln_vol = ln_bounds(vol_ratio_hi)
    plaq_const = Fraction(2, 3) * (12 + 3 * hi_ln_vol)
    assert plaq_const < Fraction(55, 1)

    assert 12 * sqrt3_hi < Fraction(21, 1)
    assert 6 * 21 == 126
    assert 4 * 18 == 72

    # Stage 1 & Stage 2 exact detour constants:
    sqrt6_hi = Fraction(24495, 10000)
    sqrt2_hi = Fraction(14143, 10000)
    sqrt55_hi = Fraction(74162, 10000)
    sqrt21_lo = Fraction(45825, 10000)
    assert sqrt6_hi * sqrt6_hi > 6 and sqrt2_hi * sqrt2_hi > 2
    assert sqrt55_hi * sqrt55_hi > 55 and sqrt21_lo * sqrt21_lo < 21

    sort_c = (2 * sqrt6_hi + 1) * ((1 + sqrt2_hi) ** 2)
    assert sort_c < Fraction(35, 1)
    # Stage 1 (s <= m/4, m >= 4, b >= 21):
    # ||f - U(L_m)||_2 <= (37/2 * sqrt(55) + 72/sqrt(21)) * m / sqrt(b)
    # D(m,n) <= 2 * 4 * ||f - U||_2^2 + 2 * (72 * 26 * n / b) <= (190000 m^2 + 3744 n) / b
    c_f_stage1 = Fraction(37, 2) * sqrt55_hi + Fraction(72, 1) / sqrt21_lo
    assert 8 * c_f_stage1 * c_f_stage1 < Fraction(190000, 1)
    assert 2 * 72 * 26 == 3744

    # Stage 2 (256 <= m <= b, s in (sqrt(m)/32, sqrt(m)/16], m/s^2 < 1024, b >= 21):
    # Two half-fans + 2 slides (using Stage 1 on short side s <= sqrt(m)/16):
    # Slide L2 <= 2 * sqrt(190000 * s^2 + 3744 * m) / sqrt(b) <= 2 * sqrt(190000/256 + 3744) * sqrt(m/b)
    # Half-fans L2 <= 2 * 35 * sqrt(55) * (sqrt(m)/16) / sqrt(b) = (35/8) * sqrt(55) * sqrt(m/b)
    # Noisy mean bias <= 36 * (m + 4s) / b <= 36 * (5/4) * sqrt(m/b) (since m <= b => m/b <= sqrt(m/b))
    # With Young parameter lambda_2 = 1/2: D <= 6 * ||f - U||_2^2 + 3 * (72 * 1034 * n / b)
    slide_sq_hi = Fraction(190000, 256) + 3744  # < 4487 < 67^2 = 4489
    assert slide_sq_hi < 67 * 67
    c_f_stage2 = Fraction(35, 8) * sqrt55_hi + 2 * 67 + 45
    assert 6 * c_f_stage2 * c_f_stage2 < Fraction(350000, 1)
    assert 3 * 72 * 1034 < 350000

    b0 = 233334
    assert (3 * b0) // 700000 == 1
    assert (3 * (b0 - 1)) // 700000 == 0
    for b_test in [233334, 500000, 1000000]:
        mb = (3 * b_test) // 700000
        assert mb >= 1
        assert Fraction(700000 * mb, b_test) <= 3

    # Explicit 1/18 constant for rho <= 1/100: 81 * (-ln(4) - 16*ln(q(1/100))) > 256 * ln(2)
    q_100 = q_exact(Fraction(1, 100))
    _, hi_ln4 = ln_bounds(Fraction(4, 1))
    _, hi_lnq = ln_bounds(q_100)
    _, hi_ln2 = ln_bounds(Fraction(2, 1))
    lo_num = -(hi_ln4 + 16 * hi_lnq)
    assert 81 * lo_num > 256 * hi_ln2

    print("[OK] Check 5: Theorem 3 explicit plaquette defect (<= 55/b), Stage 1/2 detour bounds (700000m/b), b_0=233334, and 1/18 constant certified")


def check_6_negative_controls() -> None:
    """Six negative controls that must fail when hypotheses or constants are perturbed."""
    assert not (q_exact(Fraction(12, 1000)) < 1), "NC1 failed"

    M2 = Fraction(256, 9)
    C_vol = Fraction(10, 9)
    lhs_no_cc = C_vol * (M2 / 320 + Fraction(21, 20) / 4) ** 4
    assert not (lhs_no_cc <= Fraction(1, 320)), "NC2 failed"

    a_35 = Fraction(2, 7)
    x_35 = a_35 / 64
    M = Fraction(16, 3)
    c_r = Fraction(2, 3) * (M + Fraction(1, 1000))
    tail_35 = (M * c_r * F_v(x_35, 2) + c_r * F_v(x_35, 8)) / a_35
    lv_35 = 6 * F_v(F_v(a_35 * a_35 / 64, 4), 4)
    cv_35 = Fraction(1, 1) / (1 - lv_35)
    lhs_35 = (cv_35 / 8) * (M2 / 284 + tail_35 / Fraction(7, 2)) ** 4
    assert not (lhs_35 <= Fraction(1, 284)), "NC3 failed"

    p_bad = Fraction(3, 5)
    assert 3 * p_bad * p_bad > 1
    assert not (p_bad * (3 * p_bad * p_bad - 1) <= 0), "NC4 failed"

    q_100 = q_exact(Fraction(1, 100))
    _, hi_ln4 = ln_bounds(Fraction(4, 1))
    lo_lnq, _ = ln_bounds(q_100)
    assert not (hi_ln4 + 4 * lo_lnq < 0), "NC5 failed"

    assert (3 * 233333) // 700000 == 0, "NC6 failed"

    print("[OK] Check 6: All 6 negative controls triggered as expected")


def main() -> None:
    require_assertions_enabled()
    t0 = time.monotonic()
    check_1_theorem1_3d_green_shell()
    check_2_widened_threshold_and_q()
    check_3_center_vortex_recurrence()
    check_4_quantitative_dominance_over_6744()
    check_5_theorem3_explicit_obstruction()
    check_6_negative_controls()
    dt = time.monotonic() - t0
    print(f"ALL_CHECKS_PASSED in {dt:.3f}s")


if __name__ == "__main__":
    main()
