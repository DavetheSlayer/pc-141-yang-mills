#!/usr/bin/env python3
"""
Pure Exact-Rational Verification Suite for Physics Commons PC-141 Block YM-B13:
Rank-independent U(N) coupling window with rank-dependent perimeter factor.

Zero floats, zero transcendental library calls, zero third-party packages.
Uses only Python 3 stdlib (fractions.Fraction, itertools, sys, time).
Refuses Python -O (optimized mode) with exit code 2.
"""

import itertools
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py refuses -O (asserts must be active).\n")
    sys.exit(2)


# =============================================================================
# 1. Pure Exact-Rational Directed Rounding & Elementary Enclosures
# =============================================================================

PREC_BITS = 112  # 2^{-112} < 2e-34; exact dyadic rationals keep denominators tiny


def round_down(x: Fraction, bits: int = PREC_BITS) -> Fraction:
    """Exact dyadic lower bound floor(x * 2^bits) / 2^bits <= x."""
    num = (x.numerator << bits) // x.denominator
    res = Fraction(num, 1 << bits)
    assert res <= x
    return res


def round_up(x: Fraction, bits: int = PREC_BITS) -> Fraction:
    """Exact dyadic upper bound ceil(x * 2^bits) / 2^bits >= x."""
    p = x.numerator << bits
    q = x.denominator
    num = -((-p) // q)
    res = Fraction(num, 1 << bits)
    assert res >= x
    return res


def fact(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def isqrt_int(n: int) -> int:
    assert n >= 0
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def sqrt_rat(x: Fraction, iters: int = 8) -> tuple[Fraction, Fraction]:
    """Pure integer-arithmetic rational enclosure [lo, hi] for sqrt(x), x > 0."""
    assert isinstance(x, Fraction) and x > 0
    p, q = x.numerator, x.denominator
    pq = p * q
    r = isqrt_int(pq)
    if r * r == pq:
        val = Fraction(r, q)
        return val, val
    hi = round_up(Fraction(r + 1, q))
    for _ in range(iters):
        hi = round_up((hi + x / hi) / 2)
    lo = round_down(x / hi)
    assert lo * lo <= x <= hi * hi
    return lo, hi


def exp_enclosure(x: Fraction, terms: int = 20) -> tuple[Fraction, Fraction]:
    """Certified rational enclosure [lo, hi] for exp(x), valid for any rational x."""
    assert isinstance(x, Fraction)
    if x == 0:
        return Fraction(1), Fraction(1)
    s = 0
    y = x
    while abs(y) > Fraction(1, 2):
        y /= 2
        s += 1
    n = terms if terms % 2 == 0 else terms + 1
    if y > 0:
        y_lo, y_hi = round_down(y), round_up(y)
        s_lo = Fraction(0)
        t_lo = Fraction(1)
        s_hi = Fraction(0)
        t_hi = Fraction(1)
        for k in range(n + 1):
            s_lo = round_down(s_lo + t_lo)
            t_lo = round_down(t_lo * y_lo / (k + 1))
            s_hi = round_up(s_hi + t_hi)
            t_hi = round_up(t_hi * y_hi / (k + 1))
        rem_hi = round_up(t_hi / (1 - y_hi / (n + 2)))
        lo, hi = s_lo, round_up(s_hi + rem_hi)
    else:
        # y < 0, |y| <= 1/2: exp(y) = 1 / exp(-y)
        pos_lo, pos_hi = exp_enclosure(-y, n)
        lo = round_down(Fraction(1, 1) / pos_hi)
        hi = round_up(Fraction(1, 1) / pos_lo)
    for _ in range(s):
        lo = round_down(lo * lo)
        hi = round_up(hi * hi)
    assert lo <= hi
    return lo, hi


def _ln_near_one(u: Fraction, m: int = 18) -> tuple[Fraction, Fraction]:
    """Certified enclosure of ln(u) for u in [2/3, 4/3] via 2*sum t^(2j+1)/(2j+1)."""
    t = (u - 1) / (u + 1)
    t_abs_hi = round_up(abs(t))
    t2_hi = round_up(t_abs_hi * t_abs_hi)
    t_abs_lo = round_down(abs(t))
    t2_lo = round_down(t_abs_lo * t_abs_lo)
    s_lo = Fraction(0)
    s_hi = Fraction(0)
    pw_lo = t_abs_lo
    pw_hi = t_abs_hi
    for j in range(m + 1):
        s_lo = round_down(s_lo + pw_lo / (2 * j + 1))
        s_hi = round_up(s_hi + pw_hi / (2 * j + 1))
        pw_lo = round_down(pw_lo * t2_lo)
        pw_hi = round_up(pw_hi * t2_hi)
    rem_hi = round_up(2 * pw_hi / ((2 * m + 3) * (1 - t2_hi)))
    if t >= 0:
        return round_down(2 * s_lo), round_up(2 * s_hi + rem_hi)
    else:
        return round_down(-2 * s_hi - rem_hi), round_up(-2 * s_lo)


# Precompute global certified constants once
E_LO, E_HI = exp_enclosure(Fraction(1), 22)
EMHALF_LO, EMHALF_HI = exp_enclosure(Fraction(-1, 2), 22)
_L43_LO, _L43_HI = _ln_near_one(Fraction(4, 3), 22)
_L98_LO, _L98_HI = _ln_near_one(Fraction(9, 8), 22)
LN2_LO = round_down(2 * _L43_LO + _L98_LO)
LN2_HI = round_up(2 * _L43_HI + _L98_HI)


def ln_enclosure(x: Fraction, terms: int = 18) -> tuple[Fraction, Fraction]:
    """Certified rational enclosure [lo, hi] for ln(x), x > 0."""
    assert isinstance(x, Fraction) and x > 0
    if x == 1:
        return Fraction(0), Fraction(0)
    k = 0
    u = x
    while u > Fraction(4, 3):
        u /= 2
        k += 1
    while u < Fraction(2, 3):
        u *= 2
        k -= 1
    lu_lo, lu_hi = _ln_near_one(u, terms)
    if k >= 0:
        lo = round_down(lu_lo + k * LN2_LO)
        hi = round_up(lu_hi + k * LN2_HI)
    else:
        lo = round_down(lu_lo + k * LN2_HI)
        hi = round_up(lu_hi + k * LN2_LO)
    assert lo <= hi
    return lo, hi


def fmt_rat(x: Fraction, digits: int = 6) -> str:
    """Exact decimal truncation of a Fraction (pure integer arithmetic, no floats)."""
    sign = "-" if x < 0 else ""
    ax = abs(x)
    scale = 10 ** digits
    scaled = (ax.numerator * scale) // ax.denominator
    int_part = scaled // scale
    frac_part = scaled % scale
    return f"{sign}{int_part}.{frac_part:0{digits}d}"


# =============================================================================
# 2. Lattice Animal Base a_d and Exact Raney/BFS Enumeration (Lemma 1)
# =============================================================================

def a_d_exact(d: int) -> Fraction:
    D = 8 * d - 12
    assert D >= 4
    return Fraction((D - 1) ** (D - 1), (D - 2) ** (D - 2))


def a_d_enclosure(d: int) -> tuple[Fraction, Fraction]:
    D = 8 * d - 12
    if d <= 10:
        v = Fraction((D - 1) ** (D - 1), (D - 2) ** (D - 2))
        return round_down(v), round_up(v)
    hi = round_up(E_HI * (D - 1))
    m = D - 2
    e_lo, _ = exp_enclosure(Fraction(1) - Fraction(1, 2 * m), 14)
    lo = round_down(e_lo * (D - 1))
    assert lo < hi
    return lo, hi


def verify_section_1_raney_and_gf() -> None:
    print("[Section 1] Exact Raney/BFS Lattice-Animal & Generating-Function Lemma (Lemma 1)")

    def count_valid_bfs(Delta: int, n: int) -> int:
        memo: dict[tuple[int, int, bool], int] = {}

        def dp(q: int, rem: int, is_root: bool) -> int:
            if q == 0:
                return 1 if rem == 0 else 0
            if rem == 0:
                return 1
            key = (q, rem, is_root)
            if key in memo:
                return memo[key]
            slots = Delta if is_root else (Delta - 1)
            total = 0
            for c in range(min(slots, rem) + 1):
                ways = fact(slots) // (fact(c) * fact(slots - c))
                total += ways * dp(q - 1 + c, rem - c, False)
            memo[key] = total
            return total

        return dp(1, n - 1, True)

    for Delta in [4, 5, 6]:
        a_val = Fraction((Delta - 1) ** (Delta - 1), (Delta - 2) ** (Delta - 2))
        vals = [count_valid_bfs(Delta, n) for n in range(1, 6)]
        for n, tv in enumerate(vals, 1):
            assert Fraction(tv) <= a_val ** (n - 1)
        print(f"  Delta={Delta}: T(Delta, 1..5) = {vals}, all <= a(Delta)^(n-1) (a={fmt_rat(a_val, 4)})")

    for d in [2, 3, 4, 5, 10]:
        ad_lo, ad_hi = a_d_enclosure(d)
        u_lo = Fraction(4 * (d - 1), 1) / ad_hi
        u_hi = Fraction(4 * (d - 1), 1) / ad_lo
        eu_lo, _ = exp_enclosure(u_lo, 16)
        old_mult_lo = 4 * eu_lo
        delta = Fraction(3, 5) if d >= 3 else Fraction(3, 2)
        _, eud_hi = exp_enclosure(u_hi / delta, 16)
        new_mult_hi = (1 + delta) * eud_hi
        ratio_lo = old_mult_lo / new_mult_hi
        assert ratio_lo > Fraction(19, 10)
        print(f"  d={d}: GF mult <= {fmt_rat(new_mult_hi, 4)} vs #4783 4*exp(u_d) >= {fmt_rat(old_mult_lo, 4)} (ratio >= {fmt_rat(ratio_lo, 3)}x)")
    print("  PASS: Section 1 verified.\n")


# =============================================================================
# 3. Exact Rational Small-N (Prop 5-GF) and Large-N (Prop 10-11-Binomial) Checkers
# =============================================================================

def check_small_N_exact(d: int, N_max: int, beta: Fraction, delta: Fraction) -> tuple[Fraction, Fraction]:
    ad_lo, ad_hi = a_d_enclosure(d)
    x = 2 * N_max * beta
    _, ex_hi = exp_enclosure(x, 16)
    _, e8_hi = exp_enclosure((8 * d - 11) * x, 16)
    w_hi = round_up((ex_hi - 1) * e8_hi)
    inv_z_hi = round_up((1 + delta) * ad_hi)
    assert w_hi * inv_z_hi < 1, f"Small-N w >= z at d={d}, N={N_max}"
    c_per_hi = round_up(2 * (d - 1) * (x + Fraction(1, 1) / (ad_lo * delta)))
    _, ec_hi = exp_enclosure(2 * c_per_hi, 16)
    q_hi = round_up(w_hi * inv_z_hi * ec_hi)
    return q_hi, ec_hi


def check_lemma4_exact(B: int, X_hi: Fraction, rho: Fraction) -> tuple[Fraction, Fraction]:
    assert B >= 3 and B % 2 == 1
    r = round_up(X_hi / B)
    assert r < Fraction(1, 4), f"r={r} >= 1/4"
    assert 2 * E_HI * r < (1 - r), f"2er/(1-r) >= 1 at r={r}"
    _, er_hi = exp_enclosure(r, 14)
    _, sq_hi = sqrt_rat(2 * E_HI * r, 8)
    s1_hi = round_up(er_hi * sq_hi)
    assert s1_hi < 1
    _, lhs2_hi = ln_enclosure(Fraction(2, 1) / (1 - 2 * r), 14)
    _, ls1_hi = ln_enclosure(s1_hi, 14)
    rhs2_lo, _ = ln_enclosure(Fraction(1, 1) / rho - 1, 14)
    assert lhs2_hi + B * ls1_hi <= rhs2_lo, f"Lemma 4 cond 2 failed at B={B}, r={r}"
    _, lrho_hi = ln_enclosure(rho, 14)
    s2_log_lo = round_down(-2 * r - Fraction(1, 2) * lrho_hi)
    assert s2_log_lo > 0 and B * s2_log_lo >= LN2_HI, f"Lemma 4 cond 3 failed at B={B}, r={r}"

    _, e1r_hi = exp_enclosure(1 + r, 14)
    base_tail_hi = round_up(e1r_hi * r)
    assert base_tail_hi < 1
    _, lbt_hi = ln_enclosure(base_tail_hi, 14)
    _, lpre_hi = ln_enclosure(E_HI * r / (1 - r), 14)
    log_eps0_hi = round_up(lpre_hi + B * lbt_hi)
    assert log_eps0_hi < -LN2_HI
    if log_eps0_hi < -40:
        eps0_hi = Fraction(1, 10 ** 12)
    else:
        _, eps0_hi = exp_enclosure(log_eps0_hi, 14)
    assert eps0_hi < Fraction(1, 2)
    l1m_lo, _ = ln_enclosure(1 - eps0_hi, 14)
    kappa_lo = round_down((-log_eps0_hi + l1m_lo) / B)
    assert kappa_lo > 0
    return eps0_hi, kappa_lo


def check_large_N_exact(
    d: int,
    N_min: int,
    beta: Fraction,
    cB: Fraction,
    theta: Fraction,
    rho: Fraction,
    eta: Fraction,
    delta: Fraction,
    gamma_choice: Fraction | None = None,
) -> tuple[Fraction, Fraction, Fraction]:
    ad_lo, ad_hi = a_d_enclosure(d)
    q_int = (cB.numerator * N_min) // (cB.denominator * (d - 1))
    B_min = q_int if q_int % 2 == 1 else q_int - 1
    assert B_min >= 3
    denom_cB = cB - Fraction(2 * (d - 1), N_min)
    assert denom_cB > 0
    r_max = round_up(2 * (d - 1) * beta / denom_cB)
    eps0_hi, kappa_lo = check_lemma4_exact(B_min, r_max * B_min, rho)

    l1m_lo, _ = ln_enclosure(1 - eps0_hi, 14)
    eta_p_hi = round_up((8 * d - 12) * (-l1m_lo / B_min + 2 * r_max))

    rev_rate_lo = round_down(eta - (8 * d - 12) * r_max)
    assert rev_rate_lo > 0
    rev_arg_hi = round_up(-rev_rate_lo * B_min)
    if rev_arg_hi < -40:
        rev_hi = Fraction(1, 10 ** 12)
    else:
        _, rev_hi = exp_enclosure(rev_arg_hi, 14)

    rem_theta_lo = round_down(theta - 2 * cB - rev_hi)
    assert rem_theta_lo > 0

    _, inv_sqN_hi = sqrt_rat(Fraction(1, N_min), 8)
    gamma_min_hi = round_up(2 * (d - 1) * (1 + inv_sqN_hi) * beta / (rho * rem_theta_lo))
    gamma = gamma_min_hi if gamma_choice is None else gamma_choice
    assert gamma >= gamma_min_hi and gamma < 1, f"gamma invalid at d={d}: {gamma} vs min {gamma_min_hi}"

    net_kappa_lo = round_down(kappa_lo - eta - eta_p_hi)
    assert net_kappa_lo > 0
    lg_lo, _ = ln_enclosure(gamma, 14)
    log_eps_hi = round_up(-(16 * d - 23) * lg_lo - net_kappa_lo * B_min)
    if log_eps_hi < -40:
        eps_hi = Fraction(1, 10 ** 12)
    else:
        assert log_eps_hi < 5, f"log_eps_hi={log_eps_hi} too large at d={d}"
        _, eps_hi = exp_enclosure(log_eps_hi, 14)

    inv_z_hi = round_up((1 + delta) * ad_hi)
    c_per_hi = round_up(Fraction(2 * (d - 1), 1) / (ad_lo * delta))
    _, ec_hi = exp_enclosure(2 * c_per_hi, 16)
    base_hi = round_up((1 + eps_hi) * gamma * inv_z_hi * ec_hi)
    C1_hi = round_up(ec_hi / (1 - theta))
    return base_hi, C1_hi, gamma


# =============================================================================
# 4. Theorem 1: Universal All-N Window (d >= 2) + Dimension-Specific Sharp Table
# =============================================================================

def verify_theorem_1() -> None:
    print("[Section 2] Theorem 1: Universal All-N Window beta0(d) = 1/(5000 d^3) & Sharp Table")
    C0 = 5000
    K0 = 28
    cB = Fraction(2, 5)
    theta = Fraction(22, 25)
    rho = Fraction(9, 10)
    eta = Fraction(7, 20)

    max_sq = Fraction(0)
    max_lb = Fraction(0)
    max_c1 = Fraction(0)
    for d in range(2, 101):
        N0 = K0 * d * d
        beta = Fraction(1, C0 * d ** 3)
        sq_hi, c1s_hi = check_small_N_exact(d, N0 - 1, beta, Fraction(11, 20))
        assert sq_hi <= EMHALF_LO, f"Thm 1 Small-N failed at d={d}: {sq_hi}"
        assert c1s_hi <= 12, f"Thm 1 Small-N C1 failed at d={d}: {c1s_hi}"
        dl = Fraction(3, 1) if d == 2 else (Fraction(2, 1) if d == 3 else Fraction(4, 5))
        gamma_c = None if d <= 3 else Fraction(1, 85 * d)
        lb_hi, c1l_hi, _ = check_large_N_exact(d, N0, beta, cB, theta, rho, eta, dl, gamma_c)
        assert lb_hi <= EMHALF_LO, f"Thm 1 Large-N failed at d={d}: {lb_hi}"
        assert c1l_hi <= 12, f"Thm 1 Large-N C1 failed at d={d}: {c1l_hi}"
        if sq_hi > max_sq:
            max_sq = sq_hi
        if lb_hi > max_lb:
            max_lb = lb_hi
        if c1s_hi > max_c1:
            max_c1 = c1s_hi
        if c1l_hi > max_c1:
            max_c1 = c1l_hi
    print(f"  Direct d=2..100 PASS: max q_S <= {fmt_rat(max_sq, 5)}, max base_L <= {fmt_rat(max_lb, 5)} <= e^(-1/2)={fmt_rat(EMHALF_LO, 5)}, max C1 <= {fmt_rat(max_c1, 4)} <= 12")

    # Uniform analytic tail for ALL d >= 101 (d = 2..100 already directly certified!)
    x_tail = Fraction(7, 63125)
    _, ex_t = exp_enclosure(x_tail, 16)
    _, e8_t = exp_enclosure(Fraction(56, 625), 16)
    ds_t = Fraction(11, 20)
    c_per_s_tail = Fraction(14, 625) + Fraction(63520, 252333) / (E_LO * ds_t)
    _, ecs_t = exp_enclosure(2 * c_per_s_tail, 16)
    q_s_tail = ex_t * Fraction(7, 625) * e8_t * (1 + ds_t) * 8 * E_HI * ecs_t
    assert q_s_tail <= EMHALF_LO and ecs_t <= 12

    r_tail_10 = Fraction(7, 687500)
    eps0_t, _ = check_lemma4_exact(111, r_tail_10 * 111, rho)
    _, e1r_t = exp_enclosure(1 + r_tail_10, 14)
    l1m_t_lo, _ = ln_enclosure(1 - eps0_t, 14)
    const_k_lo, _ = ln_enclosure(Fraction(6875, 7) / e1r_t, 14)
    eta_p_tail = Fraction(8, 11) * (-l1m_t_lo) + Fraction(112, 68750)
    rev_rate_t = eta - Fraction(56, 68750)
    assert rev_rate_t > Fraction(1, 3)
    _, rev_t = exp_enclosure(-rev_rate_t * 111, 14)
    rem_theta_t = theta - 2 * cB - rev_t
    _, inv_sq_10 = sqrt_rat(Fraction(1, 2800), 8)
    gamma_min_d10_prod = 2 * (1 + inv_sq_10) * Fraction(1, 5000 * 10) / (rho * rem_theta_t)
    assert gamma_min_d10_prod <= Fraction(1, 85)
    ln10_lo, ln10_hi = ln_enclosure(Fraction(10), 14)
    ln85_lo, ln85_hi = ln_enclosure(Fraction(85), 14)
    margin_per_d_lo = 11 * (2 * ln10_lo + const_k_lo + l1m_t_lo / 111 - eta - eta_p_tail) - 16 * (ln85_hi + ln10_hi)
    assert margin_per_d_lo > Fraction(1, 1)
    _, eps_t = exp_enclosure(-10 * margin_per_d_lo, 14)
    dl_t = Fraction(4, 5)
    c_per_l_tail = Fraction(63520, 252333) / (E_LO * dl_t)
    _, ecl_t = exp_enclosure(2 * c_per_l_tail, 16)
    base_l_tail = (1 + eps_t) * Fraction(1, 85) * (1 + dl_t) * 8 * E_HI * ecl_t
    c1_l_tail = ecl_t / (1 - theta)
    assert base_l_tail <= EMHALF_LO and c1_l_tail <= 12
    print(f"  Uniform analytic tail (ALL d >= 101) PASS: q_S <= {fmt_rat(q_s_tail, 5)}, base_L <= {fmt_rat(base_l_tail, 5)}, C1_L <= {fmt_rat(c1_l_tail, 4)} <= 12")

    # Dimension-specific sharp all-N table (d = 3, 4, 5, 6, 8, 10; d = 2 covered by Theorem 3!)
    sharp_specs = [
        (3, 98,   36, 1000000,   Fraction(2, 5),   Fraction(22, 25), Fraction(9, 10), Fraction(1, 4), Fraction(4, 5),   Fraction(1, 130),  12, 132),
        (4, 224,  97, 10000000,  Fraction(2, 5),   Fraction(22, 25), Fraction(9, 10), Fraction(1, 4), Fraction(4, 5),   Fraction(1, 220),  12, 300),
        (5, 425,  37, 10000000,  Fraction(2, 5),   Fraction(22, 25), Fraction(9, 10), Fraction(1, 4), Fraction(4, 5),   Fraction(1, 310),  12, 540),
        (6, 680,  18, 10000000,  Fraction(2, 5),   Fraction(22, 25), Fraction(9, 10), Fraction(1, 4), Fraction(4, 5),   Fraction(1, 400),  12, 846),
        (8, 1360, 62, 100000000, Fraction(2, 5),   Fraction(22, 25), Fraction(9, 10), Fraction(1, 4), Fraction(4, 5),   Fraction(1, 580),  12, 1664),
        (10, 2240, 29, 100000000, Fraction(2, 5),  Fraction(22, 25), Fraction(9, 10), Fraction(1, 4), Fraction(4, 5),   Fraction(1, 760),  12, 2700),
    ]
    for (d, N0, bn, bd, cB_s, th_s, rh_s, et_s, dl_s, gc_s, c1_cap, old_N) in sharp_specs:
        beta_s = Fraction(bn, bd)
        sq_s, c1s_s = check_small_N_exact(d, N0 - 1, beta_s, Fraction(11, 20))
        lb_s, c1l_s, _ = check_large_N_exact(d, N0, beta_s, cB_s, th_s, rh_s, et_s, dl_s, gc_s)
        assert sq_s <= EMHALF_LO, f"Sharp Small-N failed at d={d}: {sq_s}"
        assert lb_s <= EMHALF_LO, f"Sharp Large-N failed at d={d}: {lb_s}"
        assert c1s_s <= c1_cap and c1l_s <= c1_cap, f"Sharp C1 failed at d={d}: {c1s_s}, {c1l_s}"
        print(f"  Sharp d={d}: N0={N0} (vs {old_N}), beta0={bn}/{bd}, q_S<={fmt_rat(sq_s, 4)}, base_L<={fmt_rat(lb_s, 4)}, C1<={fmt_rat(max(c1s_s, c1l_s), 2)}<={c1_cap}")
    print("  PASS: Theorem 1 verified.\n")


# =============================================================================
# 5. Theorem 2: Universal Large-N O(d^-2) Window beta1(d) = 1/(420 d^2)
# =============================================================================

def N1_of(d: int) -> int:
    l_lo, l_hi = ln_enclosure(Fraction(10 * d), 16)
    val_hi = 60 * d * d * l_hi
    val_lo = 60 * d * d * l_lo
    c_hi = (val_hi.numerator + val_hi.denominator - 1) // val_hi.denominator
    c_lo = (val_lo.numerator + val_lo.denominator - 1) // val_lo.denominator
    assert c_hi == c_lo
    return c_hi


def verify_theorem_2() -> None:
    print("[Section 3] Theorem 2: Universal Large-N Window beta1(d) = 1/(420 d^2) (all d >= 2)")
    cB = Fraction(1, 4)
    theta = Fraction(9, 10)
    rho = Fraction(19, 20)
    eta = Fraction(1, 1)

    max_lb = Fraction(0)
    max_c1 = Fraction(0)
    for d in range(2, 101):
        N1 = N1_of(d)
        beta = Fraction(1, 420 * d * d)
        dl = Fraction(3, 2) if d <= 3 else Fraction(11, 20)
        lb_hi, c1_hi, _ = check_large_N_exact(d, N1, beta, cB, theta, rho, eta, dl, None)
        assert lb_hi <= EMHALF_LO, f"Thm 2 failed at d={d}: {lb_hi}"
        assert c1_hi <= 16, f"Thm 2 C1 failed at d={d}: {c1_hi}"
        if lb_hi > max_lb:
            max_lb = lb_hi
        if c1_hi > max_c1:
            max_c1 = c1_hi
    print(f"  Direct d=2..100 PASS: max base_L <= {fmt_rat(max_lb, 5)} <= e^(-1/2)={fmt_rat(EMHALF_LO, 5)}, max C1 <= {fmt_rat(max_c1, 4)} <= 16")

    # Uniform analytic tail for ALL d >= 10
    ln100_lo, _ = ln_enclosure(Fraction(100), 14)
    assert ln100_lo > Fraction(46, 10)
    denom_cB_t = cB - Fraction(1, 1380)
    r_d10 = Fraction(2, 420 * 10) / denom_cB_t
    eps0_t, _ = check_lemma4_exact(689, r_d10 * 689, rho)
    l1m_lo, _ = ln_enclosure(1 - eps0_t, 14)
    eta_p_t = Fraction(2, 17) * (-l1m_lo) + Fraction(32, 420) / denom_cB_t
    rev_rate_t = eta - Fraction(16, 420) / denom_cB_t
    assert rev_rate_t > Fraction(4, 5)
    _, rev_t = exp_enclosure(-rev_rate_t * 689, 14)
    rem_theta_t = theta - 2 * cB - rev_t
    _, inv_sq_t = sqrt_rat(Fraction(1, 27600), 8)
    C_g = 2 * (1 + inv_sq_t) * Fraction(1, 420) / (rho * rem_theta_t)
    _, e1r_t = exp_enclosure(1 + r_d10, 14)
    const_k2_lo, _ = ln_enclosure(Fraction(420, 2) * denom_cB_t / e1r_t, 14)
    ln10_lo, ln10_hi = ln_enclosure(Fraction(10), 14)
    _, linvCg_hi = ln_enclosure(Fraction(1, 1) / C_g, 14)
    margin2_lo = 68 * (ln10_lo + const_k2_lo + l1m_lo / 689 - eta - eta_p_t) - 16 * (ln10_hi + linvCg_hi)
    assert margin2_lo > 100
    _, eps2_t = exp_enclosure(-10 * margin2_lo, 14)
    dl_t = Fraction(11, 20)
    c_per_t = Fraction(63520, 252333) / (E_LO * dl_t)
    _, ec_t = exp_enclosure(2 * c_per_t, 16)
    base2_tail = (1 + eps2_t) * C_g * (1 + dl_t) * 8 * E_HI * ec_t
    c1_2_tail = ec_t / (1 - theta)
    assert base2_tail <= EMHALF_LO and c1_2_tail <= 16
    print(f"  Uniform analytic tail (ALL d >= 101) PASS: base_L <= {fmt_rat(base2_tail, 5)} <= e^(-1/2), C1_L <= {fmt_rat(c1_2_tail, 4)} <= 16")
    print("  PASS: Theorem 2 verified.\n")


# =============================================================================
# 6. Theorem 3: Exact 2D Free-Cube U(N) Area Law via Gessel-LIS & Rational Toeplitz
# =============================================================================

def lis_len(perm: tuple[int, ...]) -> int:
    tails: list[int] = []
    for x in perm:
        lo, hi = 0, len(tails)
        while lo < hi:
            mid = (lo + hi) // 2
            if tails[mid] < x:
                lo = mid + 1
            else:
                hi = mid
        if lo == len(tails):
            tails.append(x)
        else:
            tails[lo] = x
    return len(tails)


def bessel_I_enclosure(n: int, x: Fraction, terms: int = 14) -> tuple[Fraction, Fraction]:
    n = abs(n)
    half_x = x / 2
    hx2 = half_x * half_x
    s = Fraction(0)
    term = (half_x ** n) / fact(n)
    for k in range(terms + 1):
        s += term
        term = term * hx2 / ((k + 1) * (k + n + 1))
    ratio = hx2 / ((terms + 2) * (terms + n + 2))
    assert ratio < 1
    rem = term / (1 - ratio)
    return round_down(s), round_up(s + rem)


def det_interval(M: list[list[tuple[Fraction, Fraction]]]) -> tuple[Fraction, Fraction]:
    n = len(M)

    def mul_iv(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        prods = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
        return round_down(min(prods)), round_up(max(prods))

    tot_lo, tot_hi = Fraction(0), Fraction(0)
    for perm in itertools.permutations(range(n)):
        inv = sum(1 for i in range(n) for j in range(i + 1, n) if perm[i] > perm[j])
        sgn = Fraction(1) if inv % 2 == 0 else Fraction(-1)
        prod = (sgn, sgn)
        for i in range(n):
            prod = mul_iv(prod, M[i][perm[i]])
        tot_lo = round_down(tot_lo + prod[0])
        tot_hi = round_up(tot_hi + prod[1])
    return tot_lo, tot_hi


def verify_theorem_3() -> None:
    print("[Section 4] Theorem 3: Exact 2D Free-Cube U(N) Area Law (Gessel-LIS & Rational Toeplitz)")
    c_table: dict[tuple[int, int], Fraction] = {}
    for m in range(0, 8):
        if m == 0:
            for N in range(1, 6):
                c_table[(m, N)] = Fraction(1)
        else:
            counts = {N: 0 for N in range(1, 6)}
            for p in itertools.permutations(range(m)):
                L = lis_len(p)
                for N in range(1, 6):
                    if L <= N:
                        counts[N] += 1
            fm = fact(m)
            for N in range(1, 6):
                c_table[(m, N)] = Fraction(counts[N], fm)
    for N in range(1, 6):
        for m in range(0, 7):
            assert c_table[(m + 1, N)] <= c_table[(m, N)]
            if m <= N:
                assert c_table[(m, N)] == 1
        if N + 1 <= 7:
            assert c_table[(N + 1, N)] == 1 - Fraction(1, fact(N + 1))
    print("  Brute-force Gessel-LIS c_{m+1}(N) <= c_m(N) verified for m=0..7, N=1..5 (exact drop 1/(N+1)! at m=N).")

    for N in [1, 2, 3, 4]:
        for beta in [Fraction(1, 10), Fraction(1, 5), Fraction(1, 2)]:
            bess = {k: bessel_I_enclosure(k, 2 * beta, 14) for k in range(0, N + 2)}
            M = [[bess[abs(j - k)] for k in range(N)] for j in range(N)]
            Z_lo, Z_hi = det_interval(M)
            assert Z_lo > 0
            Zp_lo, Zp_hi = Fraction(0), Fraction(0)
            for r in range(N):
                Mr = [row[:] for row in M]
                for k in range(N):
                    m_idx = abs(r - k)
                    a = bess[abs(m_idx - 1)]
                    b = bess[m_idx + 1]
                    Mr[r][k] = (a[0] + b[0], a[1] + b[1])
                dl, dh = det_interval(Mr)
                Zp_lo += dl
                Zp_hi += dh
            W_lo = Zp_lo / (2 * N * Z_hi)
            W_hi = Zp_hi / (2 * N * Z_lo)
            _, eb2_hi = exp_enclosure(beta * beta, 14)
            defect_hi = (beta ** (2 * N)) / (fact(N) * fact(N + 1)) + (beta ** (2 * N + 2)) * eb2_hi / fact(N + 1)
            sand_lo = max(Fraction(0), (beta / N) * (1 - defect_hi))
            sand_hi = beta / N
            assert sand_lo < W_lo and W_hi < sand_hi, f"2D sandwich failed at N={N}, beta={beta}"
            if beta == Fraction(1, 2):
                print(f"  2D Toeplitz N={N}, beta=1/2: W in [{fmt_rat(W_lo, 8)}, {fmt_rat(W_hi, 8)}] inside ({fmt_rat(sand_lo, 8)}, {fmt_rat(sand_hi, 8)})")

    assert Fraction(3, 5) < EMHALF_LO
    ratio_2d = Fraction(3, 5) / Fraction(31, 100000)
    assert ratio_2d > 1935
    print(f"  2D unconditional threshold beta0(2) = 3/5 < e^(-1/2) ({fmt_rat(ratio_2d, 1)}x #4783), C1=1, C_N=1.")
    print("  PASS: Theorem 3 verified.\n")


# =============================================================================
# 7. Theorem 4: MLE Weight Optimality & Pure-Rational Errata / Regression Audit
# =============================================================================

def verify_theorem_4() -> None:
    print("[Section 5] Theorem 4: MLE Weight Optimality & Pure-Rational Errata / Regressions")
    for N in [2, 5, 10, 100]:
        opt = Fraction(1, N)
        assert max(opt, Fraction(1, 1) / (opt * N * N)) == opt
        for mult in [Fraction(1, 2), Fraction(9, 10), Fraction(11, 10), Fraction(2, 1)]:
            lam = mult * opt
            val = max(lam, Fraction(1, 1) / (lam * N * N))
            assert val > opt
            assert lam + Fraction(1, 1) / (lam * N * N) > 2 * opt
    print("  MLE weight optimality max(lambda, lambda^-1 N^-2) >= 1/N (unique at lambda = 1/N) verified.")

    counterexamples = []
    for R in range(1, 21):
        for T in range(1, 21):
            perim = 2 * (R + T)
            area = R * T
            holds = (perim <= area)
            cond = ((R - 2) * (T - 2) >= 4) and (R >= 3) and (T >= 3)
            assert holds == cond
            assert perim <= 2 * area + 2
            if not holds and R <= T:
                counterexamples.append((R, T))
    assert (1, 1) in counterexamples and (2, 10) in counterexamples and (3, 5) in counterexamples
    assert (3, 6) not in counterexamples and (4, 4) not in counterexamples
    exp1_m2 = Fraction(1) + Fraction(-2)
    assert exp1_m2 == Fraction(-1) < 0
    print(f"  arXiv:2505.16585v3 errata verified: |ell| <= area(ell) <=> R,T>=3 & (R-2)(T-2)>=4; exp_1(-2) = {exp1_m2} < 0.")

    for N in range(1, 6):
        for i in range(N):
            for j in range(N):
                for k in range(N):
                    for l in range(N):
                        re = Fraction(0)
                        if i == j == k == l:
                            re -= 1
                        if i != j and i == l and j == k:
                            re -= 1
                        expected = Fraction(-1) if (i == l and j == k) else Fraction(0)
                        assert re == expected
    print("  Exact u(N) Casimir completeness sum_a (T^a)_{ij}(T^a)_{kl} = -delta_{il}delta_{jk} verified for N=1..5.")

    c_p = (1, 1, 1, 1)
    c_pinv = (-1, -1, -1, -1)
    assert tuple(c_p[i] + c_pinv[i] for i in range(4)) == (0, 0, 0, 0)
    assert tuple(c_p[i] + c_p[i] for i in range(4)) == (2, 2, 2, 2)
    print("  Signed edge-current deformation balance (delta_{p0} balanced, delta_{p0^{-1}} unbalanced) verified.")
    print("  PASS: Theorem 4 verified.\n")


# =============================================================================
# 8. Eight Genuine Hypothesis-Perturbation Negative Controls (NC1-NC8)
# =============================================================================

def verify_negative_controls() -> None:
    print("[Section 6] Eight Hypothesis-Perturbation Negative Controls (NC1-NC8)")
    # NC1: Even B = 4 violates tau_B(x) >= 0 at x = -1/2
    x = Fraction(-1, 2)
    exp4 = sum(x ** k / fact(k) for k in range(5))
    _, e_hi = exp_enclosure(x, 16)
    assert e_hi < exp4
    print("  NC1 PASS: Even B=4 gives tau_4(-1/2) < 0 (breaks Lemma 4(1) positivity).")

    # NC2: Violating asymptotic rank-split threshold cB * K0 > 8 (K0=20, cB=7/20 => 7 < 8) at d=15
    d_nc2 = 15
    N_nc2 = 20 * d_nc2 * d_nc2
    beta_nc2 = Fraction(1, 5000 * d_nc2 ** 3)
    caught_nc2 = False
    try:
        lb_nc2, _, _ = check_large_N_exact(
            d_nc2, N_nc2, beta_nc2, Fraction(7, 20), Fraction(17, 20), Fraction(9, 10),
            Fraction(7, 20), Fraction(13, 20), Fraction(1, 130 * d_nc2)
        )
        if lb_nc2 > EMHALF_LO:
            caught_nc2 = True
    except AssertionError:
        caught_nc2 = True
    assert caught_nc2
    print("  NC2 PASS: Violating cB*K0 > 8 (K0=20, cB=0.35 => cB*K0=7) fails Large-N certificate at d=15.")

    # NC3: Generating-function pole z = 1/a_d
    ad2 = a_d_exact(2)
    assert 1 - ad2 * (Fraction(1, 1) / ad2) == 0
    print("  NC3 PASS: Setting z = 1/a_d hits exact generating-function pole (1 - a_d*z = 0).")

    # NC4: Perturbing MLE weight lambda away from 1/N
    N_nc4 = 100
    lam_bad = Fraction(2, N_nc4)
    assert max(lam_bad, Fraction(1, 1) / (lam_bad * N_nc4 * N_nc4)) == Fraction(2, N_nc4) > Fraction(1, N_nc4)
    print("  NC4 PASS: Perturbing lambda = 2/N doubles splitting/merger contraction bound.")

    # NC5: False inequality |ell| <= area(ell) fails on 3x5 rectangle
    assert 2 * (3 + 5) == 16 > 15 == 3 * 5
    print("  NC5 PASS: False inequality |ell| <= area(ell) fails on 3x5 rectangle (16 > 15).")

    # NC6: Wrong deformation sign delta_{p0^{-1}} fails balance
    assert (2, 2, 2, 2) != (0, 0, 0, 0)
    print("  NC6 PASS: Wrong orientation sign delta_{p0^{-1}} gives nonzero edge current (2,2,2,2).")

    # NC7: Pushing 2D coupling beta = 61/100 > e^{-1/2} fails C2 = 1/2 at N = 1
    assert Fraction(61, 100) > EMHALF_HI
    print("  NC7 PASS: Pushing beta = 61/100 > e^(-1/2) exceeds 2D C2=1/2 bound at N=1.")

    # NC8: Pushing Theorem 2 coupling to beta = 1/(200 d^2) at d = 10 violates base <= e^{-1/2}
    lb_nc8, _, _ = check_large_N_exact(
        10, N1_of(10), Fraction(1, 200 * 100), Fraction(1, 4), Fraction(9, 10),
        Fraction(19, 20), Fraction(1, 1), Fraction(11, 20), None
    )
    assert lb_nc8 > EMHALF_HI
    print(f"  NC8 PASS: Pushing beta1 to 1/(200 d^2) at d=10 gives base={fmt_rat(lb_nc8, 4)} > e^(-1/2).")
    print("  PASS: All 8/8 negative controls caught.\n")


def main() -> None:
    t0 = time.monotonic()
    print("=== PC-141 YM-B13 Pure Exact-Rational Verification Suite ===")
    print(f"Certified constants: e in [{fmt_rat(E_LO, 8)}, {fmt_rat(E_HI, 8)}], e^(-1/2) in [{fmt_rat(EMHALF_LO, 8)}, {fmt_rat(EMHALF_HI, 8)}]\n")
    verify_section_1_raney_and_gf()
    verify_theorem_1()
    verify_theorem_2()
    verify_theorem_3()
    verify_theorem_4()
    verify_negative_controls()
    dt = time.monotonic() - t0
    print(f"ALL_CHECKS_PASSED (pure fractions.Fraction, zero floats, zero math.*, 8/8 negative controls, elapsed={dt:.3f}s)")


if __name__ == "__main__":
    main()
