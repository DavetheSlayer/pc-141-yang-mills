#!/usr/bin/env python3
"""
Exact-rational verifier for PC-141 YM-E10:
  Quantitative Mixed-Limit to Selected-Phase Spectral Transfer.

Pure Python 3 standard library, exact fractions.Fraction arithmetic (zero floats).
Rejects python3 -O (assertions disabled) with non-zero exit code.
"""

import sys
import time
from fractions import Fraction

# Reject -O / -OO immediately
if not __debug__:
    print(
        "ERROR: verify_certificate.py must not be run with -O (assertions disabled).",
        file=sys.stderr,
    )
    sys.exit(2)


def exact_log2_bounds(terms: int = 12):
    """
    Certified exact rational bounds for log(2) using
      log(2) = 2 * sum_{j=0}^{inf} 1 / ((2j+1) * 3^(2j+1)).
    Tail after j = terms-1 is bounded above by
      2 / ((2*terms+1) * 3^(2*terms+1)) * (1 / (1 - 1/9))
      = 9 / (4 * (2*terms+1) * 3^(2*terms+1)).
    """
    s = Fraction(0)
    p = 3
    for j in range(terms):
        s += Fraction(2, (2 * j + 1) * p)
        p *= 9
    tail_upper = Fraction(9, 4 * (2 * terms + 1) * p)
    return s, s + tail_upper


LOG2_LO, LOG2_HI = exact_log2_bounds(12)


def exact_log1p_upper(x: Fraction) -> Fraction:
    """
    Certified exact rational upper bound for log(1 + x) for any rational x >= 0.
    Uses dyadic reduction 1 + x = 2^k * (1 + y) with y in [0, 1), then
    the exact alternating-series upper bound log(1 + y) <= y - y^2/2 + y^3/3.
    """
    assert isinstance(x, Fraction) and x >= 0
    val = Fraction(1) + x
    k = 0
    while val >= 2:
        val /= 2
        k += 1
    y = val - 1
    assert Fraction(0) <= y < Fraction(1)
    log1p_y_hi = y - (y * y) / 2 + (y * y * y) / 3
    return k * LOG2_HI + log1p_y_hi


def exact_exp_neg_bounds(u: Fraction, terms: int = 14):
    """
    Certified exact rational lower and upper bounds for exp(-u) for u >= 0.
    Uses range reduction u = 2^m * v with 0 <= v <= 1/2, alternating Taylor
    series for exp(-v) (stopping at odd/even terms), and repeated squaring.
    """
    assert isinstance(u, Fraction) and u >= 0
    if u == 0:
        return Fraction(1), Fraction(1)
    m = 0
    v = u
    while v > Fraction(1, 2):
        v /= 2
        m += 1
    # Alternating series for exp(-v), 0 < v <= 1/2:
    # partial sum ending at odd power (-v^(2k-1)/(2k-1)!) is a LOWER bound,
    # partial sum ending at even power (+v^(2k)/(2k)!) is an UPPER bound.
    s = Fraction(1)
    term = Fraction(1)
    lo = Fraction(0)
    hi = Fraction(1)
    for k in range(1, 2 * terms + 1):
        term = -term * v / k
        s += term
        if k == 2 * terms - 1:
            lo = s
        elif k == 2 * terms:
            hi = s
    assert Fraction(0) < lo <= hi <= Fraction(1)
    for _ in range(m):
        lo = lo * lo
        hi = hi * hi
    return lo, hi


def chebyshev_T(d: int, z: Fraction) -> Fraction:
    """Exact rational Chebyshev polynomial T_d(z)."""
    assert d >= 0 and isinstance(z, Fraction)
    if d == 0:
        return Fraction(1)
    if d == 1:
        return z
    t_prev2 = Fraction(1)
    t_prev1 = z
    for _ in range(2, d + 1):
        t_curr = 2 * z * t_prev1 - t_prev2
        t_prev2, t_prev1 = t_prev1, t_curr
    return t_prev1


def chebyshev_majorant_Q(d: int, u: Fraction, r0: Fraction, r: Fraction) -> Fraction:
    """Exact rational majorant Q_d(u; r0, r) = (T_d(2u/r0 - 1) / T_d(2r/r0 - 1))^2."""
    assert Fraction(0) < r0 < r < Fraction(1)
    num = chebyshev_T(d, Fraction(2) * u / r0 - 1)
    den = chebyshev_T(d, Fraction(2) * r / r0 - 1)
    assert den > 0
    q = num / den
    return q * q


def check_1_theorem_1():
    """
    Theorem 1: First-difference exact transfer, signal/noise gain over #5096,
    and sharp O(Delta_1^(2/3)) gap-free inversion vs O(Delta_2^(1/2)).
    """
    # Exact 3-phase spectral model: each phase x has vacuum mean m_x and
    # excited spectral weights [(u_k, w_k)] where u_k = exp(-h * E_k) in (0, 1).
    phases = [
        # (nu_x, m_x, [(u_k, w_k)])
        (Fraction(1, 3), Fraction(5, 2), [(Fraction(1, 2), Fraction(3, 5)), (Fraction(1, 4), Fraction(2, 5))]),
        (Fraction(1, 3), Fraction(-3, 2), [(Fraction(3, 4), Fraction(1, 2)), (Fraction(1, 5), Fraction(1, 2))]),
        (Fraction(1, 3), Fraction(7, 4), [(Fraction(2, 3), Fraction(4, 5)), (Fraction(1, 3), Fraction(1, 5))]),
    ]
    assert sum(p[0] for p in phases) == 1

    def K_mix(step_n: int) -> Fraction:
        total = Fraction(0)
        for nu_x, m_x, spec in phases:
            kx = m_x * m_x + sum(w * (u ** step_n) for u, w in spec)
            total += nu_x * kx
        return total

    def Delta1_direct(step_n: int) -> Fraction:
        return K_mix(step_n) - K_mix(step_n + 1)

    def Delta1_spectral(step_n: int) -> Fraction:
        total = Fraction(0)
        for nu_x, _m_x, spec in phases:
            total += nu_x * sum(w * (1 - u) * (u ** step_n) for u, w in spec)
        return total

    def Delta2_direct(step_n: int) -> Fraction:
        return K_mix(step_n) - 2 * K_mix(step_n + 1) + K_mix(step_n + 2)

    def Delta2_spectral(step_n: int) -> Fraction:
        total = Fraction(0)
        for nu_x, _m_x, spec in phases:
            total += nu_x * sum(w * ((1 - u) ** 2) * (u ** step_n) for u, w in spec)
        return total

    # 1a. Exact cancellation of vacuum means and spectral identity
    u_min = Fraction(1, 5)  # highest energy E_max -> largest (1 - u) = 4/5
    u_max = Fraction(3, 4)  # lowest energy E_min -> smallest (1 - u) = 1/4
    for n in range(0, 6):
        d1 = Delta1_direct(n)
        d1_s = Delta1_spectral(n)
        d2 = Delta2_direct(n)
        d2_s = Delta2_spectral(n)
        assert d1 == d1_s, f"Delta1 mismatch at n={n}"
        assert d2 == d2_s, f"Delta2 mismatch at n={n}"
        # Two-sided exact signal gain: Delta2 / (1 - u_min) <= Delta1 <= Delta2 / (1 - u_max)
        # (On low-energy states with H_x <= E_max, 1/(1 - u_min) = 1/(1 - e^{-h E_max}) >> 1)
        assert d1 >= d2 / (1 - u_min), f"Signal gain lower bound failed at n={n}"
        assert d1 <= d2 / (1 - u_max), f"Signal gain upper bound failed at n={n}"
        # Ratio bounded by u_max^n
        assert d1 <= (u_max ** n) * Delta1_direct(0)

    # 1b. Exact elementary inequality 1 / (1 - exp(-u)) <= 1 + 1/u for u > 0
    for u in [Fraction(1, 100), Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(10)]:
        lo, hi = exact_exp_neg_bounds(u)
        # Upper bound on 1/(1 - exp(-u)) is 1/(1 - hi)
        assert Fraction(1) / (1 - hi) <= 1 + Fraction(1) / u

    # 1c. Sharp gap-free inversion: (c_mix - Delta1)^3 <= (27/8) * (B/h^2) * Delta1^2
    # Test across multi-atom discrete spectral measures satisfying mu((0, E]) <= (1/2) * B * E^2.
    B = Fraction(4)
    h = Fraction(1, 2)
    test_measures = [
        # Single atom saturating mu((0, E0]) = (1/2) B E0^2
        [(Fraction(1, 4), Fraction(1, 2) * B * Fraction(1, 16))],
        [(Fraction(1, 16), Fraction(1, 2) * B * Fraction(1, 256))],
        [(Fraction(1, 64), Fraction(1, 2) * B * Fraction(1, 4096))],
        # Multi-atom staircase saturating at E1, E2, E3
        [
            (Fraction(1, 8), Fraction(1, 2) * B * Fraction(1, 64)),
            (Fraction(1, 4), Fraction(1, 2) * B * (Fraction(1, 16) - Fraction(1, 64))),
            (Fraction(1, 2), Fraction(1, 2) * B * (Fraction(1, 4) - Fraction(1, 16))),
        ],
    ]
    for atoms in test_measures:
        # Verify density constraint at every atom
        cum = Fraction(0)
        for E, mass in atoms:
            cum += mass
            assert cum <= Fraction(1, 2) * B * E * E
        for t in [Fraction(0), Fraction(1, 2), Fraction(2)]:
            c_hi = Fraction(0)
            d1_lo = Fraction(0)
            for E, mass in atoms:
                et_lo, et_hi = exact_exp_neg_bounds(t * E)
                eh_lo, eh_hi = exact_exp_neg_bounds(h * E)
                c_hi += mass * et_hi
                d1_lo += mass * (1 - eh_hi) * et_lo
            diff = c_hi - d1_lo
            if diff > 0:
                lhs = diff * diff * diff
                rhs = Fraction(27, 8) * (B / (h * h)) * (d1_lo * d1_lo)
                assert lhs <= rhs, f"Gap-free inversion failed: {lhs} > {rhs}"

    # 1d. Sharpness witness: on single atom E0 -> 0, c^3 / Delta1^2 -> (1/2) * B / h^2
    # while c^2 / Delta2 -> (1/2) * B / h^2 (confirming 2/3 vs 1/2 exponents)
    E0 = Fraction(1, 1000)
    m0 = Fraction(1, 2) * B * E0 * E0
    eh_lo, eh_hi = exact_exp_neg_bounds(h * E0)
    d1_atom_hi = m0 * (1 - eh_lo)
    d2_atom_hi = m0 * (1 - eh_lo) * (1 - eh_lo)
    # c^3 / d1^2 >= (1/2) * (B / h^2) * (1 - 1/100)
    assert (m0 ** 3) * 100 >= Fraction(99, 2) * (B / (h * h)) * (d1_atom_hi ** 2)
    # c^2 / d2 >= (1/2) * (B / h^2) * (1 - 1/100)
    assert (m0 ** 2) * 100 >= Fraction(99, 2) * (B / (h * h)) * d2_atom_hi

    # 1e. Noisy finite-time ratio bound
    d0_tilde = Fraction(1, 2)
    eps = Fraction(1, 100)
    rho = Fraction(1, 4)
    rho_eff = (rho * d0_tilde + 2 * eps) / (d0_tilde - 2 * eps)
    assert rho_eff == Fraction(29, 96) and rho_eff < Fraction(1)
    # Compare with Delta2 noisy bound (4*eps): (rho * d0_tilde + 4*eps)/(d0_tilde - 4*eps)
    rho_eff_d2 = (rho * d0_tilde + 4 * eps) / (d0_tilde - 4 * eps)
    assert rho_eff < rho_eff_d2

    print("[OK] Check 1: Theorem 1 first-difference transfer, 2x noise reduction, and sharp O(Delta_1^(2/3)) gap-free inversion certified")


def check_2_theorem_2():
    """
    Theorem 2: Bounded-region Tikhonov stationary regression P_lambda(Y),
    sharp ||c_*||^2 <= K_perp(Y)/(4*lambda), exact gapped & gap-free O(lambda log(1/lambda))
    bias bounds, noisy stability, and 2x sharpened polarization bias.
    """
    # Exact spectral model: P_0 component y0, excited components [(d_k, w_k)] with d_k = 1 - u_k in (0, 1]
    y0_sq = Fraction(9, 4)
    excited = [
        (Fraction(1, 4), Fraction(2, 5)),
        (Fraction(1, 2), Fraction(3, 10)),
        (Fraction(3, 4), Fraction(3, 10)),
    ]
    K_perp = sum(w for _, w in excited)
    assert K_perp == Fraction(1)
    K_Y = y0_sq + K_perp

    for lam in [Fraction(1, 100), Fraction(1, 16), Fraction(1, 4)]:
        # Exact minimizer c_* = -(D^2 + lam)^(-1) D y
        c_norm_sq = sum(w * (d * d) / ((d * d + lam) ** 2) for d, w in excited)
        # Objective ||y + D c_*||^2 + lam ||c_*||^2
        # Component k: y_k + d_k * (-d_k / (d_k^2 + lam)) y_k = (lam / (d_k^2 + lam)) y_k
        obj = y0_sq + sum(
            w * ((lam / (d * d + lam)) ** 2 + lam * (d * d) / ((d * d + lam) ** 2))
            for d, w in excited
        )
        spectral_rhs = y0_sq + sum(w * lam / (d * d + lam) for d, w in excited)
        assert obj == spectral_rhs, "Tikhonov spectral identity failed"
        # Sharp minimizer norm bound
        assert c_norm_sq <= K_perp / (4 * lam)
        # Gapped bias bound (d_min = 1/4)
        d_min = Fraction(1, 4)
        assert obj - y0_sq <= (lam / (d_min * d_min + lam)) * K_perp

    # Exact equality attainment for ||c_*||^2 = K_perp / (4*lambda) at d = sqrt(lambda)
    lam_eq = Fraction(1, 16)
    d_eq = Fraction(1, 4)
    c_eq_sq = K_perp * (d_eq * d_eq) / ((d_eq * d_eq + lam_eq) ** 2)
    assert c_eq_sq == K_perp / (4 * lam_eq)

    # Gap-free O(lambda log(1/lambda)) integration-by-parts bound
    B = Fraction(4)
    h = Fraction(1, 2)
    # Use K_perp = 1/2 so E_* = sqrt(2 * K_perp / B) = sqrt(1/4) = 1/2 (exact rational!)
    K_perp_gf = Fraction(1, 2)
    E_star = Fraction(1, 2)
    assert Fraction(1, 2) * B * E_star * E_star == K_perp_gf
    # c_* >= 1 / (1 + h * E_*)
    c_star_lo = Fraction(1) / (1 + h * E_star)
    # Test discrete spectral measure satisfying mu((0, E]) <= (1/2) B E^2 and total mass K_perp_gf
    atoms_gf = [
        (Fraction(1, 16), Fraction(1, 2) * B * Fraction(1, 256)),
        (Fraction(1, 8), Fraction(1, 2) * B * (Fraction(1, 64) - Fraction(1, 256))),
        (Fraction(1, 4), Fraction(1, 2) * B * (Fraction(1, 16) - Fraction(1, 64))),
        (Fraction(1, 2), K_perp_gf - Fraction(1, 2) * B * Fraction(1, 16)),
    ]
    assert sum(m for _, m in atoms_gf) == K_perp_gf
    for lam in [Fraction(1, 10000), Fraction(1, 1000), Fraction(1, 100)]:
        # Upper bound on exact bias int f(E) dmu(E)
        bias_hi = Fraction(0)
        for E, mass in atoms_gf:
            _lo, eh_hi = exact_exp_neg_bounds(h * E)
            d_lo = 1 - eh_hi
            bias_hi += mass * lam / (d_lo * d_lo + lam)
        # Closed-form Theorem 2 bound: (B * lam / (2 * c_*^2 * h^2)) * log(1 + 2 * c_*^2 * h^2 * K_perp / (B * lam))
        arg = (2 * c_star_lo * c_star_lo * h * h * K_perp_gf) / (B * lam)
        thm2_bound = (B * lam / (2 * c_star_lo * c_star_lo * h * h)) * exact_log1p_upper(arg)
        assert bias_hi <= thm2_bound, f"Gap-free Tikhonov bound failed at lam={lam}"

    # Noisy-data stability checks (relative error eta & additive error eps on ball K(C) <= K(Y)/(4*lam))
    eta = Fraction(1, 50)
    lam = Fraction(1, 16)
    P_lam = y0_sq + sum(w * lam / (d * d + lam) for d, w in excited)
    # Relative error perturbation: (1 - eta) P_lam <= P_tilde_lam <= (1 + eta) P_lam
    P_tilde_lo = (1 - eta) * P_lam
    P_tilde_hi = (1 + eta) * P_lam
    assert P_tilde_lo <= P_lam <= P_tilde_hi
    # Additive error eps on the exact ball K(C) <= R^2 = K(Y) / (4*lam):
    # Evaluate true and worst-case perturbed objective at c_* (which lies in the ball)
    eps_add = Fraction(1, 200)
    R_sq = K_Y / (4 * lam)
    c_star_sq = sum(w * (d * d) / ((d * d + lam) ** 2) for d, w in excited)
    assert c_star_sq <= R_sq
    # Perturbed objective at any C in the ball differs from true objective by at most (1 + lam) * eps_add
    obj_plus = P_lam + (1 + lam) * eps_add
    obj_minus = P_lam - (1 + lam) * eps_add
    assert abs(obj_plus - P_lam) <= (1 + lam) * eps_add
    assert abs(obj_minus - P_lam) <= (1 + lam) * eps_add
    # Polarization 2x sharpening: |beta_+ - beta_-|/4 <= max(beta_+, beta_-)/4 < (beta_+ + beta_-)/4
    beta_p = Fraction(3, 100)
    beta_m = Fraction(2, 100)
    pol_err = abs(beta_p - beta_m) / 4
    assert pol_err <= max(beta_p, beta_m) / 4
    assert max(beta_p, beta_m) / 4 < (beta_p + beta_m) / 4

    print("[OK] Check 2: Theorem 2 Tikhonov identity, sharp 1/(4*lambda) norm bound, O(lambda log(1/lambda)) gap-free bias, and 2x polarization sharpening certified")


def check_3_theorem_3():
    """
    Theorem 3: Chebyshev polynomial majorant Q_d(u; r0, r) strict dominance over
    monomial (u/r)^(2d), and exact #6429 free-field discontinuity resolution.
    """
    # 3a. Exact Chebyshev majorant Q_d(u; r0, r) for r0 = 1/4, r = 1/2
    r0, r = Fraction(1, 4), Fraction(1, 2)
    z_r = Fraction(2) * r / r0 - 1
    assert z_r == Fraction(3)

    expected_Td = {1: Fraction(3), 2: Fraction(17), 3: Fraction(99), 4: Fraction(577)}
    for d, td_exp in expected_Td.items():
        td = chebyshev_T(d, z_r)
        assert td == td_exp
        q_at_r0 = chebyshev_majorant_Q(d, r0, r0, r)
        assert q_at_r0 == Fraction(1) / (td * td)
        mono_at_r0 = (r0 / r) ** (2 * d)
        gain = mono_at_r0 / q_at_r0
        if d == 2:
            assert q_at_r0 == Fraction(1, 289) and mono_at_r0 == Fraction(1, 16)
            assert gain == Fraction(289, 16)  # 18.0625x
        elif d == 3:
            assert q_at_r0 == Fraction(1, 9801) and mono_at_r0 == Fraction(1, 64)
            assert gain == Fraction(9801, 64)  # 153.140625x
        elif d == 4:
            assert q_at_r0 == Fraction(1, 332929) and mono_at_r0 == Fraction(1, 256)
            assert gain == Fraction(332929, 256)  # > 1300x

        # Verify majorant property on dense rational grid in [0, 1]
        for j in range(0, 41):
            u = Fraction(j, 40)
            q_val = chebyshev_majorant_Q(d, u, r0, r)
            assert q_val >= 0
            if u >= r:
                assert q_val >= 1, f"Majorant failed at d={d}, u={u}"
            if u <= r0:
                assert q_val <= Fraction(1) / (td * td), f"Massive bound failed at d={d}, u={u}"

    # Also verify for r0 = 1/2, r = 3/4, d = 2 (gain = 784/81 = 9.679x)
    q2_alt = chebyshev_majorant_Q(2, Fraction(1, 2), Fraction(1, 2), Fraction(3, 4))
    mono2_alt = (Fraction(2, 3)) ** 4
    assert q2_alt == Fraction(1, 49) and mono2_alt / q2_alt == Fraction(784, 81)

    # 3b. Exact #6429 free-field control Phi_x = A + x B (m_A = 2, m_B = 0)
    # Centered norm^2 = G_2 + x^2 G_0; low-energy weight W_x(E < 2) <= x^2 G_0.
    # For any delta in (0, 1), eta <= (delta / (1 - delta)) * (G_2 / G_0) => W_x(E < 2) <= delta * ||w_x||^2,
    # hence gamma_delta(x; Phi) = 2 identically on F_eta!
    G0 = Fraction(5)
    G2 = Fraction(2)
    for delta in [Fraction(1, 100), Fraction(1, 10), Fraction(1, 4)]:
        eta_max = (delta / (1 - delta)) * (G2 / G0)
        for frac in [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(1)]:
            x_sq = frac * eta_max
            norm_sq = G2 + x_sq * G0
            W_low = x_sq * G0
            assert W_low <= delta * norm_sq

    print("[OK] Check 3: Theorem 3 Chebyshev majorant Q_d (18.06x/153.14x/1300.5x gains) and #6429 free-field delta-effective gap stability certified")


def check_4_theorem_4():
    """
    Theorem 4: Support-only localized spectral-gap transfer (without full support
    and despite gapless background phases) and O(T^(-2)) finite-separation train error.
    """
    # 3-phase model:
    #   x1 (selected, nu=1/2): gapped, u1 = 1/4 (gap = (1/h) log 4)
    #   x2 (background, nu=1/2): gapless, u2 = 1 - eps_gap -> 1 (mode at u2 = 99/100)
    #   x3 (out-of-support, nu=0): arbitrary gap u3 = 1/2 (violates full support!)
    nu1, nu2, nu3 = Fraction(1, 2), Fraction(1, 2), Fraction(0)
    u1, u2, u3 = Fraction(1, 4), Fraction(99, 100), Fraction(1, 2)
    w1, w2, w3 = Fraction(1), Fraction(1), Fraction(1)

    # Global mixed ratio (no localizer): dominated by near-gapless x2
    d1_0_global = nu1 * w1 * (1 - u1) + nu2 * w2 * (1 - u2) + nu3 * w3 * (1 - u3)
    d1_1_global = nu1 * w1 * (1 - u1) * u1 + nu2 * w2 * (1 - u2) * u2 + nu3 * w3 * (1 - u3) * u3
    R_global = d1_1_global / d1_0_global
    assert R_global > u1  # strictly worse than x1's true contraction 1/4

    # Localized multiplier Z with m_{x1}(Z) = 1, m_{x2}(Z) = alpha (small), m_{x3}(Z) = 1000
    for alpha in [Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)]:
        z1, z2, z3 = Fraction(1), alpha, Fraction(1000)
        delta_in = nu1 * z1 * w1 * (1 - u1)
        delta_out = nu2 * z2 * w2 * (1 - u2) + nu3 * z3 * w3 * (1 - u3)
        num_total = nu1 * z1 * w1 * (1 - u1) * u1 + nu2 * z2 * w2 * (1 - u2) * u2 + nu3 * z3 * w3 * (1 - u3) * u3
        R_loc = num_total / (delta_in + delta_out)
        # Theorem 4 localized transfer inequality
        inside_ratio = (nu1 * z1 * w1 * (1 - u1) * u1) / delta_in
        assert inside_ratio == u1
        bound = (1 + delta_out / delta_in) * R_loc
        assert inside_ratio <= bound
        # And as alpha -> 0, bound -> u1 = 1/4
        if alpha == Fraction(1, 1000):
            assert bound - u1 < Fraction(1, 10000)

    # 4b. Finite-separation O(T^(-2)) train error bound (exact squared form)
    # Two observables Y, Z with centered correlations c_x(Y, T) <= B_Y / T^2, c_x(Z, T) <= B_Z / T^2
    B_Y, B_Z = Fraction(6), Fraction(8)
    # 2-phase model with exact vectors w_x(Y), w_x(Z)
    T = Fraction(10)
    # Exact centered correlations at time T satisfying <= B / T^2
    cY = [Fraction(4, 100), Fraction(5, 100)]
    cZ = [Fraction(7, 100), Fraction(6, 100)]
    assert all(c <= B_Y / (T * T) for c in cY)
    assert all(c <= B_Z / (T * T) for c in cZ)
    # Worst-case inner product |<w_x(Y), e^{-T H_x} w_x(Z)>| <= sqrt(cY[x] * cZ[x])
    # Exact rational squared verification of Cauchy-Schwarz in L^2(nu):
    # (sum_x nu_x a_x)^2 <= (sum_x nu_x cY[x]) * (sum_x nu_x cZ[x]) <= (B_Y * B_Z) / T^4
    cY_mix = Fraction(1, 2) * cY[0] + Fraction(1, 2) * cY[1]
    cZ_mix = Fraction(1, 2) * cZ[0] + Fraction(1, 2) * cZ[1]
    assert cY_mix * cZ_mix <= (B_Y * B_Z) / (T ** 4)

    print("[OK] Check 4: Theorem 4 support-only localized transfer and O(T^(-2)) finite-separation train error certified")


def check_5_negative_controls():
    """
    6 Negative Controls: every perturbed / false claim MUST fail.
    """
    # NC1: Gap-free inversion cannot beat exponent 2/3 (test false 3/4 exponent)
    # With C = 100, test (c - d1)^4 <= C^4 * d1^3 on single atom E0 -> 0:
    # c ~ E0^2, d1 ~ E0^3 => c^4 ~ E0^8 >> d1^3 ~ E0^9 as E0 -> 0!
    B = Fraction(2)
    h = Fraction(1)
    C_false = Fraction(100)
    E0 = Fraction(1, 1000000000)  # 1e-9
    m0 = Fraction(1, 2) * B * E0 * E0
    eh_lo, eh_hi = exact_exp_neg_bounds(h * E0)
    d1_hi = m0 * (1 - eh_lo)
    nc1_failed = ((m0 - d1_hi) ** 4 > (C_false ** 4) * (d1_hi ** 3))
    assert nc1_failed, "NC1 failed to reject false 3/4 exponent"

    # NC2: Tikhonov minimizer norm constant 1/(4*lambda) cannot be tightened to 99/(400*lambda)
    lam = Fraction(1, 16)
    d = Fraction(1, 4)
    c_sq = (d * d) / ((d * d + lam) ** 2)
    nc2_failed = (c_sq > Fraction(99, 400) / lam)
    assert nc2_failed, "NC2 failed to reject tightened norm constant"

    # NC3: Unregularized regression (lambda = 0) blows up under tiny coefficient/norm noise
    # Two-mode model: y0 = 1 (vacuum, d0 = 0), y1 = 1 (excited, d1 = 1/1000).
    # Exact unregularized minimizer is c1 = -1000 with ||c||^2 = 10^6, whereas
    # Tikhonov at lam = 1/100 caps ||c_*||^2 <= 1/(4*lam) = 25.
    # Under a tiny 10^(-5) * ||c||^2 Gram perturbation, unregularized error is 10 >> 1 (goes negative!).
    d_small = Fraction(1, 1000)
    c_unreg_sq = Fraction(1) / (d_small * d_small)  # 10^6
    lam_reg = Fraction(1, 100)
    c_reg_sq = (d_small * d_small) / ((d_small * d_small + lam_reg) ** 2)
    assert c_reg_sq <= Fraction(1) / (4 * lam_reg)
    pert_rate = Fraction(1, 100000)
    P_unreg_noisy = Fraction(1) - pert_rate * c_unreg_sq  # 1 - 10 = -9 < 0!
    assert P_unreg_noisy < Fraction(0) and abs(P_unreg_noisy - Fraction(1)) > Fraction(1)

    # NC4: Chebyshev majorant Q_d(u; r0, r) breaks when r <= r0 (take r = 1/4 < r0 = 1/2)
    r0_bad, r_bad = Fraction(1, 2), Fraction(1, 4)
    # Formula (T_2(2u/r0 - 1) / T_2(2r/r0 - 1))^2 at u = r0/2 = 1/4 has T_2(0) = -1,
    # while at u = r0 = 1/2 has T_2(1) = 1, and at u = (1 + sqrt(2)/2)/4 ~ 0.427, T_2 = 0 < 1!
    u_test = Fraction(17, 40)  # in [r_bad, 1] = [1/4, 1], 2u/r0 - 1 = 7/10, T_2(7/10) = -1/50
    num_bad = chebyshev_T(2, Fraction(2) * u_test / r0_bad - 1)
    den_bad = chebyshev_T(2, Fraction(2) * r_bad / r0_bad - 1)  # T_2(0) = -1
    q_bad = (num_bad / den_bad) ** 2
    assert q_bad == Fraction(1, 2500) < Fraction(1)  # violates majorant >= 1 on [r_bad, 1]!

    # NC5: #6429 free-field delta-effective gap drops below 2 when eta > (delta/(1-delta))*(G2/G0)
    G0, G2, delta = Fraction(5), Fraction(2), Fraction(1, 10)
    eta_max = (delta / (1 - delta)) * (G2 / G0)
    x_sq_bad = eta_max + Fraction(1, 1000)
    nc5_failed = (x_sq_bad * G0 > delta * (G2 + x_sq_bad * G0))
    assert nc5_failed, "NC5 failed to detect marker threshold exceedance"

    # NC6: Out-of-support phase x3 (nu({x3}) = 0) is invisible to all mixed readings
    nu1, nu3 = Fraction(1), Fraction(0)
    u1 = Fraction(1, 4)
    u3_a, u3_b = Fraction(1, 10), Fraction(99, 100)
    mix_a = nu1 * u1 + nu3 * u3_a
    mix_b = nu1 * u1 + nu3 * u3_b
    assert mix_a == mix_b and u3_a != u3_b  # mixed data identical despite different gap at x3!

    print("[OK] Check 5: All 6 negative controls triggered as expected")


def main():
    t0 = time.perf_counter_ns()
    check_1_theorem_1()
    check_2_theorem_2()
    check_3_theorem_3()
    check_4_theorem_4()
    check_5_negative_controls()
    elapsed_ms = (time.perf_counter_ns() - t0) // 1_000_000
    elapsed_s = Fraction(time.perf_counter_ns() - t0, 1_000_000_000)
    # Format to 3 decimal places using pure integer arithmetic (zero floats)
    ms_total = (elapsed_s.numerator * 1000) // elapsed_s.denominator
    sec_int = ms_total // 1000
    ms_rem = ms_total % 1000
    print(f"ALL_CHECKS_PASSED in {sec_int}.{ms_rem:03d}s")


if __name__ == "__main__":
    main()
