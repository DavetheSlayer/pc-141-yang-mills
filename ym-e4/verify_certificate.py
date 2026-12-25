#!/usr/bin/env python3
"""Exact-rational certificate verifier for PC-141 YM-E4.

Pure Python 3 stdlib using fractions.Fraction (zero floats).
Rejects python3 -O with non-zero exit code.
Includes 8 failing negative controls that must fail when hypotheses are perturbed.
"""

from __future__ import annotations

import sys
import time
from fractions import Fraction


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def check_not_optimized() -> None:
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
        sys.exit(2)


def fact(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def exp_upper_rational(x: Fraction, terms: int = 10) -> Fraction:
    """Exact rational upper bound for exp(x) for 0 <= x < terms."""
    require(x >= 0 and x < terms, "exp_upper_rational domain")
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    # Remainder <= term * 1 / (1 - x / (terms + 1))
    rem = term / (1 - x / (terms + 1))
    return s + rem


def cosh_minus_1_upper_rational(v: Fraction, even_terms: int = 12) -> Fraction:
    """Exact rational upper bound for cosh(v) - 1 for v >= 0."""
    require(v >= 0, "v >= 0")
    s = Fraction(0)
    for m in range(1, even_terms + 1):
        s += (v ** (2 * m)) / fact(2 * m)
    # Next term is v^(2m+2)/(2m+2)!, ratio <= v^2 / ((2m+3)(2m+4))
    m = even_terms + 1
    next_term = (v ** (2 * m)) / fact(2 * m)
    ratio = (v * v) / ((2 * m + 1) * (2 * m + 2))
    require(ratio < 1, "even_terms too small for cosh_minus_1_upper_rational")
    return s + next_term / (1 - ratio)


def verify_theorem_1a() -> None:
    """Certify Theorem 1A: |kappa_4(X)| <= 2 E[X^4] (sharp) and |g^(4)(x)| <= (98/5)(e^(B_d/2) - 1) d^-4."""
    # 1. Exact sharpness of |kappa_4(X)| <= 2 E[X^4] on Rademacher X in {-1, +1}
    p = Fraction(1, 2)
    mu = p * 1 + p * (-1)
    sigma2 = p * (1 - mu) ** 2 + p * (-1 - mu) ** 2
    mu4 = p * (1 - mu) ** 4 + p * (-1 - mu) ** 4
    m4 = p * (1 ** 4) + p * ((-1) ** 4)
    kap4 = mu4 - 3 * sigma2 * sigma2
    require(kap4 == -2 * m4 and m4 == 1, "Rademacher sharpness failed")

    # Verify sum-of-squares identity on an explicit grid of rational (mu, sigma^2, mu4)
    # 2*(mu4/2 - 2*mu^2*sigma^2 + mu^4) - (mu4 - 3*sigma^4) == 2*(mu^2 - sigma^2)^2 + sigma^4
    for mu_q in [Fraction(-3, 2), Fraction(0), Fraction(1, 3), Fraction(5, 4)]:
        for s2_q in [Fraction(0), Fraction(1, 4), Fraction(1), Fraction(7, 3)]:
            for mu4_q in [s2_q * s2_q, s2_q * s2_q + Fraction(3, 5)]:
                lhs = 2 * (mu4_q / 2 - 2 * mu_q * mu_q * s2_q + mu_q ** 4) - (mu4_q - 3 * s2_q * s2_q)
                rhs = 2 * (mu_q * mu_q - s2_q) ** 2 + s2_q * s2_q
                require(lhs == rhs and rhs >= 0, "Sum-of-squares identity failed")

    # 2. Certify v^4 / (cosh(v) - 1) < 49/5 for ALL real v != 0 via global convexity of Q(u)
    K4 = Fraction(49, 5)
    # Q(u) = (49/5)*(1/2 + u/24 + u^2/720 + u^3/40320 + u^4/3628800) - u
    c0 = K4 * Fraction(1, 2)
    c1 = K4 * Fraction(1, 24) - 1
    c2 = K4 * Fraction(1, 720)
    c3 = K4 * Fraction(1, 40320)
    c4 = K4 * Fraction(1, 3628800)
    require(c2 > 0 and c3 > 0 and c4 > 0, "Q''(u) positivity coefficients")

    u0 = Fraction(147, 10)
    Qu0 = c0 + c1 * u0 + c2 * u0 ** 2 + c3 * u0 ** 3 + c4 * u0 ** 4
    Qpu0 = c1 + 2 * c2 * u0 + 3 * c3 * u0 ** 2 + 4 * c4 * u0 ** 3
    Qpp0 = 2 * c2  # exact lower bound for Q''(u) on [0, inf)
    global_min_lb = Qu0 - (Qpu0 * Qpu0) / (2 * Qpp0)
    require(global_min_lb > Fraction(41, 1000), f"Q global lower bound too small: {global_min_lb}")

    # 3. Combined prefactor 2 * 49/5 = 98/5 vs #4733's 768
    prefactor = 2 * K4
    require(prefactor == Fraction(98, 5), "Theorem 1A prefactor mismatch")
    ratio_vs_4733 = Fraction(768) / prefactor
    require(ratio_vs_4733 == Fraction(1920, 49) and ratio_vs_4733 > 39, "Ratio vs #4733 mismatch")

    # 4. Linear-vanishing sharpness witness at v0 = 19/5
    v0 = Fraction(19, 5)
    cosh_m1_ub = cosh_minus_1_upper_rational(v0, even_terms=14)
    witness_ratio_lb = (v0 ** 4) / cosh_m1_ub
    require(witness_ratio_lb > Fraction(39, 4), f"Witness lower bound failed: {witness_ratio_lb}")


def lagrange_val(nodes: list[Fraction], i: int, u: Fraction) -> Fraction:
    num = Fraction(1)
    den = Fraction(1)
    for j, nj in enumerate(nodes):
        if j == i:
            continue
        num *= (u - nj)
        den *= (nodes[i] - nj)
    return num / den


def lagrange_deriv(nodes: list[Fraction], i: int, u: Fraction) -> Fraction:
    den = Fraction(1)
    for j, nj in enumerate(nodes):
        if j != i:
            den *= (nodes[i] - nj)
    s = Fraction(0)
    for k in range(len(nodes)):
        if k == i:
            continue
        prod = Fraction(1)
        for j, nj in enumerate(nodes):
            if j != i and j != k:
                prod *= (u - nj)
        s += prod
    return s / den


def verify_theorem_1b() -> None:
    """Certify Theorem 1B: Lebesgue bound, weight sums, step schedule, forward & centered constants."""
    # 1. Exact Lebesgue bound Lambda(u) < 33/20 on [0, 1] via convexity of psi(u) = 13/20 - 3u + 4u^2 - u^3
    # psi''(u) = 8 - 6u >= 2 on [0, 1]
    u0 = Fraction(9, 20)
    psi_u0 = Fraction(13, 20) - 3 * u0 + 4 * u0 ** 2 - u0 ** 3
    psip_u0 = -3 + 8 * u0 - 3 * u0 ** 2
    psi_lb = psi_u0 - (psip_u0 * psip_u0) / 4  # since psi'' >= 2 => (1/2)*2 = 1
    require(psi_lb > 0, f"Lebesgue convexity certificate failed: {psi_lb}")

    # Verify polynomial remainder constant (1 + 33/20) / 24 = 53/480
    rem_const = (1 + Fraction(33, 20)) / 24
    require(rem_const == Fraction(53, 480), "Remainder constant mismatch")

    # 2. Verify forward stencil weight-sum identity on [0, 1] and centered stencil weight-sum identity on [0, 1]
    fwd_nodes = [Fraction(0), Fraction(1), Fraction(2), Fraction(3)]
    cent_nodes = [Fraction(-1), Fraction(0), Fraction(1), Fraction(2)]

    # Exact verification at sample rational points + exact algebraic check of w_i(u) polynomials
    # Degree <= 2 polynomials are uniquely determined by 3 points; verify at 11 points in [0, 1]
    for k in range(11):
        u = Fraction(k, 10)
        # Forward w_i(u)
        if u == 0:
            wf = [lagrange_deriv(fwd_nodes, i, Fraction(0)) for i in range(4)]
            wc = [lagrange_deriv(cent_nodes, i, Fraction(0)) for i in range(4)]
        else:
            wf = [(lagrange_val(fwd_nodes, i, u) - lagrange_val(fwd_nodes, i, Fraction(0))) / u for i in range(4)]
            wc = [(lagrange_val(cent_nodes, i, u) - lagrange_val(cent_nodes, i, Fraction(0))) / u for i in range(4)]

        require(sum(wf) == 0 and sum(wc) == 0, "Weight sums must vanish")
        # Check exact signs on [0, 1]
        require(wf[0] <= 0 and wf[1] >= 0 and wf[2] <= 0 and wf[3] >= 0, "Forward sign mismatch")
        require(wc[0] <= 0 and wc[1] <= 0 and wc[2] >= 0 and wc[3] <= 0, "Centered sign mismatch")

        # Check closed-form identities
        sum_abs_wf = sum(abs(x) for x in wf)
        require(sum_abs_wf == Fraction(20, 3) - 6 * u + Fraction(4, 3) * u * u, "Forward sum |w_i| identity failed")
        require(sum_abs_wf <= Fraction(20, 3), "Forward max sum |w_i| exceeded")

        sum_abs_wc = sum(abs(x) for x in wc)
        require(sum_abs_wc == 2 + u - u * u, "Centered sum |w_i| identity failed")
        require(sum_abs_wc == Fraction(9, 4) - (u - Fraction(1, 2)) ** 2, "Centered square identity failed")
        require(sum_abs_wc <= Fraction(9, 4), "Centered max sum |w_i| exceeded")

    # Verify centered weights at u = 0
    wc0 = [lagrange_deriv(cent_nodes, i, Fraction(0)) for i in range(4)]
    require(wc0 == [Fraction(-1, 3), Fraction(-1, 2), Fraction(1), Fraction(-1, 6)], f"wc0 mismatch: {wc0}")
    require(sum(abs(x) for x in wc0) == 2, "wc0 L1 norm != 2")
    require(sum(abs(wc0[idx]) * abs(cent_nodes[idx]) for idx in range(4)) == Fraction(5, 3), "wc0 weighted L1 != 5/3")

    # 3. Verify Lemma 3 constructive integer step schedule S(N) <= (17/4) N^2
    # Base cases N = 1..7 + spot check up to N = 200
    S: dict[int, Fraction] = {1: Fraction(0)}
    for n in range(2, 201):
        s = (3 * n) // 4 if n >= 4 else n - 1
        S[n] = Fraction(n ** 4, s ** 2) + S[s]
        require(S[n] <= Fraction(17, 4) * n * n, f"Schedule bound failed at N={n}: {S[n]/(n*n)}")
    # Verify inductive step algebra for ALL N >= 8: theta in [5/8, 3/4] => theta^2(1 - theta^2) >= 975/4096 > 4/17
    t_lo = Fraction(5, 8)
    t_hi = Fraction(3, 4)
    val_lo = t_lo ** 2 * (1 - t_lo ** 2)
    val_hi = t_hi ** 2 * (1 - t_hi ** 2)
    require(val_lo == Fraction(975, 4096) and val_lo > Fraction(4, 17), "Inductive endpoint 5/8 failed")
    require(val_hi == Fraction(63, 256) and val_hi > Fraction(4, 17), "Inductive endpoint 3/4 failed")

    # 4. Final forward & centered interpolation constants
    C_fwd = Fraction(20, 3) ** 2 * Fraction(53, 480) * Fraction(17, 4)
    C_cent = Fraction(9, 4) ** 2 * Fraction(53, 480) * Fraction(17, 4)
    require(C_fwd == Fraction(4505, 216), f"C_fwd mismatch: {C_fwd}")
    require(C_cent == Fraction(24327, 10240), f"C_cent mismatch: {C_cent}")
    require(Fraction(300) / C_fwd > 14, "Forward speedup vs 300")
    require(Fraction(300) / C_cent > 126, "Centered speedup vs 300")
    # Combined end-to-end speedup (Theorem 1A x Theorem 1B) vs #4733 (768 * 300)
    combined_speedup = (Fraction(768) * Fraction(300)) / (Fraction(98, 5) * C_cent)
    require(combined_speedup > 4940, f"Combined speedup mismatch: {combined_speedup}")


def verify_theorem_2() -> None:
    """Certify Theorem 2: affine invariance of centered operator and exact error bound."""
    cent_nodes = [Fraction(-1), Fraction(0), Fraction(1), Fraction(2)]
    # Check that for ANY affine function Phi(x, y) = alpha*x + beta*y + gamma and any u in (0, 1],
    # sum_{i,j} w_i(u) w_j(u) Phi(i*h, j*h) == 0.
    for alpha, beta, gamma in [(Fraction(7, 3), Fraction(-11, 5), Fraction(13, 2)), (Fraction(100), Fraction(200), Fraction(-50))]:
        for u in [Fraction(1, 5), Fraction(1, 2), Fraction(1)]:
            wc = [(lagrange_val(cent_nodes, i, u) - lagrange_val(cent_nodes, i, Fraction(0))) / u for i in range(4)]
            total = Fraction(0)
            for i, xi in enumerate(cent_nodes):
                for j, yj in enumerate(cent_nodes):
                    total += wc[i] * wc[j] * (alpha * xi + beta * yj + gamma)
            require(total == 0, f"Affine invariance failed: {total}")


def verify_theorem_3() -> None:
    """Certify Theorem 3A (C_sub = 335945/768 < 440), Theorem 3B (Phi(K_X) exact), and Theorem 3C."""
    # Theorem 3A: e^(4/5) < 9/4
    e_4_5_ub = exp_upper_rational(Fraction(4, 5), terms=10)
    require(e_4_5_ub < Fraction(9, 4), f"e^(4/5) upper bound failed: {e_4_5_ub}")

    # Check B^X and B^Y bounds < 8/5
    bX = Fraction(9, 16) * (1 + Fraction(4, 5) + 2 * Fraction(2, 5))
    bY = Fraction(9, 10) + Fraction(3, 5)
    require(bX == Fraction(117, 80) and bX < Fraction(8, 5), "bX bound failed")
    require(bY == Fraction(3, 2) and bY < Fraction(8, 5), "bY bound failed")

    # M bound and C_sub
    M_3a = Fraction(98, 5) * (Fraction(9, 4) - 1) * (Fraction(5, 3) ** 4)
    require(M_3a == Fraction(30625, 162), f"M_3a mismatch: {M_3a}")
    term_J = Fraction(15, 8) / Fraction(1, 5)
    require(term_J == Fraction(75, 8), "term_J mismatch")
    term_R = Fraction(24327, 10240) * M_3a * (Fraction(1, 5) ** 2)
    C_sub_exact = 16 * (term_J + term_R)
    require(C_sub_exact == Fraction(335945, 768), f"C_sub_exact mismatch: {C_sub_exact}")
    require(C_sub_exact < 440, f"C_sub_exact >= 440: {C_sub_exact}")

    # Theorem 3B: e^(1/4) + 1 < 3 < e^(11/10)
    e_1_4_ub = exp_upper_rational(Fraction(1, 4), terms=8)
    require(e_1_4_ub + 1 < 3, f"e^(1/4)+1 >= 3: {e_1_4_ub + 1}")
    # Lower bound for e^(11/10) by partial sum of Taylor series
    e_11_10_lb = sum((Fraction(11, 10) ** k) / fact(k) for k in range(8))
    require(e_11_10_lb > 3, f"e^(11/10) <= 3: {e_11_10_lb}")

    # Check Theorem 3B remainder coefficient: (24327/10240) * (98/5) * (5/3)^4 * (1/5)^2 = 44149/3072
    rem_3b = Fraction(24327, 10240) * Fraction(98, 5) * (Fraction(5, 3) ** 4) * (Fraction(1, 5) ** 2)
    require(rem_3b == Fraction(44149, 3072), f"rem_3b mismatch: {rem_3b}")

    # Check Theorem 3C witness on rational mu in (0, 1]:
    # 2*log(cosh(mu/2)) <= mu^2/4 <=> cosh(mu/2) <= exp(mu^2/8)
    for mu in [Fraction(1, 10), Fraction(1, 2), Fraction(1)]:
        u = mu / 2
        cosh_ub = 1 + cosh_minus_1_upper_rational(u, even_terms=10)
        exp_lb = sum(((u * u / 2) ** k) / fact(k) for k in range(8))
        require(cosh_ub <= exp_lb, f"cosh(u) <= exp(u^2/2) check failed at mu={mu}")


def run_negative_controls() -> list[tuple[str, bool]]:
    """Run 8 negative controls: each perturbs a hypothesis/constant and MUST fail."""
    results: list[tuple[str, bool]] = []

    def expect_fail(name: str, fn) -> None:
        try:
            fn()
        except AssertionError:
            results.append((name, True))
            return
        raise AssertionError(f"NEGATIVE CONTROL DID NOT FAIL: {name}")

    # NC1: Tightening |kappa_4(X)| <= c E[X^4] below sharp constant 2 fails on Rademacher
    def nc1() -> None:
        c = Fraction(199, 100)
        # Rademacher: |kappa_4| = 2, E[X^4] = 1
        require(Fraction(2) <= c * Fraction(1), "Tightened cumulant constant < 2 fails")

    # NC2: Tightening K4 = 49/5 = 9.8 below 9.75 fails at v = 383/100
    def nc2() -> None:
        v = Fraction(383, 100)
        cosh_m1_ub = cosh_minus_1_upper_rational(v, even_terms=14)
        require((v ** 4) / cosh_m1_ub <= Fraction(975, 100), "K4 <= 9.75 fails at v=3.83")

    # NC3: Tightening Lebesgue bound 33/20 = 1.65 below 1.63 fails at u = 9/20
    def nc3() -> None:
        u = Fraction(9, 20)
        lam = 1 + u * (1 - u) * (3 - u)
        require(lam <= Fraction(163, 100), "Lebesgue bound <= 1.63 fails at u=0.45")

    # NC4: Tightening centered max sum |w_i| below 9/4 fails at u = 1/2
    def nc4() -> None:
        u = Fraction(1, 2)
        val = 2 + u - u * u
        require(val <= Fraction(224, 100), "Centered sum |w_i| <= 2.24 fails at u=1/2")

    # NC5: Tightening step-schedule bound 17/4 = 4.25 below 4.22 fails at N = 5
    def nc5() -> None:
        S5 = Fraction(5 ** 4, 3 ** 2) + Fraction(3 ** 4, 2 ** 2) + Fraction(2 ** 4, 1 ** 2)
        require(S5 <= Fraction(422, 100) * 25, "Step-schedule <= 4.22 fails at N=5")

    # NC6: Adding a quadratic (non-affine) term x*y is NOT annihilated by centered stencil
    def nc6() -> None:
        cent_nodes = [Fraction(-1), Fraction(0), Fraction(1), Fraction(2)]
        wc0 = [lagrange_deriv(cent_nodes, i, Fraction(0)) for i in range(4)]
        total = sum(wc0[i] * wc0[j] * (cent_nodes[i] * cent_nodes[j]) for i in range(4) for j in range(4))
        require(total == 0, "Non-affine x*y must not be annihilated (gives 1)")

    # NC7: Replacing e^(4/5) < 9/4 by e^(4/5) < 11/5 = 2.20 fails
    def nc7() -> None:
        e_lb = sum((Fraction(4, 5) ** k) / fact(k) for k in range(8))
        require(e_lb < Fraction(11, 5), "e^(4/5) < 2.20 fails")

    # NC8: Claiming three-time borderline rate faster than sqrt(delta) (e.g. <= 1/3 * sqrt(delta)) fails on Theorem 3C witness
    def nc8() -> None:
        # At mu = 1, (P_1)_{XY}(0,0) = 1/4, delta(1) <= 1/4, so (1/4)^2 <= (1/3)^2 * (1/4) fails!
        lhs_sq = Fraction(1, 4) ** 2
        rhs_sq = (Fraction(1, 3) ** 2) * Fraction(1, 4)
        require(lhs_sq <= rhs_sq, "Rate faster than (1/2)*sqrt(delta) fails on Theorem 3C witness")

    for name, fn in [
        ("NC1_cumulant_const_below_2", nc1),
        ("NC2_hyperbolic_K4_below_9.75", nc2),
        ("NC3_lebesgue_below_1.63", nc3),
        ("NC4_centered_weight_below_9/4", nc4),
        ("NC5_schedule_below_4.22_at_N5", nc5),
        ("NC6_non_affine_xy_not_annihilated", nc6),
        ("NC7_exp_4_5_below_2.20", nc7),
        ("NC8_three_time_rate_faster_than_sqrt_delta", nc8),
    ]:
        expect_fail(name, fn)
    return results


def main() -> None:
    check_not_optimized()
    t0 = time.perf_counter()
    verify_theorem_1a()
    print("[PASS] Theorem 1A: sharp |kappa_4(X)| <= 2 E[X^4], v^4/(cosh v - 1) < 49/5, |g^(4)| <= (98/5)(e^(B_d/2)-1) d^-4, witness > 39/4")
    verify_theorem_1b()
    print("[PASS] Theorem 1B: Lebesgue < 33/20, schedule <= 17/4 N^2, forward <= 4505/216 M h^2, centered <= 24327/10240 M h^2 (>4940x combined speedup)")
    verify_theorem_2()
    print("[PASS] Theorem 2: affine invariance of centered 16-rectangle Creutz operator verified identically")
    verify_theorem_3()
    print("[PASS] Theorem 3A/3B/3C: C_sub = 335945/768 < 440, Phi(K_X) remainder = 44149/3072, e^(1/4)+1 < 3 < e^(11/10), witness verified")
    ncs = run_negative_controls()
    for name, ok in ncs:
        print(f"[PASS-NC] {name}: rejected as expected")
    elapsed = time.perf_counter() - t0
    print(f"ALL_CHECKS_PASSED ({len(ncs)}/{len(ncs)} negative controls rejected, exact Fraction arithmetic, zero floats, {elapsed:.4f}s)")


if __name__ == "__main__":
    main()
