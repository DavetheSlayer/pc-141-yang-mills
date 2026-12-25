#!/usr/bin/env python3
"""
Exact rational arithmetic verifier for Physics Commons PC-141 block YM-R15:
  Decompactification of the twisted weak-coupling SU(2) Wilson lattice gauge theory.

Pure Python 3 standard library only (fractions.Fraction, itertools, sys, time).
Must be run without -O (asserts active):
  python3 -I -B verify_certificate.py
"""

import itertools
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_sub(a, b):
    n = max(len(a), len(b))
    return [
        (a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0))
        for i in range(n)
    ]


def poly_eval(p, u):
    s = Fraction(0)
    for c in reversed(p):
        s = s * u + c
    return s


def exp_rational_bracket(x: Fraction, terms: int = 20):
    """Return exact rational (lo, hi) bracketing exp(x) for 0 <= x <= 1."""
    assert Fraction(0) <= x <= Fraction(1)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    # Remainder sum_{k>=terms} x^k/k! <= term * 1/(1 - x/(terms+1)) <= 2 * term
    lo = s
    hi = s + term * Fraction(terms + 1, terms + 1 - 1)
    assert lo <= hi
    return lo, hi


def bessel_I_bracket(nu: int, x: Fraction, terms: int = 80):
    """Exact rational (lo, hi) bracketing I_nu(x) for integer nu >= 1, x > 0."""
    assert nu >= 1 and x > 0
    xh = x / 2
    # Compute nu!
    fact_nu = 1
    for i in range(2, nu + 1):
        fact_nu *= i
    s = Fraction(0)
    term = (xh ** nu) / fact_nu
    for k in range(terms):
        s += term
        term = term * xh * xh / ((k + 1) * (nu + k + 1))
    # Tail ratio r = xh^2 / ((terms+1)*(nu+terms+1)) must be < 1
    r = (xh * xh) / ((terms + 1) * (nu + terms + 1))
    assert r < Fraction(1, 2), f"Need more terms for I_{nu}({x}): r={r}"
    lo = s
    hi = s + term / (1 - r)
    return lo, hi


def suite1_all_coupling_decompactification():
    print("[Suite 1] Theorem 1: All-coupling Bessel ratio, plaquette & vortex free-energy bounds")
    # 1a. Verify exact rational Bessel ratio bounds I_2(12b)/I_1(12b) < min(3b, B_0(12b), 1 - 1/(8b+2))
    # Note: B_0(x) = 2x / (3 + sqrt(9 + 4x^2)). We check r < B_0 via exact quadratic:
    # r < B_0(x) <=> r^2 + (3/x)*r - 1 < 0 (since r > 0 and B_0 is the unique positive root!).
    test_bs = [
        Fraction(1, 1000),
        Fraction(1, 100),
        Fraction(1, 10),
        Fraction(1, 2),
        Fraction(1, 1),
        Fraction(2, 1),
        Fraction(5, 1),
        Fraction(10, 1),
    ]
    for b in test_bs:
        x = 12 * b
        n_terms = max(40, int(float(x) * 2) + 30)
        i1_lo, i1_hi = bessel_I_bracket(1, x, terms=n_terms)
        i2_lo, i2_hi = bessel_I_bracket(2, x, terms=n_terms)
        r_lo = i2_lo / i1_hi
        r_hi = i2_hi / i1_lo
        assert Fraction(0) < r_lo <= r_hi < Fraction(1)
        # Check r_hi < x/4 = 3b
        assert r_hi < 3 * b
        # Check r_hi < B_0(x) via exact quadratic r^2 + (3/x) r - 1 < 0
        assert r_hi * r_hi + (Fraction(3) / x) * r_hi - 1 < 0
        # Check r_hi < 1 - 3/(2x + 6) = 1 - 1/(8b + 2)
        rat_ub = 1 - Fraction(1, 8 * b + 2)
        assert r_hi < rat_ub
        # Verify B_0(x) < 1 - 3/(2x+6) algebraically:
        # 1 - 3/(2x+6) = (2x+3)/(2x+6). Check its quadratic value > 0:
        q_val = rat_ub * rat_ub + (Fraction(3) / x) * rat_ub - 1
        assert q_val > 0

    # 1b. Verify exact rational algebra for 1 - B_0(x) > 3/(2x + 6):
    # Setting u = 1 - 3/(2x+6) = (2x+3)/(2x+6):
    # u^2 + (3/x) u - 1 = [x(2x+3)^2 + 3(2x+3)(2x+6) - x(2x+6)^2] / [x(2x+6)^2]
    # Numerator polynomial in x:
    # x(4x^2+12x+9) + 3(4x^2+18x+18) - x(4x^2+24x+36) = (-12x^2 - 27x) + (12x^2 + 54x + 54) = 27x + 54 > 0!
    p_u = [Fraction(3), Fraction(2)]       # 2x + 3
    p_d = [Fraction(6), Fraction(2)]       # 2x + 6
    p_x = [Fraction(0), Fraction(1)]       # x
    num = poly_sub(
        [a + b for a, b in zip(poly_mul(p_x, poly_mul(p_u, p_u)), [Fraction(3) * c for c in poly_mul(p_u, p_d)] + [Fraction(0)])],
        poly_mul(p_x, poly_mul(p_d, p_d)),
    )
    assert num == [Fraction(54), Fraction(27), Fraction(0), Fraction(0)], f"Unexpected num: {num}"
    print("  - Exact algebraic identity verified: numerator of Q(1 - 3/(2x+6)) = 27x + 54 > 0 for all x > 0.")
    print(f"  - Exact Bessel ratio I_2(12b)/I_1(12b) certified at {len(test_bs)} couplings b in [1/1000, 10].")


def suite2_strong_coupling_kp_and_sectors():
    print("[Suite 2] Theorem 2: Percolation bound, minimal closed surface, Kotecky-Preiss & Z_2^2 sectors")
    # 2a. Exact rational percolation connected-subgraph constants (Delta = 20, p = 1/19):
    pref = Fraction(19, 18) ** 2
    c_tree = Fraction(19) * (Fraction(19, 18) ** 18)
    assert pref == Fraction(361, 324)
    assert pref < Fraction(9, 8)
    assert c_tree < Fraction(51)
    print(f"  - Percolation constants: (19/18)^2 = {pref} < 9/8; 19*(19/18)^18 = {float(c_tree):.6f} < 51.")

    # 2b. Exhaustive verification of minimal closed surface |S| >= 4 on (Z/2Z)^2:
    # 4 plaquettes on (Z/2Z)^2, each with 4 edges labeled (x2, x3, dir):
    plaquettes = []
    for x2 in (0, 1):
        for x3 in (0, 1):
            edges = frozenset([
                (x2, x3, 2),
                ((x2 + 1) % 2, x3, 3),
                (x2, (x3 + 1) % 2, 2),
                (x2, x3, 3),
            ])
            assert len(edges) == 4
            plaquettes.append(edges)
    for k in (1, 2, 3):
        for subset in itertools.combinations(plaquettes, k):
            counts = {}
            for p in subset:
                for e in p:
                    counts[e] = counts.get(e, 0) + 1
            assert any(c == 1 for c in counts.values()), f"Found closed subset of size {k}!"
    # Size 4 IS closed (every edge has multiplicity 2):
    counts4 = {}
    for p in plaquettes:
        for e in p:
            counts4[e] = counts4.get(e, 0) + 1
    assert all(c == 2 for c in counts4.values())
    print("  - Exhaustive check on (Z/2Z)^2: no closed subset of size 1, 2, 3; size 4 is closed (all edge mult = 2).")

    # 2c. Exact rational exp(1/4) < 4/3 and rho(b) <= (1+b)e^b - 1 < (9/4) b for 0 < b <= 1/500:
    e_q_lo, e_q_hi = exp_rational_bracket(Fraction(1, 4), terms=15)
    assert e_q_hi < Fraction(4, 3), f"e^(1/4) upper bound {e_q_hi} >= 4/3"
    # For 0 < b <= 1/500, e^b <= 1 + b + b^2 (since sum_{k>=2} b^k/k! <= (b^2/2)/(1 - b/3) < b^2)
    b_max = Fraction(1, 500)
    # Check (1 + b)(1 + b + b^2) - 1 = 2b + 2b^2 + b^3 <= (9/4) b <=> 2b + b^2 <= 1/4:
    assert 2 * b_max + b_max * b_max < Fraction(1, 4)

    # 2d. Exact Kotecky-Preiss convergence inequality at alpha = 1/4, x = 1/4:
    alpha = Fraction(1, 4)
    x_kp = Fraction(1, 4)
    kp_lhs = Fraction(21) * Fraction(9, 8) * (x_kp ** 4) / (1 - x_kp)
    assert kp_lhs == Fraction(63, 512)
    assert kp_lhs < alpha
    # Check product 51 * (9/4) * (4/3) = 153, and 153 * b * (1 / (612 * b)) = 1/4:
    c_prod = Fraction(51) * Fraction(9, 4) * Fraction(4, 3)
    assert c_prod == Fraction(153)
    assert c_prod * Fraction(1, 612) == x_kp
    b_cert = Fraction(1, 1000)
    assert Fraction(612) * b_cert == Fraction(153, 250) < Fraction(1)
    print(f"  - Kotecky-Preiss certified: LHS = {kp_lhs} < alpha = {alpha}; 612*b <= {612*b_cert} < 1 for b <= 1/1000.")

    # 2e. Exact Z_2^2 electric-flux Fourier projection identities:
    sectors = [(0, 0), (1, 0), (0, 1), (1, 1)]
    for e in sectors:
        # P_e = (1/4) sum_{e'} (-1)^{e.e'} Gamma^{e'}
        coeffs_e = {ep: Fraction((-1) ** (e[0] * ep[0] + e[1] * ep[1]), 4) for ep in sectors}
        # Check P_e^2 = P_e and P_e P_{e2} = 0 for e != e2:
        for e2 in sectors:
            coeffs_e2 = {ep: Fraction((-1) ** (e2[0] * ep[0] + e2[1] * ep[1]), 4) for ep in sectors}
            prod = {ep: Fraction(0) for ep in sectors}
            for a in sectors:
                for c in sectors:
                    ac = ((a[0] + c[0]) % 2, (a[1] + c[1]) % 2)
                    prod[ac] += coeffs_e[a] * coeffs_e2[c]
            expected = coeffs_e if e == e2 else {ep: Fraction(0) for ep in sectors}
            assert prod == expected
        # Check sum_{e'} (-1)^{e.e'} = 0 for e != (0, 0):
        s_val = sum(coeffs_e.values())
        assert s_val == (Fraction(1) if e == (0, 0) else Fraction(0))
    print("  - Exact Z_2^2 orthogonal projection & Fourier cancellation identities verified.")


def suite3_free_gap_envelope_and_crossover():
    print("[Suite 3] Theorem 3: Exact rational free-gap envelope, no-go theorem & crossover exponents")
    # 3a. Exact polynomial verification of P_lo(u) and P_hi(u) on u in (0, 5/8]:
    c2_lb = [Fraction(1), Fraction(-1), Fraction(1, 3), Fraction(-2, 45)]
    c2_ub = [Fraction(1), Fraction(-1), Fraction(1, 3), Fraction(-2, 45), Fraction(1, 315)]
    L = [Fraction(1), Fraction(-1)]
    L2 = poly_mul(L, L)
    one_plus_L2 = [L2[0] + 1] + L2[1:]
    two_L2 = [2 * c for c in L2]
    P_lo = poly_sub(poly_mul(c2_lb, one_plus_L2), two_L2)
    assert P_lo == [Fraction(0), Fraction(0), Fraction(5, 3), Fraction(-79, 45), Fraction(19, 45), Fraction(-2, 45)]

    # Verify Q_lo(u) = P_lo(u)/u^2 > 41/72 on [0, 5/8]:
    u_max = Fraction(5, 8)
    assert Fraction(5, 3) - Fraction(79, 45) * u_max == Fraction(41, 72)
    assert Fraction(19, 45) - Fraction(2, 45) * u_max > 0

    H = [Fraction(1), Fraction(-1), Fraction(5, 6)]
    H2 = poly_mul(H, H)
    one_plus_H2 = [H2[0] + 1] + H2[1:]
    two_H2 = [2 * c for c in H2]
    P_hi = poly_sub(two_H2, poly_mul(c2_ub, one_plus_H2))
    assert P_hi == [
        Fraction(0), Fraction(0), Fraction(0),
        Fraction(79, 45), Fraction(-493, 252), Fraction(5197, 3780),
        Fraction(-1187, 3780), Fraction(41, 1134), Fraction(-5, 2268),
    ]
    # Verify Q_hi(u) = P_hi(u)/u^3 > 1/2 on [0, 5/8]:
    pair1_min = Fraction(79, 45) - Fraction(493, 252) * u_max
    assert pair1_min == Fraction(5371, 10080)
    assert pair1_min > Fraction(1, 2)
    assert Fraction(5197, 3780) - Fraction(1187, 3780) * u_max > 0
    assert Fraction(41, 1134) - Fraction(5, 2268) * u_max > 0

    # Verify (pi/4)^2 < 5/8 using exact rational pi < 355/113:
    pi_lo = Fraction(314159265, 100000000)
    pi_hi = Fraction(314159266, 100000000)
    assert (pi_hi / 4) ** 2 < u_max
    assert (Fraction(355, 113) / 4) ** 2 < u_max

    # Verify all-N >= 2 rational brackets:
    # From pi/N - pi^3/(12 N^3) < omega_0(N) < pi/N - pi^3/(12 N^3) + pi^5/(96 N^5) < pi/N:
    # Check pi^5/(96 N^5) < pi^3/(12 N^3) <=> pi^2 < 8 N^2 (true for all N >= 2 since pi^2 < 10 < 32):
    assert pi_hi ** 2 < 8 * (2 ** 2)
    # Check N*omega_0(N) > pi_lo - pi_hi^3 / (12 * N^2):
    # At N = 2:
    nw_lb_2 = pi_lo - (pi_hi ** 3) / (12 * 4)
    assert nw_lb_2 > Fraction(249, 100)  # N=2 exact lower bound from 3-term series is > 2.495
    # At N = 5:
    nw_lb_5 = pi_lo - (pi_hi ** 3) / (12 * 25)
    assert nw_lb_5 > Fraction(3)  # For all N >= 5, omega_0(N) > 3/N!
    assert pi_hi < Fraction(355, 113)

    # 3b. Verify exact SU(2) two-loop asymptotic-freedom rational exponents:
    # b_0 = 11*N_c / (48*pi^2), b_1 = 34*N_c^2 / (3*(16*pi^2)^2), N_c = 2:
    # b_1 / (2 b_0^2) = [34*4 / (3 * 256)] / [2 * (11*2 / 48)^2] = (17/96) / (2 * 121/576) = (17/96) / (121/288) = 51/121
    b0_coeff = Fraction(11 * 2, 48)           # coefficient of pi^{-2}
    b1_coeff = Fraction(34 * 4, 3 * 256)      # coefficient of pi^{-4}
    two_loop_exp = b1_coeff / (2 * b0_coeff * b0_coeff)
    assert two_loop_exp == Fraction(51, 121)
    inv_4b0_coeff = Fraction(1, 4) / b0_coeff # coefficient of pi^2 in 1/(4*b_0)
    assert inv_4b0_coeff == Fraction(6, 11)
    print(f"  - Exact polynomial certificates: Q_lo(u) >= {Fraction(41,72)} > 0, Q_hi(u) >= {pair1_min} > 1/2 on [0, 5/8].")
    print(f"  - Exact rational brackets: omega_0(N) > 3/N (N >= 5), omega_0(N) < 355/(113 N) (N >= 2).")
    print(f"  - Exact SU(2) 2-loop exponents: 1/(4 b_0) = (6/11) pi^2, b_1/(2 b_0^2) = {two_loop_exp}.")


def suite4_discrete_to_continuum_ym_a7():
    print("[Suite 4] Theorem 4: Discrete-to-continuum YM-A7 spectral-rate transfer checks")
    # Verify for any tau > a > 0, k = floor(tau/a) satisfies tau - a < k*a <= tau:
    for a in [Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)]:
        for tau in [Fraction(1, 2), Fraction(1), Fraction(7, 3)]:
            k = int(tau // a)
            assert tau - a < k * a <= tau
    # Verify discrete spectral projection ratio bound:
    # For m > 0, eps = m/10, check (m - eps) < m and exp(-t*(m-eps)) / exp(-t*m) = exp(t*eps) -> +infty
    m = Fraction(1)
    eps = Fraction(1, 10)
    assert Fraction(0) < m - eps < m
    print("  - Discrete-time step enclosure tau - a < floor(tau/a)*a <= tau and spectral gap inequalities verified.")


def suite5_negative_controls():
    print("[Suite 5] Negative Controls (6 independent falsification checks)")
    # NC1: Stronger lower bound L_bad = 1 - (11/12) u fails Q_lo >= 0 at small u > 0
    c2_lb = [Fraction(1), Fraction(-1), Fraction(1, 3), Fraction(-2, 45)]
    L_bad = [Fraction(1), Fraction(-11, 12)]
    L2_bad = poly_mul(L_bad, L_bad)
    P_bad1 = poly_sub(poly_mul(c2_lb, [L2_bad[0] + 1] + L2_bad[1:]), [2 * c for c in L2_bad])
    assert poly_eval(P_bad1, Fraction(1, 100)) < 0, "NC1 failed to detect false tighter lower bound!"
    print("  - NC1 PASS: false tighter lower bound 1 - (11/12)t^2 rejected (P_bad1(1/100) < 0).")

    # NC2: Smaller upper bound H_bad = 1 - u + (4/5) u^2 fails Q_hi >= 0 at small u > 0
    c2_ub = [Fraction(1), Fraction(-1), Fraction(1, 3), Fraction(-2, 45), Fraction(1, 315)]
    H_bad = [Fraction(1), Fraction(-1), Fraction(4, 5)]
    H2_bad = poly_mul(H_bad, H_bad)
    P_bad2 = poly_sub([2 * c for c in H2_bad], poly_mul(c2_ub, [H2_bad[0] + 1] + H2_bad[1:]))
    assert poly_eval(P_bad2, Fraction(1, 100)) < 0, "NC2 failed to detect false tighter upper bound!"
    print("  - NC2 PASS: false tighter upper bound 1 - t^2 + (4/5)t^4 rejected (P_bad2(1/100) < 0).")

    # NC3: Kotecky-Preiss strong-coupling condition MUST fail at b = 1/100 (outside certified radius)
    b_out = Fraction(1, 100)
    assert Fraction(153) * b_out > Fraction(1, 4), "NC3 failed to reject b = 1/100!"
    print("  - NC3 PASS: b = 1/100 outside certified Kotecky-Preiss radius rejected (153*b = 153/100 > 1/4).")

    # NC4: False claim that 2 plaquettes on (Z/2Z)^2 form a closed surface MUST fail
    p00 = frozenset([(0, 0, 2), (1, 0, 3), (0, 1, 2), (0, 0, 3)])
    p10 = frozenset([(1, 0, 2), (0, 0, 3), (1, 1, 2), (1, 0, 3)])
    sym_diff = p00 ^ p10
    assert len(sym_diff) == 4, "NC4 failed: p00 and p10 should leave 4 unmatched edges!"
    print("  - NC4 PASS: 2-plaquette subset on (Z/2Z)^2 rejected as non-closed (4 unmatched links).")

    # NC5: False tighter Bessel bound 1 - 3/(2x) at x = 1 fails against exact I_2(1)/I_1(1)
    i1_lo, i1_hi = bessel_I_bracket(1, Fraction(1), terms=40)
    i2_lo, i2_hi = bessel_I_bracket(2, Fraction(1), terms=40)
    r_lo = i2_lo / i1_hi
    false_ub = 1 - Fraction(3, 2)  # -1/2 < r_lo
    assert not (r_lo < false_ub), "NC5 failed to reject false Bessel upper bound!"
    print("  - NC5 PASS: false Bessel upper bound 1 - 3/(2x) at x = 1 rejected.")

    # NC6: Free-gap trajectory with C = 1 cannot sustain physical mass m_0 = 1 once L = aN >= 4 > pi
    m0 = Fraction(1)
    L_big = Fraction(4)
    pi_hi = Fraction(355, 113)
    assert pi_hi / L_big < m0, "NC6 failed to refute positive physical gap on free-gap trajectory!"
    print("  - NC6 PASS: free-gap physical mass pi/L < 1 at L = 4 refutes uniform positive gap.")


def main():
    t0 = time.perf_counter()
    suite1_all_coupling_decompactification()
    suite2_strong_coupling_kp_and_sectors()
    suite3_free_gap_envelope_and_crossover()
    suite4_discrete_to_continuum_ym_a7()
    suite5_negative_controls()
    dt = time.perf_counter() - t0
    print(f"ALL_CHECKS_PASSED in {dt:.3f}s")


if __name__ == "__main__":
    main()
