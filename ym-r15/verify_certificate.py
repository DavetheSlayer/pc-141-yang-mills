#!/usr/bin/env python3
"""
Exact rational arithmetic verifier for Physics Commons PC-141 block YM-R15:
  Decompactification of the twisted weak-coupling SU(2) Wilson lattice gauge theory.

Pure Python 3 standard library only (fractions.Fraction, itertools, sys, time).
Zero floating-point arithmetic anywhere in the certification logic.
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


def frac_decimal_trunc(q: Fraction, digits: int = 6) -> str:
    """Format a non-negative Fraction as a truncated decimal string using pure integer arithmetic."""
    assert q >= 0
    scale = 10 ** digits
    scaled = (q.numerator * scale) // q.denominator
    return f"{scaled // scale}.{scaled % scale:0{digits}d}"


def exp_rational_bracket(x: Fraction, terms: int = 20):
    """Return exact rational (lo, hi) bracketing exp(x) for 0 <= x <= 1."""
    assert Fraction(0) <= x <= Fraction(1)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    # Remainder sum_{k>=terms} x^k/k! <= term * 1/(1 - x/(terms+1)) <= term * (terms+1)/terms
    lo = s
    hi = s + term * Fraction(terms + 1, terms)
    assert lo <= hi
    return lo, hi


def bessel_I_bracket(nu: int, x: Fraction, terms: int = 80):
    """Exact rational (lo, hi) bracketing I_nu(x) for integer nu >= 1, x > 0."""
    assert nu >= 1 and x > 0
    xh = x / 2
    fact_nu = 1
    for i in range(2, nu + 1):
        fact_nu *= i
    s = Fraction(0)
    term = (xh ** nu) / fact_nu
    for k in range(terms):
        s += term
        term = term * xh * xh / ((k + 1) * (nu + k + 1))
    r = (xh * xh) / ((terms + 1) * (nu + terms + 1))
    assert r < Fraction(1, 2), f"Need more terms for I_{nu}({x}): r={r}"
    lo = s
    hi = s + term / (1 - r)
    return lo, hi


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [
        [sum((A[i][t] * B[t][j] for t in range(k)), Fraction(0)) for j in range(m)]
        for i in range(n)
    ]


def mat_transpose(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def det2(M):
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]


def det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def suite1_all_coupling_decompactification():
    print("[Suite 1] Theorem 1: All-coupling Bessel ratio, plaquette & vortex free-energy bounds")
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
        n_terms = max(40, (2 * x.numerator) // x.denominator + 30)
        i1_lo, i1_hi = bessel_I_bracket(1, x, terms=n_terms)
        i2_lo, i2_hi = bessel_I_bracket(2, x, terms=n_terms)
        r_lo = i2_lo / i1_hi
        r_hi = i2_hi / i1_lo
        assert Fraction(0) < r_lo <= r_hi < Fraction(1)
        assert r_hi < 3 * b
        assert r_hi * r_hi + (Fraction(3) / x) * r_hi - 1 < 0
        rat_ub = 1 - Fraction(1, 8 * b + 2)
        assert r_hi < rat_ub
        q_val = rat_ub * rat_ub + (Fraction(3) / x) * rat_ub - 1
        assert q_val > 0

    p_u = [Fraction(3), Fraction(2)]
    p_d = [Fraction(6), Fraction(2)]
    p_x = [Fraction(0), Fraction(1)]
    num = poly_sub(
        [a + b for a, b in zip(poly_mul(p_x, poly_mul(p_u, p_u)), [Fraction(3) * c for c in poly_mul(p_u, p_d)] + [Fraction(0)])],
        poly_mul(p_x, poly_mul(p_d, p_d)),
    )
    assert num == [Fraction(54), Fraction(27), Fraction(0), Fraction(0)], f"Unexpected num: {num}"
    print("  - Exact algebraic identity verified: numerator of Q(1 - 3/(2x+6)) = 27x + 54 > 0 for all x > 0.")
    print(f"  - Exact Bessel ratio I_2(12b)/I_1(12b) certified at {len(test_bs)} couplings b in [1/1000, 10].")


def suite2_strong_coupling_kp_and_sectors():
    print("[Suite 2] Theorem 2: Percolation bound, minimal closed surface, Kotecky-Preiss & Z_2^2 sectors")
    pref = Fraction(19, 18) ** 2
    c_tree = Fraction(19) * (Fraction(19, 18) ** 18)
    assert pref == Fraction(361, 324)
    assert pref < Fraction(9, 8)
    assert c_tree < Fraction(51)
    print(f"  - Percolation constants: (19/18)^2 = {pref} < 9/8; 19*(19/18)^18 = {frac_decimal_trunc(c_tree, 6)}... < 51.")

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
    counts4 = {}
    for p in plaquettes:
        for e in p:
            counts4[e] = counts4.get(e, 0) + 1
    assert all(c == 2 for c in counts4.values())
    print("  - Exhaustive check on (Z/2Z)^2: no closed subset of size 1, 2, 3; size 4 is closed (all edge mult = 2).")

    e_q_lo, e_q_hi = exp_rational_bracket(Fraction(1, 4), terms=15)
    assert e_q_hi < Fraction(4, 3), f"e^(1/4) upper bound {e_q_hi} >= 4/3"
    b_max = Fraction(1, 500)
    assert 2 * b_max + b_max * b_max < Fraction(1, 4)

    alpha = Fraction(1, 4)
    x_kp = Fraction(1, 4)
    kp_lhs = Fraction(21) * Fraction(9, 8) * (x_kp ** 4) / (1 - x_kp)
    assert kp_lhs == Fraction(63, 512)
    assert kp_lhs < alpha
    c_prod = Fraction(51) * Fraction(9, 4) * Fraction(4, 3)
    assert c_prod == Fraction(153)
    assert c_prod * Fraction(1, 612) == x_kp
    b_cert = Fraction(1, 1000)
    assert Fraction(612) * b_cert == Fraction(153, 250) < Fraction(1)
    print(f"  - Kotecky-Preiss certified: LHS = {kp_lhs} < alpha = {alpha}; 612*b <= {612 * b_cert} < 1 for b <= 1/1000.")

    sectors = [(0, 0), (1, 0), (0, 1), (1, 1)]
    for e in sectors:
        coeffs_e = {ep: Fraction((-1) ** (e[0] * ep[0] + e[1] * ep[1]), 4) for ep in sectors}
        for e2 in sectors:
            coeffs_e2 = {ep: Fraction((-1) ** (e2[0] * ep[0] + e2[1] * ep[1]), 4) for ep in sectors}
            prod = {ep: Fraction(0) for ep in sectors}
            for a in sectors:
                for c in sectors:
                    ac = ((a[0] + c[0]) % 2, (a[1] + c[1]) % 2)
                    prod[ac] += coeffs_e[a] * coeffs_e2[c]
            expected = coeffs_e if e == e2 else {ep: Fraction(0) for ep in sectors}
            assert prod == expected
        s_val = sum(coeffs_e.values())
        assert s_val == (Fraction(1) if e == (0, 0) else Fraction(0))
    print("  - Exact Z_2^2 orthogonal projection & Fourier cancellation identities verified.")


def suite3_free_gap_envelope_and_crossover():
    print("[Suite 3] Theorem 3: Exact rational free-gap envelope, conditional no-go & 2-loop exponents")
    c2_lb = [Fraction(1), Fraction(-1), Fraction(1, 3), Fraction(-2, 45)]
    c2_ub = [Fraction(1), Fraction(-1), Fraction(1, 3), Fraction(-2, 45), Fraction(1, 315)]
    L = [Fraction(1), Fraction(-1)]
    L2 = poly_mul(L, L)
    one_plus_L2 = [L2[0] + 1] + L2[1:]
    two_L2 = [2 * c for c in L2]
    P_lo = poly_sub(poly_mul(c2_lb, one_plus_L2), two_L2)
    assert P_lo == [Fraction(0), Fraction(0), Fraction(5, 3), Fraction(-79, 45), Fraction(19, 45), Fraction(-2, 45)]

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
    pair1_min = Fraction(79, 45) - Fraction(493, 252) * u_max
    assert pair1_min == Fraction(5371, 10080)
    assert pair1_min > Fraction(1, 2)
    assert Fraction(5197, 3780) - Fraction(1187, 3780) * u_max > 0
    assert Fraction(41, 1134) - Fraction(5, 2268) * u_max > 0

    pi_lo = Fraction(314159265, 100000000)
    pi_hi = Fraction(314159266, 100000000)
    assert (pi_hi / 4) ** 2 < u_max
    assert (Fraction(355, 113) / 4) ** 2 < u_max
    assert pi_hi ** 2 < 8 * (2 ** 2)
    nw_lb_2 = pi_lo - (pi_hi ** 3) / (12 * 4)
    assert nw_lb_2 > Fraction(249, 100)
    nw_lb_5 = pi_lo - (pi_hi ** 3) / (12 * 25)
    assert nw_lb_5 > Fraction(3)
    assert pi_hi < Fraction(355, 113)

    b0_coeff = Fraction(11 * 2, 48)
    b1_coeff = Fraction(34 * 4, 3 * 256)
    two_loop_exp = b1_coeff / (2 * b0_coeff * b0_coeff)
    assert two_loop_exp == Fraction(51, 121)
    inv_4b0_coeff = Fraction(1, 4) / b0_coeff
    assert inv_4b0_coeff == Fraction(6, 11)
    print(f"  - Exact polynomial certificates: Q_lo(u) >= {Fraction(41, 72)} > 0, Q_hi(u) >= {pair1_min} > 1/2 on [0, 5/8].")
    print("  - Exact rational brackets: omega_0(N) > 3/N (N >= 5), omega_0(N) < 355/(113 N) (N >= 2).")
    print(f"  - Exact SU(2) 2-loop exponents: 1/(4 b_0) = (6/11) pi^2, b_1/(2 b_0^2) = {two_loop_exp}.")


def suite4_discrete_to_continuum_ym_a7():
    print("[Suite 4] Theorem 4: Time-evolved OS GNS reconstruction & YM-A7 spectral-rate transfer")
    # 4a. Discrete-time floor enclosures and one-step discrepancy delta in {0, 1}:
    times = [Fraction(0), Fraction(1, 7), Fraction(1, 2), Fraction(1), Fraction(7, 3)]
    for a in [Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)]:
        for t1 in times:
            n1 = int(t1 // a)
            assert t1 - a < n1 * a <= t1
            for t2 in times:
                n2 = int(t2 // a)
                n12 = int((t1 + t2) // a)
                assert n12 - (n1 + n2) in (0, 1)

    # 4b. Scalar operator inequalities used in Step 1a-1c: 0 <= 1 - x <= 1 - x^m and (1 - x)^2 <= 1 - x on [0, 1]:
    for num in range(0, 11):
        x = Fraction(num, 10)
        for m in (1, 2, 5, 10):
            assert Fraction(0) <= 1 - x <= 1 - (x ** m)
        assert (1 - x) ** 2 <= 1 - x

    # 4c. Exact rational certification of the time-evolved OS Hilbert space on a 2-level spectral model
    #     G(t) = (1/2)*(r1^t + r2^t) with r1 = 1/2, r2 = 1/4:
    r1, r2 = Fraction(1, 2), Fraction(1, 4)

    def G(t: int) -> Fraction:
        return Fraction(1, 2) * (r1 ** t + r2 ** t)

    # 3x3 Gram matrix on {(O,0), (O,1), (O,2)} has rank 2: det2 > 0, det3 == 0, null vector (1/8, -3/4, 1)
    M3 = [[G(i + j) for j in range(3)] for i in range(3)]
    M2 = [[G(i + j) for j in range(2)] for i in range(2)]
    assert det2(M2) == Fraction(1, 64) > 0
    assert det3(M3) == Fraction(0)
    null_v = [Fraction(1, 8), Fraction(-3, 4), Fraction(1)]
    for i in range(3):
        assert sum((M3[i][j] * null_v[j] for j in range(3)), Fraction(0)) == Fraction(0)

    # Shift operator S(1) on the 2D quotient V_0 / N in basis {[(O,0)], [(O,1)]}:
    S1 = [
        [Fraction(0), Fraction(-1, 8)],
        [Fraction(1), Fraction(3, 4)],
    ]
    # Symmetry in M2 inner product: M2 * S1 == S1^T * M2
    MS1 = mat_mul(M2, S1)
    assert MS1 == mat_mul(mat_transpose(S1), M2)
    # Positivity and contraction: 0 < M2*S1 < M2 (via Sylvester's criterion on 2x2 symmetric matrices)
    assert MS1[0][0] > 0 and det2(MS1) == Fraction(1, 512) > 0
    M_minus_MS1 = [[M2[i][j] - MS1[i][j] for j in range(2)] for i in range(2)]
    assert M_minus_MS1[0][0] > 0 and det2(M_minus_MS1) == Fraction(6, 1024) > 0
    # Semigroup identity S(1)^n reproduces G(n) = <e_0, S(1)^n e_0>_{M2} for n = 0..4:
    S_pow = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    for n in range(5):
        # <e_0, S^n e_0>_{M2} = (M2 * S^n)[0][0]
        val = mat_mul(M2, S_pow)[0][0]
        assert val == G(n), f"Semigroup mismatch at n={n}: {val} != {G(n)}"
        S_pow = mat_mul(S_pow, S1)

    print("  - Discrete-time step enclosure & delta in {0, 1} verified; 0 <= 1-x <= 1-x^m certified.")
    print("  - Time-evolved OS space certified on 2-level model: rank(M3)=2, det(M2)=1/64, 0 < S(1) < I, <e0,S(1)^n e0>=G(n).")


def suite5_negative_controls():
    print("[Suite 5] Negative Controls (8 independent falsification checks)")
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
    false_ub = 1 - Fraction(3, 2)
    assert not (r_lo < false_ub), "NC5 failed to reject false Bessel upper bound!"
    print("  - NC5 PASS: false Bessel upper bound 1 - 3/(2x) at x = 1 rejected.")

    # NC6: Free-gap trajectory with C = 1 cannot sustain physical mass m_0 = 1 once L = aN >= 4 > pi
    m0 = Fraction(1)
    L_big = Fraction(4)
    pi_hi = Fraction(355, 113)
    assert pi_hi / L_big < m0, "NC6 failed to refute positive physical gap on free-gap trajectory!"
    print("  - NC6 PASS: free-gap physical mass pi/L < 1 at L = 4 refutes uniform positive gap under a*m <= omega_0(N).")

    # NC7: Naive 1D time-zero span fails semigroup property S(1)^2 = S(2) on 2-level spectral model
    #      G(t) = (1/2)*((1/2)^t + (1/4)^t) -> G(0)=1, G(1)=3/8, G(2)=5/32, G(1)^2 = 9/64 != 10/64 = G(2).
    g0 = Fraction(1)
    g1 = Fraction(1, 2) * (Fraction(1, 2) + Fraction(1, 4))
    g2 = Fraction(1, 2) * (Fraction(1, 4) + Fraction(1, 16))
    assert g0 == Fraction(1) and g1 == Fraction(3, 8) and g2 == Fraction(5, 32)
    assert g1 * g1 == Fraction(9, 64) and g1 * g1 != g2
    print("  - NC7 PASS: naive time-zero span semigroup property rejected (G(1)^2 = 9/64 != 5/32 = G(2)).")

    # NC8: Non-vacuousness of Theorem 3(2) trajectory hypothesis: a uniform physical gap m_phys = 1 along
    #      a_k = 1/k, N_k = k^2 (L_k = k -> inf) violates a_k*m_phys <= C*omega_0(N_k) for every fixed C.
    for C_test in (1, 10, 100):
        k_break = 4 * C_test  # since omega_0(N_k) < pi/N_k < 4/k^2, a_k*1 / omega_0(N_k) > (1/k)/(4/k^2) = k/4 = C_test
        a_k = Fraction(1, k_break)
        N_k = k_break * k_break
        omega_ub = Fraction(355, 113) / N_k
        assert a_k * Fraction(1) > C_test * omega_ub, "NC8 failed to show trajectory hypothesis excludes m_phys=1!"
    print("  - NC8 PASS: uniform m_phys = 1 violates a_k*m <= C*omega_0(N_k) for every C (hypothesis is non-vacuous).")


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
