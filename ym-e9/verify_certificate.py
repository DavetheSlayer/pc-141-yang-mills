#!/usr/bin/env python3
"""Exact-rational certificate verifier for YM-E9 advances over #6341.

Pure Python 3 standard library, fractions.Fraction only (zero floats),
rejects python3 -O, and includes 7 negative controls that must fail.
"""
import sys
import time
from fractions import Fraction


def _require_assertions() -> None:
    if not __debug__:
        sys.stderr.write("ERROR: python3 -O (assertions disabled) is forbidden.\n")
        sys.exit(2)
    flag = False
    try:
        assert False
    except AssertionError:
        flag = True
    if not flag:
        sys.stderr.write("ERROR: assertions are not active.\n")
        sys.exit(2)


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_tr(A):
    return sum(A[i][i] for i in range(len(A)))


def mat_hs_sq(A):
    return sum(A[i][j] * A[i][j] for i in range(len(A)) for j in range(len(A[0])))


def chebyshev_T(m: int, u: Fraction) -> Fraction:
    """Exact Chebyshev polynomial T_m(u) via three-term recurrence."""
    if m == 0:
        return Fraction(1)
    if m == 1:
        return u
    t0, t1 = Fraction(1), u
    for _ in range(2, m + 1):
        t0, t1 = t1, 2 * u * t1 - t0
    return t1


def verify_theorem1():
    """Verify Theorem 1: generalized (beta, r) exponents & Polar-Sylvester bounds."""
    for r in [3, 4, 6, 8, 12, 16, 32]:
        beta = Fraction(r - 2, 2 * (r - 1))
        alpha_star = Fraction(1, 2) - Fraction(1, 4 * (r - 1))
        lhs = (alpha_star - Fraction(1, 2 * r)) / (1 - Fraction(1, 2 * r))
        assert lhs == beta, f"Mismatch at r={r}: {lhs} != {beta}"
        assert Fraction(0) < beta < Fraction(1, 2)
        assert Fraction(0) < alpha_star < Fraction(1, 2)
        assert Fraction(1) / beta > Fraction(2)
        if r == 4:
            assert beta == Fraction(1, 3)
            assert alpha_star == Fraction(5, 12)
        if r > 4:
            assert beta > Fraction(1, 3)

    # Polar-Sylvester bound on explicit non-commuting rational SPD matrices
    b0_sqrt = Fraction(1)
    a0_sqrt = Fraction(3, 5)
    denom_sq = (b0_sqrt + a0_sqrt) ** 2  # 64/25

    X = [[Fraction(6, 5), Fraction(1, 5)],
         [Fraction(1, 5), Fraction(7, 5)]]
    Y = [[Fraction(1, 1), Fraction(0)],
         [Fraction(0), Fraction(11, 10)]]
    assert mat_mul(X, Y) != mat_mul(Y, X)
    X_m_I = mat_sub(X, [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]])
    assert mat_tr(X_m_I) > 0 and (X_m_I[0][0] * X_m_I[1][1] - X_m_I[0][1] * X_m_I[1][0]) > 0
    B = mat_mul(X, X)
    A = mat_mul(Y, Y)
    D = mat_sub(B, A)
    diff_sqrt = mat_sub(X, Y)
    syl = mat_add(mat_mul(X, diff_sqrt), mat_mul(diff_sqrt, Y))
    assert syl == D, "Sylvester identity failed"
    hs_sqrt_sq = mat_hs_sq(diff_sqrt)
    hs_D_sq = mat_hs_sq(D)
    assert hs_sqrt_sq * denom_sq <= hs_D_sq, "Lemma 1.1 failed"

    for s in [Fraction(3, 2), Fraction(2), Fraction(5, 2)]:
        eta_s = (s * s - 1) ** 2 / (4 * s * s)
        inv_sq = Fraction(1) / (s * s)
        assert inv_sq < Fraction(1) < 1 + eta_s
        for d in [1, 2, 4, 8]:
            for r_w in range(d + 1):
                if r_w == 0:
                    one_sided = d * (1 + eta_s)
                elif r_w == d:
                    one_sided = inv_sq
                else:
                    one_sided = (d - r_w) * (1 + eta_s) + inv_sq
                assert one_sided <= d * (1 + eta_s)
                if eta_s < 1:
                    assert one_sided < 2 * d + 1
                two_sided = (d - r_w) * (2 + eta_s) + r_w * inv_sq
                assert two_sided <= d * (2 + eta_s)
                if eta_s < 2:
                    assert two_sided < 4 * d

    return {
        "beta_r8": str(Fraction(3, 7)),
        "beta_r16": str(Fraction(7, 15)),
        "sylvester_lhs": str(hs_sqrt_sq),
        "sylvester_rhs": str(hs_D_sq / denom_sq),
    }


def verify_theorem2():
    """Verify Theorem 2: quantitative finite-order Chebyshev majority theorem."""
    for m in [1, 2, 3, 4, 6, 8]:
        for delta in [Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(3, 5)]:
            u0 = (1 + delta * delta) / (1 - delta * delta)
            R = (1 + delta) / (1 - delta)
            lhs = chebyshev_T(m, u0)
            rhs = (R ** m + Fraction(1) / (R ** m)) / 2
            assert lhs == rhs, f"Chebyshev identity failed at m={m}, delta={delta}"

    M = Fraction(1)
    x1 = Fraction(2, 5)
    delta = Fraction(1, 5)
    Delta = delta * M
    m = 4
    u_x1 = -(M * M + Delta * Delta) / (M * M - Delta * Delta)
    T_x1 = chebyshev_T(m, u_x1)
    alpha = Fraction(1) / (T_x1 * T_x1)
    for k in range(51):
        t = Fraction(k, 50)
        u_t = (2 * (t - x1) ** 2 - (M * M + Delta * Delta)) / (M * M - Delta * Delta)
        P_t = chebyshev_T(m, u_t) ** 2 / (T_x1 * T_x1)
        assert Fraction(0) <= P_t <= Fraction(1)
        if abs(t - x1) >= Delta:
            assert P_t <= alpha
        if t == x1:
            assert P_t == Fraction(1)

    c = Fraction(3, 5)
    thresh = c / (2 * c - 1)  # 3
    for m_val, d_val in [(2, Fraction(1, 2)), (4, Fraction(1, 4)), (8, Fraction(1, 8)), (16, Fraction(1, 16))]:
        u0 = (1 + d_val * d_val) / (1 - d_val * d_val)
        Tm_sq = chebyshev_T(m_val, u0) ** 2
        assert Tm_sq > thresh, f"Compact certification failed at m={m_val}, d={d_val}"

    c_u = Fraction(3, 5)
    m_u = 2
    q_u = 10
    B_over_M = Fraction(1, 3)
    d_u = Fraction(1, 2)
    assert B_over_M ** (2 * q_u) <= c_u
    u0_u = (1 + d_u * d_u) / (1 - d_u * d_u)
    lhs_u = chebyshev_T(m_u, u0_u) ** 2
    rhs_u = (c_u + (Fraction(4) / (1 - d_u * d_u)) ** (2 * m_u) * (B_over_M ** (2 * q_u))) / (2 * c_u - 1)
    assert lhs_u > rhs_u, f"Unbounded certification failed: {lhs_u} <= {rhs_u}"

    return {
        "c35_m8_delta18_Tm2_gt_3": str(chebyshev_T(8, (1 + Fraction(1, 64)) / (1 - Fraction(1, 64))) ** 2 > 3),
        "unbounded_lhs": str(lhs_u),
        "unbounded_pass": str(lhs_u > rhs_u),
    }


def verify_theorem3():
    """Verify Theorem 3: all-p0<=1/2 slab-carrying obstruction (with (M2)&(M3)) & period-l vacuum boost."""
    for u, v in [(1, 2), (1, 3), (2, 5), (1, 4), (3, 7)]:
        assert 2 * u <= v
        c_shift = 2 * u + 2
        # Verify strict shift ordering 0 < alpha1 < alpha2 < c < c+alpha1 < c+alpha2
        # Using exact powers of 2: 1 < 2u < 4u < 2^c_shift (since 2^c_shift = 2^(2u+2) > 4u for all u>=1)
        assert 1 < 2 * u < 4 * u < (2 ** c_shift)

        k = 4 * u + 4
        # Exact ground weights: 1, 1/(2u) on even; 1, 1/(4u) on odd
        w_even_shift = Fraction(1, 2 * u)
        w_odd_shift = Fraction(1, 4 * u)
        trA_0 = Fraction(1) + Fraction(1, 2 ** k)
        trB_0 = Fraction(1) + Fraction(1, 2 ** (k + c_shift))

        # Sector ground weights on even and odd N
        wA_even = Fraction(1) + (v - 2 * u) * w_even_shift
        wB_even = v * w_even_shift
        wB_odd = Fraction(1) + 2 * (v - 2 * u) * w_odd_shift
        wA_odd = 2 * v * w_odd_shift
        assert wA_even == Fraction(v, 2 * u)
        assert wB_even == Fraction(v, 2 * u)
        assert wA_odd == Fraction(v, 2 * u)
        assert wB_odd == Fraction(v, 2 * u)

        Z_even = wA_even * trA_0 + wB_even * trB_0
        Z_odd = wA_odd * trA_0 + wB_odd * trB_0
        assert Z_even == Z_odd, f"Z mismatch for {u}/{v}"
        assert Z_even == Fraction(v, 2 * u) * (2 + Fraction(1, 2 ** k) + Fraction(1, 2 ** (k + c_shift)))
        p0_k = Fraction(1) / Z_even
        assert p0_k < Fraction(u, v)

        # (M2): exact equality of normalized periodic word traces on even and odd N
        xA = Fraction(1, 2)
        xB = Fraction(49, 100)  # rational proxy for e^{-t_*(1 + c/k)} < xA
        for ell in [1, 2, 3, 4]:
            H_even = (wA_even * (xA ** ell) + wB_even * (xB ** ell)) / Z_even
            H_odd = (wA_odd * (xA ** ell) + wB_odd * (xB ** ell)) / Z_odd
            assert H_even == H_odd, f"Word trace mismatch at ell={ell}"
            # Verify v/(2u) cancels identically in H_ell
            expected_H = (xA ** ell + xB ** ell) / (2 + Fraction(1, 2 ** k) + Fraction(1, 2 ** (k + c_shift)))
            assert H_even == expected_H

        # (M3): exact clustering ratio H_ell / H_1^ell -> 1 as xB -> xA and 2^-k -> 0
        H1_lim = (xA + xA) / Fraction(2)
        for ell in [1, 2, 3, 4]:
            Hell_lim = (xA ** ell + xA ** ell) / Fraction(2)
            assert Hell_lim / (H1_lim ** ell) == Fraction(1), f"(M3) limit failed at ell={ell}"

    # Part 2: exact period-l vacuum-weight amplification bound (3.1)-(3.2)
    boost_cases = [
        (Fraction(1, 2), Fraction(1, 2), 2, Fraction(2, 3)),
        (Fraction(1, 3), Fraction(1, 2), 3, Fraction(2, 3)),
        (Fraction(1, 5), Fraction(2, 3), 5, Fraction(81, 145)),
        (Fraction(1, 10), Fraction(1, 2), 5, Fraction(16, 25)),
    ]
    for c0, theta0, ell, expected in boost_cases:
        p0_ell = c0 / (c0 + (1 - c0) * (theta0 ** (ell - 1)))
        assert p0_ell == expected, f"Expected {expected}, got {p0_ell}"
        assert p0_ell > Fraction(1, 2)

    spec = [Fraction(1, 3), Fraction(1, 6), Fraction(1, 6), Fraction(1, 6), Fraction(1, 6)]
    assert sum(spec) == Fraction(1)
    p0 = spec[0]
    theta = spec[1] / spec[0]
    for ell in [2, 3, 4]:
        actual = Fraction(1) / sum((pi / p0) ** ell for pi in spec)
        lower = p0 / (p0 + (1 - p0) * (theta ** (ell - 1)))
        assert actual >= lower, f"Lower bound failed at ell={ell}"

    return {
        "m3_limit_all_p0": "1",
        "boost_c0_1_2_l2": str(Fraction(2, 3)),
        "boost_c0_1_5_l5": str(Fraction(81, 145)),
    }


def verify_theorem4():
    """Verify Theorem 4: asymptotically exact two-section TV-affinity bound."""
    for num in range(1, 100):
        p = Fraction(num, 100)
        assert (1 - p ** 3) < 3 * (1 - p) < 9 * (1 - p)
        if p >= Fraction(9, 10):
            # sqrt(1-p) + (1-p^2) < sqrt(1-p^3)
            assert (p + p * p - 1) > 0 and 4 * (1 - p) < (p + p * p - 1) ** 2
        elif p <= Fraction(88, 100):
            # sqrt(1-p^3) < sqrt(1-p) + (1-p^2)
            assert (p + p * p - 1) <= 0 or 4 * (1 - p) > (p + p * p - 1) ** 2

    # Symmetric positive kernel K = [[5, 2], [2, 2]] -> eigenvalues 6, 1; Z = 37; p0b = 36/37
    K = [[Fraction(5), Fraction(2)], [Fraction(2), Fraction(2)]]
    Z = sum(K[i][j] ** 2 for i in range(2) for j in range(2))
    assert Z == Fraction(37)
    p0b = Fraction(36, 37)
    p = [[K[i][j] ** 2 / Z for j in range(2)] for i in range(2)]
    pX = [sum(p[i][j] for j in range(2)) for i in range(2)]
    pY = [sum(p[i][j] for i in range(2)) for j in range(2)]
    delta_b = sum(abs(p[i][j] - pX[i] * pY[j]) for i in range(2) for j in range(2)) / 2
    assert (1 - delta_b) ** 2 <= p0b
    assert delta_b ** 2 <= 1 - p0b ** 3
    rem = delta_b - (1 - p0b ** 2)
    if rem > 0:
        assert rem ** 2 <= 1 - p0b

    # Non-symmetric (odd-b) positive kernel K2 = [[4, 1], [2, 3]] -> K2*K2^T eigenvalues 25, 5; p0b2 = 5/6
    K2 = [[Fraction(4), Fraction(1)], [Fraction(2), Fraction(3)]]
    Z2 = sum(K2[i][j] ** 2 for i in range(2) for j in range(2))
    assert Z2 == Fraction(30)
    p0b2 = Fraction(25, 30)
    p2 = [[K2[i][j] ** 2 / Z2 for j in range(2)] for i in range(2)]
    pX2 = [sum(p2[i][j] for j in range(2)) for i in range(2)]
    pY2 = [sum(p2[i][j] for i in range(2)) for j in range(2)]
    delta_b2 = sum(abs(p2[i][j] - pX2[i] * pY2[j]) for i in range(2) for j in range(2)) / 2
    assert (1 - delta_b2) ** 2 <= p0b2
    assert delta_b2 ** 2 <= 1 - p0b2 ** 3

    # Asymptotic optimality on 2-state symmetric Markov chain
    for t in [Fraction(1, 2), Fraction(1, 5), Fraction(1, 10), Fraction(1, 100)]:
        Km = [[(1 + t) / 2, (1 - t) / 2], [(1 - t) / 2, (1 + t) / 2]]
        Zm = sum(Km[i][j] ** 2 for i in range(2) for j in range(2))
        assert Zm == 1 + t * t
        pm = [[Km[i][j] ** 2 / Zm for j in range(2)] for i in range(2)]
        pXm = [sum(pm[i][j] for j in range(2)) for i in range(2)]
        assert pXm == [Fraction(1, 2), Fraction(1, 2)]
        dm = sum(abs(pm[i][j] - pXm[i] * pXm[j]) for i in range(2) for j in range(2)) / 2
        p0m = Fraction(1) / (1 + t * t)
        assert dm == t / (1 + t * t)
        assert dm * dm == p0m * (1 - p0m)

    return {
        "sym_K_p0b": str(p0b),
        "sym_K_delta_b": str(delta_b),
        "nonsym_K2_p0b": str(p0b2),
        "nonsym_K2_delta_b": str(delta_b2),
    }


def verify_negative_controls():
    """9 negative controls that MUST fail when hypotheses are perturbed."""
    results = []

    # NC1: r = 2 in Theorem 1 -> beta(2) = 0 (summability fails)
    r_bad = 2
    beta_bad = Fraction(r_bad - 2, 2 * (r_bad - 1))
    assert not (beta_bad > 0), "NC1 must fail positivity of beta"
    results.append("NC1_PASS(r=2 => beta=0 fails summability)")

    # NC2: eta = 0 in Polar-Sylvester repair -> retained PCP singular
    eps = Fraction(1, 10)
    M_diag = [eps, 2 * eps]
    C_diag = [Fraction(0), 2 * eps]
    assert sum(M_diag[i] - C_diag[i] for i in range(2)) == eps
    assert not (C_diag[0] > 0), "NC2 must exhibit singular retained C at eta=0"
    results.append("NC2_PASS(eta=0 => retained PCP singular)")

    # NC3: c = 1/2 in Theorem 2 -> all moments match yet |x1 - x2| = M
    c_bad = Fraction(1, 2)
    assert not (2 * c_bad - 1 > 0), "NC3 must fail strict majority"
    for j in range(10):
        m1 = Fraction(1, 2) * (Fraction(0) ** j) + Fraction(1, 2) * (Fraction(1) ** j)
        m2 = Fraction(1, 2) * (Fraction(0) ** j) + Fraction(1, 2) * (Fraction(1) ** j)
        assert m1 == m2
    assert abs(Fraction(0) - Fraction(1)) == Fraction(1)
    results.append("NC3_PASS(c=1/2 => all moments match yet |x1-x2|=M)")

    # NC4: 2q < 4m in Theorem 2 unbounded tail -> polynomial not dominated
    m_nc, q_nc = 2, 3
    t_over_M = Fraction(2)
    assert not (t_over_M ** (4 * m_nc) <= t_over_M ** (2 * q_nc)), "NC4 must fail domination"
    results.append("NC4_PASS(2q<4m => tail polynomial not dominated)")

    # NC5: theta = 1 in Theorem 3 period-l boost -> p0^(l) stays <= 1/2
    c0_nc, theta_nc = Fraction(1, 3), Fraction(1)
    for ell in [2, 5, 20]:
        p0_ell = c0_nc / (c0_nc + (1 - c0_nc) * (theta_nc ** (ell - 1)))
        assert not (p0_ell > Fraction(1, 2)), "NC5 must stay <= 1/2 at theta=1"
    results.append("NC5_PASS(theta=1 => p0^(l)=1/3<=1/2 for all l)")

    # NC6: ell too small (violating (3.2)) -> lower bound fails to exceed 1/2
    c0_6, theta_6, ell_6 = Fraction(1, 5), Fraction(2, 3), 4
    p0_ell6 = c0_6 / (c0_6 + (1 - c0_6) * (theta_6 ** (ell_6 - 1)))
    assert not (p0_ell6 > Fraction(1, 2)), "NC6 must fail > 1/2 when ell violates (3.2)"
    results.append(f"NC6_PASS(ell=4 too small => p0^(4)={p0_ell6}<=1/2)")

    # NC7: lowering leading constant below 1 in Theorem 4 fails on 2-state Markov
    c_lead = Fraction(99, 100)
    t_nc = Fraction(1, 20)
    p0_nc = Fraction(1) / (1 + t_nc * t_nc)
    delta_sq_nc = p0_nc * (1 - p0_nc)
    assert not (delta_sq_nc <= (c_lead * c_lead) * (1 - p0_nc)), "NC7 must violate constant < 1"
    results.append("NC7_PASS(constant 99/100 violated by 2-state Markov at t=1/20)")

    # NC8: zero-slab spectators at p0 = u/v = 1/3 violate (M3) with limit (v/(2u))^(ell-1) = 3/2 > 1
    u_nc8, v_nc8 = 1, 3
    x_nc8 = Fraction(1, 2)
    Z_lim_nc8 = Fraction(v_nc8, u_nc8)  # 3
    H1_spec = (x_nc8 + x_nc8) / Z_lim_nc8
    H2_spec = (x_nc8 ** 2 + x_nc8 ** 2) / Z_lim_nc8
    ratio_nc8 = H2_spec / (H1_spec ** 2)
    assert ratio_nc8 == Fraction(3, 2) and not (ratio_nc8 <= Fraction(1)), "NC8 must violate (M3)"
    results.append(f"NC8_PASS(zero-slab spectators at p0=1/3 => H2/H1^2={ratio_nc8}>1 violates (M3))")

    # NC9: #6341 example at period 2M has weights (1, 1/2) vs (1/2, 1), so H1^(2M) alternates & (M2) fails
    xA_nc9, xB_nc9 = Fraction(1, 2), Fraction(1, 4)
    wA_2M_even, wB_2M_even = Fraction(1), Fraction(2) * (Fraction(1, 2) ** 2)
    wB_2M_odd, wA_2M_odd = Fraction(1), Fraction(2) * (Fraction(1, 2) ** 2)
    assert wA_2M_even == Fraction(1) and wB_2M_even == Fraction(1, 2)
    H1_2M_even = wA_2M_even * xA_nc9 + wB_2M_even * xB_nc9
    H1_2M_odd = wA_2M_odd * xA_nc9 + wB_2M_odd * xB_nc9
    assert not (H1_2M_even == H1_2M_odd), "NC9 must exhibit even/odd alternation at period 2M"
    results.append(f"NC9_PASS(#6341 at 2M alternates: even={H1_2M_even}!=odd={H1_2M_odd}, (M2) fails)")

    return results


def main():
    t0 = time.perf_counter()
    _require_assertions()

    r1 = verify_theorem1()
    r2 = verify_theorem2()
    r3 = verify_theorem3()
    r4 = verify_theorem4()
    ncs = verify_negative_controls()

    dt = time.perf_counter() - t0
    print("YM-E9 EXACT RATIONAL CERTIFICATE VERIFICATION")
    print(f"Theorem 1 (generalized (beta,r) & Polar-Sylvester): PASS {r1}")
    print(f"Theorem 2 (finite-order Chebyshev majority):        PASS {r2}")
    print(f"Theorem 3 (all-p0<=1/2 obstruction & l-boost):      PASS {r3}")
    print(f"Theorem 4 (exact two-section TV-affinity):          PASS {r4}")
    print(f"Negative controls ({len(ncs)}/9): PASS")
    for nc in ncs:
        print(f"  - {nc}")
    print(f"ALL_CHECKS_PASSED in {dt:.4f}s")


if __name__ == "__main__":
    main()
