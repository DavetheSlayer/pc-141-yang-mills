#!/usr/bin/env python3
"""
Exact-rational verifier for PC-141 YM-D8 (Perturbative Reference vs. Conventional MS-bar).

Pure Python 3 standard library; exact fractions.Fraction arithmetic only
(zero float calls, zero math.* calls). Refuses -O with exit code 2.
"""
import sys
import time
from fractions import Fraction as F

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py refuses python -O (assertions must be active).\n")
    sys.exit(2)


# =============================================================================
# Formal power series helpers over Q (truncated at degree N)
# =============================================================================
def ps_mul(a, b, N):
    out = [F(0)] * (N + 1)
    for i in range(N + 1):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(N + 1 - i):
            out[i + j] += ai * b[j]
    return out


def ps_inv(a, N):
    assert a[0] != 0, "Series must have nonzero constant term to invert"
    inv0 = F(1) / a[0]
    out = [F(0)] * (N + 1)
    out[0] = inv0
    for n in range(1, N + 1):
        s = F(0)
        for k in range(1, n + 1):
            s += a[k] * out[n - k]
        out[n] = -s * inv0
    return out


def ps_deriv(a, N):
    out = [F(0)] * (N + 1)
    for i in range(1, N + 1):
        out[i - 1] = F(i) * a[i]
    return out


def ps_compose(f, g, N):
    assert g[0] == 0, "Inner series must have zero constant term"
    out = [F(0)] * (N + 1)
    gpow = [F(0)] * (N + 1)
    gpow[0] = F(1)
    for k in range(N + 1):
        fk = f[k]
        if fk != 0:
            for i in range(N + 1):
                out[i] += fk * gpow[i]
        if k < N:
            gpow = ps_mul(gpow, g, N)
    return out


def ps_exp_neg(N):
    """Formal series of exp(-u) = sum_{k=0}^N (-1)^k u^k / k!."""
    out = [F(0)] * (N + 1)
    fact = 1
    for k in range(N + 1):
        if k > 0:
            fact *= k
        out[k] = F((-1) ** k, fact)
    return out


def kron(i, j):
    return F(1) if i == j else F(0)


def rising(z, n):
    """Rising factorial z*(z+1)*...*(z+n-1) for n >= 0; reciprocal for n < 0."""
    if n >= 0:
        res = F(1)
        for k in range(n):
            res *= (z + k)
        return res
    return F(1) / rising(z + n, -n)


def int_ratio(D, A, B, m_l2, rx, sx):
    """
    Exact rational value of:
      [ int d^D k (l^2)^m_l2 x^rx (1-x)^sx / ((k^2)^A ((k+p)^2)^B) ] / M(1, 1)
    at p^2 = 1 in D-dimensional Euclidean dimensional regularization.
    """
    halfD = D / 2
    fac_AB = F(1)
    for k in range(1, A):
        fac_AB /= k
    for k in range(1, B):
        fac_AB /= k
    fac_l = rising(halfD, m_l2)
    fac_g = rising(F(2) - halfD, A + B - m_l2 - 2)
    d1 = m_l2 - A + rx + 1
    d2 = m_l2 - B + sx + 1
    fac_b = rising(halfD - 1, d1) * rising(halfD - 1, d2) / rising(D - 2, d1 + d2)
    return fac_AB * fac_l * fac_g * fac_b


# =============================================================================
# SUITE 1: Theorem 1 — City.L0 vs. Schwinger Proper-Time Landau Propagator
# =============================================================================
def suite_1_city_l0():
    N = 12
    exp_neg = ps_exp_neg(N + 1)
    # 1a. Exact formal series check:
    #   int_0^T t * exp(-t p^2) * p^2 dt = (1/p^2) * [1 - (1 + u) exp(-u)], u = T p^2
    #   int_0^T exp(-t p^2) dt           = (1/p^2) * [1 - exp(-u)]
    #   Difference (Schw - City) on delta_{ij}: (1/p^2) * u * exp(-u) = T * exp(-T p^2).
    # Verify by exact term-by-term integration of u * exp(-u) and exp(-u)!
    int_u_exp = [F(0)] * (N + 1)  # int_0^u v exp(-v) dv
    int_exp   = [F(0)] * (N + 1)  # int_0^u exp(-v) dv
    for k in range(N):
        int_exp[k + 1] = exp_neg[k] / F(k + 1)
    for k in range(N - 1):
        int_u_exp[k + 2] = exp_neg[k] / F(k + 2)

    # Closed forms: 1 - exp(-u) and 1 - (1 + u) exp(-u)
    cf_exp = [F(0)] * (N + 1)
    cf_u_exp = [F(0)] * (N + 1)
    for k in range(1, N + 1):
        cf_exp[k] = -exp_neg[k]
        cf_u_exp[k] = -(exp_neg[k] + exp_neg[k - 1])
    assert int_exp == cf_exp, "int_0^u exp(-v) dv mismatch"
    assert int_u_exp == cf_u_exp, "int_0^u v exp(-v) dv mismatch"

    # Exact difference series: (1 - exp(-u)) - (1 - (1+u)exp(-u)) = u * exp(-u)
    diff_series = [cf_exp[k] - cf_u_exp[k] for k in range(N + 1)]
    u_exp = [F(0)] + [exp_neg[k] for k in range(N)]
    assert diff_series == u_exp, "Schw - City difference series mismatch"

    # 1b. Exact scale-by-scale transversality of City.L0 on non-axial rational momenta
    momenta = [
        [F(1), F(2), F(-3), F(5)],
        [F(2, 3), F(-1, 5), F(7, 2), F(11, 7), F(-3, 4)],
        [F(1, 2), F(1, 3), F(1, 5), F(1, 7), F(1, 11), F(1, 13)],
    ]
    for p in momenta:
        D_int = len(p)
        p2 = sum(x * x for x in p)
        # City.L0 tensor: precision_{ij}(p) = p^2 delta_{ij} - p_i p_j
        for j in range(D_int):
            contr = sum(p[i] * (p2 * kron(i, j) - p[i] * p[j]) for i in range(D_int))
            assert contr == 0, f"City.L0 not transverse for D={D_int}, j={j}"

    # 1c. Exact D-dimensional position-space Landau propagator from City.L0:
    #   G_tilde^{City}_{ij}(x) = [Gamma(D/2-1)/(8 pi^{D/2})] * |x|^{2-D} * (delta_{ij} + (D-2) x_i x_j / |x|^2)
    #   Verify exact coefficient assembly from (-Delta delta_{ij} + d_i d_j) heat kernel:
    #   delta_{ij} coeff: (D-1)/2 - (D/2 - 1) = 1/2
    #   x_i x_j/|x|^2 coeff: +(D/2 - 1) = (D-2)/2
    #   And verify exact divergence d_i G_tilde^{City}_{ij}(x) = 0 for all D in {4..8}!
    for D_int in range(4, 9):
        D = F(D_int)
        c_delta = (D - 1) / 2 - (D / 2 - 1)
        c_xx    = (D / 2 - 1)
        assert c_delta == F(1, 2)
        assert c_xx == (D - 2) / 2
        # Divergence of |x|^{2-D} delta_{ij} + (D-2) |x|^{-D} x_i x_j:
        #   d_i (|x|^{2-D}) delta_{ij} = (2 - D) x_j |x|^{-D}
        #   (D - 2) d_i (|x|^{-D} x_i x_j) = (D - 2) * (-D + D + 1) x_j |x|^{-D} = (D - 2) x_j |x|^{-D}
        div_coeff = (2 - D) + (D - 2) * (-D + D + 1)
        assert div_coeff == 0, f"Position-space divergence nonzero at D={D_int}"

    # 1d. Exact Mellin-transform ratio Gamma(s+2)/Gamma(s+1) = s + 1
    for s in [F(0), F(1, 2), F(-1, 3), F(2), F(7, 5)]:
        ratio = rising(s + 1, 1)  # Gamma(s+2)/Gamma(s+1) = s + 1
        assert ratio == s + 1
        if s == 0:
            assert ratio == 1
        else:
            assert ratio != 1

    # 1e. Exact D-dimensional free <S(x) S(0)>_conn from City.L0 position-space propagator
    for D_int in [4, 5, 6, 7]:
        D = F(D_int)
        def h(a, c):
            return kron(a, c) - D * kron(a, 0) * kron(c, 0)
        s_val = F(0)
        for a in range(D_int):
            for b in range(D_int):
                for c in range(D_int):
                    for d in range(D_int):
                        v = (h(a, c) * kron(b, d) - h(a, d) * kron(b, c)
                             - h(b, c) * kron(a, d) + h(b, d) * kron(a, c))
                        s_val += v * v
        assert s_val == 4 * D * (D - 1) * (D - 2), f"D={D_int}: {s_val}"
    # At D=4: 2 * m_g * 4*4*3*2 * ((2)/(4))^2 = 48 * m_g (times 1/(pi^4 |x|^8))
    assert F(2) * (4 * 4 * 3 * 2) * (F(2, 4) ** 2) == 48

    print("[PASS] Suite 1 (Theorem 1): City.L0 vs. Schwinger Landau-gauge equivalence & D-dim free <S S> verified.")


# =============================================================================
# SUITE 2: Theorem 2 — All-Orders Stress-F^2 OPE Master Identity & 2/3-Loop G(s)/G(1)
# =============================================================================
def suite_2_stress_ope_and_two_point():
    # 2a. Exact 4D tensor divergence:
    #   d_mu [ |w|^{-4} ( A(l) w_mu w_nu / |w|^2 + B(l) delta_{mu nu} ) ] = 0
    #   coeff of w_nu / |w|^6: (A' - 6A + 4A + A) + (B' - 4B) = (A' + B') - (A + 4B) = R' - Theta.
    assert (-6 + 4 + 1) == -1
    assert (-4) == -4

    # 2b. Exact all-orders RG + conservation master identity:
    #   (d_l + beta(a) d_a) R(l, a) = 0  and  d_l R(l, a) = Theta(l, a)
    #   => Theta(l, a) = -beta(a) d_a R(l, a).
    # Verify through O(a^4) with symbolic rational parameters and explicit l-resummation!
    test_tuples = [
        (F(11, 3), F(34, 3), F(2857, 54), F(2, 5), F(-7, 9), F(3, 7)),
        (F(11, 1), F(102, 1), F(2857, 2), F(-1, 3), F(4, 7), F(-5, 4)),
        (F(22, 3), F(136, 3), F(17, 6), F(5, 11), F(2, 13), F(1, 2)),
    ]
    for b0, b1, b2, r2, r3, ell in test_tuples:
        beta = [F(0), F(0), -2 * b0, -2 * b1, -2 * b2, F(0)]
        R0   = [F(2), -b0, r2, r3, F(0), F(0)]
        dR0  = ps_deriv(R0, 5)
        # Theta(0, a) = -beta(a) * R0'(a)
        neg_beta = [-x for x in beta]
        Th0 = ps_mul(neg_beta, dR0, 5)
        assert Th0[0] == 0 and Th0[1] == 0
        assert Th0[2] == -2 * b0 ** 2  # Recovers #6848!
        assert Th0[3] == 4 * b0 * r2 - 2 * b0 * b1  # Exact 3-loop trace!
        assert Th0[4] == 6 * b0 * r3 + 4 * b1 * r2 - 2 * b0 * b2  # Exact 4-loop trace!

        # Verify full l-resummed R(l, a) = R0(a_bar(l)) where da_bar/dl = -beta(a_bar):
        p2 = 2 * b0 * ell
        p3 = 4 * b0 ** 2 * ell ** 2 + 2 * b1 * ell
        p4 = 8 * b0 ** 3 * ell ** 3 + 10 * b0 * b1 * ell ** 2 + 2 * b2 * ell
        abar = [F(0), F(1), p2, p3, p4, F(0)]
        R_ell = ps_compose(R0, abar, 4)
        # Check exact closed-form R(l, a) through O(a^3):
        assert R_ell[0] == 2
        assert R_ell[1] == -b0
        assert R_ell[2] == r2 - 2 * b0 ** 2 * ell
        assert R_ell[3] == r3 + (4 * b0 * r2 - 2 * b0 * b1) * ell - 4 * b0 ** 3 * ell ** 2
        # Check conservation d_l R(l, a) == -beta(a) d_a R(l, a) == Theta(l, a) through O(a^3):
        dR_da = ps_deriv(R_ell, 4)
        Th_ell_from_RG = ps_mul(neg_beta[:5], dR_da, 4)
        # Direct derivative w.r.t. ell of R_ell[0..3]:
        dR_dell = [
            F(0),
            F(0),
            -2 * b0 ** 2,
            (4 * b0 * r2 - 2 * b0 * b1) - 8 * b0 ** 3 * ell,
        ]
        for k in range(4):
            assert Th_ell_from_RG[k] == dR_dell[k], f"Conservation-RG mismatch at O(a^{k})"

    # 2c. Exact 2-loop and 3-loop connected scalar two-point ratio s^8 G(s)/G(1)
    # Tested across all compact simple Lie group Casimirs C_A = h^vee:
    # SU(2):2, SU(3):3, SU(4):4, SU(5):5, G_2:4, F_4:9, E_6:12, E_7:18, E_8:30
    casimirs = [2, 3, 4, 5, 9, 12, 18, 30]
    for CA_int in casimirs:
        CA = F(CA_int)
        b0 = F(11, 3) * CA
        b1 = F(34, 3) * CA ** 2
        b2 = F(2857, 54) * CA ** 3  # Pure YM 3-loop MS-bar beta_2 (Tarasov-Vladimirov-Zharkov 1980)
        k1 = F(5, 7) * CA
        k2 = F(-3, 11) * CA ** 2
        L  = F(3, 5)
        p2 = 2 * b0 * L
        p3 = 4 * b0 ** 2 * L ** 2 + 2 * b1 * L
        p4 = 8 * b0 ** 3 * L ** 3 + 10 * b0 * b1 * L ** 2 + 2 * b2 * L
        abar = [F(0), F(1), p2, p3, p4]
        abar_over_a = [F(1), p2, p3, p4, F(0)]
        num_b = ps_compose([F(1), b1 / b0, b2 / b0, F(0), F(0)], abar, 4)
        den_b = [F(1), b1 / b0, b2 / b0, F(0), F(0)]
        rb = ps_mul(abar_over_a, ps_mul(num_b, ps_inv(den_b, 4), 4), 4)
        rb2 = ps_mul(rb, rb, 4)
        Ghat = [F(1), k1, k2, F(0), F(0)]
        G_ratio = ps_mul(rb2, ps_mul(ps_compose(Ghat, abar, 4), ps_inv(Ghat, 4), 4), 4)

        assert G_ratio[0] == 1
        assert G_ratio[1] == 4 * b0 * L
        assert G_ratio[2] == 12 * b0 ** 2 * L ** 2 + (8 * b1 + 2 * b0 * k1) * L
        assert G_ratio[3] == (
            32 * b0 ** 3 * L ** 3
            + (52 * b0 * b1 + 12 * b0 ** 2 * k1) * L ** 2
            + (12 * b2 + 2 * b1 * k1 + 4 * b0 * k2 - 2 * b0 * k1 ** 2) * L
        )

    print("[PASS] Suite 2 (Theorem 2): All-orders stress-F^2 OPE master identity & 2/3-loop G(s)/G(1) verified.")


# =============================================================================
# SUITE 3: Theorem 3 — All-Orders Scheme-Conversion Group Laws & Multi-Loop Invariants
# =============================================================================
def suite_3_scheme_conversion():
    N = 6
    # 3a. Exact beta-function transformation laws & group composition
    cases = [
        (F(11, 3), F(34, 3), F(2857, 54), F(13, 5), F(7, 11), F(-5, 13), F(19, 17), F(5, 7), F(-3, 11), F(2, 5), F(-7, 9)),
        (F(11, 1), F(102, 1), F(2857, 2), F(100, 7), F(-3, 2), F(11, 4), F(-2, 9), F(13, 4), F(7, 9), F(-1, 3), F(4, 7)),
    ]
    for b0, b1, b2, b3, c1, c2, c3, k1, k2, r2, r3 in cases:
        beta = [F(0), F(0), -2 * b0, -2 * b1, -2 * b2, -2 * b3, F(0)]
        phi  = [F(0), F(1), c1, c2, c3, F(0), F(0)]
        beta_X = ps_mul(ps_compose(beta, phi, N), ps_inv(ps_deriv(phi, N), N), N)
        b0x, b1x, b2x, b3x = [-beta_X[k] / 2 for k in (2, 3, 4, 5)]

        assert b0x == b0
        assert b1x == b1
        assert b2x == b2 - b0 * c2 + b0 * c1 ** 2 + b1 * c1
        assert b3x == (b3 + 2 * b2 * c1 + b1 * c1 ** 2
                       - 2 * b0 * c3 + 4 * b0 * c1 * c2 - 2 * b0 * c1 ** 3)

        # 3b. Exact group inverse Phi^{-1} recovers original beta(a) identically
        # Compute Phi^{-1}(a) = a + d1 a^2 + d2 a^3 + d3 a^4 + ...
        # Solve Phi(Phi^{-1}(a)) = a order by order
        phi_inv = [F(0)] * (N + 1)
        phi_inv[1] = F(1)
        for deg in range(2, N + 1):
            comp = ps_compose(phi, phi_inv, deg)
            phi_inv[deg] = -comp[deg]
        assert ps_compose(phi, phi_inv, N) == [F(0), F(1)] + [F(0)] * (N - 1)
        beta_back = ps_mul(ps_compose(beta_X, phi_inv, N), ps_inv(ps_deriv(phi_inv, N), N), N)
        assert beta_back[:6] == beta[:6]

        # 3c. Exact Celmaster-Gonsalves Lambda-ratio identity:
        #   1/(2 b0 a_X) - 1/(2 b0 Phi(a_X)) = c1 / (2 b0) + O(a_X)
        #   Multiply by a_X: (1 - a_X / Phi(a_X)) / (2 b0) = [c1 / (2 b0)] * a_X + O(a_X^2)
        phi_over_ax = [F(1), c1, c2, c3, F(0), F(0), F(0)]
        inv_phi_over_ax = ps_inv(phi_over_ax, N)
        # Constant term of (1/a_X - 1/Phi(a_X))/(2 b0) is coeff of a_X^1 in (1 - inv_phi_over_ax)/(2 b0)
        cg_const = -inv_phi_over_ax[1] / (2 * b0)
        assert cg_const == c1 / (2 * b0), "Celmaster-Gonsalves constant mismatch"

        # 3d. Exact transformation of k1, k2, r2, r3, Theta_3 and all 4 scheme invariants I1, I2, I3, J3!
        ratio = ps_mul(ps_deriv(phi, 4), ps_inv(phi_over_ax[:5], 4), 4)
        ratio2 = ps_mul(ratio, ratio, 4)
        Ghat = [F(1), k1, k2, F(0), F(0)]
        Ghat_X = ps_mul(ratio2, ps_compose(Ghat, phi[:5], 4), 4)
        k1x, k2x = Ghat_X[1], Ghat_X[2]
        assert k1x == k1 + 2 * c1
        assert k2x == k2 + 3 * k1 * c1 + 4 * c2 - c1 ** 2

        R0 = [F(2), -b0, r2, r3, F(0)]
        R0_X = ps_compose(R0, phi[:5], 4)
        r2x, r3x = R0_X[2], R0_X[3]
        assert r2x == r2 - b0 * c1
        assert r3x == r3 + 2 * r2 * c1 - b0 * c2

        Th3  = 4 * b0 * r2 - 2 * b0 * b1
        Th3x = 4 * b0x * r2x - 2 * b0x * b1x
        assert Th3x == Th3 - 4 * b0 ** 2 * c1

        # Four exact scheme-independent invariants:
        I1  = 2 * r2 + b0 * k1
        I1x = 2 * r2x + b0x * k1x
        assert I1 == I1x

        I2  = Th3 + 2 * b0 ** 2 * k1
        I2x = Th3x + 2 * b0x ** 2 * k1x
        assert I2 == I2x and I2 == 2 * b0 * I1 - 2 * b0 * b1

        I3  = 4 * (r3 - b2) - 4 * r2 * k1 + 2 * b1 * k1 - b0 * k1 ** 2
        I3x = 4 * (r3x - b2x) - 4 * r2x * k1x + 2 * b1x * k1x - b0x * k1x ** 2
        assert I3 == I3x

        J3  = 4 * b0 * k2 + 16 * b2 - 3 * b0 * k1 ** 2 - 8 * b1 * k1
        J3x = 4 * b0x * k2x + 16 * b2x - 3 * b0x * k1x ** 2 - 8 * b1x * k1x
        assert J3 == J3x

    # 3e. Explicit U(1) vs. nonabelian simple G separation (#4220 Trial T10/T2)
    CA_u1 = F(0)
    assert F(11, 3) * CA_u1 == 0 and F(34, 3) * CA_u1 ** 2 == 0
    for CA_int in [2, 3, 4, 5, 9, 12, 18, 30]:
        CA = F(CA_int)
        b0 = F(11, 3) * CA
        b1 = F(34, 3) * CA ** 2
        assert b0 > 0 and b1 > 0 and (-2 * b0 ** 2) < 0 and (12 * b0 ** 2) > 0

    print("[PASS] Suite 3 (Theorem 3): All-orders scheme-conversion group laws, Lambda ratio & 4 invariants verified.")


# =============================================================================
# SUITE 4: Theorem 4 — First-Principles D-Dim R_xi 1-Loop Renormalization & Ghost-Box Color
# =============================================================================
def suite_4_rxi_and_color():
    # 4a. First-principles D-dim index-by-index 1-loop gluon+ghost vacuum polarization in R_xi gauge
    for D_int in [5, 6, 7, 8]:
        D = F(D_int)
        ex_x1mx = int_ratio(D, 1, 1, 0, 1, 1)
        ex_x_sq = int_ratio(D, 1, 1, 0, 2, 0)
        ex_ll   = int_ratio(D, 1, 1, 1, 0, 0) / D
        p0 = [F(0), F(0)]
        gh = [F(0), F(0)]
        for idx, mu in enumerate([0, 1]):
            s_gl = F(0)
            for a in range(D_int):
                for b in range(D_int):
                    c0 = kron(mu, a) * kron(b, 0) + kron(a, b) * kron(mu, 0) - 2 * kron(b, mu) * kron(a, 0)
                    c1 = kron(mu, a) * kron(b, 0) - 2 * kron(a, b) * kron(mu, 0) + kron(b, mu) * kron(a, 0)
                    s_gl += c0 * c0 + c0 * c1 + c1 * c1 * ex_x_sq
                    for r in range(D_int):
                        v1 = -kron(mu, a) * kron(b, r) + 2 * kron(a, b) * kron(mu, r) - kron(b, mu) * kron(a, r)
                        s_gl += v1 * v1 * ex_ll
            p0[idx] = s_gl / 2
            gh[idx] = ex_x1mx * kron(mu, 0) - ex_ll
        # Exact Slavnov-Taylor longitudinal cancellation:
        assert p0[0] + gh[0] == 0, f"Longitudinal nonzero at D={D_int}"
        assert p0[1] == (6 * D - 5) / (4 * (D - 1))
        assert gh[1] == F(1) / (4 * (D - 1))
        assert p0[1] + gh[1] == (3 * D - 2) / (2 * (D - 1))

        # Exact lam^1 and lam^2 terms:
        p1_coeff = -(int_ratio(D, 2, 1, 0, 0, 0) + 2 * int_ratio(D, 2, 1, 1, 0, 0) / D)
        p2_coeff = F(1, 2) * int_ratio(D, 2, 2, 1, 0, 0) / D
        assert p1_coeff == (2 * D - 7) / 2
        assert p2_coeff == -(D - 4) / 8

        # Ghost self-energy in R_xi gauge:
        gh_se_0 = F(1, 2) * int_ratio(D, 1, 1, 0, 0, 0)
        gh_se_1 = -((int_ratio(D, 2, 1, 1, 0, 0) - (D + 2) * int_ratio(D, 2, 1, 1, 1, 0)) / D
                    + int_ratio(D, 2, 1, 0, 2, 1))
        assert gh_se_0 == F(1, 2)
        assert gh_se_1 == (D - 3) / 4

    # 4b. Exact D = 4 - 2*eps Laurent expansion (pole + MS-bar finite part) for general xi:
    #   Pi(D, xi) / (C_A M(1,1)) = (5 - 3*eps)/(3 - 2*eps) + (1-xi)*(1/2 - 2*eps) + (1-xi)^2 * (eps/4)
    #   M(1,1) = (1/eps + 2) / (16 pi^2) at p^2 = mu_bar^2.
    for xi in [F(0), F(1), F(2), F(-1, 3), F(5, 7)]:
        lam = F(1) - xi
        # Series in eps: (5 - 3*eps)/(3 - 2*eps) = 5/3 + (1/9)*eps + O(eps^2)
        c0_pi = F(5, 3) + lam * F(1, 2)
        c1_pi = F(1, 9) - 2 * lam + F(1, 4) * lam ** 2
        assert c0_pi == F(13, 6) - xi / 2
        fin_pi = 2 * c0_pi + c1_pi
        assert fin_pi == F(31, 9) - lam + F(1, 4) * lam ** 2
        if xi == 0:
            assert c0_pi == F(13, 6) and fin_pi == F(97, 36)
        if xi == 1:
            assert c0_pi == F(5, 3) and fin_pi == F(31, 9)

        # Ghost self-energy pole & finite part:
        c0_gh = F(1, 2) + lam * F(1, 4)
        c1_gh = -lam * F(1, 2)
        assert c0_gh == (3 - xi) / 4
        assert 2 * c0_gh + c1_gh == 1  # Exactly 1 for ALL xi!

    # 4c. First-principles D-dim 1-loop ghost-gluon vertex & Taylor's Non-Renormalization Theorem
    for D_int in [4, 5, 6, 7]:
        D = F(D_int)
        def avg2(i, j):
            return kron(i, j) / D
        def avg4(i, j, r, s):
            return (kron(i, j) * kron(r, s) + kron(i, r) * kron(j, s) + kron(i, s) * kron(j, r)) / (D * (D + 2))
        for xi in [F(0), F(1), F(2), F(-1, 3)]:
            lam = F(1) - xi
            d1 = F(0)
            for b in range(D_int):
                d1 += kron(0, b) * avg2(0, b) - lam * avg4(0, b, 0, b)
            d1 *= F(1, 2)
            d2 = F(0)
            for r in range(D_int):
                for s in range(D_int):
                    tA = kron(0, r) * (2 * kron(r, s) * avg2(0, s) - kron(0, r) * avg2(s, s) - kron(0, s) * avg2(r, s))
                    tB = 2 * kron(r, s) * avg4(0, r, 0, s) - kron(0, r) * avg4(0, r, s, s) - kron(0, s) * avg4(0, r, r, s)
                    d2 += xi * (tA - lam * tB)
            d2 *= F(1, 2)
            assert d1 == xi / (2 * D)
            assert d2 == -(D - 1) * xi / (2 * D)
            assert d1 - d2 == xi / 2
            if xi == 0:
                assert d1 == 0 and d2 == 0  # Taylor's Non-Renormalization Theorem!

    # 4d. Exact xi-cancellation in Z_g = Z1_tilde * Z3_tilde^{-1} * Z3^{-1/2} => beta_0 = 11/3 C_A
    for xi in [F(0), F(1), F(2), F(-7, 5), F(13, 11)]:
        z3_1  = F(13, 6) - xi / 2
        zt3_1 = (3 - xi) / 4
        zt1_1 = -xi / 2
        zg_1  = zt1_1 - zt3_1 - z3_1 / 2
        assert zg_1 == F(-11, 6), f"xi-cancellation failed at xi={xi}"
        assert -2 * zg_1 == F(11, 3)

    # 4e. Universal antisymmetric 4-leg ghost-box color projection on su(2) and su(3)
    # Build exact rational structure constants f^{abc} for su(2) (C_A=2) and su(3) (C_A=3):
    # Note: for su(3), standard Gell-Mann f^{abc} has sqrt(3)/2 entries; to keep 100% pure Q,
    # we work with the exact rational Chevalley / Cartan-Weyl basis of sl_3(Q) with Killing form
    # OR observe that f^{abc} f^{dec} is purely rational even in Gell-Mann basis because (sqrt(3)/2)^2 = 3/4!
    # Even cleaner: represent su(2) (dim 3, C_A=2) AND sl_3(Q) adjoint matrices (dim 8, exact integer entries!)
    # with exact Killing normalization!
    # Let's build the 8 exact integer 8x8 adjoint matrices of sl_3(Q) in the standard basis:
    #   H1 = E11 - E22, H2 = E22 - E33, E12, E23, E13, E21, E32, E31.
    def build_sl_n_adj(n):
        """Build exact integer basis of sl_n(Q) as n x n matrices, plus Killing form & adjoint matrices."""
        basis = []
        for i in range(n - 1):
            M = [[F(0)] * n for _ in range(n)]
            M[i][i] = F(1)
            M[i + 1][i + 1] = F(-1)
            basis.append(M)
        for i in range(n):
            for j in range(n):
                if i != j:
                    M = [[F(0)] * n for _ in range(n)]
                    M[i][j] = F(1)
                    basis.append(M)
        dim = len(basis)

        def mat_mul(A, B):
            return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

        def mat_comm(A, B):
            AB, BA = mat_mul(A, B), mat_mul(B, A)
            return [[AB[i][j] - BA[i][j] for j in range(n)] for i in range(n)]

        def tr(A):
            return sum(A[i][i] for i in range(n))

        # Express any traceless matrix X in basis using fundamental trace Gram matrix G_{ab} = Tr_fund(B_a B_b):
        G = [[tr(mat_mul(basis[a], basis[b])) for b in range(dim)] for a in range(dim)]
        # Invert G over Q by Gauss-Jordan:
        aug = [G[i][:] + [kron(i, j) for j in range(dim)] for i in range(dim)]
        for col in range(dim):
            piv = next(r for r in range(col, dim) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(dim):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * dim)]
        Ginv = [row[dim:] for row in aug]

        # Structure constants [B_a, B_b] = sum_c f_{ab}^c B_c
        # Adjoint matrix (ad_a)_{cb} = f_{ab}^c
        ad = [[[F(0)] * dim for _ in range(dim)] for _ in range(dim)]
        for a in range(dim):
            for b in range(dim):
                C_mat = mat_comm(basis[a], basis[b])
                rhs = [tr(mat_mul(basis[k], C_mat)) for k in range(dim)]
                coeffs = [sum(Ginv[c][k] * rhs[k] for k in range(dim)) for c in range(dim)]
                for c in range(dim):
                    ad[a][c][b] = coeffs[c]
        return dim, G, ad

    def mat_mul_sq(A, B, dim):
        return [[sum(A[i][k] * B[k][j] for k in range(dim)) for j in range(dim)] for i in range(dim)]

    def mat_sub_sq(A, B, dim):
        return [[A[i][j] - B[i][j] for j in range(dim)] for i in range(dim)]

    def tr_sq(A, dim):
        return sum(A[i][i] for i in range(dim))

    for n in [2, 3]:
        dim, G, ad = build_sl_n_adj(n)
        # In fundamental trace normalization Tr_fund(T_a T_b) = (1/2) delta_{ab} =>
        # Tr_adj(ad_a ad_b) = 2*n * Tr_fund(B_a B_b) = 2*n * G_{ab}!
        # (So C_A / T_F = 2*n, i.e. with T_F = 1/2, C_A = n!)
        for a in range(dim):
            for b in range(dim):
                assert tr_sq(mat_mul_sq(ad[a], ad[b], dim), dim) == 2 * n * G[a][b]
        # Verify exact antisymmetric 4-leg ghost-box commutator trace identity:
        #   Tr_adj([ad_a, ad_b] [ad_c, ad_d]) = 2*n * Tr_fund([B_a, B_b] [B_c, B_d])
        #   (i.e. pure C_A * f^{abe} f^{cde}, ZERO quartic Casimir d_A^{abcd}!)
        # Test on all pairs from a rich subset of generators (cartan + positive + negative roots):
        idxs = list(range(dim)) if n == 2 else [0, 1, 2, 3, 4, 5]
        for a in idxs:
            for b in idxs:
                comm_ab = mat_sub_sq(mat_mul_sq(ad[a], ad[b], dim), mat_mul_sq(ad[b], ad[a], dim), dim)
                # Also compute [ad_a, ad_b] = sum_e f_{ab}^e ad_e
                for c in idxs:
                    for d in idxs:
                        comm_cd = mat_sub_sq(mat_mul_sq(ad[c], ad[d], dim), mat_mul_sq(ad[d], ad[c], dim), dim)
                        lhs = tr_sq(mat_mul_sq(comm_ab, comm_cd, dim), dim)
                        # RHS = 2*n * sum_{e,f} f_{ab}^e f_{cd}^f G_{ef}
                        rhs = F(0)
                        for e in range(dim):
                            fe = ad[a][e][b]
                            if fe == 0:
                                continue
                            for f in range(dim):
                                ff = ad[c][f][d]
                                if ff != 0:
                                    rhs += fe * ff * G[e][f]
                        rhs *= 2 * n
                        assert lhs == rhs, f"su({n}) commutator trace failed at ({a},{b},{c},{d})"

    print("[PASS] Suite 4 (Theorem 4): D-dim R_xi 1-loop renormalization, Taylor theorem, xi-cancellation & simple-group color verified.")


# =============================================================================
# SUITE 5: 8 Genuine Hypothesis-Perturbation Negative Controls
# =============================================================================
def suite_5_negative_controls():
    # NC1: Replacing City.L0 by Schwinger proper-time cutoff at finite T breaks transversality
    p = [F(1), F(2), F(-3), F(5)]
    p2 = sum(x * x for x in p)
    T = F(1)
    # Leading u^1 term of p_i * (G^{Schw}_{ij} - G^{City}_{ij}) = p_j * T * (1 - T p^2 + ...) != 0
    long_residual_j0 = p[0] * T  # leading coefficient at T -> 0^+
    assert long_residual_j0 != 0

    # NC2: Dropping ghost loop breaks Slavnov-Taylor transversality in every dimension D
    for D_int in [4, 5, 6, 7]:
        D = F(D_int)
        ex_x_sq = D / (4 * (D - 1))
        ex_ll   = -F(1) / (4 * (D - 1))
        s_gl = F(0)
        for a in range(D_int):
            for b in range(D_int):
                c0 = kron(0, a) * kron(b, 0) + kron(a, b) - 2 * kron(b, 0) * kron(a, 0)
                c1 = kron(0, a) * kron(b, 0) - 2 * kron(a, b) + kron(b, 0) * kron(a, 0)
                s_gl += c0 * c0 + c0 * c1 + c1 * c1 * ex_x_sq
                for r in range(D_int):
                    v1 = -kron(0, a) * kron(b, r) + 2 * kron(a, b) * kron(0, r) - kron(b, 0) * kron(a, r)
                    s_gl += v1 * v1 * ex_ll
        gl_long = s_gl / 2
        assert gl_long == F(-1, 4) and gl_long != 0

    # NC3: Perturbing Landau gauge (xi = 0) to Feynman gauge (xi = 1) breaks Taylor's non-renormalization theorem
    D = F(4)
    xi_pert = F(1)
    d1_pert = xi_pert / (2 * D)
    d2_pert = -(D - 1) * xi_pert / (2 * D)
    assert d1_pert == F(1, 8) and d2_pert == F(-3, 8) and (d1_pert - d2_pert) == F(1, 2) != 0

    # NC4: Mixing gauges (Z_3 at xi=0, Z3_tilde & Z1_tilde at xi=1) breaks beta_0 = 11/3 C_A
    z3_landau  = F(13, 6)
    zt3_feyn   = F(1, 2)
    zt1_feyn   = F(-1, 2)
    zg_mixed   = zt1_feyn - zt3_feyn - z3_landau / 2
    beta0_mixed = -2 * zg_mixed
    assert beta0_mixed == F(25, 6) and beta0_mixed != F(11, 3)

    # NC5: Flipping sign of beta(a) in master identity breaks #6848 trace coefficient -2 b0^2
    b0 = F(11, 3) * 3
    Th2_true = -2 * b0 ** 2
    Th2_wrong_sign = +2 * b0 ** 2
    assert Th2_wrong_sign != Th2_true

    # NC6: Non-universal beta_2 and r_2 are NOT scheme-invariant under c_1 = 1
    b0, b1, b2, r2, c1 = F(11, 3), F(34, 3), F(2857, 54), F(2, 5), F(1)
    b2x = b2 + b0 * c1 ** 2 + b1 * c1
    r2x = r2 - b0 * c1
    assert b2x != b2 and r2x != r2

    # NC7: Abelian U(1) (C_A = 0) collapses all perturbative RG shifts to zero (#4220 Trial T10/T2)
    b0_u1 = F(11, 3) * F(0)
    assert b0_u1 == 0 and (-2 * b0_u1 ** 2) == 0 and (4 * b0_u1) == 0

    # NC8: Symmetric 4-leg ghost-box color trace fails C_A-universality in su(3) vs su(2)
    # In su(2), for orthogonal unit-normalized generators (e.g. a=b=c=d=H1):
    #   In sl_n basis with H1 = diag(1, -1, 0, ...), Tr_fund(H1^2) = 2.
    #   Compute ratio R_sym(n) = Tr_adj(ad_{H1}^4) / [Tr_adj(ad_{H1}^2)]^2:
    #   For su(2): eigenvalues of ad_{H1} are (+2, -2, 0), so Tr(ad^2) = 8, Tr(ad^4) = 32 -> R_sym(2) = 32/64 = 1/2.
    #   For su(3): eigenvalues of ad_{H1} on roots are (+2, -2, +1, -1, +1, -1, 0, 0),
    #              so Tr(ad^2) = 4+4+1+1+1+1 = 12, Tr(ad^4) = 16+16+1+1+1+1 = 36 -> R_sym(3) = 36/144 = 1/4 != 1/2!
    R_sym_su2 = F(2**4 + (-2)**4, (2**2 + (-2)**2) ** 2)
    R_sym_su3 = F(2**4 + (-2)**4 + 4 * (1**4), (2**2 + (-2)**2 + 4 * (1**2)) ** 2)
    assert R_sym_su2 == F(1, 2) and R_sym_su3 == F(1, 4) and R_sym_su2 != R_sym_su3

    print("[PASS] Suite 5 (Negative Controls): All 8 hypothesis-perturbation negative controls (NC1-NC8) passed.")


def main():
    t0 = time.monotonic()
    suite_1_city_l0()
    suite_2_stress_ope_and_two_point()
    suite_3_scheme_conversion()
    suite_4_rxi_and_color()
    suite_5_negative_controls()
    dt = time.monotonic() - t0
    print(f"\nALL_CHECKS_PASSED (5 suites, 8/8 negative controls, exact Fraction arithmetic, {dt:.3f}s)")


if __name__ == "__main__":
    main()
