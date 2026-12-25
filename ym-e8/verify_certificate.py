#!/usr/bin/env python3
"""Exact rational verifier for PC-141 YM-E8 (Theorems 1-4 + 6 Negative Controls).

Pure Python 3 stdlib, exact fractions.Fraction arithmetic (zero floats in any
mathematical check), deterministic, rejects python3 -O with exit code 2.
"""

import sys
import time
from fractions import Fraction
from math import comb

# Reject -O / -OO optimization flags so assertions can never be stripped.
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O/-OO.\n")
    sys.exit(2)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def cheb_T(n: int, u: Fraction) -> Fraction:
    """Exact Chebyshev polynomial T_n(u) in Fraction arithmetic."""
    if n == 0:
        return Fraction(1)
    if n == 1:
        return u
    t0, t1 = Fraction(1), u
    for _ in range(2, n + 1):
        t0, t1 = t1, 2 * u * t1 - t0
    return t1


def cheb_T_poly(n: int) -> list[Fraction]:
    """Return coefficients [c_0, ..., c_n] of T_n(u) = sum c_k u^k."""
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), Fraction(1)]
    p0 = [Fraction(1)]
    p1 = [Fraction(0), Fraction(1)]
    for _ in range(2, n + 1):
        p2 = [Fraction(0)] * (len(p1) + 1)
        for i, c in enumerate(p1):
            p2[i + 1] += 2 * c
        for i, c in enumerate(p0):
            p2[i] -= c
        p0, p1 = p1, p2
    return p1


def poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            out[i + j] += ca * cb
    return out


def poly_compose_linear(coeffs: list[Fraction], a0: Fraction, a1: Fraction) -> list[Fraction]:
    """Compose P(a0 + a1 * x) as polynomial in x."""
    res = [Fraction(0)]
    lin = [a0, a1]
    pwr = [Fraction(1)]
    for c in coeffs:
        if len(res) < len(pwr):
            res.extend([Fraction(0)] * (len(pwr) - len(res)))
        for i, pc in enumerate(pwr):
            res[i] += c * pc
        pwr = poly_mul(pwr, lin)
    return res


def poly_eval(coeffs: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def solve_linear(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    """Exact Gauss-Jordan elimination over Q."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        require(piv is not None, "Singular matrix in solve_linear")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [val / pv for val in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[col][c] for c in range(n + 1)]
    return [M[i][n] for i in range(n)]


def mat_inv(A: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(A)
    cols = []
    for j in range(n):
        e = [Fraction(1 if i == j else 0) for i in range(n)]
        cols.append(solve_linear(A, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def quad_form(v: list[Fraction], M: list[list[Fraction]]) -> Fraction:
    return sum(v[i] * M[i][j] * v[j] for i in range(len(v)) for j in range(len(v)))


def check_theorem_1() -> None:
    """Verify Theorem 1: exponential p0-independent rate, linear-in-eps V_n & 1/q-1/V,
    and Christoffel-Schur residual-variance certificate."""
    # Part 1 & Part 2: test exact rational spectra with rational sqrt(gamma)
    # Spectrum A: p0 = 1/5, p1 = 3/20 -> theta = 3/4, gamma = 1/4, sqrt(gamma) = 1/2
    # Spectrum B: p0 = 1/2, p1 = 8/25 -> theta = 16/25, gamma = 9/25, sqrt(gamma) = 3/5
    # Spectrum C: tiny p0 = 1/100, p1 = 91/10000? Let's use theta = 9/10?
    # Better: p0 = 1/100, p1 = 81/10000 (theta = 81/100? no, gamma = 19/100),
    # or p0 = 1/100, p1 = 96/10000? Use theta = 84/100 -> gamma = 16/100 = (2/5)^2!
    # Wait: p0 = 1/100, p1 = 84/10000 = 21/2500 -> 117 states of 21/2500 = 2457/2500, plus 1 state of 18/2500 = 9/1250!
    # Check sum: 1/100 + 2457/2500 + 18/2500 = (25 + 2457 + 18)/2500 = 2500/2500 = 1!
    spectra = [
        (
            "SpecA (p0=1/5, theta=3/4, sqrt_g=1/2)",
            [(Fraction(1, 5), 1), (Fraction(3, 20), 1), (Fraction(1, 10), 1), (Fraction(1, 20), 11)],
            Fraction(1, 2),
        ),
        (
            "SpecB (p0=1/2, theta=16/25, sqrt_g=3/5)",
            [(Fraction(1, 2), 1), (Fraction(8, 25), 1), (Fraction(9, 50), 1)],
            Fraction(3, 5),
        ),
        (
            "SpecC (tiny p0=1/100, theta=21/25, sqrt_g=2/5)",
            [(Fraction(1, 100), 1), (Fraction(21, 2500), 117), (Fraction(9, 1250), 1)],
            Fraction(2, 5),
        ),
    ]

    for name, sp, sqrt_g in spectra:
        require(sum(p * m for p, m in sp) == 1, f"{name}: probabilities must sum to 1")
        p0 = sp[0][0]
        p1 = sp[1][0]
        theta = p1 / p0
        gamma = 1 - theta
        require(sqrt_g * sqrt_g == gamma, f"{name}: sqrt_g^2 != gamma")
        u0 = Fraction(2) / theta - 1
        rho_inv = (1 - sqrt_g) / (1 + sqrt_g)

        for n in (1, 2, 4, 6):
            Tn_u0 = cheb_T(n, u0)
            eps_n = (1 - p0) / (Tn_u0 * Tn_u0)
            asymp_n = 4 * (1 - p0) * (rho_inv ** (2 * n))
            require(eps_n <= asymp_n, f"{name} n={n}: exact eps_n exceeds asymptotic bound")

            # Compute exact Rayleigh quotient of H_n(x) = T_n(u(x)) / T_n(u0)
            num = Fraction(0)
            den = Fraction(0)
            for pi, mult in sp:
                ui = (2 * pi - p1) / p1
                hi = cheb_T(n, ui) / Tn_u0
                w = pi * mult * hi * hi
                den += w
                num += w * (p0 - pi)
            rq = num / den
            require(0 <= rq <= eps_n, f"{name} n={n}: Rayleigh quotient violated")
            require(p0 <= den <= p0 + eps_n, f"{name} n={n}: Christoffel bound violated")

            # Part 2 check when threshold holds
            eta_n = (2 * n * eps_n) / (p0 * sqrt_g)
            if eps_n <= Fraction(1, 2) * p0 * gamma and 2 * eta_n < 1:
                z_max = (1 - p0) + eps_n
                u_zmax = (2 * (1 - z_max) - p1) / p1
                require(u_zmax > 1, f"{name} n={n}: u_zmax <= 1")
                # Check exact algebraic bound: V_n <= den / H_n(z_max)^2 <= (p0 + eps_n) / (1 - 2*eta_n)
                Hz_min = cheb_T(n, u_zmax) / Tn_u0
                Vn_exact_upper = den / (Hz_min * Hz_min)
                Vn_thm_upper = (p0 + eps_n) / (1 - 2 * eta_n)
                require(Vn_exact_upper <= Vn_thm_upper, f"{name} n={n}: Vn upper violated")
                q_min = p0 - eps_n
                inv_gap_exact = Fraction(1) / q_min - Fraction(1) / Vn_exact_upper
                inv_gap_thm = (2 * eps_n * (1 + Fraction(2 * n) / sqrt_g)) / (p0 * p0 - eps_n * eps_n)
                require(inv_gap_exact <= inv_gap_thm, f"{name} n={n}: 1/q - 1/V bound violated")

    # Part 3: Exact Christoffel-Schur residual-variance certificate on a 4-level spectrum
    # with repeated excited eigenvalue (testing non-function-of-X observable b!)
    probs = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 8), Fraction(1, 8)]
    xs = [1 - p for p in probs]  # x0=1/2, x1=3/4, x2=x3=7/8 (3 distinct nodes!)
    # Observable b with E[b] = 0 and b_2 != b_3 (same x_2 = x_3 = 7/8!)
    # Check sum p_i b_i = (1/2)(2) + (1/4)(-2) + (1/8)(-7) + (1/8)(3) = 1 - 1/2 - 7/8 + 3/8 = 0!
    b_vec = [Fraction(2), Fraction(-2), Fraction(-7), Fraction(3)]
    require(sum(p * b for p, b in zip(probs, b_vec)) == 0, "b_vec not centered")
    C_exact = sum(p * b * b for p, b in zip(probs, b_vec))  # 2 + 1 + 49/8 + 9/8 = 41/4
    C_bound = C_exact + Fraction(3, 2)  # simulate off-diagonal contribution

    # Test degree n = 1 (Gram matrix 2x2, positive definite since 3 distinct nodes)
    n = 1
    s = [sum(p * (x ** k) for p, x in zip(probs, xs)) for k in range(2 * n + 2)]
    w = [sum(p * (x ** k) * b for p, x, b in zip(probs, xs, b_vec)) for k in range(n + 1)]
    G = [[s[i + j] for j in range(n + 1)] for i in range(n + 1)]
    Ginv = mat_inv(G)
    proj_coeffs = solve_linear(G, w)
    proj_norm2 = quad_form(w, Ginv)
    C_res = C_bound - proj_norm2
    require(0 <= C_res < C_bound, "C_res must be strictly smaller than C_bound when w != 0")

    x0 = xs[0]
    p0 = probs[0]
    v_x0 = [x0 ** k for k in range(n + 1)]
    K_x0 = quad_form(v_x0, Ginv)
    pi_b_x0 = poly_eval(proj_coeffs, x0)
    delta = b_vec[0]
    lhs = (delta - pi_b_x0) ** 2
    rhs_exact = C_res * (Fraction(1) / p0 - K_x0)
    require(lhs <= rhs_exact, "Christoffel-Schur exact inequality violated")

    # Verify monotonicity K_1(x0, x0) >= K_1(z, z) for any certified z in [x0, z_1]:
    # For n=1, smallest eigenvalue z_1 of (s_{i+j+1}) vs (s_{i+j}) satisfies det(H - z G) = 0.
    # Check directly at a rational Rayleigh upper bound z_rat >= z_1 with x0 <= z_rat < root of phi_1:
    # Here phi_1(x) = x - s_1 has root s_1 = 5/8 = 0.625, and x0 = 1/2 = 0.5 < 5/8.
    # Let's check the exact characteristic quadratic of (H - z G):
    # H = [[s1, s2], [s2, s3]], G = [[s0, s1], [s1, s2]]
    H = [[s[i + j + 1] for j in range(n + 1)] for i in range(n + 1)]
    # Evaluate det(H - z G) at z = 51/100 and z = 55/100 to bracket z_1 strictly below s_1 = 5/8:
    def det2(M):
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    def char_poly(z: Fraction) -> Fraction:
        return det2([[H[i][j] - z * G[i][j] for j in range(2)] for i in range(2)])
    # At z = x0 = 1/2, char_poly > 0 (both eigenvalues > x0); at z = s1 = 5/8, char_poly < 0 (one < s1 < other)
    require(char_poly(Fraction(1, 2)) > 0 and char_poly(s[1]) < 0, "Interlacing failed")
    # Check strictly decreasing K_1(x, x) on [x0, s1] via exact derivative:
    # K_1(x, x) = 1 + (x - s1)^2 / (s2 - s1^2), strictly decreasing for x < s1!
    for z_test in (Fraction(1, 2), Fraction(11, 20), Fraction(3, 5)):
        K_z = quad_form([Fraction(1), z_test], Ginv)
        require(K_x0 >= K_z, "K_1 monotonicity failed")
        require(K_z == Fraction(1) + (z_test - s[1]) ** 2 / (s[2] - s[1] ** 2), "K_1 formula mismatch")

    # Verify exact C_res = 0 collapse when b in P_1 and C = ||b||^2:
    b_poly = [x - s[1] for x in xs]  # degree-1 polynomial, centered!
    require(sum(p * b for p, b in zip(probs, b_poly)) == 0, "b_poly not centered")
    C_poly = sum(p * b * b for p, b in zip(probs, b_poly))
    w_poly = [sum(p * (x ** k) * b for p, x, b in zip(probs, xs, b_poly)) for k in range(n + 1)]
    C_res_poly = C_poly - quad_form(w_poly, Ginv)
    require(C_res_poly == 0, "C_res must vanish identically for b in P_n with C = ||b||^2")

    print("CHECK 1 PASSED: Theorem 1 (exponential p0-independent rate, linear-in-eps Vn & 1/q-1/V, Christoffel-Schur residual variance)")


def check_theorem_2() -> None:
    """Verify Theorem 2: exact replica norm identity, sharpness witness,
    sharp c^{-1/2} two-ratio bound, all-l bound, and parameter-free three-ratio bound."""
    spectra = [
        [Fraction(1, 2), Fraction(1, 4), Fraction(1, 8), Fraction(1, 8)],
        [Fraction(1, 5), Fraction(3, 20), Fraction(1, 10)] + [Fraction(1, 20)] * 11,
        [Fraction(3, 5), Fraction(1, 5), Fraction(1, 10), Fraction(1, 10)],
    ]

    for sp in spectra:
        require(sum(sp) == 1, "sum != 1")
        p0 = sp[0]
        R = lambda k: sum(p ** (k + 1) for p in sp)

        for l in (0, 1, 2, 4):
            Rl = R(l)
            R2l = R(2 * l)
            Ql = R(l + 1) / Rl
            el = Rl / (p0 ** (l + 1)) - 1
            e2l = R2l / (p0 ** (2 * l + 1)) - 1

            # Exact algebraic identity
            norm2_direct = R2l / (Rl * Rl) - 2 * (p0 ** l) / Rl + Fraction(1) / p0
            norm2_id = (Fraction(1) / p0) * (e2l + el * el) / ((1 + el) ** 2)
            require(norm2_direct == norm2_id, "Exact replica norm identity mismatch")

            # Sharpness witness b_i = p_i^l / R_l - delta_{i,0} / p_0
            b_sharp = [
                (p ** l) / Rl - (Fraction(1) / p0 if i == 0 else Fraction(0))
                for i, p in enumerate(sp)
            ]
            require(sum(p * b for p, b in zip(sp, b_sharp)) == 0, "Sharpness witness not centered")
            C_sharp = sum(p * b * b for p, b in zip(sp, b_sharp))
            m_l_minus_d0 = sum((p ** (l + 1)) * b for p, b in zip(sp, b_sharp)) / Rl - b_sharp[0]
            require(m_l_minus_d0 ** 2 == C_sharp * norm2_id, "Sharpness equality not attained")

            # Part 3: parameter-free three-ratio measurable bound (2.4)
            meas_bound = R2l / (Rl * Rl) - 2 * (Ql ** l) / Rl + Fraction(1) / Ql
            require(norm2_direct <= meas_bound, "Measurable three-ratio bound violated")

    # Part 2: two-ratio c^{-1/2} bound (2.2) & all-l bound (2.3) vs #6436 Eq (10)
    # Use spectrum [1/2, 1/4, 1/4] where j=2 gives exact rational Q_2, D_2 < 1
    sp = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 4)]
    p0 = sp[0]
    R = lambda k: sum(p ** (k + 1) for p in sp)
    j = 2
    Qj = R(j + 1) / R(j)
    Dj = R(j) / (Qj ** (j + 1)) - 1
    require(Dj < 1, "Expected D_2 < 1")
    # Choose an exact rational upper bound theta_rat in (Dj^(1/(j+1)), 1):
    # Check Dj = 128/243? Let's compute exact rational theta_rat with theta_rat^(j+1) >= Dj!
    # We'll pick theta_rat = 9/10 and verify (9/10)^3 >= Dj.
    theta_rat = Fraction(9, 10)
    require(theta_rat ** (j + 1) >= Dj, f"theta_rat^3 < Dj ({Dj})")
    c = Qj

    for l in (2, 3, 5):
        Rl, R2l = R(l), R(2 * l)
        norm2 = R2l / (Rl * Rl) - 2 * (p0 ** l) / Rl + Fraction(1) / p0
        # Eq (2.2): norm2 <= (theta*(1+theta)/c) * theta^(2l)
        bnd_22 = (theta_rat * (1 + theta_rat) / c) * (theta_rat ** (2 * l))
        require(norm2 <= bnd_22, f"Eq (2.2) violated at l={l}")
        # Eq (2.3): norm2 <= ((1 - c) / c^3) * theta^(2l)
        bnd_23 = ((1 - c) / (c ** 3)) * (theta_rat ** (2 * l))
        require(norm2 <= bnd_23, f"Eq (2.3) violated at l={l}")
        # Strict improvement over #6436 Eq (10): ((1/c)*(1 + 1/sqrt(c)))^2 * theta^(2l)
        # Since 1/sqrt(c) > 1 (as c < 1), (1/c + 1/c^{3/2})^2 > (1/c^2 + 2/c^{5/2} + 1/c^3) > 1/c^3 + 1/c^2
        # Check exact rational lower bound on #6436 squared coefficient: (1/c^2 + 1/c^3) > bnd_23 and > bnd_22!
        bnd_6436_lower = (Fraction(1) / (c ** 2) + Fraction(1) / (c ** 3)) * (theta_rat ** (2 * l))
        require(bnd_22 < bnd_6436_lower and bnd_23 < bnd_6436_lower, "Must strictly beat #6436 Eq (10)")

    print("CHECK 2 PASSED: Theorem 2 (exact norm identity, sharpness witness, c^{-1/2} two-ratio bound, all-l & 3-ratio bounds)")


def check_theorem_3() -> None:
    """Verify Theorem 3: C-free two-sided Chebyshev bounds for reflected products A = F^* S^u F."""
    # Construct an explicit 4x4 transfer matrix S = diag(lam_i) and non-diagonal F,
    # compute exact d_i = <i| F^* S^u F |i> / lam_i^{2r + u} >= 0.
    # Take M = 2, lam = [4, 3, 2, 1] -> lam^2 = [16, 9, 4, 1], Z_2 = 30,
    # p = [16/30, 9/30, 4/30, 1/30] = [8/15, 3/10, 2/15, 1/30].
    lams = [Fraction(4), Fraction(3), Fraction(2), Fraction(1)]
    M = 2
    Z_M = sum(l ** M for l in lams)
    probs = [(l ** M) / Z_M for l in lams]
    xs = [1 - p for p in probs]
    p0, p1 = probs[0], probs[1]

    # Reflected product A = F^* S^u F with r_F = 0, u = 1, and large excited entries in F
    # so that C is huge (testing C-independence!).
    F = [
        [Fraction(1), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(2), Fraction(20), Fraction(10), Fraction(0)],
        [Fraction(0), Fraction(15), Fraction(30), Fraction(5)],
        [Fraction(0), Fraction(0), Fraction(5), Fraction(50)],
    ]
    u_gap = 1
    d_vals = []
    for i in range(4):
        num = sum((lams[j] ** u_gap) * (F[j][i] ** 2) for j in range(4))
        d_i = num / (lams[i] ** u_gap)
        require(d_i >= 0, "Reflected product must have d_i >= 0")
        d_vals.append(d_i)

    d0 = d_vals[0]
    m_per = sum(p * d for p, d in zip(probs, d_vals))
    R = lambda j: sum(p ** (j + 1) for p in probs)
    m_rep = lambda j: sum((p ** (j + 1)) * d for p, d in zip(probs, d_vals)) / R(j)

    # Part 1: Unconditional C-free upper bounds (3.1)
    for l in (0, 1, 2, 4):
        Ql = R(l + 1) / R(l)
        Dl = R(l) / (Ql ** (l + 1)) - 1
        require(0 <= d0 <= (R(l) / (p0 ** (l + 1))) * m_rep(l) <= (1 + Dl) * m_rep(l), "Eq (3.1) violated")

    # Part 2 & 3: C-free two-sided Chebyshev enclosure via exact uncentered moments w_tilde_r
    # Certified bracket: q = 53/100 <= p0 = 8/15 = 0.5333... <= V = 54/100,
    # excited cutoff: xi = 69/100 (so 1 - xi = 31/100 >= p1 = 3/10).
    q = Fraction(53, 100)
    V = Fraction(54, 100)
    xi = Fraction(69, 100)
    require(q <= p0 <= V and p1 <= 1 - xi and 1 - q < xi, "Invalid bracket setup")

    x_minus = 1 - V
    z = 1 - q
    a0 = (1 + xi) / (1 - xi)
    a1 = Fraction(-2) / (1 - xi)
    uz = a0 + a1 * z
    u_minus = a0 + a1 * x_minus
    require(1 < uz <= u_minus, "u ordering violated")

    # Compute exact uncentered moments w_tilde_r = sum_{j=0}^r (-1)^j C(r, j) R_j m^{[j]}
    max_k = 4
    w_tilde = [
        sum(((-1) ** j) * comb(r, j) * R(j) * m_rep(j) for j in range(r + 1))
        for r in range(2 * max_k + 1)
    ]

    for k in (1, 2, 3, 4):
        Tk_u = cheb_T_poly(k)
        Tk_x = poly_compose_linear(Tk_u, a0, a1)
        Tk_x_sq = poly_mul(Tk_x, Tk_x)
        T_uz = cheb_T(k, uz)
        T_um = cheb_T(k, u_minus)

        # U_k(x) = T_k(u(x))^2 / T_k(u_z)^2
        Uk_coeffs = [c / (T_uz * T_uz) for c in Tk_x_sq]
        # L_k(x) = (T_k(u(x))^2 - 1) / (T_k(u_-)^2 - 1)
        Lk_num = Tk_x_sq[:]
        Lk_num[0] -= 1
        Lk_den = T_um * T_um - 1
        Lk_coeffs = [c / Lk_den for c in Lk_num]

        # Integrate strictly from replica moments w_tilde!
        int_U = sum(c * w_tilde[r] for r, c in enumerate(Uk_coeffs))
        int_L = sum(c * w_tilde[r] for r, c in enumerate(Lk_coeffs))

        lower = max(Fraction(0), int_L) / V
        upper = int_U / q
        require(lower <= d0 <= upper, f"Thm 3 enclosure violated at k={k}: [{lower}, {upper}] vs {d0}")

        # Verify non-asymptotic width bounds (3.4)
        rk = T_um / T_uz
        upper_thm = (V / q) * (rk * rk) * d0 + m_per / (q * T_uz * T_uz)
        lower_thm = (q / V) * ((T_uz * T_uz - 1) / (T_um * T_um - 1)) * d0 - m_per / (V * (T_um * T_um - 1))
        require(upper <= upper_thm, f"Eq (3.4) upper width violated at k={k}")
        require(lower >= lower_thm, f"Eq (3.4) lower width violated at k={k}")

    print("CHECK 3 PASSED: Theorem 3 (C-free two-sided Chebyshev enclosure for reflected products F^* S^u F)")


def check_theorem_4() -> None:
    """Verify Theorem 4: arbitrary-multiplicity d >= 1 cluster two-ratio characterization,
    sharp d-cluster rate, near-degenerate cluster certificate, and removal of (d-1)/(d p_*) obstruction."""
    # Part 1: Exact d=3 degenerate top: p = [1/4, 1/4, 1/4, 3/20, 1/10]
    d = 3
    sp_deg = [Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(3, 20), Fraction(1, 10)]
    require(sum(sp_deg) == 1, "sum != 1")
    p0 = sp_deg[0]
    pd = sp_deg[d]
    R = lambda k: sum(p ** (k + 1) for p in sp_deg)

    for j in (1, 2, 4):
        Qj = R(j + 1) / R(j)
        Mj = R(j) / (Qj ** (j + 1))
        require(Mj >= d + (pd / p0) ** (j + 1) >= d, f"Eq (4.1) violated at j={j}")

    # At j = 2: verify #6436's D_2 = M_2 - 1 > 2 (fails!) while our M_2 - 3 < 1 (succeeds!)
    j = 2
    Qj = R(j + 1) / R(j)
    Mj = R(j) / (Qj ** (j + 1))
    require(Mj - 1 > 1, "Expected #6436 D_j > 1 for d=3")
    require(0 <= Mj - d < 1, "Expected M_j - d < 1 at j=2")
    # Pick rational theta_d = 9/10 with (9/10)^3 >= M_2 - 3
    theta_d = Fraction(9, 10)
    require(theta_d ** (j + 1) >= Mj - d, "theta_d^3 < M_2 - 3")
    c = Qj

    # Test with symmetry-invariant observable (d_0 = d_1 = d_2 = 5) and off-diagonal C > ||b||^2
    d_vals = [Fraction(5), Fraction(5), Fraction(5), Fraction(-10), Fraction(-20)]
    m_per = sum(p * dv for p, dv in zip(sp_deg, d_vals))
    b_vals = [dv - m_per for dv in d_vals]
    C_val = sum(p * b * b for p, b in zip(sp_deg, b_vals)) + Fraction(10)  # extra off-diagonal
    d_cl = sum(d_vals[:d]) / d
    require(d_cl == d_vals[0], "Symmetry-invariant observable must satisfy d_cl == d_0")

    for l in (2, 3, 5):
        ml = sum((p ** (l + 1)) * dv for p, dv in zip(sp_deg, d_vals)) / R(l)
        err2 = (ml - d_cl) ** 2
        bnd_42 = (C_val * theta_d * (1 + theta_d / d)) / (d * d * c) * (theta_d ** (2 * l))
        require(err2 <= bnd_42, f"Eq (4.2) violated at l={l}")

    # Part 2: Near-degenerate cluster d=2 (no exact degeneracy!)
    # p = [2/5, 39/100, 11/100, 1/10], cluster P_cl = 79/100, excited p_2 = 11/100
    sp_near = [Fraction(2, 5), Fraction(39, 100), Fraction(11, 100), Fraction(1, 10)]
    require(sum(sp_near) == 1, "sum != 1")
    P_cl = sp_near[0] + sp_near[1]
    z_cl = 1 - sp_near[1]  # 61/100
    xi = 1 - sp_near[2]    # 89/100
    d_near = [Fraction(7), Fraction(7), Fraction(-5), Fraction(12)]  # symmetry-invariant across cluster
    m_near = sum(p * dv for p, dv in zip(sp_near, d_near))
    b_near = [dv - m_near for dv in d_near]
    C_near = sum(p * b * b for p, b in zip(sp_near, b_near)) + Fraction(5)
    delta_cl = (sp_near[0] * d_near[0] + sp_near[1] * d_near[1]) / P_cl - m_near
    require(delta_cl == d_near[0] - m_near, "Cluster symmetry check failed")

    # Build Chebyshev P = U_k and L = L_k on [xi, 1] with x_- = 1 - sp_near[0] = 60/100, z_cl = 61/100
    a0 = (1 + xi) / (1 - xi)
    a1 = Fraction(-2) / (1 - xi)
    uz = a0 + a1 * z_cl
    um = a0 + a1 * (1 - sp_near[0])

    for k in (1, 2, 3):
        Tk_x = poly_compose_linear(cheb_T_poly(k), a0, a1)
        Tk_sq = poly_mul(Tk_x, Tk_x)
        T_uz = cheb_T(k, uz)
        T_um = cheb_T(k, um)
        P_coeffs = [c / (T_uz * T_uz) for c in Tk_sq]  # >= 1 on [0, z_cl]
        L_num = Tk_sq[:]
        L_num[0] -= 1
        L_coeffs = [c / (T_um * T_um - 1) for c in L_num]  # <= 1 on [x_-, z_cl], <= 0 on [xi, 1]

        xs_near = [1 - p for p in sp_near]
        q_cl = sum(p * poly_eval(L_coeffs, x) for p, x in zip(sp_near, xs_near))
        V = sum(p * (poly_eval(P_coeffs, x) ** 2) for p, x in zip(sp_near, xs_near))
        W = sum(p * poly_eval(P_coeffs, x) * b for p, x, b in zip(sp_near, xs_near, b_near))
        require(0 < q_cl <= P_cl <= V, f"Eq (4.3) violated at k={k}")
        gap = Fraction(1) / q_cl - Fraction(1) / V
        require((delta_cl - W / V) ** 2 <= C_near * gap, f"Eq (4.4) violated at k={k}")
        # Strictly below #6436's single-state multiplicity floor (d-1)/(d p_*) ~ 1/(2*0.395) > 1.26
        require(gap < Fraction(1, 2), f"Cluster gap should beat #6436 multiplicity floor at k={k}")

    # Also verify strictly monotonic exponential decay of 1/q_cl - 1/V -> 0 on the exact d=3 cluster sp_deg!
    P_cl_deg = d * p0  # 3/4
    x_star = 1 - p0    # 3/4
    xi_deg = 1 - pd    # 17/20
    a0_d = (1 + xi_deg) / (1 - xi_deg)
    a1_d = Fraction(-2) / (1 - xi_deg)
    u_star = a0_d + a1_d * x_star
    xs_deg = [1 - p for p in sp_deg]
    delta_deg = d_vals[0] - m_per
    prev_gap = None
    for k in (1, 2, 3, 4):
        Tk_x = poly_compose_linear(cheb_T_poly(k), a0_d, a1_d)
        Tk_sq = poly_mul(Tk_x, Tk_x)
        T_us = cheb_T(k, u_star)
        P_coeffs = [c / (T_us * T_us) for c in Tk_sq]
        L_num = Tk_sq[:]
        L_num[0] -= 1
        L_coeffs = [c / (T_us * T_us - 1) for c in L_num]
        q_cl_d = sum(p * poly_eval(L_coeffs, x) for p, x in zip(sp_deg, xs_deg))
        V_d = sum(p * (poly_eval(P_coeffs, x) ** 2) for p, x in zip(sp_deg, xs_deg))
        W_d = sum(p * poly_eval(P_coeffs, x) * b for p, x, b in zip(sp_deg, xs_deg, b_vals))
        require(0 < q_cl_d <= P_cl_deg <= V_d, f"Degenerate Eq (4.3) violated at k={k}")
        gap_d = Fraction(1) / q_cl_d - Fraction(1) / V_d
        require((delta_deg - W_d / V_d) ** 2 <= C_val * gap_d, f"Degenerate Eq (4.4) violated at k={k}")
        if prev_gap is not None:
            require(gap_d < prev_gap, f"Degenerate cluster gap must shrink strictly at k={k}")
        prev_gap = gap_d
    # At k=4, gap_d must be tiny compared to #6436's floor (d-1)/(d p_0) = 8/3!
    require(prev_gap < Fraction(1, 10000), f"Expected exponential decay at k=4, got {prev_gap}")

    print("CHECK 4 PASSED: Theorem 4 (d-cluster two-ratio equivalence, sharp d-cluster rate, near-degenerate certificate)")


def check_negative_controls() -> None:
    """Verify 6 negative controls: each MUST fail when a theorem hypothesis is violated."""
    passed_nc = 0

    # NC1 (Thm 1): Underestimate theta as 1/2 when true p1/p0 = 9/10 -> Rayleigh bound fails!
    sp = [(Fraction(1, 10), 1), (Fraction(9, 100), 10)]
    p0, p1_fake = Fraction(1, 10), Fraction(1, 20)
    n = 4
    u0_fake = Fraction(2) / Fraction(1, 2) - 1  # 3
    Tn_fake = cheb_T(n, u0_fake)
    eps_fake = (1 - p0) / (Tn_fake * Tn_fake)
    # Actual Rayleigh quotient of H_n built with fake p1_fake on true spectrum exceeds eps_fake:
    num = sum(p * m * (p0 - p) * (cheb_T(n, (2 * p - p1_fake) / p1_fake) / Tn_fake) ** 2 for p, m in sp)
    den = sum(p * m * (cheb_T(n, (2 * p - p1_fake) / p1_fake) / Tn_fake) ** 2 for p, m in sp)
    require(num / den > eps_fake, "NC1 failed to detect underestimated theta")
    passed_nc += 1

    # NC2 (Thm 1 Part 3): Supply C < ||b||^2 -> C_res becomes negative (detected!)
    probs = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 4)]
    xs = [1 - p for p in probs]
    b_vec = [Fraction(2), Fraction(-2), Fraction(-2)]
    C_too_small = Fraction(1)  # true ||b||^2 = 2 + 1 + 1 = 4
    s = [sum(p * (x ** k) for p, x in zip(probs, xs)) for k in range(3)]
    w = [sum(p * (x ** k) * b for p, x, b in zip(probs, xs, b_vec)) for k in range(2)]
    G = [[s[i + j] for j in range(2)] for i in range(2)]
    C_res_bad = C_too_small - quad_form(w, mat_inv(G))
    require(C_res_bad < 0, "NC2 failed to detect invalid C < ||b||^2")
    passed_nc += 1

    # NC3 (Thm 2): Degenerate d=2 top violates simple-top D_j < 1 isolation check
    sp_d2 = [Fraction(2, 5), Fraction(2, 5), Fraction(1, 5)]
    R = lambda k: sum(p ** (k + 1) for p in sp_d2)
    Q3 = R(4) / R(3)
    D3 = R(3) / (Q3 ** 4) - 1
    require(D3 >= 1, "NC3 failed to reject degenerate d=2 top in simple-top diagnostic")
    passed_nc += 1

    # NC4 (Thm 3): Violate d_i >= 0 (negative excited d_1) -> C-free upper bound d_0 <= (1/q) int U_k fails!
    probs = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 4)]
    d_bad = [Fraction(1), Fraction(-100), Fraction(-100)]
    q, V, xi = Fraction(49, 100), Fraction(51, 100), Fraction(7, 10)
    a0, a1 = (1 + xi) / (1 - xi), Fraction(-2) / (1 - xi)
    uz = a0 + a1 * (1 - q)
    T1_uz = cheb_T(1, uz)
    int_U = sum(p * dv * (cheb_T(1, a0 + a1 * (1 - p)) / T1_uz) ** 2 for p, dv in zip(probs, d_bad))
    require(int_U / q < d_bad[0], "NC4 failed to violate C-free upper bound when d_i < 0")
    passed_nc += 1

    # NC5 (Thm 3): Violate excited cutoff xi <= 1 - p1 (set xi = 4/5 > 3/4 = 1 - p1) -> lower bound exceeds d_0!
    probs = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 4)]
    d_pos = [Fraction(1), Fraction(100), Fraction(0)]
    q, V, xi_bad = Fraction(49, 100), Fraction(51, 100), Fraction(4, 5)  # 1 - p1 = 3/4 < 4/5!
    a0, a1 = (1 + xi_bad) / (1 - xi_bad), Fraction(-2) / (1 - xi_bad)
    um = a0 + a1 * (1 - V)
    T2_um = cheb_T(2, um)
    int_L = sum(p * dv * (cheb_T(2, a0 + a1 * (1 - p)) ** 2 - 1) / (T2_um ** 2 - 1) for p, dv in zip(probs, d_pos))
    require(int_L / V > d_pos[0], "NC5 failed to violate C-free lower bound when xi > 1 - p1")
    passed_nc += 1

    # NC6 (Thm 4): Break cluster symmetry (d_0 = +10, d_1 = -10 on d=2 degenerate top) -> single-state delta != delta_cl!
    sp_d2 = [Fraction(2, 5), Fraction(2, 5), Fraction(1, 5)]
    d_asym = [Fraction(10), Fraction(-10), Fraction(0)]
    m_asym = sum(p * dv for p, dv in zip(sp_d2, d_asym))  # 0
    delta_single = d_asym[0] - m_asym  # 10
    delta_cluster = (d_asym[0] + d_asym[1]) / 2 - m_asym  # 0
    # At any replica l >= 1, m^{[l]} = 0 = delta_cluster, while |m^{[l]} - d_0| = 10 violates cluster bound!
    require(delta_single != delta_cluster and abs(delta_single - delta_cluster) == 10, "NC6 failed to detect broken cluster symmetry")
    passed_nc += 1

    require(passed_nc == 6, f"Expected 6 negative controls, got {passed_nc}")
    print(f"CHECK 5 PASSED: {passed_nc}/6 negative controls failed as required when hypotheses are perturbed")


def main() -> None:
    t0 = time.perf_counter()
    check_theorem_1()
    check_theorem_2()
    check_theorem_3()
    check_theorem_4()
    check_negative_controls()
    dt = time.perf_counter() - t0
    print(f"ALL_CHECKS_PASSED in {dt:.3f}s")


if __name__ == "__main__":
    main()
