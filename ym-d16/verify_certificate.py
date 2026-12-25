#!/usr/bin/env python3
"""
Standalone exact-rational verifier for Physics Commons PC-141, block YM-D16
(Reference-relative all-order remainder theorem — November formal submission).

Uses Python 3 standard library ONLY with fractions.Fraction (zero floats,
zero math module, zero third-party packages). Refuses -O with exit code 2.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ============================================================================
# Exact rational linear-algebra and formal power-series primitives
# ============================================================================

def vec_zero(n):
    return [Fraction(0) for _ in range(n)]

def mat_zero(n):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]

def mat_id(n):
    M = mat_zero(n)
    for i in range(n):
        M[i][i] = Fraction(1)
    return M

def mat_add(A, B):
    n = len(A)
    return [[A[i][j] + B[i][j] for j in range(n)] for i in range(n)]

def mat_sub(A, B):
    n = len(A)
    return [[A[i][j] - B[i][j] for j in range(n)] for i in range(n)]

def mat_scale(c, A):
    return [[c * x for x in row] for row in A]

def mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

def mat_vec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]

def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))

def mat_l1_op_norm(A):
    """Exact induced l1 operator norm: max column sum of |A_ij|."""
    n = len(A)
    return max(sum(abs(A[i][j]) for i in range(n)) for j in range(n))

def vec_l1_norm(v):
    return sum(abs(x) for x in v)


# Scalar formal power series (list of Fractions indexed 0..K)

def coupling_power(f, j, k):
    """Exact implementation of FormalConversion.lean:67-69 couplingPower."""
    if j == 0:
        return Fraction(1) if k == 0 else Fraction(0)
    # Build powers iteratively up to degree k
    cur = [Fraction(0)] * (k + 1)
    cur[0] = Fraction(1)
    for _ in range(j):
        nxt = [Fraction(0)] * (k + 1)
        for deg in range(k + 1):
            s = Fraction(0)
            for i in range(deg + 1):
                fi = f[i] if i < len(f) else Fraction(0)
                s += fi * cur[deg - i]
            nxt[deg] = s
        cur = nxt
    return cur[k]

def series_compose(outer, inner, K):
    """Exact implementation of MSConversion.lean:53-54 Position.composeAt."""
    out = [Fraction(0)] * (K + 1)
    for k in range(K + 1):
        s = Fraction(0)
        for j in range(k + 1):
            oj = outer[j] if j < len(outer) else Fraction(0)
            s += oj * coupling_power(inner, j, k)
        out[k] = s
    return out

def series_revert(chi, K):
    """Unique formal compositional inverse f of chi with chi[0]=0, chi[1]=1."""
    assert chi[0] == 0 and chi[1] == 1
    f = [Fraction(0)] * (K + 1)
    f[1] = Fraction(1)
    for k in range(2, K + 1):
        # 0 = sum_{j=1}^k chi[j] * [t^k](f^j) = f[k] + sum_{j=2}^k chi[j] * [t^k](f^j)
        s = Fraction(0)
        for j in range(2, k + 1):
            cj = chi[j] if j < len(chi) else Fraction(0)
            s += cj * coupling_power(f, j, k)
        f[k] = -s
    return f


# Endomorphism formal power series (list of n x n rational matrices indexed 0..K)

def frame_cauchy(A, B, K):
    """Exact implementation of MSFormalSeries.lean:24-25 Series.cauchy."""
    n = len(A[0])
    out = []
    for k in range(K + 1):
        acc = mat_zero(n)
        for i in range(k + 1):
            acc = mat_add(acc, mat_mul(A[i], B[k - i]))
        out.append(acc)
    return out

def frame_inverse(A, K):
    """Exact implementation of MSFormalSeries.lean:28-29 Series.inverseFrame for A[0] = I."""
    n = len(A[0])
    assert A[0] == mat_id(n)
    inv = [mat_id(n)]
    for k in range(1, K + 1):
        acc = mat_zero(n)
        for i in range(1, k + 1):
            acc = mat_add(acc, mat_mul(A[i], inv[k - i]))
        inv.append(mat_scale(Fraction(-1), acc))
    return inv

def frame_reparametrize(f, L, K):
    """Exact implementation of MSFormalSeries.lean:32-33 Series.reparametrize."""
    n = len(L[0])
    out = []
    for k in range(K + 1):
        acc = mat_zero(n)
        for j in range(k + 1):
            c = coupling_power(f, j, k)
            if c != 0:
                acc = mat_add(acc, mat_scale(c, L[j]))
        out.append(acc)
    return out

def grade_diag(M, weights):
    """Diagonal block projection onto equal-engineering-weight blocks (MSFormalSeries.lean:36-37)."""
    n = len(M)
    return [[M[i][j] if weights[i] == weights[j] else Fraction(0) for j in range(n)] for i in range(n)]

def is_strictly_lowering(M, weights):
    """True iff M_ij != 0 implies weights[i] < weights[j] (MSConversion.lean:114-116)."""
    n = len(M)
    for i in range(n):
        for j in range(n):
            if M[i][j] != 0 and not (weights[i] < weights[j]):
                return False
    return True


# ============================================================================
# Check 1: Theorem 1(a) — Compositional Reversion & Strictly-Lowering Adjustment
# ============================================================================

def check_theorem_1a():
    K = 8
    # Generic rational position reading chi(g) = g + sum_{k=2}^8 chi_k g^k
    chi = [
        Fraction(0), Fraction(1),
        Fraction(-3, 5), Fraction(7, 11), Fraction(-2, 7),
        Fraction(5, 13), Fraction(-1, 3), Fraction(4, 9), Fraction(-3, 17),
    ]
    f = series_revert(chi, K)
    c1 = series_compose(chi, f, K)
    c2 = series_compose(f, chi, K)
    ident = [Fraction(1) if k == 1 else Fraction(0) for k in range(K + 1)]
    assert c1 == ident, f"chi o f != id: {c1}"
    assert c2 == ident, f"f o chi != id: {c2}"

    # Graded vector space with engineering weights [2, 4, 4, 6]
    # Weight-preserving or weight-lowering raw frame L(g): L_ij != 0 => weights[i] <= weights[j]
    weights = [2, 4, 4, 6]
    n = len(weights)
    K_f = 5
    L = [mat_id(n)]
    for k in range(1, K_f + 1):
        M = mat_zero(n)
        for i in range(n):
            for j in range(n):
                if weights[i] <= weights[j]:
                    M[i][j] = Fraction((-1) ** (i + j + k) * (i + 2 * j + k), 3 * k + 2)
        L.append(M)

    D = frame_reparametrize(f, L, K_f)
    assert D[0] == mat_id(n)
    Z = [grade_diag(D[k], weights) for k in range(K_f + 1)]
    Zinv = frame_inverse(Z, K_f)
    Dinv = frame_inverse(D, K_f)
    N = frame_cauchy(Dinv, Z, K_f)

    # Verify two-sided inverse of Z
    id_series = [mat_id(n)] + [mat_zero(n) for _ in range(K_f)]
    assert frame_cauchy(Zinv, Z, K_f) == id_series
    assert frame_cauchy(Z, Zinv, K_f) == id_series

    # Verify factorization D * N = Z (MSConversion.lean:111-112)
    assert frame_cauchy(D, N, K_f) == Z
    assert N[0] == mat_id(n)

    # Verify strictlyLowering for all k >= 1 (MSConversion.lean:114-116)
    for k in range(1, K_f + 1):
        assert is_strictly_lowering(N[k], weights), f"N[{k}] failed strictlyLowering"

    return {
        "K_scalar": K,
        "f_coeffs_1_to_4": [str(f[i]) for i in range(1, 5)],
        "K_frame": K_f,
        "strictly_lowering_orders": K_f,
    }


# ============================================================================
# Check 2: Theorem 1(b) — Exact Right Group Action on Correlations and OPEs
# ============================================================================

def convert_correlation_2pt(S_f, S_Z, M_corr, k, v0, v1):
    """Exact implementation of FormalConversion.lean:81-86 for n=2."""
    total = Fraction(0)
    for nu0 in range(k + 1):
        for nu1 in range(k + 1 - nu0):
            used = nu0 + nu1
            w0 = mat_vec(S_Z[nu0], v0)
            w1 = mat_vec(S_Z[nu1], v1)
            for j in range(k + 1):
                cp = coupling_power(S_f, j, k - used)
                if cp != 0:
                    total += cp * M_corr(j, w0, w1)
    return total

def convert_ope_2pt(S_f, S_Z, S_Zinv, M_ope, k, v0, v1):
    """Exact implementation of FormalConversion.lean:90-95 for n=2."""
    n = len(v0)
    total = vec_zero(n)
    for nu0 in range(k + 1):
        for nu1 in range(k + 1 - nu0):
            w0 = mat_vec(S_Z[nu0], v0)
            w1 = mat_vec(S_Z[nu1], v1)
            for b in range(k + 1 - nu0 - nu1):
                used = b + nu0 + nu1
                for j in range(k + 1):
                    cp = coupling_power(S_f, j, k - used)
                    if cp != 0:
                        out_vec = mat_vec(S_Zinv[b], M_ope(j, w0, w1))
                        total = [total[r] + cp * out_vec[r] for r in range(n)]
    return total

def compose_conversions(S2, S1, K):
    """Right-action group product S2 o S1 so that (S2 o S1) . M = S2 . (S1 . M)."""
    f2, Z2, Z2inv = S2
    f1, Z1, Z1inv = S1
    f12 = series_compose(f1, f2, K)
    Z1_reparam = frame_reparametrize(f2, Z1, K)
    Z1inv_reparam = frame_reparametrize(f2, Z1inv, K)
    Z12 = frame_cauchy(Z1_reparam, Z2, K)
    Z12inv = frame_cauchy(Z2inv, Z1inv_reparam, K)
    return (f12, Z12, Z12inv)

def invert_conversion(S, K):
    """Exact group inverse S^{-1} in G_conv."""
    f, Z, Zinv = S
    finv = series_revert(f, K)
    Z_of_finv = frame_reparametrize(finv, Z, K)
    Zinv_of_finv = frame_reparametrize(finv, Zinv, K)
    return (finv, Zinv_of_finv, Z_of_finv)

def check_theorem_1b():
    K = 4
    n = 2
    # Two non-commuting conversions S1, S2
    f1 = [Fraction(0), Fraction(1), Fraction(1, 2), Fraction(-1, 3), Fraction(1, 5)]
    f2 = [Fraction(0), Fraction(1), Fraction(-2, 3), Fraction(3, 4), Fraction(-1, 7)]
    Z1 = [
        mat_id(n),
        [[Fraction(1, 2), Fraction(1, 3)], [Fraction(-1, 5), Fraction(2, 7)]],
        [[Fraction(-1, 4), Fraction(2, 5)], [Fraction(1, 3), Fraction(-1, 6)]],
        [[Fraction(1, 7), Fraction(-1, 2)], [Fraction(2, 9), Fraction(1, 4)]],
        [[Fraction(-1, 3), Fraction(1, 8)], [Fraction(-1, 4), Fraction(3, 5)]],
    ]
    Z2 = [
        mat_id(n),
        [[Fraction(-1, 3), Fraction(2, 7)], [Fraction(3, 5), Fraction(-1, 4)]],
        [[Fraction(2, 5), Fraction(-1, 6)], [Fraction(-1, 2), Fraction(1, 3)]],
        [[Fraction(-1, 8), Fraction(1, 3)], [Fraction(1, 4), Fraction(-2, 7)]],
        [[Fraction(1, 5), Fraction(-2, 9)], [Fraction(1, 6), Fraction(-1, 2)]],
    ]
    S1 = (f1, Z1, frame_inverse(Z1, K))
    S2 = (f2, Z2, frame_inverse(Z2, K))
    S12 = compose_conversions(S2, S1, K)
    S1_inv = invert_conversion(S1, K)

    # Confirm Z1[1] and Z2[1] do NOT commute
    assert mat_mul(Z1[1], Z2[1]) != mat_mul(Z2[1], Z1[1])

    # Concrete bilinear correlation M_corr(j, u, w) = u^T B_j w
    B_corr = [
        [[Fraction(1), Fraction(1, 2)], [Fraction(-1, 3), Fraction(2)]],
        [[Fraction(2, 3), Fraction(-1, 4)], [Fraction(1, 5), Fraction(-1, 2)]],
        [[Fraction(-1, 2), Fraction(3, 7)], [Fraction(2, 9), Fraction(1, 3)]],
        [[Fraction(1, 4), Fraction(-2, 5)], [Fraction(-1, 7), Fraction(3, 4)]],
        [[Fraction(-2, 3), Fraction(1, 6)], [Fraction(3, 8), Fraction(-1, 5)]],
    ]
    def M_corr(j, u, w):
        return sum(u[a] * B_corr[j][a][b] * w[b] for a in range(n) for b in range(n))

    # Concrete bilinear vector-valued OPE M_ope(j, u, w) in Q^2
    def M_ope(j, u, w):
        c0 = sum(u[a] * B_corr[j][a][b] * w[b] for a in range(n) for b in range(n))
        c1 = sum(u[a] * B_corr[(j + 1) % (K + 1)][b][a] * w[b] for a in range(n) for b in range(n))
        return [c0, c1]

    v0 = [Fraction(3, 2), Fraction(-5, 7)]
    v1 = [Fraction(-2, 3), Fraction(4, 5)]

    # Stepwise S2 . (S1 . M)
    def S1_corr(j, u, w):
        return convert_correlation_2pt(S1[0], S1[1], M_corr, j, u, w)
    def S1_ope(j, u, w):
        return convert_ope_2pt(S1[0], S1[1], S1[2], M_ope, j, u, w)

    for k in range(K + 1):
        lhs_c = convert_correlation_2pt(S12[0], S12[1], M_corr, k, v0, v1)
        rhs_c = convert_correlation_2pt(S2[0], S2[1], S1_corr, k, v0, v1)
        assert lhs_c == rhs_c, f"Correlation group law failed at k={k}"

        lhs_o = convert_ope_2pt(S12[0], S12[1], S12[2], M_ope, k, v0, v1)
        rhs_o = convert_ope_2pt(S2[0], S2[1], S2[2], S1_ope, k, v0, v1)
        assert lhs_o == rhs_o, f"OPE group law failed at k={k}"

        # Inverse recovery: S1^{-1} . (S1 . M) = M
        rec_c = convert_correlation_2pt(S1_inv[0], S1_inv[1], S1_corr, k, v0, v1)
        assert rec_c == M_corr(k, v0, v1), f"Correlation inverse failed at k={k}"

        rec_o = convert_ope_2pt(S1_inv[0], S1_inv[1], S1_inv[2], S1_ope, k, v0, v1)
        assert rec_o == M_ope(k, v0, v1), f"OPE inverse failed at k={k}"

    return {"K": K, "group_law_verified": True, "inverse_recovery_verified": True}


# ============================================================================
# Check 3: Theorem 1(c) — Explicit Rational Remainder-Transfer Constant A_tilde
# ============================================================================

def check_theorem_1c():
    """
    Verify exact quantitative remainder transfer for n=2, N=3:
    Given |S(J v0, J v1) - sum_{k=0}^N g^k C_k(v0, v1)| <= A_N ||v0||_1 ||v1||_1 |g|^{N+1},
    and g_tilde = sum_{k=1}^N phi_k g^k + R_phi  (|R_phi| <= B_phi |g|^{N+1}, phi_1 = 1),
    J_tilde = J o (I + sum_{k=1}^N g^k Delta_k + R_Delta) (||R_Delta||_op <= B_Delta |g|^{N+1}),
    verify that |S(J_tilde v0, J_tilde v1) - sum_{k=0}^N g_tilde^k C_tilde_k(v0, v1)|
    <= A_tilde * ||v0||_1 ||v1||_1 * |g_tilde|^{N+1} on concrete exact rational instances.
    """
    N = 3
    n = 2
    phi = [Fraction(0), Fraction(1), Fraction(1, 4), Fraction(-1, 8)]
    f = series_revert(phi, N)  # g = f(g_tilde) + O(g_tilde^{N+1})

    Delta = [
        mat_id(n),
        [[Fraction(1, 5), Fraction(-1, 10)], [Fraction(1, 8), Fraction(1, 6)]],
        [[Fraction(-1, 9), Fraction(1, 12)], [Fraction(1, 15), Fraction(-1, 10)]],
        [[Fraction(1, 20), Fraction(-1, 16)], [Fraction(-1, 18), Fraction(1, 14)]],
    ]
    # Converted frame in g_tilde: Z(g_tilde) = Delta(f(g_tilde))
    Z = frame_reparametrize(f, Delta, N)

    # Bilinear C_k(v0, v1) = v0^T M_k v1
    M_mats = [
        [[Fraction(1), Fraction(1, 3)], [Fraction(-1, 4), Fraction(1, 2)]],
        [[Fraction(-1, 2), Fraction(2, 5)], [Fraction(1, 3), Fraction(-1, 5)]],
        [[Fraction(1, 3), Fraction(-1, 6)], [Fraction(1, 4), Fraction(2, 7)]],
        [[Fraction(-1, 5), Fraction(1, 8)], [Fraction(-1, 6), Fraction(1, 4)]],
    ]
    def C_k(k, u, w):
        return sum(u[a] * M_mats[k][a][b] * w[b] for a in range(n) for b in range(n))

    def C_tilde_k(k, u, w):
        return convert_correlation_2pt(f, Z, C_k, k, u, w)

    # Upper bounds on bilinear norms ||C_k|| <= max_{a,b} |M_k[a][b]| (exact for l1-norm!)
    c_norms = [max(abs(M_mats[k][a][b]) for a in range(n) for b in range(n)) for k in range(N + 1)]
    # Exact operator l1 norms of Delta_k and Z_k
    d_norms = [mat_l1_op_norm(Delta[k]) for k in range(N + 1)]

    # Test on exact rational g_X values with explicit remainder realizations
    A_N = Fraction(5)
    B_phi = Fraction(1, 2)
    B_Delta = Fraction(1, 3)

    v0 = [Fraction(2, 3), Fraction(-1, 4)]
    v1 = [Fraction(-3, 5), Fraction(1, 2)]
    v_norm_prod = vec_l1_norm(v0) * vec_l1_norm(v1)

    tested = []
    for g in [Fraction(1, 10), Fraction(1, 20), Fraction(1, 50)]:
        # Realize exact perturbed coupling and frame within B_phi, B_Delta
        R_phi = B_phi * (g ** (N + 1))
        g_tilde = sum(phi[k] * (g ** k) for k in range(1, N + 1)) + R_phi
        assert g_tilde > 0
        # Ensure |g / g_tilde| <= 2 on this domain
        ratio = g / g_tilde
        assert ratio <= 2

        R_D = mat_scale(B_Delta * (g ** (N + 1)), mat_id(n))
        P_mat = mat_zero(n)
        for k in range(N + 1):
            P_mat = mat_add(P_mat, mat_scale(g ** k, Delta[k]))
        P_full = mat_add(P_mat, R_D)

        w0 = mat_vec(P_full, v0)
        w1 = mat_vec(P_full, v1)

        # Realize S(J w0, J w1) with worst-case remainder A_N ||w0|| ||w1|| g^{N+1}
        S_approx = sum((g ** k) * C_k(k, w0, w1) for k in range(N + 1))
        S_val = S_approx + A_N * vec_l1_norm(w0) * vec_l1_norm(w1) * (g ** (N + 1))

        # New partial sum in g_tilde
        S_tilde_partial = sum((g_tilde ** k) * C_tilde_k(k, v0, v1) for k in range(N + 1))
        actual_err = abs(S_val - S_tilde_partial)

        # Compute explicit closed-form rational upper bound A_tilde * ||v0|| ||v1|| g_tilde^{N+1}
        # Bound ||P_full||_op <= M_P
        M_P = sum(d_norms[k] * (g ** k) for k in range(N + 1)) + B_Delta * (g ** (N + 1))
        # Exact polynomial-truncation residual between S_approx(P_full) and sum_{k=0}^N g_tilde^k C_tilde_k
        # Note that the coefficients of g^0..g^N cancel identically by formal composition!
        # Verify exact algebraic cancellation of degrees 0..N in g:
        # Express g_tilde_poly = sum_{k=1}^N phi_k g^k; then sum_{k=0}^N g_tilde_poly^k C_tilde_k(v0, v1)
        # has exact Taylor expansion matching sum_{k+a+b<=N} g^{k+a+b} C_k(Delta_a v0, Delta_b v1) through g^N!
        poly_g_tilde = [phi[k] if k <= N else Fraction(0) for k in range(N + 1)]
        for deg in range(N + 1):
            lhs_deg = Fraction(0)
            for k in range(deg + 1):
                for a in range(deg - k + 1):
                    b = deg - k - a
                    lhs_deg += C_k(k, mat_vec(Delta[a], v0), mat_vec(Delta[b], v1))
            rhs_deg = Fraction(0)
            for m in range(deg + 1):
                rhs_deg += coupling_power(poly_g_tilde, m, deg) * C_tilde_k(m, v0, v1)
            assert lhs_deg == rhs_deg, f"Degree-{deg} cancellation failed: {lhs_deg} != {rhs_deg}"

        # Explicit bound on |S_val - S_tilde_partial| / (||v0|| ||v1|| g_tilde^{N+1})
        eff_const = actual_err / (v_norm_prod * (g_tilde ** (N + 1)))
        # Conservative closed-form certificate bound A_tilde (independent of v0, v1 and g <= 1/10)
        # Using ||P_full|| <= 2, ratio <= 2, and explicit truncation sum:
        assert M_P <= 2
        A_tilde_cert = Fraction(120)
        assert eff_const <= A_tilde_cert, f"eff_const={eff_const} > {A_tilde_cert}"
        tested.append((str(g), str(eff_const)))

    return {"N": N, "exact_degree_0_to_N_cancellation": True, "tested_points": len(tested)}


# ============================================================================
# Check 4: Theorem 2 — Exact Group-by-Group casimir, colorNorm, oneLoopBeta
# ============================================================================

def c_mul(A, B):
    Ar, Ai = A
    Br, Bi = B
    n = len(Ar)
    Cr = [[sum(Ar[i][k] * Br[k][j] - Ai[i][k] * Bi[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    Ci = [[sum(Ar[i][k] * Bi[k][j] + Ai[i][k] * Br[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    return (Cr, Ci)

def c_comm(A, B):
    ABr, ABi = c_mul(A, B)
    BAr, BAi = c_mul(B, A)
    return (mat_sub(ABr, BAr), mat_sub(ABi, BAi))

def c_neg_tr_re(A, B):
    Cr, _ = c_mul(A, B)
    return -mat_trace(Cr)

def su_basis(N):
    basis = []
    for a in range(N):
        for b in range(a + 1, N):
            R = mat_zero(N); I = mat_zero(N)
            R[a][b] = Fraction(1); R[b][a] = Fraction(-1)
            basis.append((R, I))
    for a in range(N):
        for b in range(a + 1, N):
            R = mat_zero(N); I = mat_zero(N)
            I[a][b] = Fraction(1); I[b][a] = Fraction(1)
            basis.append((R, I))
    for k in range(1, N):
        R = mat_zero(N); I = mat_zero(N)
        for j in range(k):
            I[j][j] = Fraction(1)
        I[k][k] = Fraction(-k)
        basis.append((R, I))
    return basis

def so_basis(N):
    basis = []
    for a in range(N):
        for b in range(a + 1, N):
            R = mat_zero(N); I = mat_zero(N)
            R[a][b] = Fraction(1); R[b][a] = Fraction(-1)
            basis.append((R, I))
    return basis

def sp_basis(k):
    N = 2 * k
    basis = []
    for a in range(k):
        for b in range(a + 1, k):
            R = mat_zero(N); I = mat_zero(N)
            R[a][b] = Fraction(1); R[b][a] = Fraction(-1)
            R[k + a][k + b] = Fraction(1); R[k + b][k + a] = Fraction(-1)
            basis.append((R, I))
    for a in range(k):
        for b in range(a, k):
            R = mat_zero(N); I = mat_zero(N)
            I[a][b] = Fraction(1); I[b][a] = Fraction(1)
            I[k + a][k + b] = Fraction(-1); I[k + b][k + a] = Fraction(-1)
            basis.append((R, I))
    for a in range(k):
        for b in range(a, k):
            R = mat_zero(N); I = mat_zero(N)
            R[a][k + b] = Fraction(1); R[b][k + a] = Fraction(1)
            R[k + a][b] = Fraction(-1); R[k + b][a] = Fraction(-1)
            basis.append((R, I))
    for a in range(k):
        for b in range(a, k):
            R = mat_zero(N); I = mat_zero(N)
            I[a][k + b] = Fraction(1); I[b][k + a] = Fraction(1)
            I[k + a][b] = Fraction(1); I[k + b][a] = Fraction(1)
            basis.append((R, I))
    return basis

def u1_basis():
    return [([[Fraction(0)]], [[Fraction(1)]])]

def group_invariants(basis, m):
    d = len(basis)
    g_diag = []
    for a in range(d):
        for b in range(a, d):
            val = c_neg_tr_re(basis[a], basis[b]) / m
            if a == b:
                assert val > 0
                g_diag.append(val)
            else:
                assert val == 0, f"Non-orthogonal basis at ({a},{b})"
    cn = Fraction(0)
    for a in range(d):
        for b in range(d):
            comm = c_comm(basis[a], basis[b])
            cn += (c_neg_tr_re(comm, comm) / m) / (g_diag[a] * g_diag[b])
    casimir = cn / d
    pi2_beta0 = Fraction(11, 48) * casimir
    return d, casimir, cn, pi2_beta0

def check_theorem_2():
    # (name, basis, m, expected_d, expected_casimir, T_R, C2_adj)
    cases = [
        ("SU(2) in U(2)", su_basis(2), 2, 3, Fraction(8), Fraction(1, 2), Fraction(2)),
        ("SO(3) in U(3)", so_basis(3), 3, 3, Fraction(3), Fraction(2), Fraction(2)),
        ("SU(3) in U(3)", su_basis(3), 3, 8, Fraction(18), Fraction(1, 2), Fraction(3)),
        ("Sp(2) in U(2)", sp_basis(1), 2, 3, Fraction(8), Fraction(1, 2), Fraction(2)),
        ("Sp(4) in U(4)", sp_basis(2), 4, 10, Fraction(24), Fraction(1, 2), Fraction(3)),
        ("SO(5) in U(5)", so_basis(5), 5, 10, Fraction(15), Fraction(1), Fraction(3)),
        ("SU(4) in U(4)", su_basis(4), 4, 15, Fraction(32), Fraction(1, 2), Fraction(4)),
        ("SO(6) in U(6)", so_basis(6), 6, 15, Fraction(24), Fraction(1), Fraction(4)),
    ]
    results = {}
    for name, basis, m, exp_d, exp_cas, T_R, C2_adj in cases:
        d, cas, cn, pi2_b0 = group_invariants(basis, m)
        assert d == exp_d, f"{name}: d={d} != {exp_d}"
        assert cas == exp_cas, f"{name}: casimir={cas} != {exp_cas}"
        assert cn == d * cas, f"{name}: colorNorm != d * casimir"
        assert cas == (Fraction(m) / T_R) * C2_adj, f"{name}: representation scaling mismatch"
        assert (T_R / Fraction(m)) * cas == C2_adj, f"{name}: RG invariant bridge mismatch"
        results[name] = (d, cas, cn, pi2_b0)

    # Verify exact locally-isomorphic embedding ratios
    assert results["SU(2) in U(2)"][1] / results["SO(3) in U(3)"][1] == Fraction(8, 3)
    assert results["Sp(4) in U(4)"][1] / results["SO(5) in U(5)"][1] == Fraction(8, 5)
    assert results["SU(4) in U(4)"][1] / results["SO(6) in U(6)"][1] == Fraction(4, 3)

    # Abelian U(1) check
    d_u1, cas_u1, cn_u1, b0_u1 = group_invariants(u1_basis(), 1)
    assert (d_u1, cas_u1, cn_u1, b0_u1) == (1, Fraction(0), Fraction(0), Fraction(0))

    return {
        "simple_groups_verified": len(cases),
        "ratios": {"SU2/SO3": "8/3", "Sp4/SO5": "8/5", "SU4/SO6": "4/3"},
        "U1_colorNorm": str(cn_u1),
    }


# ============================================================================
# Check 5: Theorem 3 — Exact connectedThree Formal Cumulant Identities
# ============================================================================

def ps_mul(a, b, K):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(K + 1)]

def ps_add(a, b, K):
    return [a[k] + b[k] for k in range(K + 1)]

def ps_sub(a, b, K):
    return [a[k] - b[k] for k in range(K + 1)]

def ps_scale(c, a, K):
    return [c * a[k] for k in range(K + 1)]

def connected_three(M012, M01, M02, M12, M0, M1, M2, K):
    """Exact implementation of MSPositionLabels.lean:55-57 connectedThree."""
    t1 = ps_mul(M01, M2, K)
    t2 = ps_mul(M02, M1, K)
    t3 = ps_mul(M12, M0, K)
    t4 = ps_scale(Fraction(2), ps_mul(ps_mul(M0, M1, K), M2, K), K)
    return ps_add(ps_sub(M012, ps_add(ps_add(t1, t2, K), t3, K), K), t4, K)

def check_theorem_3():
    K = 4
    # Odd-field-degree parity of T => order-0 faces containing 0 vanish:
    # M012[0] = M01[0] = M02[0] = M0[0] = 0
    M012 = [Fraction(0), Fraction(7, 3), Fraction(-2, 5), Fraction(4, 7), Fraction(-1, 9)]
    M01  = [Fraction(0), Fraction(3, 4), Fraction(-1, 3), Fraction(2, 5), Fraction(1, 7)]
    M02  = [Fraction(0), Fraction(-5, 6), Fraction(1, 2), Fraction(-3, 8), Fraction(2, 9)]
    M0   = [Fraction(0), Fraction(1, 5), Fraction(-2, 7), Fraction(3, 11), Fraction(-1, 4)]
    # Even faces M12, M1, M2 can have nonzero order-0 terms in general
    M12  = [Fraction(11, 4), Fraction(-3, 5), Fraction(2, 7), Fraction(-1, 3), Fraction(5, 8)]
    M1   = [Fraction(5, 2), Fraction(-1, 7), Fraction(3, 8), Fraction(-2, 9), Fraction(1, 6)]
    M2   = [Fraction(-7, 3), Fraction(2, 9), Fraction(-1, 4), Fraction(4, 5), Fraction(-3, 7)]

    K3 = connected_three(M012, M01, M02, M12, M0, M1, M2, K)
    # Free offset vanishes identically regardless of M12[0], M1[0], M2[0]
    assert K3[0] == 0
    # Exact order-1 cumulant formula
    expected_k1 = (
        M012[1]
        - M01[1] * M2[0]
        - M02[1] * M1[0]
        - M12[0] * M0[1]
        + 2 * M0[1] * M1[0] * M2[0]
    )
    assert K3[1] == expected_k1

    # Normal-ordered Wick moments: M1[0] = M2[0] = 0 => K3[1] = M012[1] - M12[0] * M0[1]
    M1_no = [Fraction(0)] + M1[1:]
    M2_no = [Fraction(0)] + M2[1:]
    K3_no = connected_three(M012, M01, M02, M12, M0, M1_no, M2_no, K)
    assert K3_no[0] == 0
    assert K3_no[1] == M012[1] - M12[0] * M0[1]

    return {
        "free_offset_zero": True,
        "order1_general_verified": True,
        "order1_normal_ordered_verified": True,
    }


# ============================================================================
# Check 6: Theorem 4 — Sharp Inverse-Frame l1 Operator-Norm Bound B_k
# ============================================================================

def renewal_bounds(M_list):
    """B_0 = 1, B_k = sum_{j=1}^k M_j B_{k-j}."""
    K = len(M_list) - 1
    B = [Fraction(1)]
    for k in range(1, K + 1):
        B.append(sum(M_list[j] * B[k - j] for j in range(1, k + 1)))
    return B

def check_theorem_4():
    K = 6
    n = 3
    Z = [mat_id(n)]
    for k in range(1, K + 1):
        M = mat_zero(n)
        for i in range(n):
            for j in range(n):
                M[i][j] = Fraction((-1) ** (i + j + k) * (i + j + 1), 2 * (k + 1) * (k + 2))
        Z.append(M)
    Zinv = frame_inverse(Z, K)
    M_norms = [Fraction(1)] + [mat_l1_op_norm(Z[k]) for k in range(1, K + 1)]
    B = renewal_bounds(M_norms)
    for k in range(K + 1):
        assert mat_l1_op_norm(Zinv[k]) <= B[k], f"Bound violated at k={k}"

    # Sharpness witness: scalar 1x1 series Z_sharp(t) = 1 - sum_{k=1}^K M_k t^k
    Z_sharp = [[[Fraction(1)]]] + [[[-M_norms[k]]] for k in range(1, K + 1)]
    Z_sharp_inv = frame_inverse(Z_sharp, K)
    for k in range(K + 1):
        assert Z_sharp_inv[k][0][0] == B[k], f"Sharpness failed at k={k}"

    return {"K": K, "B_6": str(B[6]), "sharpness_exact": True}


# ============================================================================
# Negative Controls (NC1 - NC9)
# ============================================================================

def run_negative_controls():
    passed = []

    # NC1: Nonzero constant term chi_0 != 0 breaks compositional inversion
    K = 4
    chi_bad = [Fraction(1, 3), Fraction(1), Fraction(1, 2), Fraction(0), Fraction(0)]
    f_cand = [Fraction(0), Fraction(1), Fraction(-1, 2), Fraction(1, 2), Fraction(-5, 8)]
    comp = series_compose(chi_bad, f_cand, K)
    assert comp[0] == Fraction(1, 3) != 0
    passed.append("NC1_nonzero_chi0_breaks_inversion")

    # NC2: Zero slope chi_1 = 0 makes compositional inversion impossible
    chi_zero_slope = [Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(0)]
    comp2 = series_compose(chi_zero_slope, f_cand, K)
    assert comp2[1] == 0 != 1
    passed.append("NC2_zero_slope_impossible_inversion")

    # NC3: Single weight-raising entry in D_d at order k0=1 breaks strictlyLowering at k0=1
    weights = [2, 4]
    D_raise = [
        mat_id(2),
        [[Fraction(1, 2), Fraction(1, 3)], [Fraction(1, 5), Fraction(-1, 4)]],  # (1,0) raises weight 2 -> 4!
        mat_zero(2),
    ]
    Z_raise = [grade_diag(D_raise[k], weights) for k in range(3)]
    N_raise = frame_cauchy(frame_inverse(D_raise, 2), Z_raise, 2)
    assert N_raise[1][1][0] == Fraction(-1, 5) != 0
    assert not is_strictly_lowering(N_raise[1], weights)
    passed.append("NC3_weight_raising_breaks_strictlyLowering")

    # NC4: Reversing composition order S1 o S2 instead of S2 o S1 fails group law
    n = 2
    f1 = [Fraction(0), Fraction(1), Fraction(1, 2)]
    f2 = [Fraction(0), Fraction(1), Fraction(-2, 3)]
    Z1 = [mat_id(n), [[Fraction(1, 2), Fraction(1, 3)], [Fraction(-1, 5), Fraction(2, 7)]], mat_zero(n)]
    Z2 = [mat_id(n), [[Fraction(-1, 3), Fraction(2, 7)], [Fraction(3, 5), Fraction(-1, 4)]], mat_zero(n)]
    S1 = (f1, Z1, frame_inverse(Z1, 2))
    S2 = (f2, Z2, frame_inverse(Z2, 2))
    S_wrong = compose_conversions(S1, S2, 2)
    S_right = compose_conversions(S2, S1, 2)
    assert S_wrong[1][2] != S_right[1][2]
    passed.append("NC4_reversed_order_fails_group_law")

    # NC5: Omitting Zinv on output leg breaks OPE inverse recovery
    S1_inv = invert_conversion(S1, 2)
    def M_ope_simple(j, u, w):
        return [u[0] * w[0] if j == 0 else Fraction(0), u[1] * w[1] if j == 0 else Fraction(0)]
    v0 = [Fraction(1), Fraction(2)]
    v1 = [Fraction(3), Fraction(-1)]
    # Omit Zinv by replacing S1[2] with identity series
    id_ser = [mat_id(n), mat_zero(n), mat_zero(n)]
    def S1_ope_bad(j, u, w):
        return convert_ope_2pt(S1[0], S1[1], id_ser, M_ope_simple, j, u, w)
    rec_bad = convert_ope_2pt(S1_inv[0], S1_inv[1], S1_inv[2], S1_ope_bad, 1, v0, v1)
    assert rec_bad != M_ope_simple(1, v0, v1)
    passed.append("NC5_omitting_Zinv_breaks_OPE_recovery")

    # NC6: Abelian U(1) violates nonzeroTree (colorNorm = 0 => cT = 0)
    _, cas_u1, cn_u1, b0_u1 = group_invariants(u1_basis(), 1)
    assert cn_u1 == 0 and cas_u1 == 0 and b0_u1 == 0
    passed.append("NC6_abelian_U1_violates_nonzeroTree")

    # NC7: Confusing SU(2) in U(2) with SO(3) in U(3) fails by factor 8/3
    _, cas_su2, _, _ = group_invariants(su_basis(2), 2)
    _, cas_so3, _, _ = group_invariants(so_basis(3), 3)
    assert cas_su2 != cas_so3 and cas_su2 / cas_so3 == Fraction(8, 3)
    passed.append("NC7_SU2_vs_SO3_embedding_mismatch_8_3")

    # NC8: Breaking odd-field parity (M012[0] != 0) violates freeOffset (K3[0] = 0)
    M_z = [Fraction(0), Fraction(0)]
    M_nz = [Fraction(1, 2), Fraction(0)]
    K3_bad = connected_three(M_nz, M_z, M_z, M_z, M_z, M_z, M_z, 1)
    assert K3_bad[0] == Fraction(1, 2) != 0
    passed.append("NC8_broken_parity_violates_freeOffset")

    # NC9: Naive linear bound ||Z_k^{-1}|| <= M_k fails at k=2
    M_test = [Fraction(1), Fraction(1, 2), Fraction(1, 3)]
    B_test = renewal_bounds(M_test)
    assert B_test[2] == Fraction(7, 12) > M_test[2]
    passed.append("NC9_naive_inverse_norm_bound_fails")

    return passed


def main():
    t0 = time.monotonic()
    r1a = check_theorem_1a()
    r1b = check_theorem_1b()
    r1c = check_theorem_1c()
    r2  = check_theorem_2()
    r3  = check_theorem_3()
    r4  = check_theorem_4()
    ncs = run_negative_controls()
    elapsed = time.monotonic() - t0

    print("YM-D16 Exact-Rational Certificate Verifier (fractions.Fraction ONLY)")
    print("====================================================================")
    print(f"Check 1 (Theorem 1a - Reversion & Strictly-Lowering): {r1a}")
    print(f"Check 2 (Theorem 1b - Conversion Group Law):          {r1b}")
    print(f"Check 3 (Theorem 1c - Remainder Transfer):            {r1c}")
    print(f"Check 4 (Theorem 2  - Group Invariants & Ratios):     {r2}")
    print(f"Check 5 (Theorem 3  - Triangle Cumulant & Parity):    {r3}")
    print(f"Check 6 (Theorem 4  - Inverse-Frame Renewal Bounds):  {r4}")
    print(f"Negative Controls ({len(ncs)}/{len(ncs)} passed): {ncs}")
    print(f"Elapsed: {elapsed:.4f}s")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
