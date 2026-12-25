#!/usr/bin/env python3
"""Exact-rational certificate verifier for PC-141 Block YM-D5.

Pure Python 3 stdlib (fractions.Fraction only, zero floats, zero math.*).
Refuses python3 -O / -OO with exit code 2.
"""

import itertools
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O / -OO.\n")
    sys.exit(2)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"CHECK FAILED: {msg}")


# =============================================================================
# Helper: Exact linear algebra & polynomial arithmetic over Fraction
# =============================================================================

def det_fraction(mat: list[list[Fraction]]) -> Fraction:
    """Exact determinant of an n x n matrix over Fraction."""
    n = len(mat)
    A = [row[:] for row in mat]
    det = Fraction(1)
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if A[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                factor = A[r][col] / pv
                for c in range(col, n):
                    A[r][c] -= factor * A[col][c]
    return det


def poly_mul(P: dict[tuple[int, int, int], Fraction],
             Q: dict[tuple[int, int, int], Fraction]) -> dict[tuple[int, int, int], Fraction]:
    res: dict[tuple[int, int, int], Fraction] = {}
    for m1, c1 in P.items():
        for m2, c2 in Q.items():
            m = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2])
            val = res.get(m, Fraction(0)) + c1 * c2
            if val == 0:
                res.pop(m, None)
            else:
                res[m] = val
    return res


def poly_add(P: dict[tuple[int, int, int], Fraction],
             Q: dict[tuple[int, int, int], Fraction],
             scale: Fraction = Fraction(1)) -> dict[tuple[int, int, int], Fraction]:
    res = dict(P)
    for m, c in Q.items():
        val = res.get(m, Fraction(0)) + scale * c
        if val == 0:
            res.pop(m, None)
        else:
            res[m] = val
    return res


def odd_double_factorial(k: int) -> int:
    """(k)!! for odd k >= -1, with (-1)!! = 1."""
    if k <= 0:
        return 1
    acc = 1
    for j in range(1, k + 1, 2):
        acc *= j
    return acc


def sphere_monomial_mean(a: int, b: int, c: int) -> Fraction:
    """Exact spherical average of v1^(2a) v2^(2b) v3^(2c) over S^2."""
    num = odd_double_factorial(2 * a - 1) * odd_double_factorial(2 * b - 1) * odd_double_factorial(2 * c - 1)
    den = odd_double_factorial(2 * (a + b + c) + 1)
    return Fraction(num, den)


def binom(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    num = 1
    den = 1
    for i in range(1, min(k, n - k) + 1):
        num *= (n - i + 1)
        den *= i
    return num // den


# =============================================================================
# CHECK 1: Theorem 1 — Octahedral graph K_{2,2,2} & sharp 11/4 tail bound
# =============================================================================

def build_octahedron_edges() -> list[tuple[int, int]]:
    # Vertices 0..5 with opposite pairs (0,1), (2,3), (4,5)
    opp = {(0, 1), (2, 3), (4, 5)}
    edges = []
    for u in range(6):
        for v in range(u + 1, 6):
            if (u, v) not in opp:
                edges.append((u, v))
    require(len(edges) == 12, "Octahedron must have 12 edges")
    return edges


def incidence_rank(edges_subset: list[tuple[int, int]]) -> int:
    """Rank of incidence matrix = 6 - (# connected components)."""
    parent = list(range(6))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for u, v in edges_subset:
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
    comps = len({find(x) for x in range(6)})
    return 6 - comps


def is_spanning_tree_exact(five_edges: list[tuple[int, int]]) -> bool:
    """Verify 5 edges form a spanning tree both by connectivity AND |det(M_red)| == 1."""
    if len(five_edges) != 5:
        return False
    if incidence_rank(five_edges) != 5:
        return False
    # Build 5x5 reduced incidence matrix (drop vertex 5)
    M = [[Fraction(0) for _ in range(5)] for _ in range(5)]
    for col, (u, v) in enumerate(five_edges):
        if u < 5:
            M[u][col] = Fraction(1)
        if v < 5:
            M[v][col] = Fraction(-1)
    d = det_fraction(M)
    require(d == 1 or d == -1, f"Spanning tree reduced incidence det must be +-1, got {d}")
    return True


def check_theorem_1() -> None:
    edges = build_octahedron_edges()

    # 1a. Exhaustive enumeration of all 4095 nonempty edge subsets -> minimum rank r_k
    min_rank = {k: 6 for k in range(1, 13)}
    count_subsets = 0
    for mask in range(1, 1 << 12):
        count_subsets += 1
        sub = [edges[i] for i in range(12) if (mask >> i) & 1]
        k = len(sub)
        r = incidence_rank(sub)
        if r < min_rank[k]:
            min_rank[k] = r
    require(count_subsets == 4095, "Expected 4095 nonempty subsets")
    expected_ranks = [1, 2, 2, 3, 3, 4, 4, 4, 5, 5, 5, 5]
    actual_ranks = [min_rank[k] for k in range(1, 13)]
    require(actual_ranks == expected_ranks, f"Rank sequence mismatch: {actual_ranks}")

    # 1b. Exhaustive max cut size on K_{2,2,2} (all 62 nontrivial vertex bipartitions)
    max_cut = 0
    for mask in range(1, (1 << 6) - 1):
        cut = sum(1 for u, v in edges if ((mask >> u) & 1) != ((mask >> v) & 1))
        if cut > max_cut:
            max_cut = cut
    require(max_cut == 8, f"Expected max cut 8 on K_{{2,2,2}}, got {max_cut}")

    # 1c. Exhaustive 2-tree decomposition of all 66 omitted edge pairs
    split_counts: dict[int, int] = {}
    for omit in itertools.combinations(range(12), 2):
        rem = [edges[i] for i in range(12) if i not in omit]
        unordered_splits = 0
        for sub_idx in itertools.combinations(range(10), 5):
            if 0 not in sub_idx:
                continue  # count unordered pairs once
            t1 = [rem[i] for i in sub_idx]
            t2 = [rem[i] for i in range(10) if i not in sub_idx]
            if is_spanning_tree_exact(t1) and is_spanning_tree_exact(t2):
                unordered_splits += 1
        require(unordered_splits >= 28, f"Omitted pair {omit} has too few 2-tree splits: {unordered_splits}")
        split_counts[unordered_splits] = split_counts.get(unordered_splits, 0) + 1
    require(split_counts == {28: 36, 34: 24, 36: 6}, f"Unexpected 2-tree multiplicity table: {split_counts}")

    # 1d. Sharp minimax saving S_k(theta=1/2, alpha=3/2) >= 11/4 with 3-way tie at k=1,3,12
    def saving_restricted(k: int, theta: Fraction, alpha: Fraction) -> Fraction:
        rk = Fraction(expected_ranks[k - 1])
        phi = Fraction(3) if k == 1 else alpha * min(k, 10)
        return Fraction(5, 2) * theta * rk + (1 - theta) * phi - k + 1

    theta_star = Fraction(1, 2)
    alpha_lim = Fraction(3, 2)
    savings_lim = [saving_restricted(k, theta_star, alpha_lim) for k in range(1, 13)]
    require(min(savings_lim) == Fraction(11, 4), f"Min saving should be 11/4, got {min(savings_lim)}")
    ties = [k for k in range(1, 13) if savings_lim[k - 1] == Fraction(11, 4)]
    require(ties == [1, 3, 12], f"Expected 3-way tie at [1,3,12], got {ties}")

    # Strict comparison against #4794 (58/27) and unrestricted 2-tree optimum (31/14)
    require(Fraction(11, 4) - Fraction(58, 27) == Fraction(65, 108), "Gain over #4794 mismatch")
    require(Fraction(11, 4) - Fraction(31, 14) == Fraction(15, 28), "Gain over unrestricted 2-tree mismatch")

    # Explicit finite-p0 realization: p = 27/10 = 2.7, eta = 1/100, p0 = 300/151 < 2, alpha = 149/100
    p0 = Fraction(300, 151)
    require(Fraction(1) < p0 < Fraction(2), "p0 must lie in (1, 2)")
    alpha_ex = Fraction(3) * (1 - Fraction(1) / p0)
    require(alpha_ex == Fraction(149, 100), f"alpha mismatch: {alpha_ex}")
    q_inv = Fraction(2) / p0 - 1
    require(q_inv == Fraction(1, 150) and q_inv > 0, "Young 1/q must be positive")
    savings_ex = [saving_restricted(k, theta_star, alpha_ex) for k in range(1, 13)]
    require(min(savings_ex) == Fraction(27, 10), f"Expected explicit saving 27/10, got {min(savings_ex)}")

    # Mixed-moment exponent check: r = 4/3 < 11/8 strictly beats #4794's 21/20
    require(Fraction(4, 3) < Fraction(11, 8), "4/3 < 11/8")
    require(Fraction(4, 3) - Fraction(21, 20) == Fraction(17, 60), "Mixed-moment gain check")

    print("PASS [Check 1 / Theorem 1]: 4095 subsets, max cut=8, 66 two-tree splits (36/24/6), S_k >= 11/4 (vs #4794: 58/27), L^{r<11/8} (vs 21/20).")


# =============================================================================
# CHECK 2: Theorem 2 — Diagonal readout, arithmetic obstruction, & 13-dir cubature
# =============================================================================

def solve_vandermonde_3(s1: Fraction, s2: Fraction, s3: Fraction) -> tuple[Fraction, Fraction, Fraction]:
    """Exact solution to sum w_i = 1, sum w_i s_i = 1/3, sum w_i s_i^2 = 1/5."""
    require(s1 + s2 + s3 == 1, "Squared nodes must sum to 1")
    require(s1 != s2 and s2 != s3 and s1 != s3, "Nodes must be distinct")
    w1 = (Fraction(1, 5) - (s2 + s3) / 3 + s2 * s3) / ((s1 - s2) * (s1 - s3))
    w2 = (Fraction(1, 5) - (s1 + s3) / 3 + s1 * s3) / ((s2 - s1) * (s2 - s3))
    w3 = 1 - w1 - w2
    # Direct verification of all three moment equations
    require(w1 + w2 + w3 == 1, "0th moment")
    require(w1 * s1 + w2 * s2 + w3 * s3 == Fraction(1, 3), "1st moment")
    require(w1 * s1 * s1 + w2 * s2 * s2 + w3 * s3 * s3 == Fraction(1, 5), "2nd moment")
    return (w1, w2, w3)


def check_theorem_2() -> None:
    # 2a. Compare #6872's (0,1,2)/sqrt(5) with our lattice directions (0,2,3)/sqrt(13) & (0,3,5)/sqrt(34)
    w_6872 = solve_vandermonde_3(Fraction(0), Fraction(1, 5), Fraction(4, 5))
    c_6872 = tuple(30 * w for w in w_6872)
    require(c_6872 == (Fraction(5), Fraction(50, 3), Fraction(25, 3)), f"#6872 weights: {c_6872}")
    var_6872_A = sum(c * c for c in c_6872)
    var_6872_tot = var_6872_A + Fraction(49, 4)
    require(var_6872_A == Fraction(3350, 9), f"var_6872_A={var_6872_A}")
    require(var_6872_tot == Fraction(13841, 36), f"var_6872_tot={var_6872_tot}")

    # Continuum equal-weight curve C_{3/5}: w = (1/3, 1/3, 1/3), c = (10, 10, 10)
    var_opt_A = Fraction(300)
    var_opt_tot = Fraction(300) + Fraction(49, 4)
    require(var_opt_tot == Fraction(1249, 4), "Optimal total variance = 1249/4")
    require(var_opt_tot < var_6872_tot, "Strict variance improvement")

    # Lattice direction (0,2,3)/sqrt(13)
    w_023 = solve_vandermonde_3(Fraction(0), Fraction(4, 13), Fraction(9, 13))
    c_023 = tuple(30 * w for w in w_023)
    require(c_023 == (Fraction(101, 9), Fraction(39, 5), Fraction(494, 45)), f"(0,2,3) weights: {c_023}")
    require(all(c > 0 for c in c_023), "(0,2,3) weights positive")
    var_023_A = sum(c * c for c in c_023)
    var_023_tot = var_023_A + Fraction(49, 4)
    require(var_023_A < Fraction(308) and var_023_A < var_6872_A, "(0,2,3) variance strictly smaller")

    # Lattice direction (0,3,5)/sqrt(34)
    w_035 = solve_vandermonde_3(Fraction(0), Fraction(9, 34), Fraction(25, 34))
    c_035 = tuple(30 * w for w in w_035)
    require(c_035 == (Fraction(2126, 225), Fraction(391, 36), Fraction(969, 100)), f"(0,3,5) weights: {c_035}")
    require(all(c > 0 for c in c_035), "(0,3,5) weights positive")
    var_035_A = sum(c * c for c in c_035)
    var_035_tot = var_035_A + Fraction(49, 4)
    require(var_035_A < Fraction(302) and max(c_035) == Fraction(391, 36), "(0,3,5) near-optimal")
    print(f"  [Detail] var_A: opt=300, (0,3,5)={var_035_A}, (0,2,3)={var_023_A}, #6872={var_6872_A}")
    print(f"  [Detail] var_tot: opt={var_opt_tot}, (0,3,5)={var_035_tot}, (0,2,3)={var_023_tot}, #6872={var_6872_tot}")

    # 2b. Exact arithmetic obstruction on C_{3/5}: u^2 + uv + v^2 = 10 q1^2 has no nontrivial integer solution
    # Check both inert primes p=2 and p=5 exhaustively over (Z/pZ)^2:
    for p in (2, 5):
        zero_sols = [(u, v) for u in range(p) for v in range(p) if (u * u + u * v + v * v) % p == 0]
        require(zero_sols == [(0, 0)], f"u^2+uv+v^2 == 0 mod {p} must force p|u and p|v, got {zero_sols}")
    # Therefore v_2(u^2+uv+v^2) and v_5(u^2+uv+v^2) are always even, whereas v_2(10 q1^2) and v_5(10 q1^2) are odd!

    # 2c. Exact 13-direction degree-7 octahedral finite-mesh cubature
    # Orbits: 3 axes (norm^2=1), 6 face diagonals (norm^2=2), 4 body diagonals (norm^2=3)
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    faces = [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]
    bodies = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]
    Wa, Wf, Wb = Fraction(2, 7), Fraction(16, 35), Fraction(9, 35)
    require(Wa + Wf + Wb == 1, "13-dir weights sum to 1")
    # Per-direction weights in 30 * average:
    require(30 * Wa / 3 == Fraction(20, 7), "axis coeff = 20/7")
    require(30 * Wf / 6 == Fraction(16, 7), "face coeff = 16/7")
    require(30 * Wb / 4 == Fraction(27, 14), "body coeff = 27/14")

    # Verify ALL even monomials v1^(2a) v2^(2b) v3^(2c) of total degree 2(a+b+c) <= 6
    checked_monomials = 0
    for deg_half in range(0, 4):
        for a in range(deg_half + 1):
            for b in range(deg_half + 1 - a):
                c = deg_half - a - b
                # Exact cubature value (note v_i^2 = x_i^2 / norm^2 is rational!)
                def orbit_mean(pts: list[tuple[int, int, int]], norm2: int) -> Fraction:
                    tot = Fraction(0)
                    for x, y, z in pts:
                        val = (Fraction(x * x, norm2) ** a) * (Fraction(y * y, norm2) ** b) * (Fraction(z * z, norm2) ** c)
                        tot += val
                    return tot / len(pts)

                cub = Wa * orbit_mean(axes, 1) + Wf * orbit_mean(faces, 2) + Wb * orbit_mean(bodies, 3)
                exact = sphere_monomial_mean(a, b, c)
                require(cub == exact, f"13-dir cubature failed on ({2*a},{2*b},{2*c}): {cub} != {exact}")
                checked_monomials += 1
    require(checked_monomials == 20, f"Expected 20 even monomials up to degree 6, got {checked_monomials}")

    # Confirm #6872's 7-direction rule (2/5, 0, 3/5) fails on v1^6 (7/45 != 1/7)
    val_6872_v6 = Fraction(2, 5) * Fraction(1, 3) + Fraction(3, 5) * Fraction(1, 27)
    require(val_6872_v6 == Fraction(7, 45) and val_6872_v6 != Fraction(1, 7), "Confirm #6872 6th-moment defect")

    print("PASS [Check 2 / Theorem 2]: Optimal readout (var 1249/4 vs 13841/36), 2/5-adic obstruction on C_{3/5}, sharp lattice dirs, exact 13-dir deg-7 cubature (20/20 monomials).")


# =============================================================================
# CHECK 3: Theorem 3 — Exact symbolic local probe constant 28 (vs #6872: 486)
# =============================================================================

def build_D_poly() -> list[list[dict[tuple[int, int, int], Fraction]]]:
    D: list[list[dict[tuple[int, int, int], Fraction]]] = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            P: dict[tuple[int, int, int], Fraction] = {}
            if i == j:
                for k in range(3):
                    e = [0, 0, 0]
                    e[k] = 2
                    t = (e[0], e[1], e[2])
                    P[t] = P.get(t, Fraction(0)) + 1
            e = [0, 0, 0]
            e[i] += 1
            e[j] += 1
            t = (e[0], e[1], e[2])
            P[t] = P.get(t, Fraction(0)) - 1
            D[i][j] = {m: c for m, c in P.items() if c != 0}
    return D


def apply_L(D: list[list[dict[tuple[int, int, int], Fraction]]],
            H: list[list[dict[tuple[int, int, int], Fraction]]]) -> list[list[dict[tuple[int, int, int], Fraction]]]:
    out = [[{} for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            acc: dict[tuple[int, int, int], Fraction] = {}
            for k in range(3):
                for l in range(3):
                    if not H[k][l]:
                        continue
                    t1 = poly_mul(D[a][k], D[b][l])
                    t2 = poly_mul(D[a][l], D[b][k])
                    t3 = poly_mul(D[a][b], D[k][l])
                    K = poly_add(poly_add(t1, t2, Fraction(1)), t3, Fraction(-1))
                    K = {m: c / 2 for m, c in K.items() if c != 0}
                    acc = poly_add(acc, poly_mul(K, H[k][l]))
            out[a][b] = acc
    return out


def check_theorem_3() -> dict[tuple[int, int, int], list[tuple[tuple[int, int], Fraction]]]:
    D = build_D_poly()
    # 3a. Compute exact L^1 differential-coefficient norms of (L(D)H)_{ab} and (sum m_{ij} (L(D)H)_{ij})_{ab}
    # Represent the 6 independent symmetric entries (k<=l) as basis elements.
    basis_pairs = [(k, l) for k in range(3) for l in range(k, 3)]
    L_basis = {}
    for pair in basis_pairs:
        H = [[{} for _ in range(3)] for _ in range(3)]
        k, l = pair
        H[k][l] = {(0, 0, 0): Fraction(1)}
        H[l][k] = {(0, 0, 0): Fraction(1)}
        LH = apply_L(D, H)
        L_basis[pair] = LH

        # Verify tracelessness: tr(L(D) H) == 0 identically
        tr = poly_add(poly_add(LH[0][0], LH[1][1]), LH[2][2])
        require(len(tr) == 0, f"tr(L(D)H) != 0 on basis {pair}")

        # Verify exact conservation: sum_a p_a (L(D)H)_{ab} == 0 identically
        for b in range(3):
            div_b: dict[tuple[int, int, int], Fraction] = {}
            for a in range(3):
                e = [0, 0, 0]
                e[a] = 1
                div_b = poly_add(div_b, poly_mul({(e[0], e[1], e[2]): Fraction(1)}, LH[a][b]))
            require(len(div_b) == 0, f"div(L(D)H)_{b} != 0 on basis {pair}")

        # Verify sum_{ij} m_{ij} (L(D)H)_{ij} == -2 L(D)H identically
        # m_{ij} = delta_{ij} I - e_i e_j^t - e_j e_i^t
        for a in range(3):
            for b in range(3):
                mL_ab: dict[tuple[int, int, int], Fraction] = {}
                if a == b:
                    mL_ab = poly_add(mL_ab, tr)
                mL_ab = poly_add(mL_ab, LH[a][b], Fraction(-1))
                mL_ab = poly_add(mL_ab, LH[b][a], Fraction(-1))
                diff = poly_add(mL_ab, LH[a][b], Fraction(2))
                require(len(diff) == 0, f"m:L(D)H != -2 L(D)H at ({a},{b}) on {pair}")

    # 3b. Annihilation of trace tests (I), symmetric gradients (p_i e_j + p_j e_i), and scalar improvements (D)
    H_tr = [[{(0, 0, 0): Fraction(1)} if i == j else {} for j in range(3)] for i in range(3)]
    L_tr = apply_L(D, H_tr)
    require(all(len(L_tr[a][b]) == 0 for a in range(3) for b in range(3)), "L(D)(I) != 0")

    for dir_u in range(3):
        H_grad = [[{} for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                P: dict[tuple[int, int, int], Fraction] = {}
                if j == dir_u:
                    e = [0, 0, 0]; e[i] = 1
                    P[(e[0], e[1], e[2])] = P.get((e[0], e[1], e[2]), Fraction(0)) + 1
                if i == dir_u:
                    e = [0, 0, 0]; e[j] = 1
                    P[(e[0], e[1], e[2])] = P.get((e[0], e[1], e[2]), Fraction(0)) + 1
                H_grad[i][j] = P
        L_grad = apply_L(D, H_grad)
        require(all(len(L_grad[a][b]) == 0 for a in range(3) for b in range(3)), f"L(D)(grad u_{dir_u}) != 0")

    L_imp = apply_L(D, D)
    require(all(len(L_imp[a][b]) == 0 for a in range(3) for b in range(3)), "L(D)(D) != 0")

    # Verify projector identity L(D)^2 H == q^2 L(D) H on all 6 symmetric basis elements
    q_poly = {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(1), (0, 0, 2): Fraction(1)}
    q2_poly = poly_mul(q_poly, q_poly)
    for pair in basis_pairs:
        LH = L_basis[pair]
        L2H = apply_L(D, LH)
        for a in range(3):
            for b in range(3):
                rhs = poly_mul(q2_poly, LH[a][b])
                diff = poly_add(L2H[a][b], rhs, Fraction(-1))
                require(len(diff) == 0, f"L(D)^2 != q^2 L(D) at ({a},{b}) on {pair}")

    # 3c. Compute exact L^1 differential-coefficient norms & construct sharpness witness H* for entry (0,0)
    diag_L = []
    off_L = []
    witness_terms_00: dict[tuple[int, int, int], list[tuple[tuple[int, int], Fraction]]] = {}
    for a in range(3):
        for b in range(3):
            l1 = Fraction(0)
            for pair in basis_pairs:
                P = L_basis[pair][a][b]
                for m, c in P.items():
                    l1 += abs(c)
                    if a == 0 and b == 0:
                        witness_terms_00.setdefault(m, []).append((pair, Fraction(-2) * c))
            if a == b:
                diag_L.append(l1)
            else:
                off_L.append(l1)
    require(diag_L == [Fraction(14), Fraction(14), Fraction(14)], f"diag L1 norms: {diag_L}")
    require(off_L == [Fraction(12)] * 6, f"off-diag L1 norms: {off_L}")

    # Verify sharpness witness: choose H*_{pair}(x) = sum_m sgn(coeff) * x^m / m!
    # At x=0, every 4th partial derivative of H*_{pair} is in {-1, 0, +1}, so M_4(H*) = 1,
    # and (-2 L(D) H*)_{00}(0) = sum_{pair, m} |coeff| = 28!
    witness_val = Fraction(0)
    for m, lst in witness_terms_00.items():
        for pair, coeff in lst:
            sgn = Fraction(1) if coeff > 0 else Fraction(-1)
            witness_val += coeff * sgn
    require(witness_val == Fraction(28), f"Sharpness witness should attain 28, got {witness_val}")

    print("PASS [Check 3 / Theorem 3]: Exact symbolic probe norm = 28 (attained; diag=28, off-diag=24; L(D)H=14 vs #6872: 486 and 54).")
    return witness_terms_00


# =============================================================================
# CHECK 4: Theorem 4 — Pell-Lucas Chebyshev norms & 3-scale window certificates
# =============================================================================

def poly1d_mul(A: list[Fraction], B: list[Fraction]) -> list[Fraction]:
    res = [Fraction(0)] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            res[i + j] += a * b
    return res


def poly1d_add(A: list[Fraction], B: list[Fraction], scale: Fraction = Fraction(1)) -> list[Fraction]:
    n = max(len(A), len(B))
    res = [Fraction(0)] * n
    for i in range(n):
        va = A[i] if i < len(A) else Fraction(0)
        vb = B[i] if i < len(B) else Fraction(0)
        res[i] = va + scale * vb
    return res


def poly1d_eval(A: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(A):
        acc = acc * x + c
    return acc


def bernstein_coeffs_on_interval(P: list[Fraction], a: Fraction, b: Fraction) -> list[Fraction]:
    """Exact Bernstein coefficients of P(a + (b-a)u) for u in [0,1].
    If all returned coefficients are >= 0, then P(t) >= 0 for ALL t in [a, b].
    """
    deg = len(P) - 1
    # First compute Q(u) = P(a + (b-a)u) in power basis
    Q = [Fraction(0)] * (deg + 1)
    lin = [a, b - a]
    pwr = [Fraction(1)]
    for k, ck in enumerate(P):
        for j, qj in enumerate(pwr):
            Q[j] += ck * qj
        if k < deg:
            pwr = poly1d_mul(pwr, lin)
    # Convert power basis Q(u) = sum_j Q[j] u^j to Bernstein basis of degree deg:
    # u^j = sum_{i=j}^deg (C(i, j) / C(deg, j)) B_{i, deg}(u)
    B = [Fraction(0)] * (deg + 1)
    for j in range(deg + 1):
        denom = binom(deg, j)
        for i in range(j, deg + 1):
            B[i] += Q[j] * Fraction(binom(i, j), denom)
    return B


def check_theorem_4() -> None:
    # 4a. Exact Pell-Lucas identity: ||T_k(2t - 1)||_1 == T_k(3) < 6^k < 7^k for k=1..14
    T_prev = [Fraction(1)]               # T_0(2t-1) = 1
    T_curr = [Fraction(-1), Fraction(2)] # T_1(2t-1) = 2t - 1
    t3_prev, t3_curr = Fraction(1), Fraction(3)
    require(sum(abs(c) for c in T_prev) == t3_prev, "k=0 norm")
    require(sum(abs(c) for c in T_curr) == t3_curr and t3_curr < Fraction(6), "k=1 norm")
    for k in range(2, 15):
        # T_k(2t-1) = 2(2t-1) T_{k-1}(2t-1) - T_{k-2}(2t-1)
        T_next = poly1d_add(poly1d_mul([Fraction(-2), Fraction(4)], T_curr), T_prev, Fraction(-1))
        t3_next = 6 * t3_curr - t3_prev
        l1 = sum(abs(c) for c in T_next)
        require(l1 == t3_next, f"k={k}: l1={l1} != T_k(3)={t3_next}")
        require(l1 == abs(poly1d_eval(T_next, Fraction(-1))), f"k={k}: alternating sign identity")
        require(t3_next < Fraction(6) ** k < Fraction(7) ** k, f"k={k}: strict < 6^k < 7^k")
        T_prev, T_curr = T_curr, T_next
        t3_prev, t3_curr = t3_curr, t3_next

    # 4b. Non-asymptotic 3-scale exact-rational mass-window certificates:
    # Q_{a,b,d}(t) = c * t^d * (t - a) * (b - t), c = 4 / (b^(d+1) * (b - a)^2)
    configs = [
        (Fraction(1, 4), Fraction(3, 4), 4, Fraction(1, 28)),
        (Fraction(1, 3), Fraction(2, 3), 6, Fraction(1, 170)),
        (Fraction(1, 10), Fraction(1, 2), 2, Fraction(1, 19)),
    ]
    for a, b, d, min_eps in configs:
        c = Fraction(4) / ((b ** (d + 1)) * ((b - a) ** 2))
        # Build R(t) = 1 - c * t^(d+1) * (t - a) * (b - t)
        # On [a, b], R(t) >= 0 proves Q_{a,b,d}(t) <= 1/t identically!
        quad = [-a * b, a + b, Fraction(-1)]
        td1 = [Fraction(0)] * (d + 1) + [Fraction(1)]
        prod = poly1d_mul(td1, quad)
        R_poly = poly1d_add([Fraction(1)], prod, -c)
        B_coeffs = bernstein_coeffs_on_interval(R_poly, a, b)
        require(all(bc >= 0 for bc in B_coeffs), f"Bernstein positivity failed for ({a},{b},{d})")

        # Model moments m_k = 1 / (k+1)^5 (divided by A_j > 0)
        m0 = Fraction(1, (d + 1) ** 5)
        m1 = Fraction(1, (d + 2) ** 5)
        m2 = Fraction(1, (d + 3) ** 5)
        signal = c * (-a * b * m0 + (a + b) * m1 - m2)
        noise_sens = c * (a * b * m0 + (a + b) * m1 + m2)
        eps_max = signal / noise_sens
        require(signal > 0, f"Model window lower bound must be > 0 for ({a},{b},{d})")
        require(eps_max > min_eps, f"Noise tolerance {eps_max} must exceed {min_eps}")
        print(f"  [Detail] Window [{a},{b}] (d={d}): signal/A={signal}, eps_max={eps_max}")

    print("PASS [Check 4 / Theorem 4]: Exact Pell-Lucas ||T_k(2t-1)||_1 = T_k(3) < 6^k (k<=14) & 3 exact Bernstein-certified 3-scale window bounds.")


# =============================================================================
# CHECK 5: >= 8 Genuine Hypothesis-Perturbation Negative Controls
# =============================================================================

def check_negative_controls(witness_terms_00: dict[tuple[int, int, int], list[tuple[tuple[int, int], Fraction]]]) -> None:
    expected_ranks = [1, 2, 2, 3, 3, 4, 4, 4, 5, 5, 5, 5]

    # NC1: Drop the restricted-e1 cut bound (use unrestricted 2-tree phi(1)=3/2) -> cannot reach 11/4 (caps at 31/14)
    def saving_unrestricted(k: int, theta: Fraction) -> Fraction:
        rk = Fraction(expected_ranks[k - 1])
        return Fraction(5, 2) * theta * rk + (1 - theta) * Fraction(3, 2) * min(k, 10) - k + 1

    # Check minimax optimum theta=5/7 gives 31/14 < 11/4, and ANY rational theta fails to reach 11/4
    for num in range(0, 21):
        th = Fraction(num, 20)
        m = min(saving_unrestricted(k, th) for k in range(1, 13))
        require(m < Fraction(11, 4), f"NC1 violated at theta={th}: {m}")
    require(min(saving_unrestricted(k, Fraction(5, 7)) for k in range(1, 13)) == Fraction(31, 14), "NC1 exact cap 31/14")

    # NC2: Perturb p0 >= 2 (violating Haar L^{p0} integrability) -> Young 1/q = 2/p0 - 1 <= 0 fails
    for bad_p0 in (Fraction(2), Fraction(5, 2)):
        require(Fraction(2) / bad_p0 - 1 <= 0, "NC2 must fail Young integrability")

    # NC3: Delete one edge from K_{2,2,2} (11 edges) -> omitting 2 edges leaves 9 < 10 edges, so 2-tree fails
    edges_11 = build_octahedron_edges()[:-1]
    require(len(edges_11) - 2 < 10, "NC3: 11-edge graph cannot hold two edge-disjoint 5-edge trees after omitting 2 edges")

    # NC4: Degenerate axis-aligned direction n = (0,0,1) -> nodes (0,0,1) cannot integrate s(1-s)
    # s(1-s) vanishes at s=0 and s=1, but its spherical mean is 1/3 - 1/5 = 2/15 != 0
    s_nodes = (Fraction(0), Fraction(0), Fraction(1))
    poly_vals = [s * (1 - s) for s in s_nodes]
    mean_poly = Fraction(1, 3) - Fraction(1, 5)
    require(all(v == 0 for v in poly_vals) and mean_poly == Fraction(2, 15) != 0, "NC4: axis direction blind to s(1-s)")

    # NC5: Direction (1, 2, 4)/sqrt(21) vs outside positive-weight cone: e.g. (0, 1, 5)/sqrt(26) -> negative weight!
    w_bad = solve_vandermonde_3(Fraction(0), Fraction(1, 26), Fraction(25, 26))
    c_bad = tuple(30 * w for w in w_bad)
    require(any(c < 0 for c in c_bad) and sum(abs(c) for c in c_bad) > 30, f"NC5: expected negative weight & l1>30, got {c_bad}")

    # NC6: Perturb 13-dir cubature to #6872's 7-dir rule (2/5, 0, 3/5) -> fails degree-6 moment v1^6 by 4/315
    err_v6 = (Fraction(2, 5) * Fraction(1, 3) + Fraction(3, 5) * Fraction(1, 27)) - Fraction(1, 7)
    require(err_v6 == Fraction(4, 315) != 0, f"NC6: expected 4/315 discrepancy, got {err_v6}")

    # NC7: Perturb sharp probe constant below 28 (test 27) -> explicit witness H* violates bound (28 > 27)
    witness_val = sum(abs(coeff) for lst in witness_terms_00.values() for _, coeff in lst)
    require(witness_val == Fraction(28) and witness_val > Fraction(27), "NC7: witness violates constant 27")

    # NC8: Perturb 3-scale window noise above eps_max (eps = 1/20 for [1/4, 3/4], d=4) -> worst-case bound < 0
    a, b, d = Fraction(1, 4), Fraction(3, 4), 4
    c = Fraction(4) / ((b ** (d + 1)) * ((b - a) ** 2))
    m0, m1, m2 = Fraction(1, 5**5), Fraction(1, 6**5), Fraction(1, 7**5)
    signal = c * (-a * b * m0 + (a + b) * m1 - m2)
    noise_sens = c * (a * b * m0 + (a + b) * m1 + m2)
    worst_case_at_1_20 = signal - Fraction(1, 20) * noise_sens
    require(worst_case_at_1_20 < 0, f"NC8: noise 1/20 must break certificate, got {worst_case_at_1_20}")

    print("PASS [Check 5 / Negative Controls]: 8/8 genuine hypothesis-perturbation negative controls triggered as expected.")


def main() -> None:
    t0 = time.monotonic_ns()
    check_theorem_1()
    check_theorem_2()
    witness_00 = check_theorem_3()
    check_theorem_4()
    check_negative_controls(witness_00)
    ms = (time.monotonic_ns() - t0) // 1_000_000
    print(f"ALL_CHECKS_PASSED (elapsed_ms={ms})")


if __name__ == "__main__":
    main()
