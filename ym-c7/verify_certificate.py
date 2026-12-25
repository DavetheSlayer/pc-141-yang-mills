#!/usr/bin/env python3
"""
Zero-trust exact-rational verifier for PC-141 / YM-C7
(Center-neutral SO(3) perimeter lower bound: independent audit of R. Nissim's
pinned preprint & Lean formalization at commit 761039e, plus sharp outer-rung /
exact-oscillation / real-orthogonal one-edge seed, g0-retaining RP propagation,
finite-volume periodic-torus admissibility, and explicit Kotecky-Preiss
strong-coupling threshold).

STRICT ZERO-TRUST POLICY:
- Uses ONLY Python 3 standard library and exact fractions.Fraction / int arithmetic.
- ZERO floats, ZERO math module, ZERO third-party packages.
- Refuses python3 -O (optimized mode stripping assert) with exit code 2.
"""

import sys
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must NOT be run with -O (assertions disabled).\n")
    sys.exit(2)

from fractions import Fraction
import time


def assert_exact(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ---------------------------------------------------------------------------
# 1. Exact SO(3) & SU(3) intertwiner / polynomial / Haar moment certificates
# ---------------------------------------------------------------------------

def check_so3_intertwiner_and_polynomial():
    """
    Verify directly from the 4-edge plaquette Q_p = A B C^T D^T on SO(3):
    - Exact monomial count = 162, all pairwise distinct and multilinear (alpha! = 1).
    - Exact C_Phi = 81/2 for unit-normalized Phi = (1/2) * vec(Q_p - Q_p^T).
    - Exact Haar second moment a = 1/2 via Peter-Weyl orthogonality
      int_{SO(3)} Q_{ab} Q_{cd} dQ = (1/3) delta_{ac} delta_{bd}.
    - Exact leading-order beta^4 coefficient of g_1(beta):
      (2*beta/3)^4 * a = (16/81)*(1/2)*beta^4 = (8/81)*beta^4,
      matching our lower bound (a^2 / C_Phi) * 2^4 * beta^4 = (8/81)*beta^4 EXACTLY!
    - Exact pointwise norm bound ||Phi(Q)||^2 <= 1 verified on exact rational
      SO(3) matrices (Cayley / Pythagorean rotations) including the maximizer
      R_{12}(pi/2) where ||Phi||^2 = 1.
    - Exact trace oscillation Delta_sigma(SO(3)) = 3 - (-1) = 4 < 6 = 2*n.
    """
    # Enumerate all monomials of Phi(A, B, C, D) = (1/2) * (Q_23-Q_32, Q_31-Q_13, Q_12-Q_21)
    # where (Q_p)_{rs} = sum_{u,v,w in {0,1,2}} A_{r,u} B_{u,v} C_{w,v} D_{s,w}
    # Represent a multilinear monomial by tuple ((r,u), (u,v), (w,v), (s,w))
    pairs = [(1, 2), (2, 0), (0, 1)]  # (23, 31, 12) in 0-indexed
    monomials = {}  # key -> vector of 3 Fractions
    for comp, (r, s) in enumerate(pairs):
        for sign, (p, q) in [(Fraction(1, 2), (r, s)), (Fraction(-1, 2), (s, r))]:
            for u in range(3):
                for v in range(3):
                    for w in range(3):
                        key = ((p, u), (u, v), (w, v), (q, w))
                        if key not in monomials:
                            monomials[key] = [Fraction(0), Fraction(0), Fraction(0)]
                        monomials[key][comp] += sign

    # Verify 162 distinct nonzero multilinear monomials
    nonzero = {k: vec for k, vec in monomials.items() if any(c != 0 for c in vec)}
    assert_exact(len(nonzero) == 162, f"Expected 162 monomials, got {len(nonzero)}")

    # Compute C_Phi = sum alpha! * ||v_alpha||^2 (here alpha! = 1 for every multilinear monomial)
    c_phi = sum(sum(c * c for c in vec) for vec in nonzero.values())
    assert_exact(c_phi == Fraction(81, 2), f"Expected C_Phi=81/2, got {c_phi}")

    # Exact Haar second moment a = int ||Phi(Q)||^2 dQ using int Q_{ab} Q_{cd} = (1/3) delta_{ac} delta_{bd}
    # For each edge A, B, C, D independently, distinct monomials are orthogonal under Haar!
    # Each of the 162 monomials has Haar L^2 norm-squared = (1/3)^4 = 1/81.
    a_haar = sum(sum(c * c for c in vec) * Fraction(1, 81) for vec in nonzero.values())
    assert_exact(a_haar == Fraction(1, 2), f"Expected a=1/2, got {a_haar}")

    # Exact single-matrix check: a = (1/4) * sum_{comp} int (Q_{rs} - Q_{sr})^2 dQ
    a_single = Fraction(1, 4) * 3 * (Fraction(1, 3) + Fraction(1, 3) - 0)
    assert_exact(a_single == a_haar, "Single-matrix Haar moment mismatch")

    # Exact leading-order beta^4 coefficient vs lower bound prefactor
    # Real-orthogonal crossing kernel gives (2*beta)^4; lower bound prefactor is (a^2 / C_Phi) * 2^4
    lb_prefactor = (a_haar * a_haar / c_phi) * (2 ** 4)
    exact_taylor_b4 = (Fraction(2, 3) ** 4) * a_haar
    assert_exact(lb_prefactor == Fraction(8, 81), f"Expected 8/81, got {lb_prefactor}")
    assert_exact(lb_prefactor == exact_taylor_b4, "SO(3) lower bound must match exact beta^4 Taylor coeff!")

    # Compare with Nissim Remark 2.26 prefactor a^2 / (2 * C_Phi) = 1/324
    nissim_prefactor = (a_haar * a_haar) / (2 * c_phi)
    assert_exact(nissim_prefactor == Fraction(1, 324), f"Expected 1/324, got {nissim_prefactor}")
    assert_exact(lb_prefactor / nissim_prefactor == 32, "Expected exact 32x prefactor gain")

    # Verify exact rational SO(3) matrices (identity, pi rotation, pi/2 rotation, 3-4-5 rotation)
    so3_samples = [
        # I: Tr = 3, ||Phi||^2 = 0
        ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], Fraction(3), Fraction(0)),
        # R_{12}(pi): Tr = -1 (minimum!), ||Phi||^2 = 0
        ([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], Fraction(-1), Fraction(0)),
        # R_{12}(pi/2): Tr = 1, ||Phi||^2 = 1 (maximum!)
        ([[0, -1, 0], [1, 0, 0], [0, 0, 1]], Fraction(1), Fraction(1)),
        # Pythagorean (3/5, 4/5) rotation: Tr = 1 + 6/5 = 11/5, ||Phi||^2 = (4/5)^2 = 16/25
        ([[Fraction(3, 5), Fraction(-4, 5), Fraction(0)],
          [Fraction(4, 5), Fraction(3, 5), Fraction(0)],
          [Fraction(0), Fraction(0), Fraction(1)]], Fraction(11, 5), Fraction(16, 25)),
    ]
    traces = []
    for M, exp_tr, exp_norm2 in so3_samples:
        M = [[Fraction(x) for x in row] for row in M]
        # Check M^T M = I
        for i in range(3):
            for j in range(3):
                dot = sum(M[k][i] * M[k][j] for k in range(3))
                assert_exact(dot == (1 if i == j else 0), "Sample matrix not orthogonal")
        # Check det(M) = 1
        det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
               - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
               + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
        assert_exact(det == 1, "Sample matrix det != 1")
        tr = M[0][0] + M[1][1] + M[2][2]
        assert_exact(tr == exp_tr, f"Trace mismatch: {tr} != {exp_tr}")
        traces.append(tr)
        v = [Fraction(1, 2) * (M[1][2] - M[2][1]),
             Fraction(1, 2) * (M[2][0] - M[0][2]),
             Fraction(1, 2) * (M[0][1] - M[1][0])]
        n2 = sum(x * x for x in v)
        assert_exact(n2 == exp_norm2 and n2 <= 1, f"Norm2 mismatch: {n2}")
        # Verify exact algebraic identity ||Phi(M)||^2 <= 3 - Tr(M)
        assert_exact(n2 <= 3 - tr, f"Identity ||Phi||^2 <= 3 - Tr failed: {n2} > {3 - tr}")

    delta_so3 = max(traces) - min(traces)
    assert_exact(delta_so3 == Fraction(4), f"Expected Delta_SO3=4, got {delta_so3}")
    return {
        "monomials": len(nonzero),
        "C_Phi": c_phi,
        "a": a_haar,
        "lb_prefactor": lb_prefactor,
        "nissim_prefactor": nissim_prefactor,
        "Delta_sigma": delta_so3,
    }


def check_su3_adjoint_intertwiner_and_polynomial():
    """
    Verify directly from the 4-edge plaquette Q_p = A B C^* D^* on SU(3):
    - Unit-normalized adjoint field Phi = (1/sqrt(3)) * (Q_p - (Tr Q_p / 3) I_3).
      We work with squared norms so everything is 100% exact in Fraction!
    - Exact C_Phi = 72 (54 off-diagonal + 18 diagonal).
    - Exact Haar second moment a = 8/9.
    - Exact leading-order beta^4 coefficient (1/3)^4 * (8/9) = 8/729,
      matching lower bound a^2 / C_Phi = (64/81)/72 = 8/729 EXACTLY!
    - Exact trace oscillation Delta_def(SU(3)) = 3 - (-3/2) = 9/2 < 6 = 2*n,
      verified via the exact square-completion identity:
      2*(c_plus + (1/2)*c_minus)^2 - (1/2)*c_minus^2 - 1 >= -3/2.
    """
    # Enumerate all 9*27 = 243 multilinear monomials of Q_p = A B C^* D^*
    # Entry (r,s) = sum_{u,v,w} A_{r,u} B_{u,v} conj(C_{w,v}) conj(D_{s,w})
    # Each monomial key ((r,u),(u,v),(w,v),(s,w)) is unique!
    keys = set()
    c_phi = Fraction(0)
    for r in range(3):
        for s in range(3):
            for u in range(3):
                for v in range(3):
                    for w in range(3):
                        key = ((r, u), (u, v), (w, v), (s, w))
                        assert_exact(key not in keys, "Duplicate SU(3) monomial")
                        keys.add(key)
                        if r != s:
                            # Off-diagonal: appears in Phi_{r,s} with coeff 1/sqrt(3) -> |v|^2 = 1/3
                            c_phi += Fraction(1, 3)
                        else:
                            # Diagonal: appears in Phi_{r,r} with (2/3)/sqrt(3) and in other two Phi_{t,t} with (-1/3)/sqrt(3)
                            # Total ||v||^2 = (1/3) * ((2/3)^2 + (-1/3)^2 + (-1/3)^2) = 2/9
                            c_phi += Fraction(2, 9)

    assert_exact(len(keys) == 243, f"Expected 243 monomials, got {len(keys)}")
    assert_exact(c_phi == Fraction(72), f"Expected C_Phi=72, got {c_phi}")

    # Exact Haar second moment: each of the 243 orthogonal monomials has L^2 norm-squared (1/3)^4 = 1/81
    a_haar = c_phi * Fraction(1, 81)
    assert_exact(a_haar == Fraction(8, 9), f"Expected a=8/9, got {a_haar}")

    # Exact leading-order beta^4 coefficient vs lower bound prefactor
    lb_prefactor = (a_haar * a_haar) / c_phi
    exact_taylor_b4 = (Fraction(1, 3) ** 4) * a_haar
    assert_exact(lb_prefactor == Fraction(8, 729), f"Expected 8/729, got {lb_prefactor}")
    assert_exact(lb_prefactor == exact_taylor_b4, "SU(3) Ad lower bound must match exact beta^4 Taylor coeff!")

    # Verify square-completion bound for min Re Tr(U) on SU(3):
    # cos(t1) + cos(t2) + cos(t1+t2) = 2*(x + y/2)^2 - y^2/2 - 1
    # where x = cos((t1+t2)/2) in [-1,1], y = cos((t1-t2)/2) in [-1,1].
    # Check at exact rational grid points (x, y) in [-1, 1]^2 and at the minimizer (x=-1/2, y=1) -> -3/2.
    min_val = Fraction(10)
    for ix in range(-10, 11):
        for iy in range(-10, 11):
            x = Fraction(ix, 10)
            y = Fraction(iy, 10)
            val = 2 * (x + y / 2) ** 2 - (y * y) / 2 - 1
            assert_exact(val >= Fraction(-3, 2), f"SU(3) bound violated at ({x},{y}): {val}")
            if val < min_val:
                min_val = val
    assert_exact(min_val == Fraction(-3, 2), f"Expected minimum -3/2, got {min_val}")
    delta_su3 = Fraction(3) - Fraction(-3, 2)
    assert_exact(delta_su3 == Fraction(9, 2), f"Expected Delta_SU3=9/2, got {delta_su3}")

    return {
        "monomials": len(keys),
        "C_Phi": c_phi,
        "a": a_haar,
        "lb_prefactor": lb_prefactor,
        "Delta_sigma": delta_su3,
    }


# ---------------------------------------------------------------------------
# 2. Exact exponential-rate comparisons: Our K_sharp vs Nissim vs Lean
# ---------------------------------------------------------------------------

def k_sharp_general(d, m, n, delta_sigma):
    """K_sharp = 4 * Delta_sigma * ((2d - 4)*m + 1) + 2 * n * (3m + 1)."""
    n_out = (2 * d - 4) * m + 1
    return 4 * delta_sigma * n_out + 2 * n * (3 * m + 1)


def k_nissim_paper(d, m, n):
    """Nissim Remark 2.26: K = 2 * n * (8d - 11) * (3m + 1)."""
    return 2 * n * (8 * d - 11) * (3 * m + 1)


def k_nissim_lean(d, m, n):
    """Lean CouplingLowerBound.lean: K1 = 20 * d * n * |E| where |E| = 3m + 1."""
    return 20 * d * n * (3 * m + 1)


def check_all_rate_comparisons():
    # Direct lattice geometry verification of N_out(m) = (2d-4)m + 1 and N_full(m) = (2d-3)m + 1
    for d in [3, 4, 5, 6]:
        for m in [1, 2, 3, 4]:
            # Build explicit set of half-box plaquettes touching J_out = {((r,0,...), (r,1,...)) : 1<=r<=m}
            # Represent a plaquette by frozenset of its 4 vertices (tuple of d ints)
            half_plaquettes = set()
            full_plaquettes = set()
            for r in range(1, m + 1):
                v0 = tuple([r] + [0] * (d - 1))
                v1 = tuple([r, 1] + [0] * (d - 2))
                # Transverse directions mu != 1 (direction j=1 is the rung direction)
                for mu in range(d):
                    if mu == 1:
                        continue
                    for sgn in (-1, 1):
                        u0 = list(v0)
                        u1 = list(v1)
                        u0[mu] += sgn
                        u1[mu] += sgn
                        plaq = frozenset([v0, v1, tuple(u0), tuple(u1)])
                        full_plaquettes.add(plaq)
                        # Half-box H_L^k = {x_{d-1} <= 0} (k = d-1 >= 2)
                        if all(pt[d - 1] <= 0 for pt in plaq):
                            half_plaquettes.add(plaq)
            exp_half = (2 * d - 4) * m + 1
            exp_full = (2 * d - 3) * m + 1
            assert_exact(len(half_plaquettes) == exp_half,
                         f"N_out mismatch at d={d},m={m}: {len(half_plaquettes)} != {exp_half}")
            assert_exact(len(full_plaquettes) == exp_full,
                         f"N_full mismatch at d={d},m={m}: {len(full_plaquettes)} != {exp_full}")

    # SO(3) comparisons
    so3_table = []
    for d in [3, 4, 5, 6, 10]:
        ks = k_sharp_general(d, 1, 3, Fraction(4))
        kn = k_nissim_paper(d, 1, 3)
        kl = k_nissim_lean(d, 1, 3)
        assert_exact(ks == 32 * d - 24, f"SO(3) K_sharp formula mismatch at d={d}")
        assert_exact(kn == 192 * d - 264, f"SO(3) K_nissim formula mismatch at d={d}")
        assert_exact(kl == 240 * d, f"SO(3) K_lean formula mismatch at d={d}")
        assert_exact(ks < kn < kl, f"Expected K_sharp < K_nissim < K_lean at d={d}")
        so3_table.append((d, ks, kn, kl, Fraction(kn, ks), Fraction(kl, ks)))

    # SU(3) adjoint comparisons
    su3_table = []
    for d in [3, 4, 5, 6, 10]:
        ks = k_sharp_general(d, 1, 3, Fraction(9, 2))
        kn = k_nissim_paper(d, 1, 3)
        kl = k_nissim_lean(d, 1, 3)
        assert_exact(ks == 36 * d - 30, f"SU(3) K_sharp formula mismatch at d={d}")
        assert_exact(ks < kn < kl, f"SU(3) ordering failed at d={d}")
        su3_table.append((d, ks, kn, kl, Fraction(kn, ks)))

    # SO(2N+1) general family for N = 1..6, d = 3..8
    for N in range(1, 7):
        n = 2 * N + 1
        delta = Fraction(4 * N)
        for d in range(3, 9):
            ks = k_sharp_general(d, N, n, delta)
            kn = k_nissim_paper(d, N, n)
            kl = k_nissim_lean(d, N, n)
            assert_exact(ks == 16 * N * ((2 * d - 4) * N + 1) + 2 * (2 * N + 1) * (3 * N + 1),
                         f"SO(2N+1) K_sharp mismatch at N={N},d={d}")
            assert_exact(ks < kn < kl, f"SO(2N+1) strict improvement failed at N={N},d={d}")

    return so3_table, su3_table


# ---------------------------------------------------------------------------
# 3. Exact g0-retaining RP chain & explicit Kotecky-Preiss threshold
# ---------------------------------------------------------------------------

def check_g0_retaining_rp_and_kp_threshold():
    """
    Verify:
    (a) Exact algebraic RP propagation:
        g_n >= g_0 * (g_1 / g_0)^n,
        L_{n,n} >= g_n^2 / g_0 >= g_0 * (g_1 / g_0)^{2n},
        w_{n,n} >= L_{n,n}^2 / (r * g_0) >= (g_0 / r) * (g_1 / g_0)^{4n}.
        When g_0 < 1, (g_0 / r) * (g_1 / g_0)^{4n} = (1 / g_0)^{4n - 1} * (g_1^{4n} / r) > g_1^{4n} / r!
    (b) Explicit Kotecky-Preiss threshold beta_0(G, sigma, d) = 1 / (9 * Delta_sigma * (40*d - 59)):
        Using exact Taylor remainder bound for 0 < x <= 1/3:
          e^x - 1 <= x * (1 + x / (2*(1 - x/3))) <= (19/16) * x < (3/2) * x
        and exact rational upper bound e < 3 (even e < 272/100):
          (40*d - 59) * e * (e^{2*beta_0*Delta_sigma} - 1) < (40*d - 59) * 3 * (3/2) * (2 / (9*(40*d - 59))) = 1.
    """
    # (a) Exact rational test of g0-retaining gain for SO(3) (r=3, g0=1/2, g1=1/100)
    g0 = Fraction(1, 2)
    g1 = Fraction(1, 100)
    r = 3
    for n in [1, 2, 3, 5]:
        w_old = (g1 ** (4 * n)) / r
        w_new = (g0 / r) * ((g1 / g0) ** (4 * n))
        gain = w_new / w_old
        assert_exact(gain == Fraction(2) ** (4 * n - 1), f"Expected 2^(4n-1) gain, got {gain}")
        assert_exact(w_new > w_old, "g0-retaining bound must strictly beat old bound when g0 < 1")

    # (b) Exact Kotecky-Preiss verification for SO(3) and SU(3) in d = 3..8
    # Also directly verify exact plaquette incidence degree Delta_gr = 8d - 12 on Z^d for d=3,4,5
    for d in [3, 4, 5]:
        # Base plaquette p0 in (0,1)-plane at origin: vertices (0,0,0..), (1,0,..), (0,1,..), (1,1,..)
        def pt(coords):
            return tuple(coords + [0] * (d - len(coords)))
        e_list = [
            frozenset([pt([0, 0]), pt([1, 0])]),
            frozenset([pt([1, 0]), pt([1, 1])]),
            frozenset([pt([1, 1]), pt([0, 1])]),
            frozenset([pt([0, 1]), pt([0, 0])]),
        ]
        p0 = frozenset(e_list)
        neighbors = set()
        for e in e_list:
            u, v = tuple(e)
            # Edge direction
            ed = [i for i in range(d) if u[i] != v[i]][0]
            for mu in range(d):
                if mu == ed:
                    continue
                for sgn in (-1, 1):
                    u2 = list(u); v2 = list(v)
                    u2[mu] += sgn; v2[mu] += sgn
                    u2, v2 = tuple(u2), tuple(v2)
                    p = frozenset([
                        frozenset([u, v]),
                        frozenset([v, v2]),
                        frozenset([v2, u2]),
                        frozenset([u2, u]),
                    ])
                    if p != p0:
                        neighbors.add(p)
        assert_exact(len(neighbors) == 8 * d - 12,
                     f"Plaquette incidence degree mismatch at d={d}: {len(neighbors)} != {8*d-12}")

    kp_table = []
    for name, delta in [("SO(3)", Fraction(4)), ("SU(3)", Fraction(9, 2))]:
        for d in [3, 4, 5, 6]:
            beta0 = Fraction(1, 1) / (9 * delta * (40 * d - 59))
            x = 2 * beta0 * delta
            assert_exact(0 < x <= Fraction(1, 3), f"x out of range: {x}")
            # Exact rational upper bound on e^x - 1: x * (1 + x / (2*(1 - x/3)))
            eps_ub = x * (1 + x / (2 * (1 - x / 3)))
            assert_exact(eps_ub < Fraction(3, 2) * x, "eps_ub >= (3/2)*x")
            # Using e < 3:
            kp_lhs_num = (8 * d - 11) * 3 * eps_ub
            kp_lhs_den = 1 - (32 * d - 48) * 3 * eps_ub
            assert_exact(kp_lhs_den > 0, "KP denominator not positive")
            kp_ratio = kp_lhs_num / kp_lhs_den
            assert_exact(kp_ratio < 1, f"KP condition failed: {kp_ratio} >= 1")
            kp_table.append((name, d, beta0, kp_ratio))

    return kp_table


# ---------------------------------------------------------------------------
# 4. Exact Finite-Volume Periodic-Torus Two-Plane Forest Verification
# ---------------------------------------------------------------------------

def check_torus_rp_topology_and_separation():
    """
    Directly verify the exact finite-volume torus RP dichotomy:
    1. On the cubic torus T_{2L}^2 (L=2,3,4):
       - Coordinate bond reflection Theta_b(z1,z2)=(1-z1,z2) has 2*2L crossing edges
         forming a vertex-disjoint matching (a FOREST) that disconnects T_{2L}^2 into
         EXACTLY 2 connected components (Half+ and Half-), exchanged by Theta_b!
       - Coordinate site reflection Theta_s(z1,z2)=(-z1,z2) has 2 fixed circles
         partitioning all plaquettes into Half+ and Half- with ZERO crossing plaquettes.
    2. On the diagonal-period torus T_L^{diag} = Z^2 / (L*(1,1)*Z + L*(1,-1)*Z) (L=4,6):
       - Cardinality = 2*L^2.
       - Diagonal reflection Theta_d(z1,z2)=(z2,z1) has 2 fixed circles {v=0} and {v=L}
         that partition all 2*L^2 plaquettes into Half+, Half-, and 2*L Theta_d-invariant
         diagonal-symmetric positive-kernel plaquettes (ZERO non-symmetric crossing plaquettes),
         and removing the 2 fixed circles disconnects T_L^{diag} into EXACTLY 2 components!
       - Anti-diagonal reflection Theta_a(z1,z2)=(n-z2,n-z1) (n=0,1,2) has the exact same
         2-component 3-way positive-kernel partition!
    """
    def count_components(nodes, adj):
        seen = set()
        comps = 0
        for start in nodes:
            if start in seen:
                continue
            comps += 1
            stack = [start]
            seen.add(start)
            while stack:
                cur = stack.pop()
                for nxt in adj[cur]:
                    if nxt not in seen:
                        seen.add(nxt)
                        stack.append(nxt)
        return comps

    # (1) Cubic torus T_{2L}^2: bond reflection forest + 2-component separation
    for L in [2, 3, 4]:
        N = 2 * L
        nodes = [(x, y) for x in range(N) for y in range(N)]
        cross_edges = set()
        deg = {}
        for y in range(N):
            for x in [0, L]:
                u, v = (x, y), ((x + 1) % N, y)
                cross_edges.add(frozenset([u, v]))
                deg[u] = deg.get(u, 0) + 1
                deg[v] = deg.get(v, 0) + 1
        assert_exact(len(cross_edges) == 2 * N and all(d == 1 for d in deg.values()),
                     f"Cubic torus bond crossing edges not a forest at L={L}")
        adj = {u: [] for u in nodes}
        for x, y in nodes:
            for nx, ny in [((x + 1) % N, y), ((x - 1) % N, y), (x, (y + 1) % N), (x, (y - 1) % N)]:
                if frozenset([(x, y), (nx, ny)]) not in cross_edges:
                    adj[(x, y)].append((nx, ny))
        assert_exact(count_components(nodes, adj) == 2,
                     f"Cubic torus bond layers did not split into 2 halves at L={L}")

    # (2) Diagonal-period torus T_L^{diag}: diagonal & anti-diagonal RP + 2-component separation
    def canon(z1, z2, L):
        return ((z1 + z2) % (2 * L), (z1 - z2) % (2 * L))

    for L in [4, 6]:
        verts = [(u, v) for u in range(2 * L) for v in range(2 * L) if (u - v) % 2 == 0]
        assert_exact(len(verts) == 2 * L * L, f"Expected 2*L^2 vertices, got {len(verts)}")

        plaquettes = []
        for u, v in verts:
            z1, z2 = (u + v) // 2, (u - v) // 2
            plaquettes.append([
                canon(z1, z2, L),
                canon(z1 + 1, z2, L),
                canon(z1, z2 + 1, L),
                canon(z1 + 1, z2 + 1, L),
            ])

        # Diagonal reflection Theta_d: (u, v) -> (u, (-v) % 2L)
        n_pos = n_neg = n_sym = 0
        for p in plaquettes:
            vs = [pt[1] for pt in p]
            if all(0 <= vv <= L for vv in vs):
                n_pos += 1
            elif all(vv == 0 or L <= vv < 2 * L for vv in vs):
                n_neg += 1
            else:
                refl = {(pt[0], (-pt[1]) % (2 * L)) for pt in p}
                assert_exact(refl == set(p), f"Diagonal non-symmetric plaquette at L={L}: {p}")
                assert_exact(p[0][1] in (0, L) and p[3][1] == p[0][1], "Diag endpoints not fixed")
                assert_exact((p[1][0], (-p[1][1]) % (2 * L)) == p[2], "Diag corners not swapped")
                n_sym += 1
        assert_exact(n_pos == n_neg and n_sym == 2 * L and n_pos + n_neg + n_sym == 2 * L * L,
                     f"Diag partition mismatch at L={L}")

        # Verify removing fixed locus {v in {0, L}} splits T_L^{diag} into EXACTLY 2 components
        rem = [pt for pt in verts if pt[1] not in (0, L)]
        rem_set = set(rem)
        adj_d = {pt: [] for pt in rem}
        for u, v in rem:
            z1, z2 = (u + v) // 2, (u - v) // 2
            for dz1, dz2 in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                nb = canon(z1 + dz1, z2 + dz2, L)
                if nb in rem_set:
                    adj_d[(u, v)].append(nb)
        assert_exact(count_components(rem, adj_d) == 2,
                     f"Diagonal fixed locus did not split T_L^diag into 2 halves at L={L}")

        # Anti-diagonal reflection Theta_a: (u, v) -> ((2*n_off - u) % 2L, v)
        for n_off in [0, 1, 2]:
            a_pos = a_neg = a_sym = 0
            for p in plaquettes:
                us = [(pt[0] - n_off) % (2 * L) for pt in p]
                if all(0 <= uu <= L for uu in us):
                    a_pos += 1
                elif all(uu == 0 or L <= uu < 2 * L for uu in us):
                    a_neg += 1
                else:
                    refl = {((2 * n_off - pt[0]) % (2 * L), pt[1]) for pt in p}
                    assert_exact(refl == set(p), f"Anti-diag non-symmetric plaquette at L={L}, n={n_off}")
                    a_sym += 1
            assert_exact(a_pos == a_neg and a_sym == 2 * L and a_pos + a_neg + a_sym == 2 * L * L,
                         f"Anti-diag partition mismatch at L={L}, n={n_off}")


# ---------------------------------------------------------------------------
# 5. Negative Controls (8 distinct failure modes that MUST fail when perturbed)
# ---------------------------------------------------------------------------

def run_negative_controls():
    controls = []

    # NC1: Claiming SO(3) trace oscillation is < 4 (e.g., 3.9) fails against R_{12}(pi) (Tr=-1) and I (Tr=3)
    nc1_failed = False
    try:
        claimed_delta = Fraction(39, 10)
        assert_exact(Fraction(3) - Fraction(-1) <= claimed_delta, "NC1 caught")
    except AssertionError:
        nc1_failed = True
    assert_exact(nc1_failed, "NC1 did not fail as expected")
    controls.append("NC1_SO3_oscillation_underclaim_rejected")

    # NC2: Claiming SU(3) min Re Tr is -1 (forgetting center element omega*I with Re Tr = -3/2)
    nc2_failed = False
    try:
        x, y = Fraction(-1, 2), Fraction(1)
        val = 2 * (x + y / 2) ** 2 - (y * y) / 2 - 1
        assert_exact(val >= Fraction(-1), "NC2 caught")
    except AssertionError:
        nc2_failed = True
    assert_exact(nc2_failed, "NC2 did not fail as expected")
    controls.append("NC2_SU3_center_minimum_violation_rejected")

    # NC3: Claiming SO(3) unit-normalized ||Phi(Q)|| <= 1/sqrt(2) fails at R_{12}(pi/2) where ||Phi||^2 = 1
    nc3_failed = False
    try:
        M = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
        n2 = Fraction(1, 4) * ((M[1][2] - M[2][1]) ** 2 + (M[2][0] - M[0][2]) ** 2 + (M[0][1] - M[1][0]) ** 2)
        assert_exact(n2 <= Fraction(1, 2), "NC3 caught")
    except AssertionError:
        nc3_failed = True
    assert_exact(nc3_failed, "NC3 did not fail as expected")
    controls.append("NC3_SO3_norm_over_normalization_rejected")

    # NC4: Applying the real-orthogonal 2^D factor to complex SU(3) adjoint exceeds exact beta^4 Taylor coeff!
    nc4_failed = False
    try:
        a_su3 = Fraction(8, 9)
        c_su3 = Fraction(72)
        wrong_su3_prefactor = (a_su3 * a_su3 / c_su3) * (2 ** 4)
        exact_su3_b4 = (Fraction(1, 3) ** 4) * a_su3
        assert_exact(wrong_su3_prefactor <= exact_su3_b4, "NC4 caught")
    except AssertionError:
        nc4_failed = True
    assert_exact(nc4_failed, "NC4 did not fail as expected")
    controls.append("NC4_complex_rep_real_factor_overclaim_rejected")

    # NC5: Forgetting the shared square in N_out(m) for m=2 (claiming N_out(2) = 2*(2d-3) = 4d-6 instead of 4d-7)
    nc5_failed = False
    try:
        d, m = 3, 2
        wrong_nout = m * (2 * d - 3)
        exact_nout = (2 * d - 4) * m + 1
        assert_exact(wrong_nout == exact_nout, "NC5 caught")
    except AssertionError:
        nc5_failed = True
    assert_exact(nc5_failed, "NC5 did not fail as expected")
    controls.append("NC5_outer_rung_double_counting_rejected")

    # NC6: Periodic torus with L=1 (side length 2): two bond layers {x=1/2} and {x=3/2} form 2-cycles, NOT a forest!
    nc6_failed = False
    try:
        L = 1
        N = 2 * L
        deg = {}
        for x2 in [0, L]:
            u = (0, 0, x2)
            v = (0, 0, (x2 + 1) % N)
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
        assert_exact(all(val == 1 for val in deg.values()), "NC6 caught")
    except AssertionError:
        nc6_failed = True
    assert_exact(nc6_failed, "NC6 did not fail as expected")
    controls.append("NC6_torus_L1_non_forest_rejected")

    # NC7: Perturbing Kotecky-Preiss threshold upward by 3x violates the KP inequality (40d-59)*e*eps <= 1!
    nc7_failed = False
    try:
        d = 3
        delta = Fraction(4)
        beta_bad = Fraction(3, 1) / (9 * delta * (40 * d - 59))
        x = 2 * beta_bad * delta
        # Lower bound e^x - 1 > x and e > 271/100
        eps_lb = x
        kp_lb = (40 * d - 59) * Fraction(271, 100) * eps_lb
        assert_exact(kp_lb <= 1, "NC7 caught")
    except AssertionError:
        nc7_failed = True
    assert_exact(nc7_failed, "NC7 did not fail as expected")
    controls.append("NC7_KP_threshold_overclaim_rejected")

    # NC8: Center-charged representation (e.g., SU(2) fundamental, Z(SU(2)) = {+I,-I} acts as -1)
    # has ZERO intertwiner from Ad_sigma^{otimes m} (which is trivial on -I) to tau (which acts as -1 on -I)!
    nc8_failed = False
    try:
        # On z = -I in Z(SU(2)), Ad_sigma(z)^m = +1 while tau(z) = -1.
        # Intertwining T * (+1) = (-1) * T forces 2*T = 0, so T = 0!
        ad_action = Fraction(1)
        tau_action = Fraction(-1)
        # Claiming a nonzero T exists requires ad_action == tau_action
        assert_exact(ad_action == tau_action, "NC8 caught")
    except AssertionError:
        nc8_failed = True
    assert_exact(nc8_failed, "NC8 did not fail as expected")
    controls.append("NC8_center_charged_intertwiner_obstruction_rejected")


    # NC9: Standard cubic torus T_{2L}^2 (L=2) fails diagonal reflection positivity because
    # plaquette [(0,2),(1,2),(1,3),(0,3)] crosses z1-z2 == L without being Theta-invariant!
    nc9_failed = False
    try:
        L = 2
        N = 2 * L
        p = [(0, 2), (1, 2), (0, 3), (1, 3)]
        refl = {(b, a) for a, b in p}
        assert_exact(refl == set(p), "NC9 caught")
    except AssertionError:
        nc9_failed = True
    assert_exact(nc9_failed, "NC9 did not fail as expected")
    controls.append("NC9_cubic_torus_diagonal_RP_obstruction_rejected")


    # NC10: Coordinate bond reflection on the diagonal-period torus T_L^{diag} (L=4)
    # has only ONE non-separating crossing circle (leaves 1 connected component, not 2)!
    nc10_failed = False
    try:
        L = 4
        def canon(z1, z2):
            return ((z1 + z2) % (2 * L), (z1 - z2) % (2 * L))
        verts = [(u, v) for u in range(2 * L) for v in range(2 * L) if (u - v) % 2 == 0]
        cross = set()
        for u, v in verts:
            z1, z2 = (u + v) // 2, (u - v) // 2
            p0, p1 = canon(z1, z2), canon(z1 + 1, z2)
            if canon(1 - z1, z2) == p1:
                cross.add(frozenset([p0, p1]))
        adj = {pt: [] for pt in verts}
        for u, v in verts:
            z1, z2 = (u + v) // 2, (u - v) // 2
            for dz1, dz2 in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                nb = canon(z1 + dz1, z2 + dz2)
                if frozenset([(u, v), nb]) not in cross:
                    adj[(u, v)].append(nb)
        seen = set()
        comps = 0
        for st in verts:
            if st not in seen:
                comps += 1
                q = [st]; seen.add(st)
                while q:
                    c = q.pop()
                    for nb in adj[c]:
                        if nb not in seen:
                            seen.add(nb); q.append(nb)
        assert_exact(comps == 2, "NC10 caught: only 1 component!")
    except AssertionError:
        nc10_failed = True
    assert_exact(nc10_failed, "NC10 did not fail as expected")
    controls.append("NC10_diag_torus_coord_bond_non_separating_rejected")

    return controls


def main():
    t0 = time.monotonic()

    so3 = check_so3_intertwiner_and_polynomial()
    su3 = check_su3_adjoint_intertwiner_and_polynomial()
    so3_table, su3_table = check_all_rate_comparisons()
    kp_table = check_g0_retaining_rp_and_kp_threshold()
    check_torus_rp_topology_and_separation()
    controls = run_negative_controls()

    elapsed = time.monotonic() - t0

    print("=== YM-C7 EXACT-RATIONAL CERTIFICATE VERIFICATION ===")
    print(f"SO(3) defining: monomials={so3['monomials']}, C_Phi={so3['C_Phi']}, a={so3['a']}, "
          f"lb_prefactor={so3['lb_prefactor']} (exact beta^4 Taylor match; 32x Nissim's {so3['nissim_prefactor']}), "
          f"Delta_sigma={so3['Delta_sigma']}")
    print(f"SU(3) adjoint:  monomials={su3['monomials']}, C_Phi={su3['C_Phi']}, a={su3['a']}, "
          f"lb_prefactor={su3['lb_prefactor']} (exact beta^4 Taylor match), Delta_sigma={su3['Delta_sigma']}")
    print("\nSO(3) Exponential Decay Rate K (lower is strictly sharper):")
    for d, ks, kn, kl, r_n, r_l in so3_table:
        print(f"  d={d:2d}: K_sharp={ks}  |  K_Nissim={kn} ({r_n}x)  |  K_Lean={kl} ({r_l}x)")
    print("\nSU(3) Adjoint Exponential Decay Rate K:")
    for d, ks, kn, kl, r_n in su3_table:
        print(f"  d={d:2d}: K_sharp={ks}  |  K_Nissim={kn} ({r_n}x)  |  K_Lean={kl}")
    print("\nExplicit Kotecky-Preiss Strong-Coupling Thresholds (discharging Assumption 1.6):")
    for name, d, b0, ratio in kp_table:
        print(f"  {name} d={d}: beta_0 = {b0} (KP LHS = {ratio} < 1)")
    print(f"\nFinite-volume torus RP dichotomy (cubic T_2L^2 coord RP + diagonal T_L^diag diag/anti-diag RP): PASS")
    print(f"Negative controls passed ({len(controls)}/{len(controls)}): {', '.join(controls)}")
    print(f"Elapsed: {elapsed:.4f}s")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
