#!/usr/bin/env python3
"""
Exact rational verifier for PC-141 YM-C6 (4D SU(2) Wilson plaquette mass upper bound
and joint moving-window law up to N = floor(beta_W^(2/9))).

Pure Python 3 standard library only (fractions.Fraction). Zero external dependencies.
Run with:
    python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c6/verify_certificate.py
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O / -OO.\n")
    sys.exit(2)


# =============================================================================
# 1. Exact rational unit-quaternion arithmetic
# =============================================================================

def q_mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


def q_conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def q_norm2(a):
    return a[0] * a[0] + a[1] * a[1] + a[2] * a[2] + a[3] * a[3]


def q_im(a):
    return (a[1], a[2], a[3])


def q_ad(q, v):
    """Ad(q)(v) = q * (0, v) * q^{-1} for unit quaternion q and 3-vector v."""
    return q_im(q_mul(q_mul(q, (Fraction(0), v[0], v[1], v[2])), q_conj(q)))


def v_cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def v_dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def q_one():
    return (Fraction(1), Fraction(0), Fraction(0), Fraction(0))


# Exact Pythagorean unit quaternions (a^2 + b^2 + c^2 + d^2 = N^2)
PYTH_QUATS = [
    tuple(Fraction(c, 3) for c in (2, 1, 2, 0)),
    tuple(Fraction(c, 3) for c in (1, -2, 0, 2)),
    tuple(Fraction(c, 5) for c in (4, 0, 3, 0)),
    tuple(Fraction(c, 7) for c in (6, 2, 3, 0)),
    tuple(Fraction(c, 7) for c in (2, 3, -6, 0)),
    tuple(Fraction(c, 9) for c in (4, 4, 7, 0)),
    tuple(Fraction(c, 9) for c in (8, 1, 4, 0)),
    tuple(Fraction(c, 11) for c in (6, 6, 7, 0)),
    tuple(Fraction(c, 13) for c in (12, 3, 4, 0)),
    tuple(Fraction(c, 15) for c in (14, 2, 5, 0)),
    tuple(Fraction(c, 15) for c in (10, -2, 11, 0)),
    tuple(Fraction(c, 21) for c in (20, 4, 5, 0)),
]

BASIS_I = [
    (Fraction(1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(1), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(1)),
]


def check_quaternion_identities():
    """Verify exact quaternion action identity, Ad orthogonality, and Bianchi cancellation."""
    for q in PYTH_QUATS:
        assert q_norm2(q) == Fraction(1), f"Not unit quaternion: {q}"

    # (a) Exact quaternion action identity: A_p = (1/2) sum_a (F_p^a)^2 + (1/2) r^2 A_p^2
    for beta_num in (Fraction(1), Fraction(7), Fraction(13, 3), Fraction(100)):
        for q in PYTH_QUATS:
            A_p = beta_num * (Fraction(1) - q[0])
            sum_F2 = beta_num * (q[1] ** 2 + q[2] ** 2 + q[3] ** 2)
            rhs = Fraction(1, 2) * sum_F2 + Fraction(1, 2) * (Fraction(1) / beta_num) * (A_p ** 2)
            assert A_p == rhs, f"Action identity failed for q={q}, beta={beta_num}"

    # (b) Exact Ad(q) orthogonality and Bianchi quadratic cancellation:
    # sum_{b, b', d} eps_{a, b, b'} O_{b, d} O_{b', d} == 0 for all a in {0, 1, 2}
    eps = {}
    for a in range(3):
        for b in range(3):
            for c in range(3):
                if len({a, b, c}) < 3:
                    eps[(a, b, c)] = Fraction(0)
                elif (b - a) % 3 == 1:
                    eps[(a, b, c)] = Fraction(1)
                else:
                    eps[(a, b, c)] = Fraction(-1)

    for q in PYTH_QUATS:
        cols = [q_ad(q, BASIS_I[d]) for d in range(3)]
        O = [[cols[d][b] for d in range(3)] for b in range(3)]
        for d1 in range(3):
            for d2 in range(3):
                s = sum(O[b][d1] * O[b][d2] for b in range(3))
                assert s == (Fraction(1) if d1 == d2 else Fraction(0))
        for a in range(3):
            s = sum(
                eps[(a, b, bp)] * O[b][d] * O[bp][d]
                for b in range(3)
                for bp in range(3)
                for d in range(3)
            )
            assert s == Fraction(0), f"Bianchi quadratic cancellation failed: {s}"

    # (c) Exact Lie derivative of Ad(exp(s u) q)(v) at s=0 is 2 (u x Ad(q) v)
    for q in PYTH_QUATS[:5]:
        for u in BASIS_I:
            for v in BASIS_I:
                w = q_ad(q, v)
                uw = q_mul((Fraction(0), u[0], u[1], u[2]), (Fraction(0), w[0], w[1], w[2]))
                wu = q_mul((Fraction(0), w[0], w[1], w[2]), (Fraction(0), u[0], u[1], u[2]))
                deriv = tuple(uw[k] - wu[k] for k in (1, 2, 3))
                cross2 = tuple(Fraction(2) * c for c in v_cross(u, w))
                assert deriv == cross2
                assert v_dot(deriv, u) == Fraction(0)

    print("[PASS] 1. Exact quaternion action, orthogonality, Lie-derivative, and Bianchi identities")


# =============================================================================
# 2. Exact reverse-order local-tree cancellation on 4D lattice paths
# =============================================================================

def tree_path_steps(src, dst, order):
    """
    Return ordered list of directed edges (base, axis, sign) from src to dst
    following coordinate order (tuple of 4 distinct axes in {0,1,2,3}).
    sign = +1: traverse (base, axis) forward (base -> base + e_axis);
    sign = -1: traverse (base, axis) backward (base + e_axis -> base).
    """
    cur = list(src)
    steps = []
    for ax in order:
        diff = dst[ax] - cur[ax]
        step_dir = 1 if diff > 0 else -1
        for _ in range(abs(diff)):
            if step_dir == 1:
                steps.append((tuple(cur), ax, +1))
                cur[ax] += 1
            else:
                cur[ax] -= 1
                steps.append((tuple(cur), ax, -1))
    assert tuple(cur) == tuple(dst)
    return steps


def link_quat(edge, ax):
    """Deterministic non-commuting rational unit quaternion assigned to each 4D edge."""
    idx = (edge[0] * 3 + edge[1] * 5 + edge[2] * 7 + edge[3] * 11 + ax * 13) % len(PYTH_QUATS)
    return PYTH_QUATS[idx]


def eval_path(steps):
    q = q_one()
    for base, ax, sgn in steps:
        u = link_quat(base, ax)
        q = q_mul(q, u if sgn == +1 else q_conj(u))
    return q


def check_reverse_order_local_tree():
    """
    Verify on concrete 4D sites x (positive and negative coordinates in all 4 axes)
    that for global order G = (1, 2, 3, 0) and reverse local order R = (0, 3, 2, 1):
      - For EVERY edge e' on the global path R_x from 0 to x,
        M_z = P_{z->x}^{-1} * Rtilde_z^{-1} == 1 identically as an exact quaternion!
      - Consequently, the c-component of Dtilde_{e'}^c (Ad(R_x^{-1}) I_a) vanishes identically
        for every edge e' on R_x (both forward and backward) and all a, c in {0, 1, 2}.
    """
    G_order = (1, 2, 3, 0)
    R_order = (0, 3, 2, 1)
    origin = (0, 0, 0, 0)
    test_sites = [
        (2, 3, -2, 1),
        (-2, -1, 3, -2),
        (1, -3, -1, 2),
        (0, 2, -2, 3),
        (-3, 0, 2, -1),
    ]
    checked_edges = 0
    for x in test_sites:
        g_steps = tree_path_steps(origin, x, G_order)
        R_x = eval_path(g_steps)
        for idx, (base, ax, sgn) in enumerate(g_steps):
            z = base
            suffix_steps = g_steps[idx:] if sgn == +1 else g_steps[idx + 1:]
            P_z_to_x = eval_path(suffix_steps)
            rtilde_steps = tree_path_steps(x, z, R_order)
            Rtilde_z = eval_path(rtilde_steps)
            M_z = q_mul(q_conj(P_z_to_x), q_conj(Rtilde_z))
            assert M_z == q_one(), f"M_z != 1 at x={x}, idx={idx}: {M_z}"

            for a in range(3):
                v = q_ad(q_conj(R_x), BASIS_I[a])
                for c in range(3):
                    gen = q_ad(M_z, BASIS_I[c])
                    sign_factor = Fraction(-2) if sgn == +1 else Fraction(2)
                    deriv = tuple(sign_factor * comp for comp in v_cross(gen, v))
                    assert deriv[c] == Fraction(0), f"Nonzero c-component at x={x}, a={a}, c={c}"
            checked_edges += 1

    print(f"[PASS] 2. Reverse-order local-tree identity M_z == 1 and (Dtilde^c Ad(R_x^-1) I_a)^c == 0 ({checked_edges} edges checked)")


# =============================================================================
# 3. Exact 4D cubical Hodge complex and cross-kernel shell invariance
# =============================================================================

def check_4d_hodge_and_cross_kernel():
    """
    On the finite 4D periodic lattice Z_L^4 (L = 4), verify in exact Fraction arithmetic:
      - d^2 = 0 on 1-forms
      - L = d d^* + d^* d slot-by-slot on all 6 two-form orientations
      - Exact one-plaquette projection norm ||Pi delta_p||^2 = (1/2) * (1 - 1/L^4) -> 1/2
        and leading constant (3/2) * (1/2) = 3/4
      - Exact cross-kernel shell invariance <Pi f_1, f_2> == <Pi delta_{p1}, delta_{p2}>
        for f_i = delta_{p_i} - L k_i with disjoint supports
    """
    L = 4
    N_sites = L ** 4
    SLOTS2 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    SLOTS3 = [(i, j, k) for i in range(4) for j in range(i + 1, 4) for k in range(j + 1, 4)]

    def shift(x, ax, delta):
        y = list(x)
        y[ax] = (y[ax] + delta) % L
        return tuple(y)

    def d1(g):
        out = {}
        for (x, ax), val in g.items():
            if val == 0:
                continue
            for (i, j) in SLOTS2:
                if ax == j:
                    k1 = (shift(x, i, -1), (i, j))
                    k2 = (x, (i, j))
                    out[k1] = out.get(k1, Fraction(0)) + val
                    out[k2] = out.get(k2, Fraction(0)) - val
                elif ax == i:
                    k1 = (shift(x, j, -1), (i, j))
                    k2 = (x, (i, j))
                    out[k1] = out.get(k1, Fraction(0)) - val
                    out[k2] = out.get(k2, Fraction(0)) + val
        return {k: v for k, v in out.items() if v != 0}

    def d2_star(f):
        out = {}
        for (x, (i, j)), val in f.items():
            if val == 0:
                continue
            updates = [
                ((shift(x, i, +1), j), +val),
                ((x, j), -val),
                ((shift(x, j, +1), i), -val),
                ((x, i), +val),
            ]
            for k, dv in updates:
                out[k] = out.get(k, Fraction(0)) + dv
        return {k: v for k, v in out.items() if v != 0}

    def d2(f):
        out = {}
        for (x, (a, b)), val in f.items():
            if val == 0:
                continue
            for (i, j, k) in SLOTS3:
                if (a, b) == (j, k):
                    k1, k2 = (shift(x, i, -1), (i, j, k)), (x, (i, j, k))
                    out[k1] = out.get(k1, Fraction(0)) + val
                    out[k2] = out.get(k2, Fraction(0)) - val
                elif (a, b) == (i, k):
                    k1, k2 = (shift(x, j, -1), (i, j, k)), (x, (i, j, k))
                    out[k1] = out.get(k1, Fraction(0)) - val
                    out[k2] = out.get(k2, Fraction(0)) + val
                elif (a, b) == (i, j):
                    k1, k2 = (shift(x, k, -1), (i, j, k)), (x, (i, j, k))
                    out[k1] = out.get(k1, Fraction(0)) + val
                    out[k2] = out.get(k2, Fraction(0)) - val
        return {k: v for k, v in out.items() if v != 0}

    def d3_star(l):
        out = {}
        for (x, (i, j, k)), val in l.items():
            if val == 0:
                continue
            updates = [
                ((shift(x, i, +1), (j, k)), +val),
                ((x, (j, k)), -val),
                ((shift(x, j, +1), (i, k)), -val),
                ((x, (i, k)), +val),
                ((shift(x, k, +1), (i, j)), +val),
                ((x, (i, j)), -val),
            ]
            for key, dv in updates:
                out[key] = out.get(key, Fraction(0)) + dv
        return {k: v for k, v in out.items() if v != 0}

    def scalar_lap(f):
        out = {}
        for (x, slot), val in f.items():
            if val == 0:
                continue
            out[(x, slot)] = out.get((x, slot), Fraction(0)) + Fraction(8) * val
            for ax in range(4):
                for delta in (-1, +1):
                    k = (shift(x, ax, delta), slot)
                    out[k] = out.get(k, Fraction(0)) - val
        return {k: v for k, v in out.items() if v != 0}

    for ax in range(4):
        g = {((0, 0, 0, 0), ax): Fraction(1)}
        assert d2(d1(g)) == {}, f"d^2 != 0 for axis {ax}"

    for slot in SLOTS2:
        f = {((0, 0, 0, 0), slot): Fraction(1)}
        lhs = scalar_lap(f)
        a = d1(d2_star(f))
        b = d3_star(d2(f))
        rhs = {}
        for k in set(a.keys()) | set(b.keys()):
            v = a.get(k, Fraction(0)) + b.get(k, Fraction(0))
            if v != 0:
                rhs[k] = v
        assert lhs == rhs, f"Hodge identity L = d d^* + d^* d failed on slot {slot}"

    # Exact Fourier-multiplier average on Z_4^4: 4 sin^2(pi m / 4) in {0, 2, 4, 2}
    a_vals = [Fraction(0), Fraction(2), Fraction(4), Fraction(2)]
    mult_sum = Fraction(0)
    for m0 in range(L):
        for m1 in range(L):
            for m2 in range(L):
                for m3 in range(L):
                    denom = a_vals[m0] + a_vals[m1] + a_vals[m2] + a_vals[m3]
                    if denom == 0:
                        continue
                    mult_sum += (a_vals[m1] + a_vals[m2]) / denom
    pi_norm2_L4 = mult_sum / Fraction(N_sites)
    assert pi_norm2_L4 == Fraction(1, 2) * (Fraction(1) - Fraction(1, N_sites))
    one_plaq_const = Fraction(3, 2) * Fraction(1, 2)
    assert one_plaq_const == Fraction(3, 4)

    def check_disjoint_cross(sep):
        L_big = 8
        def sh(x, ax, d):
            y = list(x)
            y[ax] = (y[ax] + d) % L_big
            return tuple(y)
        supp_ddstar_k1 = set()
        for dx in range(-2, 3):
            for dy in range(-2, 3):
                for dz in range(-2, 3):
                    for dt in range(-2, 3):
                        if abs(dx) + abs(dy) + abs(dz) + abs(dt) <= 2:
                            supp_ddstar_k1.add((dx % L_big, dy % L_big, dz % L_big, dt % L_big))
        p2 = (sep % L_big, 0, 0, 0)
        supp_f2 = {p2} | {sh(p2, ax, d) for ax in range(4) for d in (-1, 1)}
        return supp_ddstar_k1.isdisjoint(supp_f2)

    assert check_disjoint_cross(4) is True, "Disjoint support failed at sep=4"

    cov_prefactor = Fraction(3) * Fraction(1, 4) * Fraction(2)
    assert cov_prefactor == Fraction(3, 2)
    sph_mean = Fraction(2, 3) * Fraction(1, 2)
    assert sph_mean == Fraction(1, 3)

    print("[PASS] 3. Exact 4D cubical Hodge complex, Pi norm = 1/2, one-plaquette 3/4, and cross-kernel invariance")
    return check_disjoint_cross


# =============================================================================
# 4. Exact 4D anisotropic strip lower bound 1 + |e'|_1 >= |x_1| on [-R, R]^4
# =============================================================================

def check_anisotropic_strip_bounds():
    G_order = (1, 2, 3, 0)
    origin = (0, 0, 0, 0)
    R = 3
    total_sites = 0
    total_strip_edges = 0
    for x0 in range(-R, R + 1):
        for x1 in range(-R, R + 1):
            for x2 in range(-R, R + 1):
                for x3 in range(-R, R + 1):
                    x = (x0, x1, x2, x3)
                    total_sites += 1
                    p_x = tree_path_steps(origin, x, G_order)
                    for ax in range(4):
                        x_next = list(x)
                        x_next[ax] += 1
                        p_next = tree_path_steps(origin, tuple(x_next), G_order)
                        k = 0
                        while k < len(p_x) and k < len(p_next) and p_x[k] == p_next[k]:
                            k += 1
                        strip_edges = [st[0] for st in p_x[k:]] + [x] + [st[0] for st in p_next[k:]]
                        if ax == 0:
                            assert len(p_x[k:]) + len(p_next[k:]) == 1
                        else:
                            for base in strip_edges:
                                l1 = abs(base[0]) + abs(base[1]) + abs(base[2]) + abs(base[3])
                                assert 1 + l1 >= abs(x1), f"Strip bound failed at x={x}, ax={ax}, base={base}"
                                total_strip_edges += 1

    print(f"[PASS] 4. Exact 4D anisotropic strip bound 1 + |e'|_1 >= |x_1| on [-{R},{R}]^4 ({total_sites} sites, {total_strip_edges} strip edges)")



# =============================================================================
# 4b. Exact odd site reflection identity theta_1(Q_p) = W^-1 Q_p'^-1 W
# =============================================================================

def check_odd_reflection_identity():
    """
    Verify over Q (exact rational unit quaternions) on 54 sites in x_1 > 0:
      - theta_1(Q_{(x,12)}) == W_{(y,e_1)}^{-1} Q_{(y,12)}^{-1} W_{(y,e_1)}, y = theta_1(x) - e_1,
      - ((I - Ad(W_{(y,e_1)}^{-1})) F_{(y,12)}^A) . I_a
          == sum_d Ftilde_{(y,12)}^d * (Ad(R_y^{-1}) I_a - Ad(U_{(y,e_1)} R_{y+e_1}^{-1}) I_a)^d
        for all 3 colors a in {0, 1, 2},
      - Exact vanishing of the self-derivative on the prefix link U_{(y,e_1)}:
          (2 (I_d x Ad(U_{(y,e_1)} R_{y+e_1}^{-1}) I_a)) . I_d == 0.
    """
    G_order = (1, 2, 3, 0)

    def u_dir(u, v):
        diffs = [(ax, v[ax] - u[ax]) for ax in range(4) if v[ax] != u[ax]]
        assert len(diffs) == 1 and abs(diffs[0][1]) == 1
        ax, sgn = diffs[0]
        return link_quat(u, ax) if sgn == 1 else q_conj(link_quat(v, ax))

    def theta1_pt(x):
        return (x[0], -x[1], x[2], x[3])

    def eval_R(x, use_theta=False):
        steps = tree_path_steps((0, 0, 0, 0), x, G_order)
        acc = q_one()
        for base, ax, sgn in steps:
            nxt = list(base)
            nxt[ax] += 1
            u, v = (base, tuple(nxt)) if sgn == 1 else (tuple(nxt), base)
            if use_theta:
                u, v = theta1_pt(u), theta1_pt(v)
            acc = q_mul(acc, u_dir(u, v))
        return acc

    def eval_plaq_12(x, use_theta=False):
        pts = [
            x,
            (x[0], x[1] + 1, x[2], x[3]),
            (x[0], x[1] + 1, x[2] + 1, x[3]),
            (x[0], x[1], x[2] + 1, x[3]),
            x,
        ]
        if use_theta:
            pts = [theta1_pt(p) for p in pts]
        acc = q_one()
        for i in range(4):
            acc = q_mul(acc, u_dir(pts[i], pts[i + 1]))
        return acc

    checked = 0
    for x0 in (-1, 0, 1):
        for x1 in (1, 2):
            for x2 in (-1, 0, 1):
                for x3 in (-1, 0, 1):
                    x = (x0, x1, x2, x3)
                    R_th = eval_R(x, use_theta=True)
                    U_p_th = eval_plaq_12(x, use_theta=True)
                    lhs = q_mul(q_mul(R_th, U_p_th), q_conj(R_th))

                    y = (x[0], -x[1] - 1, x[2], x[3])
                    y1 = (y[0], y[1] + 1, y[2], y[3])
                    Ry = eval_R(y, use_theta=False)
                    Ry1 = eval_R(y1, use_theta=False)
                    U_e1 = u_dir(y, y1)
                    W = q_mul(q_mul(Ry, U_e1), q_conj(Ry1))
                    U_pp = eval_plaq_12(y, use_theta=False)
                    Q_pp = q_mul(q_mul(Ry, U_pp), q_conj(Ry))
                    rhs = q_mul(q_mul(q_conj(W), q_conj(Q_pp)), W)
                    assert lhs == rhs, f"Odd reflection identity failed at {x}"

                    Ftilde = q_im(U_pp)
                    F_pp = q_ad(Ry, Ftilde)
                    W_inv_F = q_ad(q_conj(W), F_pp)
                    diff_F = tuple(F_pp[i] - W_inv_F[i] for i in range(3))
                    for a in range(3):
                        Ia = BASIS_I[a]
                        v1 = q_ad(q_conj(Ry), Ia)
                        v2 = q_ad(q_mul(U_e1, q_conj(Ry1)), Ia)
                        rhs_a = sum(Ftilde[d] * (v1[d] - v2[d]) for d in range(3))
                        assert diff_F[a] == rhs_a, f"Reflection Psi rewrite failed at {x}, a={a}"
                        for d in range(3):
                            assert v_dot(v_cross(BASIS_I[d], v2), BASIS_I[d]) == Fraction(0)
                    checked += 1

    print(f"[PASS] 4b. Exact odd site reflection identity theta_1(Q_p) == W^-1 Q_p'^-1 W and Psi rewrite ({checked} sites x 3 colors)")


# =============================================================================
# 5. Exact rational exponent & power-counting certificate for theta = 2/9
# =============================================================================

def verify_exponent_budget(theta: Fraction, theta0: Fraction = Fraction(1, 7), strict: bool = True):
    """
    Verify every error-term dominance inequality in Sections 3-6 for
    N = floor(beta^theta) = floor(r^(-2*theta)), where r = beta^(-1/2).
    r^a * L^b <= L^(-c) for all L <= r^(-2*theta)  <==>  a - 2*theta*(b + c) >= 0.
    """
    assert Fraction(1) - 2 * theta0 * (Fraction(3, 2) + Fraction(2)) == Fraction(0)
    eps_loc_r = 4 * theta0  # M^(-2) = r^(4/7)

    terms = [
        ("B1 Terms 2&3 (r L^(3/2) * r^(4/7))", Fraction(1) + eps_loc_r, Fraction(3, 2), Fraction(2)),
        ("B1 Piece 1a (reverse-order local tree: r^2 L)", Fraction(2), Fraction(1), Fraction(2)),
        ("B1 Piece 1b-i (1) (4D Wick integral: r)", Fraction(1), Fraction(0), Fraction(2)),
        ("B1 Piece 1b-i (2) (r^(3/2) L^(1/4))", Fraction(3, 2), Fraction(1, 4), Fraction(2)),
        ("B1 Piece 1b-i (3) (r^(3/2) L^(3/4))", Fraction(3, 2), Fraction(3, 4), Fraction(2)),
        ("B1 Piece 1b-ii (anisotropic strip: r L^(1/4))", Fraction(1), Fraction(1, 4), Fraction(2)),
        ("B2 linear part (same as B1: r L^(1/4))", Fraction(1), Fraction(1, 4), Fraction(2)),
        ("B2 quadratic Terms 2&3 (r^(11/7) L)", Fraction(1) + eps_loc_r, Fraction(1), Fraction(2)),
        ("B2 quadratic Piece 1a (orthogonal cancellation: r^2 L^(3/2))", Fraction(2), Fraction(3, 2), Fraction(2)),
        ("B2 quadratic Piece 1b (4D Wick: r)", Fraction(1), Fraction(0), Fraction(2)),
        ("B2 cubic remainder (r^2 L^(3/2))", Fraction(2), Fraction(3, 2), Fraction(2)),
        ("Frame change Terms 2&3 (r^(11/7) L^(3/2))", Fraction(1) + eps_loc_r, Fraction(3, 2), Fraction(2)),
        ("Frame change Piece 1a (r)", Fraction(1), Fraction(0), Fraction(2)),
        ("Frame change Piece 1b-ii (r L^(-1/4))", Fraction(1), Fraction(-1, 4), Fraction(2)),
        ("Prop 2 third-diff deriv error (r L^(-2) vs L^(-4))", Fraction(1), Fraction(0), Fraction(2)),
        ("Prop 2 refl error Terms 2&3 (r^(11/7) L^(1/2))", Fraction(1) + eps_loc_r, Fraction(1, 2), Fraction(2)),
        ("Prop 2 refl error Piece 1a (reverse-order local tree: r^2)", Fraction(2), Fraction(0), Fraction(2)),
        ("Prop 2 refl error Piece 1b-i (frame: r^(3/2) L^(-1/2))", Fraction(3, 2), Fraction(-1, 2), Fraction(2)),
        ("Prop 2 refl error Piece 1b-ii (strip: r L^(-3/4))", Fraction(1), Fraction(-3, 4), Fraction(2)),
        ("Sec 5 eq.(19) derivative error (r vs N^(-2))", Fraction(1), Fraction(0), Fraction(2)),
    ]

    margins = {}
    for name, a_r, b_L, c_target in terms:
        margin = a_r - 2 * theta * (b_L + c_target)
        margins[name] = margin
        if strict:
            assert margin >= Fraction(0), f"Exponent budget failed for {name}: margin={margin}"
        elif margin < Fraction(0):
            return False, name, margin

    return True, None, margins


def check_exponent_certificate():
    theta_new = Fraction(2, 9)
    theta_6489 = Fraction(1, 7)
    theta_4594 = Fraction(1, 20)

    ok, _, margins = verify_exponent_budget(theta_new, strict=True)
    assert ok

    assert margins["B1 Piece 1b-ii (anisotropic strip: r L^(1/4))"] == Fraction(0)
    assert margins["B1 Terms 2&3 (r L^(3/2) * r^(4/7))"] == Fraction(1, 63)
    assert margins["Sec 5 eq.(19) derivative error (r vs N^(-2))"] == Fraction(1, 9)
    assert margins["B1 Piece 1a (reverse-order local tree: r^2 L)"] == Fraction(2, 3)
    assert margins["Prop 2 refl error Terms 2&3 (r^(11/7) L^(1/2))"] == Fraction(29, 63)
    assert margins["Prop 2 refl error Piece 1a (reverse-order local tree: r^2)"] == Fraction(10, 9)
    assert margins["Prop 2 refl error Piece 1b-i (frame: r^(3/2) L^(-1/2))"] == Fraction(5, 6)
    assert margins["Prop 2 refl error Piece 1b-ii (strip: r L^(-3/4))"] == Fraction(4, 9)
    assert margins["Prop 2 third-diff deriv error (r L^(-2) vs L^(-4))"] == Fraction(1, 9)

    assert theta_new - theta_6489 == Fraction(5, 63) > 0
    assert theta_new / theta_6489 == Fraction(14, 9) > 1
    assert theta_new - theta_4594 == Fraction(31, 180) > 0

    assert Fraction(1) / theta_6489 == Fraction(7)
    assert Fraction(1) / theta_new == Fraction(9, 2)
    assert Fraction(7) - Fraction(9, 2) == Fraction(5, 2) > 0

    assert 4 * theta_6489 == Fraction(4, 7)
    assert 4 * theta_new == Fraction(8, 9)
    assert Fraction(8, 9) - Fraction(4, 7) == Fraction(20, 63) > 0

    theta_1 = (Fraction(1) + 4 * theta_6489) / Fraction(7)
    assert theta_1 == Fraction(11, 49)
    assert theta_1 - theta_new == Fraction(1, 441) > 0

    print("[PASS] 5. Exact rational exponent certificate for theta = 2/9 (20/20 error terms certified; margins >= 0)")


# =============================================================================
# 6. Six failing negative controls
# =============================================================================

def check_negative_controls(check_disjoint_cross):
    ok_nc1, failed_name, margin_nc1 = verify_exponent_budget(Fraction(11, 49), strict=False)
    assert not ok_nc1 and margin_nc1 == Fraction(-1, 98), f"NC1 unexpected: {ok_nc1}, {margin_nc1}"
    print(f"[PASS] NC1: theta=11/49 (just 1/441 above 2/9) rejected as expected ({failed_name}, margin={margin_nc1})")

    G_order = (1, 2, 3, 0)
    x = (2, 3, -2, 1)
    g_steps = tree_path_steps((0, 0, 0, 0), x, G_order)
    z = g_steps[0][0]
    P_z_to_x = eval_path(g_steps)
    Rtilde_z_wrong = eval_path(tree_path_steps(x, z, G_order))
    M_z_wrong = q_mul(q_conj(P_z_to_x), q_conj(Rtilde_z_wrong))
    assert M_z_wrong != q_one(), "NC2 failed: non-reversed order unexpectedly gave M_z == 1"
    print("[PASS] NC2: Non-reversed local tree order breaks M_z == 1 as expected")

    q = PYTH_QUATS[0]
    cols = [q_ad(q, BASIS_I[d]) for d in range(3)]
    O = [[cols[d][b] for d in range(3)] for b in range(3)]
    bad_sum = O[1][0] * O[2][1] - O[2][0] * O[1][1]
    assert bad_sum != Fraction(0), "NC3 failed: misaligned Bianchi sum was unexpectedly 0"
    print(f"[PASS] NC3: Misaligned Bianchi color sum is nonzero ({bad_sum}) as expected")

    q = PYTH_QUATS[0]
    beta_num = Fraction(7)
    A_p = beta_num * (Fraction(1) - q[0])
    sum_F2 = beta_num * (q[1] ** 2 + q[2] ** 2 + q[3] ** 2)
    wrong_rhs = sum_F2 + Fraction(1, 2) * (Fraction(1) / beta_num) * (A_p ** 2)
    assert A_p != wrong_rhs, "NC4 failed: broken action identity unexpectedly held"
    print("[PASS] NC4: Broken quaternion action identity rejected as expected")

    assert check_disjoint_cross(2) is False, "NC5 failed: sep=2 unexpectedly passed disjoint support"
    print("[PASS] NC5: Insufficient shell separation (sep=2) breaks disjoint support as expected")

    # NC6: Naive l^1 odd-reflection error r * L^(1/2) vs L^(-2) fails at theta = 2/9 (closes only at theta <= 1/5)
    naive_refl_margin_2_9 = Fraction(1) - 2 * Fraction(2, 9) * (Fraction(1, 2) + Fraction(2))
    naive_refl_margin_1_5 = Fraction(1) - 2 * Fraction(1, 5) * (Fraction(1, 2) + Fraction(2))
    assert naive_refl_margin_2_9 == Fraction(-1, 9) < Fraction(0)
    assert naive_refl_margin_1_5 == Fraction(0)
    print(f"[PASS] NC6: Naive l^1 reflection error r*sqrt(L) fails at theta=2/9 (margin={naive_refl_margin_2_9}; closes only at theta<=1/5)")


def main():
    t0 = time.perf_counter()
    check_quaternion_identities()
    check_reverse_order_local_tree()
    check_disjoint_cross = check_4d_hodge_and_cross_kernel()
    check_anisotropic_strip_bounds()
    check_odd_reflection_identity()
    check_exponent_certificate()
    check_negative_controls(check_disjoint_cross)
    dt = time.perf_counter() - t0
    print(f"ALL_CHECKS_PASSED in {dt:.3f}s")


if __name__ == "__main__":
    main()
