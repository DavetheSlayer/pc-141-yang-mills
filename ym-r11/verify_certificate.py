#!/usr/bin/env python3
"""
Standalone zero-dependency exact rational verifier for PC-141 block YM-R11.

Verifies:
  - Theorem 1: Three-layer coplanar singlet split on (Z/L_0 Z) x ... x (Z/L_3 Z)
    for all 16 combinations in {4,5}^4 plus L=6 and unwrapped 5-step / 4-step cylinders,
    certifying uniform hard-cutoff error exponents gamma = 5/14 (all L_mu >= 4) and
    gamma = 5/16 (all L_mu >= 5), strictly sharpening #6372's gamma = 5/6.
  - Theorem 2: Exact rational positive-character spatial polynomials w^(34), w^(33), w^(32)
    certified on s = 1 + cos(theta) in [0, 2] via adaptive rational Taylor-interval
    arithmetic, together with exact rational Bessel-ratio bounds R_j = I_{j+1}(100)/I_1(100)
    and exact sufficient two-cube tests at b = 10, N = 8 strictly beating #5945's (24, 37).
  - 5 negative controls and strict -O rejection.

Run with: python3 -I -B verify_certificate.py
"""

import itertools
import math
import sys
import time
from collections import Counter
from fractions import Fraction

# Reject python -O (assertions must be active)
if not __debug__:
    sys.stderr.write("ERROR: Do not run with -O; assertions are required.\n")
    sys.exit(2)


# ============================================================================
# PART I: Exact Lattice Geometry & Singlet-Exponent Certificate (Theorem 1)
# ============================================================================

def shift_v(v, axis, delta, Ls):
    lst = list(v)
    lst[axis] = (lst[axis] + delta) % Ls[axis]
    return tuple(lst)


def plaq_edges(pl, Ls):
    v, a, b = pl
    return [
        (v, a),
        (shift_v(v, b, 1, Ls), a),
        (v, b),
        (shift_v(v, a, 1, Ls), b),
    ]


def edge_plaqs(e, Ls):
    v, a = e
    res = []
    for b in range(4):
        if b == a:
            continue
        a1, a2 = (a, b) if a < b else (b, a)
        res.append((v, a1, a2))
        res.append((shift_v(v, b, -1, Ls), a1, a2))
    return res


def check_torus_singlet_split(Ls, gamma_cap, use_l5_weights=False):
    """
    Constructs the exact expanded face set and integrated edge set around
    p0 = ((0,0,0,0), 0, 1) on the periodic rectangular torus with periods Ls,
    assigns exact rational singlet-constraint transfers, and checks every face.
    """
    p0 = ((0, 0, 0, 0), 0, 1)
    c_edges = set(plaq_edges(p0, Ls))
    assert len(c_edges) == 4

    first_faces = {pl for e in c_edges for pl in edge_plaqs(e, Ls) if pl != p0}
    trans_first = {pl for pl in first_faces if (pl[1], pl[2]) != (0, 1)}
    copl_first = {pl for pl in first_faces if (pl[1], pl[2]) == (0, 1)}
    assert len(trans_first) == 16 and len(copl_first) == 4

    translates = {
        (shift_v((0, 0, 0, 0), 2, 1, Ls), 0, 1),
        (shift_v((0, 0, 0, 0), 2, -1, Ls), 0, 1),
        (shift_v((0, 0, 0, 0), 3, 1, Ls), 0, 1),
        (shift_v((0, 0, 0, 0), 3, -1, Ls), 0, 1),
    }
    assert len(translates) == 4
    active20 = trans_first | translates
    assert len(active20) == 20

    # Layer 2 edges: opposite edge of each trans_first (16), plus all 3 outer edges of each copl_first (12)
    trans_opp_pairs = []
    copl_opp_pairs = []
    copl_side_pairs = []
    for f in trans_first:
        es = plaq_edges(f, Ls)
        ce = [e for e in es if e in c_edges]
        assert len(ce) == 1
        oe = [e for e in es if e != ce[0] and e[1] == ce[0][1]]
        assert len(oe) == 1
        trans_opp_pairs.append((f, oe[0]))
    for f in copl_first:
        es = plaq_edges(f, Ls)
        ce = [e for e in es if e in c_edges]
        assert len(ce) == 1
        for e in es:
            if e == ce[0]:
                continue
            if e[1] == ce[0][1]:
                copl_opp_pairs.append((f, e))
            else:
                copl_side_pairs.append((f, e))

    trans_opp = {e for _, e in trans_opp_pairs}
    copl_opp = {e for _, e in copl_opp_pairs}
    copl_side = {e for _, e in copl_side_pairs}
    assert len(trans_opp) == 16 and len(copl_opp) == 4 and len(copl_side) == 8
    assert not (c_edges & trans_opp) and not (c_edges & copl_opp) and not (c_edges & copl_side)
    assert not (trans_opp & copl_opp) and not (trans_opp & copl_side) and not (copl_opp & copl_side)

    # Identify corner squares (touching 2 copl_side edges) and wrap squares (touching 2 copl_opp edges)
    l2_edges = trans_opp | copl_opp | copl_side
    second_faces = {pl for e in l2_edges for pl in edge_plaqs(e, Ls) if pl != p0 and pl not in first_faces}
    corners = {pl for pl in second_faces if len(set(plaq_edges(pl, Ls)) & copl_side) == 2}
    wraps = {pl for pl in second_faces if len(set(plaq_edges(pl, Ls)) & copl_opp) == 2}
    assert len(corners) == 4
    expected_wraps = (1 if Ls[0] == 4 else 0) + (1 if Ls[1] == 4 else 0)
    assert len(wraps) == expected_wraps

    cor_outer_pairs = []
    for f in corners:
        for e in plaq_edges(f, Ls):
            if e not in copl_side:
                cor_outer_pairs.append((f, e))
    wrap_outer_pairs = []
    for f in wraps:
        for e in plaq_edges(f, Ls):
            if e not in copl_opp:
                wrap_outer_pairs.append((f, e))

    cor_outer = {e for _, e in cor_outer_pairs}
    wrap_outer = {e for _, e in wrap_outer_pairs}
    assert len(cor_outer) == 8 and len(wrap_outer) == 2 * expected_wraps
    all_int_edges = c_edges | l2_edges | cor_outer | wrap_outer
    assert len(all_int_edges) == 4 + 16 + 4 + 8 + 8 + 2 * expected_wraps

    # Exact rational exponents
    if use_l5_weights:
        assert Ls[0] >= 5 and Ls[1] >= 5
        y_trans = Fraction(1, 4)
        y_opp = Fraction(5, 16)
        y_side = Fraction(5, 16)
        y_cor = Fraction(5, 32)
        y_wrap = Fraction(0)
    else:
        y_trans = Fraction(1, 4)
        y_opp = Fraction(5, 14)
        y_side = Fraction(15, 56)
        y_cor = Fraction(5, 56)
        y_wrap = Fraction(5, 28)

    # Accumulate net exponent on every face (starting with 0; central edges each transfer 5/4 from p0)
    exps = {}
    exps[p0] = Fraction(1)  # (4t)^j / (4t^6)^m has +1 on p0 after subtracting 4 * 5/4 = 5
    for e in c_edges:
        for pl in edge_plaqs(e, Ls):
            if pl != p0:
                exps[pl] = exps.get(pl, Fraction(0)) + Fraction(5, 4)

    def apply_transfers(pairs, weight):
        if weight == 0:
            return
        for owner, e in pairs:
            exps[owner] = exps.get(owner, Fraction(0)) - weight
            for pl in edge_plaqs(e, Ls):
                if pl != owner:
                    assert pl != p0, "Layer >= 2 edge touched central face p0!"
                    exps[pl] = exps.get(pl, Fraction(0)) + weight

    apply_transfers(trans_opp_pairs, y_trans)
    apply_transfers(copl_opp_pairs, y_opp)
    apply_transfers(copl_side_pairs, y_side)
    apply_transfers(cor_outer_pairs, y_cor)
    apply_transfers(wrap_outer_pairs, y_wrap)

    # Verify every face exponent
    assert exps[p0] == Fraction(1)
    for f in active20:
        assert exps[f] == Fraction(1), f"Active face {f} has exp {exps[f]} != 1"
    non_active_exps = Counter()
    max_non_active = Fraction(0)
    for f, val in exps.items():
        if f == p0 or f in active20:
            continue
        assert val >= 0, f"Negative exponent {val} on {f}"
        if val > max_non_active:
            max_non_active = val
        non_active_exps[val] += 1

    if max_non_active > gamma_cap:
        return False, len(exps), len(all_int_edges), max_non_active, non_active_exps

    return True, len(exps), len(all_int_edges), max_non_active, non_active_exps


def check_unwrapped_cylinder_spans():
    """
    Verifies unwrapped coordinate spans on L = (10, 10, 10, 10) (no wrap)
    and on mixed L = (4, 10, 4, 4) (spatial wrap along axis 0, unwrapped time along axis 1)
    and L = (4, 4, 10, 4) (spatial wrap along axes 0,1, unwrapped time along axis 2).
    """
    # Case 1: L = (10, 10, 10, 10) — check unwrapped span of all 40 integrated edges
    Ls = (10, 10, 10, 10)
    p0 = ((0, 0, 0, 0), 0, 1)
    c_edges = set(plaq_edges(p0, Ls))
    first_faces = {pl for e in c_edges for pl in edge_plaqs(e, Ls) if pl != p0}
    trans_first = {pl for pl in first_faces if (pl[1], pl[2]) != (0, 1)}
    copl_first = {pl for pl in first_faces if (pl[1], pl[2]) == (0, 1)}
    l2_edges = set()
    copl_side = set()
    for f in trans_first:
        ce = [e for e in plaq_edges(f, Ls) if e in c_edges][0]
        oe = [e for e in plaq_edges(f, Ls) if e != ce and e[1] == ce[1]][0]
        l2_edges.add(oe)
    for f in copl_first:
        ce = [e for e in plaq_edges(f, Ls) if e in c_edges][0]
        for e in plaq_edges(f, Ls):
            if e == ce:
                continue
            l2_edges.add(e)
            if e[1] != ce[1]:
                copl_side.add(e)
    second_faces = {pl for e in l2_edges for pl in edge_plaqs(e, Ls) if pl != p0 and pl not in first_faces}
    corners = {pl for pl in second_faces if len(set(plaq_edges(pl, Ls)) & copl_side) == 2}
    cor_outer = {e for f in corners for e in plaq_edges(f, Ls) if e not in copl_side}
    all_e = c_edges | l2_edges | cor_outer
    assert len(all_e) == 40

    def unwrap(x):
        return x if x <= 5 else x - 10

    spans = []
    for ax in range(4):
        lo = min(unwrap(e[0][ax]) for e in all_e)
        hi = max(unwrap(e[0][ax]) + (1 if e[1] == ax else 0) for e in all_e)
        spans.append((lo, hi))
    assert spans == [(-1, 2), (-1, 2), (-1, 1), (-1, 1)], f"Unexpected spans: {spans}"

    # Also verify mixed cylinder with L_0 = 4 (spatial wrap) and L_1 = 10 (unwrapped kinetic time):
    # The single wrap square along axis 0 has x_0 in [2,3] and x_1 in [0,1], so its wrap_outer edges
    # lie at x_1 in {0, 1}, strictly inside [-1, 2] and thus strictly inside the 5-step cylinder [-2, 3].
    ok_kin, nf_k, ne_k, g_k, _ = check_torus_singlet_split((4, 10, 4, 4), Fraction(5, 14), use_l5_weights=False)
    assert ok_kin and g_k == Fraction(5, 14) and ne_k == 42 and nf_k <= 195
    # And spatial insertion with L_0 = L_1 = 4 (spatial wrap) and L_2 = 10 (unwrapped time):
    ok_spa, nf_s, ne_s, g_s, _ = check_torus_singlet_split((4, 4, 10, 4), Fraction(5, 14), use_l5_weights=False)
    assert ok_spa and g_s == Fraction(5, 14) and ne_s == 44 and nf_s <= 195
    return spans


# ============================================================================
# PART II: Exact Rational Spatial Polynomials & Two-Cube Tests (Theorem 2)
# ============================================================================

# Embedded exact rational certificates (basis coefficients for (2 + chi_1)^q * chi_k)
SPATIAL_CERTS = {
    34: {
        "j0": 17,
        "target_eps": Fraction(13, 10000),
        "coeffs": [
            Fraction(103698379, 20000000000000),
            Fraction(-4073880001, 20000000000000),
            Fraction(13419079951, 3125000000000),
            Fraction(-1490503799993, 25000000000000),
            Fraction(27457946954901, 50000000000000),
            Fraction(-312406247276047, 100000000000000),
            Fraction(19004664771701, 2000000000000),
            Fraction(-1155538999483089, 100000000000000),
            Fraction(468348533414719, 100000000000000),
            Fraction(-288917446695057, 25000000000000),
            Fraction(950661093687767, 100000000000000),
            Fraction(-78243214683521, 25000000000000),
            Fraction(13827953636171, 25000000000000),
            Fraction(-6143875728299, 100000000000000),
            Fraction(238230849679, 50000000000000),
            Fraction(-12102691693, 25000000000000),
            Fraction(-1099636747, 10000000000000),
        ],
    },
    33: {
        "j0": 16,
        "target_eps": Fraction(9, 2000),
        "coeffs": [
            Fraction(480490267, 25000000000000),
            Fraction(-18880183169, 25000000000000),
            Fraction(199022463363, 12500000000000),
            Fraction(-5526664750101, 25000000000000),
            Fraction(50906228955069, 25000000000000),
            Fraction(-579193347120493, 50000000000000),
            Fraction(44042727295497, 1250000000000),
            Fraction(-214234154410119, 5000000000000),
            Fraction(434153382307519, 25000000000000),
            Fraction(-2142584112991053, 50000000000000),
            Fraction(3525006189674581, 100000000000000),
            Fraction(-580244440737447, 50000000000000),
            Fraction(41018917126711, 20000000000000),
            Fraction(-2278098926429, 10000000000000),
            Fraction(1767330867427, 100000000000000),
            Fraction(-179304645083, 100000000000000),
            Fraction(-40969198319, 100000000000000),
        ],
    },
    32: {
        "j0": 16,
        "target_eps": Fraction(7, 500),
        "coeffs": [
            Fraction(-7404809219, 100000000000000),
            Fraction(25394681959, 10000000000000),
            Fraction(-916974168871, 20000000000000),
            Fraction(26516495685067, 50000000000000),
            Fraction(-195378546135791, 50000000000000),
            Fraction(833584818604369, 50000000000000),
            Fraction(-845156259662707, 25000000000000),
            Fraction(513877941458519, 25000000000000),
            Fraction(-411149999169587, 20000000000000),
            Fraction(1691062019415073, 50000000000000),
            Fraction(-835090088006939, 50000000000000),
            Fraction(39353265818983, 10000000000000),
            Fraction(-54655393031027, 100000000000000),
            Fraction(1012498323297, 20000000000000),
            Fraction(-122087911617, 20000000000000),
            Fraction(-149228288241, 100000000000000),
        ],
    },
}


def compute_b_frac():
    """Exact rational Taylor-100 character coefficients b_j of k(g) = exp(10 chi_1(g))."""
    fact = [math.factorial(k) for k in range(105)]
    b = []
    for j in range(101):
        s = Fraction(0)
        for r in range(101):
            if j + 2 * r > 100:
                break
            s += Fraction(10 ** (j + 2 * r), fact[r] * fact[j + r + 1])
        b.append((j + 1) * s)
    return b


def exp_bracket(y_frac, order=75):
    """Exact rational lower and upper bracket for exp(y_frac)."""
    if y_frac < 0:
        lo, hi = exp_bracket(-y_frac, order)
        return Fraction(1, 1) / hi, Fraction(1, 1) / lo
    s = Fraction(0)
    term = Fraction(1)
    for m in range(order + 1):
        if m > 0:
            term = term * y_frac / m
        s += term
    nxt = term * y_frac / (order + 1)
    assert order + 2 > y_frac
    rem = nxt * Fraction(order + 2, 1) / (Fraction(order + 2, 1) - y_frac)
    return s, s + rem


def compute_R_upper(max_j=100, n_terms=165):
    """
    Exact rational upper bounds on R_j = I_{j+1}(100) / I_1(100) for 0 <= j <= max_j.
    Uses I_nu(100) = sum_{r>=0} 50^{nu+2r} / (r! (nu+r)!), exact lower bound on I_1(100)
    (truncation of positive series), and exact upper bound on I_{j+1}(100) via geometric tail.
    """
    fact = [math.factorial(k) for k in range(n_terms + max_j + 5)]
    pow50 = [50 ** k for k in range(2 * n_terms + max_j + 5)]

    def bessel_bounds(nu):
        s = Fraction(0)
        for r in range(n_terms):
            s += Fraction(pow50[nu + 2 * r], fact[r] * fact[nu + r])
        nxt = Fraction(pow50[nu + 2 * n_terms], fact[n_terms] * fact[nu + n_terms])
        # ratio of consecutive terms for r >= n_terms is <= 2500 / ((n_terms+1)*(nu+n_terms+1))
        q = Fraction(2500, (n_terms + 1) * (nu + n_terms + 1))
        assert q < 1
        tail = nxt / (1 - q)
        return s, s + tail

    I1_lo, _ = bessel_bounds(1)
    R_hi = []
    # Round each R_hi[j] UP on a 10^-15 grid to keep Fraction denominators tiny while staying 100% rigorous
    grid = 10 ** 15
    for j in range(max_j + 1):
        if j == 0:
            R_hi.append(Fraction(1))
        else:
            _, Ij_hi = bessel_bounds(j + 1)
            ratio = Ij_hi / I1_lo
            num_up = (ratio.numerator * grid + ratio.denominator - 1) // ratio.denominator
            r_up = Fraction(num_up, grid)
            assert r_up >= ratio
            R_hi.append(min(Fraction(1), r_up))
    return R_hi


def build_w_frac(b_frac, dS, j0, coeffs):
    """Builds exact rational w_j = b_j + sum_col coeffs[col] * ((2+chi_1)^q chi_k)_j."""
    assert len(coeffs) == dS - j0
    w = list(b_frac[: dS + 1])
    for idx, rc in enumerate(coeffs):
        k = j0 + 1 + idx
        q = min(k - (j0 + 1), dS - k)
        poly = {k: 1}
        for _ in range(q):
            nxt = {}
            for j, v in poly.items():
                nxt[j] = nxt.get(j, 0) + 2 * v
                nxt[j + 1] = nxt.get(j + 1, 0) + v
                if j >= 1:
                    nxt[j - 1] = nxt.get(j - 1, 0) + v
            poly = nxt
        for j, v in poly.items():
            assert j0 < j <= dS
            w[j] += rc * v
    return w


def to_s_poly(w_frac):
    """Converts sum w_j U_j(s - 1) to exact polynomial in s = 1 + cos(theta)."""
    dS = len(w_frac) - 1
    U_s = [[Fraction(1)], [Fraction(-2), Fraction(2)]]
    for j in range(2, dS + 1):
        prev1, prev2 = U_s[j - 1], U_s[j - 2]
        nxt = [Fraction(0)] * (j + 1)
        for m, v in enumerate(prev1):
            nxt[m] -= 2 * v
            nxt[m + 1] += 2 * v
        for m, v in enumerate(prev2):
            nxt[m] -= v
        U_s.append(nxt)
    P = [Fraction(0)] * (dS + 1)
    for j, wj in enumerate(w_frac):
        for m, v in enumerate(U_s[j]):
            P[m] += wj * v
    return P


DEG_E = 10
E_NEG = [Fraction((-20) ** m, math.factorial(m)) for m in range(DEG_E + 1)]
FACT_E1 = math.factorial(DEG_E + 1)


def certify_adaptive_rel_err(P_s, target_eps, init_M=64, max_depth=7):
    """
    Adaptive exact rational Taylor-interval certificate proving
        max_{s in [0, 2]} |P_s(s) * exp(20 - 20 s) - 1| <= target_eps.
    """
    dS = len(P_s) - 1
    stack = [(Fraction(2 * i, init_M), Fraction(2 * (i + 1), init_M), 0) for i in range(init_M)]
    checked = 0
    worst = Fraction(0)
    while stack:
        a, b, depth = stack.pop()
        c = (a + b) / 2
        r = (b - a) / 2
        # Guarantee 20*r <= 1/2 so exp(20*r) <= exp(1/2) < 2 for Lagrange remainder
        assert 20 * r <= Fraction(1, 2)
        Q = list(P_s)
        for k in range(dS):
            for m in range(dS - 1, k - 1, -1):
                Q[m] += c * Q[m + 1]
        R_poly = [Fraction(0)] * (dS + DEG_E + 1)
        for m, qv in enumerate(Q):
            for k, ev in enumerate(E_NEG):
                R_poly[m + k] += qv * ev
        ec_lo, ec_hi = exp_bracket(Fraction(20) - 20 * c, order=75)
        r_pows = [r ** k for k in range(len(R_poly))]
        Q_abs = sum(abs(Q[k]) * r_pows[k] for k in range(dS + 1))
        rem_e = ((20 * r) ** (DEG_E + 1)) * 2 / FACT_E1
        tail_R = sum(abs(R_poly[k]) * r_pows[k] for k in range(1, len(R_poly))) + Q_abs * rem_e
        r0 = R_poly[0]
        if r0 - tail_R <= 0:
            err = Fraction(10)
        else:
            val_lo = ec_lo * (r0 - tail_R)
            val_hi = ec_hi * (r0 + tail_R)
            err = max(abs(val_lo - 1), abs(val_hi - 1))
        if err <= target_eps:
            checked += 1
            if err > worst:
                worst = err
        else:
            if depth >= max_depth:
                return False, err, checked
            mid = (a + b) / 2
            stack.append((a, mid, depth + 1))
            stack.append((mid, b, depth + 1))
    return True, worst, checked


def main():
    t_start = time.time()
    print("=== YM-R11 Exact Rational Certificate Verifier ===")
    print()

    # ------------------------------------------------------------------
    # PART I: Theorem 1 — Exhaustive lattice & cylinder checks
    # ------------------------------------------------------------------
    print("[Part I] Checking Theorem 1 (Hard-cutoff 3-layer coplanar singlet split)...")
    max_faces_l4 = 0
    max_edges_l4 = 0
    l4_worst_gamma = Fraction(0)
    l5_worst_gamma = Fraction(0)

    # All 16 rectangular torus period combinations in {4, 5}^4
    for Ls in itertools.product((4, 5), repeat=4):
        ok4, nf4, ne4, g4, _ = check_torus_singlet_split(Ls, Fraction(5, 14), use_l5_weights=False)
        assert ok4, f"L>=4 check failed on {Ls}"
        assert nf4 <= 195 and ne4 <= 44
        max_faces_l4 = max(max_faces_l4, nf4)
        max_edges_l4 = max(max_edges_l4, ne4)
        l4_worst_gamma = max(l4_worst_gamma, g4)
        if Ls[0] >= 5 and Ls[1] >= 5:
            ok5, nf5, ne5, g5, _ = check_torus_singlet_split(Ls, Fraction(5, 16), use_l5_weights=True)
            assert ok5 and nf5 == 185 and ne5 == 40 and g5 == Fraction(5, 16)
            l5_worst_gamma = max(l5_worst_gamma, g5)

    # Also check L = (6, 6, 6, 6) and (7, 7, 7, 7) to confirm stabilization for L >= 5
    for L_big in (6, 7):
        Ls = (L_big, L_big, L_big, L_big)
        ok5, nf5, ne5, g5, dist5 = check_torus_singlet_split(Ls, Fraction(5, 16), use_l5_weights=True)
        assert ok5 and nf5 == 185 and ne5 == 40 and g5 == Fraction(5, 16)
        assert dist5 == Counter({Fraction(5, 16): 60, Fraction(1, 4): 64, Fraction(5, 32): 40})

    # Verify exact L=(4,4,4,4) distribution
    ok4_exact, nf4_ex, ne4_ex, g4_ex, dist4 = check_torus_singlet_split((4, 4, 4, 4), Fraction(5, 14), use_l5_weights=False)
    assert ok4_exact and nf4_ex == 195 and ne4_ex == 44 and g4_ex == Fraction(5, 14)
    assert dist4 == Counter({
        Fraction(5, 14): 30,
        Fraction(15, 56): 32,
        Fraction(1, 4): 64,
        Fraction(5, 28): 16,
        Fraction(5, 56): 32,
    })

    spans = check_unwrapped_cylinder_spans()
    print(f"  All 16 tori in {{4,5}}^4 + L=6,7 PASSED.")
    print(f"  L >= 4 uniform: gamma = {l4_worst_gamma} ({float(l4_worst_gamma):.6f}), max faces = {max_faces_l4}, max int edges = {max_edges_l4}")
    print(f"  L >= 5 uniform: gamma = {l5_worst_gamma} ({float(l5_worst_gamma):.6f}), faces = 185, int edges = 40")
    print(f"  Unwrapped cylinder spans (axes 0..3): {spans} -> fits 5-step kinetic [-2,3] & 4-step spatial [-2,2].")
    print()

    # ------------------------------------------------------------------
    # PART II: Theorem 2 — Exact rational two-cube tests at b=10, N=8
    # ------------------------------------------------------------------
    print("[Part II] Checking Theorem 2 (Finite-degree rational two-cube tests at b=10, N=8)...")
    b_frac = compute_b_frac()
    z_star = b_frac[0]
    _, e20_hi = exp_bracket(Fraction(20), order=80)
    delta = e20_hi * Fraction(20 ** 101, math.factorial(101))
    assert delta < Fraction(1, 10 ** 18)
    R_hi = compute_R_upper(max_j=100, n_terms=165)

    V16 = 16 ** 4
    w_certified = {}
    for dS in (34, 33, 32):
        cfg = SPATIAL_CERTS[dS]
        j0 = cfg["j0"]
        eps_t = cfg["target_eps"]
        w_f = build_w_frac(b_frac, dS, j0, cfg["coeffs"])
        assert len(w_f) == dS + 1
        assert w_f[0] == z_star
        min_w = min(w_f)
        assert min_w > 0, f"dS={dS} has non-positive w_j: {min_w}"
        P_s = to_s_poly(w_f)
        ok_eps, worst_eps, n_int = certify_adaptive_rel_err(P_s, eps_t, init_M=64, max_depth=7)
        assert ok_eps, f"dS={dS} adaptive certification failed: worst={float(worst_eps)}"
        # Exact S_j upper bound
        ratio_eps = ((1 + eps_t) / (1 - eps_t)) ** 4 - 1
        S_hi = [min(Fraction(1), R_hi[j] + ratio_eps) for j in range(101)]
        X16 = (Fraction(3 * V16, 1) / z_star) * (
            delta + sum((j + 1) * abs(b_frac[j] - (w_f[j] if j <= dS else 0)) * (S_hi[j] ** 4) for j in range(101))
        )
        w_certified[dS] = (eps_t, worst_eps, n_int, min_w, S_hi, X16)
        print(f"  w^({dS}) (j0={j0}): min(w_j) = {float(min_w):.4e} > 0, |w/k - 1| <= {eps_t} (worst {float(worst_eps):.6e}, {n_int} intervals), X_16 = {float(X16):.4e}")

    # Certify the 6 target (d_T, d_S) sufficient two-cube tests
    print()
    print("  Certified sufficient two-cube tests for Q_8 = Z_16 / Z_8^16 >= 97/100:")
    tests = [
        (24, 34, Fraction(9999, 10000)),
        (23, 34, Fraction(9995, 10000)),
        (22, 34, Fraction(9969, 10000)),
        (22, 33, Fraction(9938, 10000)),
        (21, 34, Fraction(9814, 10000)),
        (23, 32, Fraction(9920, 10000)),
        (22, 32, Fraction(9745, 10000)),
    ]
    for dT, dS, fid_target in tests:
        eps_t, _, _, _, S_hi, X16 = w_certified[dS]
        Y16 = (Fraction(3 * V16, 1) / z_star) * (
            delta + sum((j + 1) * b_frac[j] * (R_hi[j] ** 2) * (S_hi[j] ** 2) for j in range(dT + 1, 101))
        )
        factor = (1 - 2 * X16) * (1 - Y16)
        assert factor >= fid_target, f"({dT},{dS}) factor {float(factor)} < {float(fid_target)}"
        assert fid_target > Fraction(97, 100)
        basis = (dT + 1) * (dT + 2) * (2 * dT + 3) // 6
        # Print integer sufficient inequality: num * I_16 >= den * I_8^16
        # fid_target * (I_16 / I_8^16) >= 97/100  <=>  (100*fid.num) * I_16 >= (97*fid.den) * I_8^16
        lhs_int = 100 * fid_target.numerator
        rhs_int = 97 * fid_target.denominator
        g = math.gcd(lhs_int, rhs_int)
        lhs_int //= g
        rhs_int //= g
        print(f"    (d_T={dT:2d}, d_S={dS:2d}) [basis={basis:4d}]: Y_16={float(Y16):.4e}, (1-2X)(1-Y)={float(factor):.6f} >= {fid_target} => {lhs_int} I_16 >= {rhs_int} I_8^16")
    print()

    # ------------------------------------------------------------------
    # PART III: Negative Controls
    # ------------------------------------------------------------------
    print("[Part III] Running 5 negative controls...")

    # NC1: gamma < 5/14 fails at L = (4,4,4,4)
    ok_nc1, _, _, g_nc1, _ = check_torus_singlet_split((4, 4, 4, 4), Fraction(5, 14) - Fraction(1, 1000), use_l5_weights=False)
    assert not ok_nc1, "NC1 failed: gamma < 5/14 should fail at L=4"
    print(f"  NC1 PASSED: gamma = 5/14 - 1/1000 rejected on L=4 (actual max = {g_nc1}).")

    # NC2: gamma < 5/16 fails at L = (5,5,5,5)
    ok_nc2, _, _, g_nc2, _ = check_torus_singlet_split((5, 5, 5, 5), Fraction(5, 16) - Fraction(1, 1000), use_l5_weights=True)
    assert not ok_nc2, "NC2 failed: gamma < 5/16 should fail at L=5"
    print(f"  NC2 PASSED: gamma = 5/16 - 1/1000 rejected on L=5 (actual max = {g_nc2}).")

    # NC3: Overly tight eps = 1/10000 rejected for w^(34)
    w34 = build_w_frac(b_frac, 34, 17, SPATIAL_CERTS[34]["coeffs"])
    ok_nc3, worst_nc3, _ = certify_adaptive_rel_err(to_s_poly(w34), Fraction(1, 10000), init_M=64, max_depth=3)
    assert not ok_nc3, "NC3 failed: eps=1e-4 should fail for w^(34)"
    print(f"  NC3 PASSED: eps = 1/10000 rejected for w^(34) (encountered {float(worst_nc3):.4e}).")

    # NC4: Negative character coefficient rejected
    bad_coeffs = list(SPATIAL_CERTS[33]["coeffs"])
    bad_coeffs[-1] -= Fraction(1, 100)
    w33_bad = build_w_frac(b_frac, 33, 16, bad_coeffs)
    assert min(w33_bad) < 0, "NC4 failed: perturbed w^(33) should have negative coeff"
    print(f"  NC4 PASSED: perturbed w^(33) has min(w_j) = {float(min(w33_bad)):.4e} < 0 (rejected).")

    # NC5: d_T = 20 with w^(34) fails satisfiability ((1-2X)(1-Y) < 0.97)
    _, _, _, _, S34, X34 = w_certified[34]
    Y20 = (Fraction(3 * V16, 1) / z_star) * (
        delta + sum((j + 1) * b_frac[j] * (R_hi[j] ** 2) * (S34[j] ** 2) for j in range(21, 101))
    )
    fac20 = (1 - 2 * X34) * (1 - Y20)
    assert fac20 < Fraction(97, 100), "NC5 failed: d_T=20 should fall below 0.97"
    print(f"  NC5 PASSED: (d_T=20, d_S=34) has (1-2X)(1-Y) = {float(fac20):.6f} < 0.97 (rejected).")

    elapsed = time.time() - t_start
    print()
    print(f"ALL_CHECKS_PASSED in {elapsed:.3f}s")


if __name__ == "__main__":
    main()
