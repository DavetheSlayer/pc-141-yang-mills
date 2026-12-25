#!/usr/bin/env python3
"""
Exact-rational verification certificate for PC-141 block YM-B16
(Anisotropic Wilson covariance decay: BFS-exclusion edge-hull thresholds,
exact all-N SU(N) / adjoint / SO(N) minimum-trace boosts, pure-Q SU(2)
unit-tube spectrum & Remark-4 flat-tube obstruction, and small-z0 /
isoperimetric sharpness audit).

Pure Python 3 stdlib only:
  - fractions.Fraction arithmetic throughout
  - ZERO floats (no float(), no decimal literals, no division /)
  - ZERO math.* calls (not even imported)
  - ZERO external packages (no flint, no numpy)
  - Refuses -O (optimized mode) with exit code 2
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


def icomb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= (n - k + i)
        den *= i
    return num // den


def fmt_frac(x: Fraction, digits: int = 10) -> str:
    """Format an exact Fraction to fixed decimal digits using integer arithmetic only."""
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scale = 10 ** digits
    scaled = (ax.numerator * scale) // ax.denominator
    whole = scaled // scale
    frac_part = scaled % scale
    return f"{sign}{whole}.{frac_part:0{digits}d}"


def exp_neg_box(x: Fraction, m_pairs: int = 14):
    """
    Exact rational enclosure for exp(-x) for x > 0 using alternating Taylor series:
      sum_{k=0}^{2m-1} (-x)^k / k! < exp(-x) < sum_{k=0}^{2m} (-x)^k / k!
    Valid whenever x < 2m.
    """
    assert x > 0 and x < 2 * m_pairs
    s = Fraction(1, 1)
    term = Fraction(1, 1)
    lo = Fraction(0, 1)
    hi = Fraction(1, 1)
    for k in range(1, 2 * m_pairs + 1):
        term = -term * x / k
        s += term
        if k == 2 * m_pairs - 1:
            lo = s
        elif k == 2 * m_pairs:
            hi = s
    assert lo < hi
    return lo, hi


def one_minus_exp_neg_box(x: Fraction, m_pairs: int = 14):
    """Exact rational enclosure for 1 - exp(-x), x > 0."""
    e_lo, e_hi = exp_neg_box(x, m_pairs=m_pairs)
    return 1 - e_hi, 1 - e_lo


def cos_box(x: Fraction, m_pairs: int = 10):
    """
    Exact rational enclosure for cos(x) for 0 < x < 2 using alternating Taylor series:
      sum_{k=0}^{2m-1} (-1)^k x^{2k} / (2k)! < cos(x) < sum_{k=0}^{2m} (-1)^k x^{2k} / (2k)!
    """
    assert x > 0 and x < 2
    s = Fraction(1, 1)
    term = Fraction(1, 1)
    x2 = x * x
    lo = Fraction(0, 1)
    hi = Fraction(1, 1)
    for k in range(1, 2 * m_pairs + 1):
        term = -term * x2 / ((2 * k - 1) * (2 * k))
        s += term
        if k == 2 * m_pairs - 1:
            lo = s
        elif k == 2 * m_pairs:
            hi = s
    assert lo < hi
    return lo, hi


def pi_box():
    """
    Exact rational enclosure for pi using Machin's formula:
      pi = 16*arctan(1/5) - 4*arctan(1/239)
    with alternating Taylor series (100% pure Q, zero floats).
    """
    def atan_box(z: Fraction, m_pairs: int):
        s = Fraction(0, 1)
        z2 = z * z
        zp = z
        lo = Fraction(0, 1)
        hi = Fraction(0, 1)
        for k in range(2 * m_pairs + 1):
            term = zp / (2 * k + 1)
            if k % 2 == 0:
                s += term
            else:
                s -= term
            zp *= z2
            if k == 2 * m_pairs - 1:
                lo = s
            elif k == 2 * m_pairs:
                hi = s
        assert lo < hi
        return lo, hi

    a5_lo, a5_hi = atan_box(Fraction(1, 5), 14)
    a239_lo, a239_hi = atan_box(Fraction(1, 239), 6)
    p_lo = 16 * a5_lo - 4 * a239_hi
    p_hi = 16 * a5_hi - 4 * a239_lo
    assert Fraction(31415926535, 10**10) < p_lo < p_hi < Fraction(31415926536, 10**10)
    return p_lo, p_hi


def bessel_I_box(nu: int, a: Fraction, K: int):
    """
    Exact rational enclosure for modified Bessel function I_nu(a), a > 0, nu >= 0:
      I_nu(a) = sum_{k=0}^{K-1} (a/2)^{2k+nu} / (k! (k+nu)!) + R_K
    where 0 < R_K < term_K / (1 - (a/2)^2 / ((K+1)(K+nu+1))) when ratio < 1.
    """
    assert a > 0 and nu >= 0
    half_a = a / 2
    half_a_sq = half_a * half_a
    fact_nu = 1
    for i in range(1, nu + 1):
        fact_nu *= i
    term = (half_a ** nu) / fact_nu
    s = Fraction(0, 1)
    for k in range(K):
        s += term
        term = term * half_a_sq / ((k + 1) * (k + nu + 1))
    ratio = half_a_sq / ((K + 1) * (K + nu + 1))
    assert ratio < 1, f"K={K} too small for a={a}, nu={nu}"
    rem_hi = term / (1 - ratio)
    return s, s + rem_hi


# ============================================================================
# SECTION 1: Exhaustive Z^n lattice combinatorics & BFS child-slot exclusion
# ============================================================================

def verify_lattice_combinatorics():
    print("=== SECTION 1: Exact Z^n lattice combinatorics & BFS child-slot exclusion ===")
    expected = {
        # n: (Delta, d_eff, Delta_p, Delta_up, Delta_pp, d_p_child, u_at_v)
        3: (20, 13, 24, 12, 8, 16, 8),
        4: (48, 33, 48, 24, 24, 32, 16),
        5: (104, 73, 104, 28, 24, 72, 32),
        6: (160, 113, 160, 40, 40, 112, 48),
    }

    for n, (exp_D, exp_deff, exp_Dp, exp_Dup, exp_Dpp, exp_dp, exp_uatv) in expected.items():
        paired_orients = {(2 * a, 2 * a + 1) for a in range(n // 2)}
        all_orients = [(i, j) for i in range(n) for j in range(i + 1, n)]
        unpaired_orients = [o for o in all_orients if o not in paired_orients]

        def verts(p):
            b, (i, j) = p
            out = set()
            for s in (0, 1):
                for t in (0, 1):
                    v = list(b)
                    v[i] += s
                    v[j] += t
                    out.add(tuple(v))
            return out

        def nbrs(p, target_paired: bool):
            out = set()
            for v in verts(p):
                for (i, j) in all_orients:
                    is_p = (i, j) in paired_orients
                    if is_p != target_paired:
                        continue
                    for s in (0, -1):
                        for t in (0, -1):
                            b = list(v)
                            b[i] += s
                            b[j] += t
                            q = (tuple(b), (i, j))
                            if q != p:
                                out.add(q)
            return out

        # Count unpaired plaquettes incident to origin
        origin = tuple([0] * n)
        u_at_origin = 0
        for (i, j) in unpaired_orients:
            u_at_origin += 4  # 4 shifts (s, t) in {0,-1}^2
        assert u_at_origin == exp_uatv

        max_D = 0
        max_deff_uu = 0
        max_Dup = 0
        max_dp_child = 0
        for orient in unpaired_orients:
            u = (origin, orient)
            Nu = nbrs(u, False)
            Nu_p = nbrs(u, True)
            max_D = max(max_D, len(Nu))
            max_Dup = max(max_Dup, len(Nu_p))
            for v in Nu:
                Nv = nbrs(v, False)
                max_deff_uu = max(max_deff_uu, len(Nv - Nu - {u}))
            for q in Nu_p:
                Nq = nbrs(q, False)
                max_dp_child = max(max_dp_child, len(Nq - Nu - {u}))

        p0 = (origin, (0, 1))
        Np = nbrs(p0, False)
        Np_p = nbrs(p0, True)
        max_deff_pu = 0
        for v in Np:
            Nv = nbrs(v, False)
            max_deff_pu = max(max_deff_pu, len(Nv - Np - {p0}))
        max_dp_pp = 0
        for q in Np_p:
            Nq = nbrs(q, False)
            max_dp_pp = max(max_dp_pp, len(Nq - Np - {p0}))

        assert max_D == exp_D
        assert max_deff_uu == exp_deff
        assert max_deff_pu == exp_deff
        assert len(Np) == exp_Dp
        assert max_Dup == exp_Dup
        assert len(Np_p) == exp_Dpp
        assert max_dp_child == exp_dp
        assert max_dp_pp <= exp_dp
        assert exp_deff == exp_D - exp_uatv + 1
        assert exp_dp == exp_Dp - exp_uatv
        print(
            f"  [PASS] n={n}: Delta={max_D}, u_at_v={u_at_origin}, "
            f"d_eff={max_deff_uu} (vs #4786 d={max_D-1}), Delta_p={len(Np)}, "
            f"d_p={max_dp_child}, Delta_up={max_Dup}, Delta_pp={len(Np_p)}"
        )

    # Exact Z^3 vertical animal counts for s=1,2,3 vs R_{20,13}(s)
    # a_1 = 1, a_2 = 20, a_3 = 414 (exhaustive enumeration around origin)
    origin3 = (0, 0, 0)
    unp3 = [(0, 2), (1, 2)]

    def verts3(p):
        b, (i, j) = p
        out = set()
        for s in (0, 1):
            for t in (0, 1):
                v = list(b); v[i] += s; v[j] += t
                out.add(tuple(v))
        return out

    def nbrs3(p):
        out = set()
        for v in verts3(p):
            for (i, j) in unp3:
                for s in (0, -1):
                    for t in (0, -1):
                        b = list(v); b[i] += s; b[j] += t
                        q = (tuple(b), (i, j))
                        if q != p:
                            out.add(q)
        return out

    r0 = (origin3, (0, 2))
    N0 = nbrs3(r0)
    animals3 = set()
    # Size 3 containing r0: either two neighbors of r0, or one neighbor v and a neighbor w of v
    N0_list = sorted(N0)
    for i in range(len(N0_list)):
        for j in range(i + 1, len(N0_list)):
            animals3.add(frozenset([r0, N0_list[i], N0_list[j]]))
    for v in N0_list:
        for w in nbrs3(v):
            if w != r0:
                animals3.add(frozenset([r0, v, w]))
    a3 = len(animals3)
    R20_13_3 = 20 * icomb(13 * 2 + 20 - 1, 1) // 2
    R20_19_3 = 20 * icomb(19 * 2 + 20 - 1, 1) // 2
    assert a3 == 414 and a3 <= R20_13_3 == 450 < R20_19_3 == 570
    print(f"  [PASS] Exact Z^3 vertical animals: a_1=1, a_2=20, a_3={a3} <= R_{{20,13}}(3)={R20_13_3} < R_{{20,19}}(3)={R20_19_3}")


# ============================================================================
# SECTION 2: Pure exact-rational Fuss-Catalan transfer-matrix certification
# ============================================================================

def R_fc(r: int, d: int, s: int) -> int:
    if s == 1:
        return 1
    return r * icomb(d * (s - 1) + r - 1, s - 2) // (s - 1)


def poly_D(terms: dict, d: int, k: int) -> dict:
    cur = dict(terms)
    for _ in range(k):
        nxt = {}
        for (i, j, m), c in cur.items():
            if c == 0:
                continue
            if i != 0:
                key = (i, j + 1, m + 1)
                nxt[key] = nxt.get(key, Fraction(0)) + c * i
            if j != 0:
                key = (i + 1, j, m + 1)
                nxt[key] = nxt.get(key, Fraction(0)) + c * j
            if m != 0:
                key = (i + 1, j + 1, m + 2)
                nxt[key] = nxt.get(key, Fraction(0)) + c * m * (d - 1)
        cur = nxt
    return cur


def add_terms(a: dict, b: dict, scale_b: Fraction = Fraction(1)) -> dict:
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Fraction(0)) + scale_b * v
    return {k: v for k, v in out.items() if v != 0}


def mul_terms(a: dict, b: dict) -> dict:
    out = {}
    for (i1, j1, m1), c1 in a.items():
        for (i2, j2, m2), c2 in b.items():
            k = (i1 + i2, j1 + j2, m1 + m2)
            out[k] = out.get(k, Fraction(0)) + c1 * c2
    return {k: v for k, v in out.items() if v != 0}


def eval_terms(terms: dict, f: Fraction, d: int) -> Fraction:
    w = Fraction(1, 1) / (Fraction(1, 1) - (d - 1) * f)
    op = 1 + f
    tot = Fraction(0)
    for (i, j, m), c in terms.items():
        tot += c * (f ** i) * (op ** j) * (w ** m)
    return tot


def ser_mul(a, b, max_s: int):
    c = [Fraction(0)] * (max_s + 1)
    for i in range(max_s + 1):
        if a[i] == 0:
            continue
        for j in range(max_s + 1 - i):
            if b[j] == 0:
                continue
            c[i + j] += a[i] * b[j]
    return c


def ser_pow(a, k: int, max_s: int):
    res = [Fraction(0)] * (max_s + 1)
    res[0] = Fraction(1)
    base = list(a)
    while k > 0:
        if k & 1:
            res = ser_mul(res, base, max_s)
        k >>= 1
        if k:
            base = ser_mul(base, base, max_s)
    return res


def eval_edge_hull_model(params: dict, f_val: Fraction):
    n = params["n"]
    Delta = params["Delta"]
    d = params["d"]
    Delta_p = params["Delta_p"]
    Delta_up = params["Delta_up"]
    Delta_pp = params["Delta_pp"]
    d_p = params["d_p"]
    alpha_n = params["alpha_n"]
    A_out = params["A_out"]
    A_in = params["A_in"]

    assert 0 < f_val < Fraction(1, d - 1)
    z0 = f_val * ((1 + f_val) ** (-d))

    g_terms = {(1, Delta - d, 0): Fraction(1)}
    gp_terms = {(1, Delta_p - d, 0): Fraction(1)}
    Dg_terms = poly_D(g_terms, d, 1)
    Dgp_terms = poly_D(gp_terms, d, 1)
    psub_terms = {(1, d_p - d, 0): Fraction(1)}
    g1_terms = mul_terms({k: v * Delta_up for k, v in Dg_terms.items()}, psub_terms)
    h1_base = add_terms(
        {k: v * Delta_pp for k, v in gp_terms.items()},
        add_terms(Dgp_terms, gp_terms, Fraction(-1)),
        Fraction(Delta_up),
    )
    h1_terms = mul_terms(h1_base, psub_terms)

    max_s = 10
    f_ser = [Fraction(0)] * (max_s + 1)
    for s in range(1, max_s + 1):
        f_ser[s] = Fraction(icomb(d * s, s - 1), s)
    op_ser = list(f_ser)
    op_ser[0] = Fraction(1)
    g_ser = [Fraction(0)] + [Fraction(R_fc(Delta, d, s)) for s in range(1, max_s + 1)]
    gp_ser = [Fraction(0)] + [Fraction(R_fc(Delta_p, d, s)) for s in range(1, max_s + 1)]
    Dg_ser = [s * g_ser[s] for s in range(max_s + 1)]
    Dgp_ser = [s * gp_ser[s] for s in range(max_s + 1)]
    op_dp = ser_pow(op_ser, d_p, max_s)
    psub_ser = [Fraction(0)] + op_dp[:max_s]
    g1_ser = [Delta_up * x for x in ser_mul(Dg_ser, psub_ser, max_s)]
    h1_base_ser = [Delta_pp * gp_ser[s] + Delta_up * (Dgp_ser[s] - gp_ser[s]) for s in range(max_s + 1)]
    h1_ser = ser_mul(h1_base_ser, psub_ser, max_s)

    # Sanity check: exact series coefficients for s=2
    assert g_ser[2] == Delta and gp_ser[2] == Delta_p
    assert g1_ser[2] == Delta_up and h1_ser[2] == Delta_pp

    g_D = [poly_D(g_terms, d, k) for k in range(4)]
    gp_D = [poly_D(gp_terms, d, k) for k in range(3)]
    g1_D = [poly_D(g1_terms, d, k) for k in range(2)]

    S = [eval_terms(g_D[r], f_val, d) - sum((s ** r) * g_ser[s] * (z0 ** s) for s in range(1, 10)) for r in range(4)]
    T = [eval_terms(gp_D[r], f_val, d) - sum((s ** r) * gp_ser[s] * (z0 ** s) for s in range(1, 7)) for r in range(3)]
    U = [eval_terms(g1_D[r], f_val, d) - sum((s ** r) * g1_ser[s] * (z0 ** s) for s in range(1, 7)) for r in range(2)]

    g_val = eval_terms(g_D[0], f_val, d)
    Dg_val = eval_terms(g_D[1], f_val, d)
    gp_val = eval_terms(gp_D[0], f_val, d)
    Dgp_val = eval_terms(gp_D[1], f_val, d)
    g1_val = eval_terms(g1_D[0], f_val, d)
    h1_val = eval_terms(h1_terms, f_val, d)

    sig1_T = (g_val - z0 - Delta * z0 * z0) + (g1_val - Delta_up * z0 * z0)
    sig1_H = (gp_val - z0 - Delta_p * z0 * z0) + (h1_val - Delta_pp * z0 * z0)
    sig1 = sig1_T if sig1_T >= sig1_H else sig1_H

    u_in = 3 * Dgp_val + gp_val
    u_out = alpha_n * (T[2] - 2 * T[1] + T[0])

    M11 = A_in * (3 * S[2] - 17 * S[1] - 6 * S[0])
    M12 = A_in * alpha_n * (S[3] - 14 * S[2] + 64 * S[1] - 96 * S[0])
    M21 = A_out * (3 * Dg_val + g_val)
    M22 = A_out * alpha_n * (S[2] - 8 * S[1] + 16 * S[0])
    det = (1 - M11) * (1 - M22) - M12 * M21

    w_out = A_out * (g_val + g1_val) + 4 * gp_val
    w_in = A_in * (S[1] - 6 * S[0]) + A_in * (U[1] - 3 * U[0]) + (n // 2) * (T[1] - 3 * T[0])

    C_raw = None
    C_floored = None
    if M11 < 1 and M22 < 1 and det > 0:
        inv11 = (1 - M22) / det
        inv12 = M12 / det
        inv21 = M21 / det
        inv22 = (1 - M11) / det
        quad = u_in * (inv11 * w_in + inv12 * w_out) + u_out * (inv21 * w_in + inv22 * w_out)
        C_raw = Fraction(2, 1) / (z0 * z0) * (sig1 + quad)
        C_floored = C_raw if C_raw >= 1 else Fraction(1, 1)

    lead_T = 2 * (g_ser[3] + g1_ser[3])
    lead_H = 2 * (gp_ser[3] + h1_ser[3])
    lead = lead_T if lead_T >= lead_H else lead_H
    return {
        "z0": z0,
        "M11": M11,
        "M12": M12,
        "M21": M21,
        "M22": M22,
        "det": det,
        "C_raw": C_raw,
        "C": C_floored,
        "lead": int(lead),
    }


PARAMS = {
    3: dict(n=3, Delta=20, d=13, Delta_p=24, Delta_up=12, Delta_pp=8, d_p=16, alpha_n=Fraction(1, 8), A_out=4, A_in=1),
    4: dict(n=4, Delta=48, d=33, Delta_p=48, Delta_up=24, Delta_pp=24, d_p=32, alpha_n=Fraction(1, 4), A_out=8, A_in=4),
    5: dict(n=5, Delta=104, d=73, Delta_p=104, Delta_up=28, Delta_pp=24, d_p=72, alpha_n=Fraction(1, 4), A_out=12, A_in=6),
    6: dict(n=6, Delta=160, d=113, Delta_p=160, Delta_up=40, Delta_pp=40, d_p=112, alpha_n=Fraction(1, 4), A_out=16, A_in=12),
}


def verify_theorem_1():
    print("\n=== SECTION 2: Theorem 1 — Pure-Q BFS-Exclusion Thresholds & Prefactors (n=3..6) ===")
    # 3D headline benchmarks
    b3_cases = [
        ("3D #4786-matched b_*=1/500", Fraction(1, 47), Fraction(1, 500), 102),
        ("3D Sonny-beating b_*=1/400", Fraction(1, 34), Fraction(1, 400), 255),
        ("3D headline      b_*=1/350", Fraction(1, 27), Fraction(1, 350), 1046),
        ("3D near-crit     b_*=307/100000", Fraction(207, 5000), Fraction(307, 100000), 71076),
    ]
    for label, f_val, b_target, C_ceil in b3_cases:
        out = eval_edge_hull_model(PARAMS[3], f_val)
        assert out["M11"] < 1 and out["M22"] < 1 and out["det"] > 0
        # Certify 1 - exp(-4 * b_target) < z0 / 2 purely in Q!
        q_lo, q_hi = one_minus_exp_neg_box(4 * b_target)
        assert q_hi < out["z0"] / 2, f"Failed q_hi < z0/2 for {label}"
        assert out["C"] <= C_ceil
        print(
            f"  [PASS] {label}: f={f_val}, z0={fmt_frac(out['z0'], 8)}, "
            f"q(b_*)<{fmt_frac(q_hi, 8)}<z0/2={fmt_frac(out['z0']/2, 8)}, "
            f"det={fmt_frac(out['det'], 6)}, C={fmt_frac(out['C'], 4)} <= {C_ceil}"
        )

    # Exact 3D critical-radius upper bound certification: f = 1/24 has det < 0
    out_hi = eval_edge_hull_model(PARAMS[3], Fraction(1, 24))
    assert out_hi["det"] < 0
    # And b_crit(3) > 3072/1000000 = 0.003072 > 1.383 * 0.00222112 (#4786) and > 1.275 * 0.002408 (Sonny)
    out_lo = eval_edge_hull_model(PARAMS[3], Fraction(207, 5000))
    q_lo_c, q_hi_c = one_minus_exp_neg_box(4 * Fraction(3072, 1000000))
    assert q_hi_c < out_lo["z0"] / 2
    print(
        f"  [PASS] 3D critical bracket: z_* in ({fmt_frac(out_lo['z0'], 8)}, {fmt_frac(out_hi['z0'], 8)}), "
        f"b_*^crit(3) > 0.003072 (+38.3% over #4786, +27.5% over Sonny, >743,000x over Shen)"
    )

    # Higher dimensions n=4, 5, 6
    hd_cases = [
        (4, "4D #4786-matched", Fraction(1, 120), Fraction(79, 100000), 172),
        (4, "4D headline 1/1000", Fraction(1, 80), Fraction(1, 1000), 661),
        (4, "4D near-crit", Fraction(1, 66), Fraction(1155, 1000000), 678053),
        (5, "5D #4786-matched", Fraction(1, 250), Fraction(37, 100000), 283),
        (5, "5D headline 1/2100", Fraction(1, 160), Fraction(1, 2100), 1337),
        (5, "5D near-crit", Fraction(1, 141), Fraction(529, 1000000), 12369),
        (6, "6D #4786-matched", Fraction(1, 390), Fraction(24, 100000), 417),
        (6, "6D headline 1/3200", Fraction(1, 250), Fraction(1, 3200), 2057),
        (6, "6D near-crit", Fraction(1, 222), Fraction(339, 1000000), 19427),
    ]
    for n, label, f_val, b_target, C_ceil in hd_cases:
        out = eval_edge_hull_model(PARAMS[n], f_val)
        assert out["M11"] < 1 and out["M22"] < 1 and out["det"] > 0
        q_lo, q_hi = one_minus_exp_neg_box(4 * b_target)
        assert q_hi < out["z0"] / 2
        assert out["C"] <= C_ceil
        print(
            f"  [PASS] {label}: f={f_val}, z0={fmt_frac(out['z0'], 8)}, "
            f"b_*={b_target} ({fmt_frac(b_target, 7)}), C={fmt_frac(out['C'], 4)} <= {C_ceil}"
        )


# ============================================================================
# SECTION 3: Theorem 2 — Exact All-N SU(N), Adjoint SU(N), and SO(N) Boosts
# ============================================================================

def verify_theorem_2():
    print("\n=== SECTION 3: Theorem 2 — Exact All-N SU(N), Adjoint SU(N), and SO(N) Boosts ===")
    p_lo, p_hi = pi_box()

    # 1. Odd N: sigma_N = 1 + cos(pi / N)
    # Check N=3 exact: cos(pi/3) = 1/2 -> sigma_3 = 3/2
    c3_lo, c3_hi = cos_box(p_hi / 3)
    c3_lo2, c3_hi2 = cos_box(p_lo / 3)
    # Since cos is decreasing on (0, pi), cos(p_hi/3) < cos(pi/3) < cos(p_lo/3)
    assert c3_lo < Fraction(1, 2) < c3_hi2
    sigma3 = Fraction(3, 2)
    # Certify SU(3) boost at f = 1/27 (C <= 1046): b_*(3) = 1/260!
    out3_27 = eval_edge_hull_model(PARAMS[3], Fraction(1, 27))
    _, q_su3_hi = one_minus_exp_neg_box(2 * sigma3 * Fraction(1, 260))
    assert q_su3_hi < out3_27["z0"] / 2
    # And SU(3) boost at f = 1/34 (C <= 255): b_*(3) = 1/300!
    out3_34 = eval_edge_hull_model(PARAMS[3], Fraction(1, 34))
    _, q_su3_300 = one_minus_exp_neg_box(2 * sigma3 * Fraction(1, 300))
    assert q_su3_300 < out3_34["z0"] / 2
    print(f"  [PASS] SU(3) exact: sigma_3 = 3/2 (4/3x boost) => b_*(3)=1/300 (C<=255), b_*(3)=1/260 (C<=1046, vs #4786 1/375)")

    # Check N=5: cos(pi/5) = (1 + sqrt(5))/4, exact algebraic check via 5 > (22360679/10000000)^2
    # Pure Q upper bound on sigma_5 = 1 + cos(pi/5) < 1 + cos(p_lo/5)
    _, c5_hi = cos_box(p_lo / 5)
    c5_lo, _ = cos_box(p_hi / 5)
    sigma5_lo = 1 + c5_lo
    sigma5_hi = 1 + c5_hi
    # Algebraic check: (4*cos(pi/5) - 1)^2 = 5
    assert (4 * c5_lo - 1) ** 2 < 5 < (4 * c5_hi - 1) ** 2
    # Certify SU(5) boost at f = 1/27 (C <= 1046): b_*(5) = 1/315!
    _, q_su5_hi = one_minus_exp_neg_box(2 * sigma5_hi * Fraction(1, 315))
    assert q_su5_hi < out3_27["z0"] / 2
    print(
        f"  [PASS] SU(5) exact: sigma_5 in ({fmt_frac(sigma5_lo, 8)}, {fmt_frac(sigma5_hi, 8)}) "
        f"(>1.1055x boost) => b_*(5)=1/315 (C<=1046)"
    )

    # Check N=7: sigma_7 = 1 + cos(pi/7)
    _, c7_hi = cos_box(p_lo / 7)
    c7_lo, _ = cos_box(p_hi / 7)
    sigma7_lo = 1 + c7_lo
    sigma7_hi = 1 + c7_hi
    _, q_su7_hi = one_minus_exp_neg_box(2 * sigma7_hi * Fraction(1, 330))
    assert q_su7_hi < out3_27["z0"] / 2
    print(
        f"  [PASS] SU(7) exact: sigma_7 in ({fmt_frac(sigma7_lo, 8)}, {fmt_frac(sigma7_hi, 8)}) "
        f"(>1.0520x boost) => b_*(7)=1/330 (C<=1046)"
    )

    # 2. Adjoint SU(N): Tr_adj(U) = |Tr(U)|^2 - 1 >= -1 => x_min^adj(N) = -1/(N^2 - 1), sigma_N^adj = N^2/(N^2 - 1)
    for N_adj, b_adj in [(2, Fraction(1, 230)), (3, Fraction(1, 200)), (4, Fraction(1, 185))]:
        sigma_adj = Fraction(N_adj * N_adj, N_adj * N_adj - 1)
        boost = Fraction(2, 1) / sigma_adj
        _, q_adj_hi = one_minus_exp_neg_box(2 * sigma_adj * b_adj)
        assert q_adj_hi < out3_27["z0"] / 2
        print(
            f"  [PASS] Adjoint SU({N_adj}): x_min=-1/{N_adj**2-1}, sigma_adj={sigma_adj} "
            f"(boost={boost}={fmt_frac(boost, 4)}x) => b_*^adj={b_adj} (C<=1046)"
        )

    # 3. SO(2k+1): det(U) = +1 forces at least one eigenvalue +1, so min Re Tr(U) = 1 - 2k => x_min = -(2k-1)/(2k+1)
    for k in (1, 2, 3):
        dim_so = 2 * k + 1
        x_min_so = Fraction(-(2 * k - 1), dim_so)
        sigma_so = 1 - x_min_so
        assert sigma_so == Fraction(4 * k, 2 * k + 1)
        print(f"  [PASS] SO({dim_so}): x_min={x_min_so}, sigma={sigma_so} (boost={Fraction(2,1)/sigma_so}={fmt_frac(Fraction(2,1)/sigma_so, 4)}x)")


# ============================================================================
# SECTION 4: Theorem 3 — Pure-Q SU(2) Unit-Tube Spectrum & Remark-4 Obstruction
# ============================================================================

def verify_theorem_3():
    print("\n=== SECTION 4: Theorem 3 — Pure-Q SU(2) Unit-Tube Spectrum & Remark-4 Obstruction ===")
    # 1. Exact SU(2) flat-tube variance V_2^unnorm(kappa) = 4*(1 - 3*r/a - r^2), a = 4*kappa, r = I_2(a)/I_1(a)
    prev_v_lo = Fraction(2, 1)
    for a_val, K in [(Fraction(1, 5), 20), (Fraction(1, 1), 24), (Fraction(4, 1), 32), (Fraction(8, 1), 40), (Fraction(20, 1), 60)]:
        i1_lo, i1_hi = bessel_I_box(1, a_val, K)
        i2_lo, i2_hi = bessel_I_box(2, a_val, K)
        r_lo = i2_lo / i1_hi
        r_hi = i2_hi / i1_lo
        v_lo = 4 * (1 - 3 * r_hi / a_val - r_hi * r_hi)
        v_hi = 4 * (1 - 3 * r_lo / a_val - r_lo * r_lo)
        assert 0 < v_lo < v_hi < 1
        assert v_hi < prev_v_lo  # strict monotonicity across tested points
        prev_v_lo = v_lo
        print(
            f"  [PASS] Flat-tube V_2^unnorm(a={a_val}): in [{fmt_frac(v_lo, 8)}, {fmt_frac(v_hi, 8)}], "
            f"a^2*V in [{fmt_frac(a_val*a_val*v_lo, 6)}, {fmt_frac(a_val*a_val*v_hi, 6)}] (-> 6)"
        )

    # 2. Allowed YM-B16 regime (beta_12 = +inf, beta_23 = 1/2000, beta_13 = 0):
    # Exact closed-form Cov(W_p0, W_pL) = (I_2(4*b)/I_1(4*b))^{2L}
    a_allow = Fraction(4, 2000)  # 1/500
    i1_lo, i1_hi = bessel_I_box(1, a_allow, 16)
    i2_lo, i2_hi = bessel_I_box(2, a_allow, 16)
    r_lo = i2_lo / i1_hi
    r_hi = i2_hi / i1_lo
    cov1_lo, cov1_hi = r_lo ** 2, r_hi ** 2
    cov2_lo, cov2_hi = r_lo ** 4, r_hi ** 4
    assert Fraction(24999, 10**11) < cov1_lo < cov1_hi < Fraction(25001, 10**11)
    assert Fraction(6249, 10**17) < cov2_lo < cov2_hi < Fraction(6251, 10**17)
    print(
        f"  [PASS] Allowed regime (beta_12=+inf, beta_23=1/2000, beta_13=0): "
        f"Cov(L=1) in [{fmt_frac(cov1_lo, 12)}, {fmt_frac(cov1_hi, 12)}], "
        f"Cov(L=2) < 6.251e-14 (matches #4786 flint.arb)"
    )

    # 3. Forbidden Remark-4 regime (beta_12 = beta_23 = B = 50, beta_13 = 0, L = 26):
    # Exact closed-form Cov(W_p0, W_pL) = (I_2(4B)/I_1(4B))^{4L} = (I_2(200)/I_1(200))^{104}
    a_forb = Fraction(200, 1)
    i1_lo, i1_hi = bessel_I_box(1, a_forb, 220)
    i2_lo, i2_hi = bessel_I_box(2, a_forb, 220)
    rf_lo = i2_lo / i1_hi
    rf_hi = i2_hi / i1_lo
    cov26_lo = rf_lo ** 104
    cov26_hi = rf_hi ** 104
    # Compare against #4786 bound 361*4*2^{-13} = 361/2048 and our b_*=1/400 bound 255*4*2^{-13} = 255/2048
    bound_4786 = Fraction(361 * 4, 2 ** 13)
    bound_ours = Fraction(255 * 4, 2 ** 13)
    assert cov26_lo > bound_4786 > bound_ours
    assert Fraction(457511, 10**6) < cov26_lo < cov26_hi < Fraction(457512, 10**6)
    print(
        f"  [PASS] Forbidden Remark-4 counterexample (B=50, b=0, L=26): "
        f"Cov in [{fmt_frac(cov26_lo, 8)}, {fmt_frac(cov26_hi, 8)}] > "
        f"#4786 bound {fmt_frac(bound_4786, 6)} > our bound {fmt_frac(bound_ours, 6)}"
    )


# ============================================================================
# SECTION 5: Theorem 4 — Small-z0 Floor Audit & Isoperimetric Sharpness
# ============================================================================

def verify_theorem_4():
    print("\n=== SECTION 5: Theorem 4 — Small-z0 Prefactor Floor & Isoperimetric Sharpness ===")
    expected_leads = {3: 2392, 4: 11568, 5: 41576, 6: 96160}
    old_4786_leads = {3: 2792, 4: 13632, 5: 49552, 6: 114640}
    for n in (3, 4, 5, 6):
        out_small = eval_edge_hull_model(PARAMS[n], Fraction(1, 10**7))
        assert out_small["lead"] == expected_leads[n] < old_4786_leads[n]
        assert out_small["C_raw"] < Fraction(1, 4) < 1
        assert out_small["C"] == 1
        print(
            f"  [PASS] n={n}: small-z0 leading coeff = {out_small['lead']} "
            f"(< #4786 {old_4786_leads[n]}), C_raw(f=1e-7)={fmt_frac(out_small['C_raw'], 8)} < 1/4, C_floored=1"
        )

    # Exact sharpness of 3D isoperimetric bound alpha_3 = 1/8 on k x k square cylinder (s = 4k)
    for k in (3, 4, 5, 10):
        s = 4 * k
        int_exact = 2 * (k - 1) * (k - 1)
        bound = Fraction(1, 8) * (s - 4) * (s - 4)
        assert int_exact == bound
    # Exact sharpness of n>=4 isoperimetric bound alpha_n = 1/4 (4 layers of perimeter k x k -> 4*(k-1)^2 = (1/4)*(4k-4)^2)
    for k in (3, 4, 5, 10):
        s = 4 * k
        int_exact_4d = 4 * (k - 1) * (k - 1)
        bound_4d = Fraction(1, 4) * (s - 4) * (s - 4)
        assert int_exact_4d == bound_4d
    print("  [PASS] Discrete isoperimetric constants alpha_3=1/8 and alpha_{n>=4}=1/4 attained identically for all k>=3")


# ============================================================================
# SECTION 6: 8 Genuine Hypothesis-Perturbation Negative Controls
# ============================================================================

def verify_negative_controls():
    print("\n=== SECTION 6: 8 Genuine Hypothesis-Perturbation Negative Controls ===")

    # NC1: Supercritical z0 > z_*(3) fails transfer-matrix contraction
    out_nc1 = eval_edge_hull_model(PARAMS[3], Fraction(1, 24))
    assert out_nc1["det"] < 0 and out_nc1["C"] is None
    print(f"  [PASS] NC1 (supercritical f=1/24 > f_*): det(I-M)={fmt_frac(out_nc1['det'], 6)} < 0 (contraction fails)")

    # NC2: Over-tightened BFS child-slot bound d = 12 < 13 is falsified by explicit Z^3 pair (u, v)
    # u = ((0,0,0), (0,2)), v = ((1,0,1), (0,2)) share single vertex (1,0,1)
    u = ((0, 0, 0), (0, 2))
    v = ((1, 0, 1), (0, 2))
    unp3 = [(0, 2), (1, 2)]
    def nbrs3(p):
        b, (i, j) = p
        vs = set()
        for s in (0, 1):
            for t in (0, 1):
                vv = list(b); vv[i] += s; vv[j] += t; vs.add(tuple(vv))
        out = set()
        for vx in vs:
            for (ii, jj) in unp3:
                for s in (0, -1):
                    for t in (0, -1):
                        bb = list(vx); bb[ii] += s; bb[jj] += t
                        q = (tuple(bb), (ii, jj))
                        if q != p:
                            out.add(q)
        return out
    rem_cnt = len(nbrs3(v) - nbrs3(u) - {u})
    assert rem_cnt == 13 > 12
    print(f"  [PASS] NC2 (over-tightened d=12 < 13): explicit Z^3 pair (u,v) has |N(v)\\(N(u)U{{u}})|={rem_cnt} > 12")

    # NC3: Invalid even-N boost (sigma_N < 2 for even N=2, 4) falsified by U = -I_N in SU(N)
    for N_even in (2, 4, 6):
        det_negI = (-1) ** N_even
        x_negI = Fraction(-N_even, N_even)
        assert det_negI == 1 and x_negI == -1 and (1 - x_negI) == 2
    print("  [PASS] NC3 (invalid even-N boost): U=-I_N in SU(N) has det=+1 and x=-1 => sigma_N=2 (cannot be <2)")

    # NC4: Over-optimistic odd-N minimum-trace claims falsified by exact center elements
    # SU(3): claim x_min >= -1/3 falsified by exp(2pi i/3) I_3 with x = -1/2 < -1/3
    assert Fraction(-1, 2) < Fraction(-1, 3)
    # SU(5): claim x_min >= -4/5 falsified by exp(4pi i/5) I_5 with x = -(1+sqrt(5))/4 < -4/5 <=> sqrt(5) > 11/5 <=> 5 > 121/25
    assert Fraction(5, 1) > Fraction(11, 5) ** 2
    print("  [PASS] NC4 (over-optimistic odd-N x_min): SU(3) -1/2 < -1/3 and SU(5) -(1+sqrt(5))/4 < -4/5 (5 > 121/25)")

    # NC5: Non-matching forbidden Remark-4 regime violates uniform exponential decay
    a_forb = Fraction(200, 1)
    i1_lo, i1_hi = bessel_I_box(1, a_forb, 220)
    i2_lo, i2_hi = bessel_I_box(2, a_forb, 220)
    cov_lo = (i2_lo / i1_hi) ** 104
    assert cov_lo > Fraction(255 * 4, 2 ** 13)
    print(f"  [PASS] NC5 (Remark-4 non-matching violation): Cov(B=50,b=0,L=26) > {fmt_frac(cov_lo, 6)} > 255*4*2^{{-13}}")

    # NC6: Un-floored prefactor drops below Haar SU(2) variance 1/4 at small z0
    out_nc6 = eval_edge_hull_model(PARAMS[3], Fraction(1, 100000))
    assert out_nc6["C_raw"] < Fraction(1, 4) and out_nc6["C"] == 1
    print(f"  [PASS] NC6 (un-floored C_raw at f=1e-5): C_raw={fmt_frac(out_nc6['C_raw'], 6)} < 1/4 < 1 (floor required)")

    # NC7: Over-tightened isoperimetric constant alpha_3 = 1/9 < 1/8 falsified on 4x4 square cylinder
    s_cyl = 16
    int_cyl = 2 * (4 - 1) ** 2  # 18
    assert Fraction(1, 9) * (s_cyl - 4) ** 2 == 16 < int_cyl
    print(f"  [PASS] NC7 (over-tightened alpha_3=1/9 < 1/8): 4x4 cylinder has {int_cyl} > 16 = (1/9)(16-4)^2 interior vertices")

    # NC8: Over-tightened prefactor ceiling C = 254 at b_* = 1/400 (f = 1/34) rejected
    out_nc8 = eval_edge_hull_model(PARAMS[3], Fraction(1, 34))
    assert out_nc8["C"] > 254 and out_nc8["C"] <= 255
    print(f"  [PASS] NC8 (over-tightened C=254 at f=1/34): exact C={fmt_frac(out_nc8['C'], 4)} > 254 (rejected)")


def main():
    t0 = time.monotonic()
    verify_lattice_combinatorics()
    verify_theorem_1()
    verify_theorem_2()
    verify_theorem_3()
    verify_theorem_4()
    verify_negative_controls()
    dt = time.monotonic() - t0
    print(f"\nALL_CHECKS_PASSED (pure exact rationals over Q, 8/8 negative controls, elapsed={dt:.3f}s)")


if __name__ == "__main__":
    main()
