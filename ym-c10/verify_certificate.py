#!/usr/bin/env python3
"""
Standalone exact-arithmetic verifier for PC-141 YM-C10:
Rigorous two-sided enclosure [0.9691, 0.97524] (width 0.00614) for the limiting
4D U(N) Wilson plaquette at beta = 10, plus unconditional finite-N upper bound
u_{N,L} <= 0.97528 for all N >= 1 and all periodic hypercubes L >= 10.

Zero third-party dependencies (Python 3 stdlib only). All certifications use
exact integer and fractions.Fraction arithmetic.
"""
import base64
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations
import json
from math import comb
import sys
import time
import zlib

if not __debug__:
    sys.stderr.write("ERROR: Refusing to run under -O / -OO (asserts must stay enabled).\n")
    sys.exit(2)

CERT_ZLIB_B64 = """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
fvsfUhtFZQ=="""

def load_cert():
    raw = zlib.decompress(base64.b64decode(CERT_ZLIB_B64))
    return json.loads(raw.decode("utf-8"))

def fmt_dec(x, digits=6):
    neg = x < 0
    ax = -x if neg else x
    scale = 10 ** digits
    num = ax.numerator * scale
    den = ax.denominator
    q, r = divmod(num, den)
    if 2 * r >= den:
        q += 1
    whole, frac = divmod(q, scale)
    sign = "-" if neg and (whole or frac) else ""
    return f"{sign}{whole}.{frac:0{digits}d}"

# ==============================================================================
# 1. Lattice geometry, stencil builder, and plaquette-tiling BFS
# ==============================================================================
def move(x, d):
    y = list(x)
    y[abs(d) - 1] += 1 if d > 0 else -1
    return tuple(y)

def edge_key(x, d):
    y = move(x, d)
    return (x, y) if x < y else (y, x)

def reverse_path(path):
    return tuple(-d for d in reversed(path))

def reduce_path(path):
    out = []
    for d in path:
        if out and out[-1] == -d:
            out.pop()
        else:
            out.append(d)
    while out and out[0] == -out[-1]:
        out = out[1:-1]
    return tuple(out)

_area_cache = {}
def area_bound(path, maxcost=4):
    w0 = reduce_path(path)
    if not w0:
        return 0
    if len(w0) == 4:
        # Verify it is a closed elementary square
        assert w0[0] == -w0[2] and w0[1] == -w0[3] and abs(w0[0]) != abs(w0[1])
        return 1
    key = (w0, maxcost)
    if key in _area_cache:
        return _area_cache[key]
    front = {w0}
    seen = {w0}
    for k in range(1, maxcost + 1):
        nxt = set()
        for w in front:
            Lw = len(w)
            for j in range(Lw):
                i = w[j]
                i2 = w[(j + 1) % Lw]
                if abs(i) != abs(i2):
                    v = w[j:] + w[:j]
                    cand = reduce_path((v[1], v[0]) + v[2:])
                    if not cand:
                        _area_cache[key] = k
                        return k
                    if cand not in seen and len(cand) <= Lw:
                        seen.add(cand)
                        nxt.add(cand)
        front = nxt
        if not front:
            break
    _area_cache[key] = None
    return None

def build_stencil_for_loop(loop_dirs, max_dist):
    origin = (0, 0, 0, 0)
    rows = []
    selected_keys = set()
    x = origin
    prefix = ()
    loop_verts = {}
    for d in loop_dirs:
        if x not in loop_verts:
            loop_verts[x] = prefix
        k = edge_key(x, d)
        assert k not in selected_keys, "Loop must be simple (no repeated edges)"
        rows.append((prefix, d, x, k))
        selected_keys.add(k)
        prefix = prefix + (d,)
        x = move(x, d)
    assert x == origin, "Loop must be closed"

    vert_frame = dict(loop_verts)
    vert_dist = {v: 0 for v in loop_verts}
    q = deque(loop_verts.keys())
    while q:
        v = q.popleft()
        dist = vert_dist[v]
        if dist >= max_dist:
            continue
        for d in (1, -1, 2, -2, 3, -3, 4, -4):
            w = move(v, d)
            if w not in vert_dist:
                vert_dist[w] = dist + 1
                vert_frame[w] = vert_frame[v] + (d,)
                q.append(w)

    candidates = {}
    for v, fv in vert_frame.items():
        for d in (1, -1, 2, -2, 3, -3, 4, -4):
            w = move(v, d)
            if w not in vert_frame:
                continue
            k = edge_key(v, d)
            if k in selected_keys:
                continue
            if k not in candidates or len(fv) < len(candidates[k][0]):
                candidates[k] = (fv, d, v, k)

    new_edges = sorted(candidates.values(), key=lambda r: (len(r[0]), r[2], r[1]))
    rows.extend(new_edges)

    # Verify strict frame-ordering invariant: every frame edge is unselected or earlier
    rank = {r[3]: idx for idx, r in enumerate(rows)}
    assert len(rank) == len(rows)
    for idx, (frame, d, v, k) in enumerate(rows):
        cur = origin
        for step in frame:
            assert rank.get(edge_key(cur, step), -1) < idx, f"Frame order violated at {idx}"
            cur = move(cur, step)
        assert cur == v
    return rows

def verify_torus_embedding(rows, min_L=10):
    # Collect all vertices of frames, selected edges, and all incident unit faces
    verts = set()
    for frame, d, v, k in rows:
        cur = (0, 0, 0, 0)
        verts.add(cur)
        for step in frame:
            cur = move(cur, step)
            verts.add(cur)
        w = move(v, d)
        verts.add(v); verts.add(w)
        b = min(v, w)
        m = abs(d)
        for j in range(1, 5):
            if j == m: continue
            for anchor in (b, move(b, -j)):
                # 4 corners of the face
                c1 = anchor
                c2 = move(c1, m)
                c3 = move(c2, j)
                c4 = move(c1, j)
                verts.update((c1, c2, c3, c4))
    mins = [min(p[i] for p in verts) for i in range(4)]
    maxs = [max(p[i] for p in verts) for i in range(4)]
    spans = [maxs[i] - mins[i] + 1 for i in range(4)]
    assert max(spans) <= min_L, f"Span {spans} exceeds min_L={min_L}"
    for L in (min_L, min_L + 1):
        mod_verts = {tuple(c % L for c in p) for p in verts}
        assert len(mod_verts) == len(verts), f"Wrap-around collision at L={L}"
    return spans

def extract_pairs(rows, maxcost=4):
    faces = defaultdict(list)
    for idx, (frame, d, v, k) in enumerate(rows):
        b = min(v, move(v, d))
        m = abs(d)
        for j in range(1, 5):
            if j == m: continue
            for y in (b, move(b, -j)):
                faces[(y, (m, j) if m < j else (j, m))].append(idx)
    pairs = []
    for (fx, (k1, k2)), idxs in faces.items():
        if len(idxs) < 2: continue
        word = (k1, k2, -k1, -k2)
        links = {}
        cur = fx
        for pos, s in enumerate(word):
            links[edge_key(cur, s)] = (pos, s)
            cur = move(cur, s)
        for i, j in combinations(idxs, 2):
            fi, di, vi, ki = rows[i]
            fj, dj, vj, kj = rows[j]
            _, si = links[ki]
            _, sj = links[kj]
            sg = (1 if di == si else -1) * (1 if dj == sj else -1)
            path = word if si == di else reverse_path(word)
            pos = path.index(di)
            path = path[pos:] + path[:pos]
            stop = path.index(dj if sg == 1 else -dj) + (1 if sg < 0 else 0)
            c1 = area_bound(fi + path[:stop] + reverse_path(fj), maxcost=maxcost)
            c2 = area_bound(fj + path[stop:] + reverse_path(fi), maxcost=maxcost)
            if c1 is not None and c2 is not None:
                a1, a2 = sorted((c1, c2))
            else:
                a1, a2 = -1, -1
            pairs.append((i, j, sg, a1, a2))
    return pairs

def exact_G_linear(pairs, c_ints, n_loop, denom, use_y0, u_min):
    assert sum(c_ints[:n_loop]) == denom, "Loop weights must sum to 1"
    d2 = denom * denom
    a0_num = 0
    a1_num = 6 * sum(ci * ci for ci in c_ints)
    for i, j, sg, a1, a2 in pairs:
        prod = sg * c_ints[i] * c_ints[j]
        if prod == 0:
            continue
        if prod > 0:
            if a1 == 0 and a2 == 1:
                a1_num += 2 * prod
            else:
                a0_num += 2 * prod
        else:
            if a1 < 0:
                a0_num += 2 * prod * (-1)
            elif a1 == 0 and a2 == 1:
                a1_num += 2 * prod
            else:
                K = (1 + a2 * a2) if (use_y0 and a1 == 1) else ((a1 + a2) ** 2)
                if K >= 39:
                    a0_num += 2 * prod * (-1)
                else:
                    assert 1 - K * (1 - u_min) >= -1, f"Lower bound < -1 for K={K}, u_min={u_min}"
                    a0_num += 2 * prod * (1 - K)
                    a1_num += 2 * prod * K
    a0 = F(a0_num, d2)
    a1 = F(a1_num, d2)
    assert a1 > 0, "Expected positive slope a1 > 0"
    return a0, a1

# ==============================================================================
# 2. Exact rational bivariate polynomial & Bernstein verifier
# ==============================================================================
def poly_mul_2d(A, B):
    out = {}
    for (i1, j1), v1 in A.items():
        if v1 == 0: continue
        for (i2, j2), v2 in B.items():
            if v2 == 0: continue
            k = (i1 + i2, j1 + j2)
            out[k] = out.get(k, F(0)) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}

def poly_add_2d(A, B, scale=F(1)):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, F(0)) + scale * v
        if nv == 0: out.pop(k, None)
        else: out[k] = nv
    return out

def bernstein_min_2d(poly, x0, x1, c0, c1):
    dx = max(i for i, j in poly)
    dc = max(j for i, j in poly)
    sx = x1 - x0
    sc = c1 - c0
    px_pow = [[F(comb(i, k)) * (x0 ** (i - k)) * (sx ** k) for k in range(i + 1)] for i in range(dx + 1)]
    pc_pow = [[F(comb(j, l)) * (c0 ** (j - l)) * (sc ** l) for l in range(j + 1)] for j in range(dc + 1)]
    uv = [[F(0)] * (dc + 1) for _ in range(dx + 1)]
    for (i, j), val in poly.items():
        for k, vx in enumerate(px_pow[i]):
            for l, vc in enumerate(pc_pow[j]):
                uv[k][l] += val * vx * vc
    min_b = None
    for r in range(dx + 1):
        for s in range(dc + 1):
            val = F(0)
            for k in range(r + 1):
                ck = F(comb(r, k), comb(dx, k))
                for l in range(s + 1):
                    val += uv[k][l] * ck * F(comb(s, l), comb(dc, l))
            if min_b is None or val < min_b:
                min_b = val
    return min_b

# ==============================================================================
# 3. Main verification routine
# ==============================================================================
def verify_all():
    t0 = time.perf_counter_ns()
    cert = load_cert()
    beta = F(10)
    l_F = F("0.949")
    m_F = F(cert["m_4702"])
    z0_F = F("0.73")
    U_F = F(cert["U_lower"])
    b_fin_F = F(cert["b_finite_N"])
    b_inf_F = F(cert["b_large_N"])
    p_u = F(cert["p_upper"])
    assert m_F == F(9757, 10000)
    assert U_F == F(9691, 10000)
    assert b_fin_F == F(12191, 12500)
    assert b_inf_F == F(24381, 25000)
    assert p_u == F(6, 25)

    # --- Step 1: Plaquette md=3 stencil & torus embedding ---
    rows_p3 = build_stencil_for_loop((1, 2, -1, -2), max_dist=3)
    assert len(rows_p3) == 704
    span_p3 = verify_torus_embedding(rows_p3, min_L=10)
    pairs_p3 = extract_pairs(rows_p3, maxcost=4)
    assert len(pairs_p3) == 4434

    # --- Step 2: Unconditional Finite-N Upper Bound (ZERO #4702) ---
    a0_fin, a1_fin = exact_G_linear(
        pairs_p3, cert["plaq_fin"]["weights"], 4, cert["plaq_fin"]["denom"],
        use_y0=False, u_min=b_fin_F
    )
    B_fin_b = beta * (a0_fin + a1_fin * b_fin_F)
    h_fin = 1 - b_fin_F * b_fin_F
    J0_fin = b_fin_F + p_u * h_fin / 2
    assert p_u > 0 and p_u < F(1, 4)
    cond1_fin = B_fin_b * (1 - 4 * p_u) - 3 * p_u
    cond2_fin = J0_fin * J0_fin - B_fin_b * h_fin
    mono_fin = 2 * b_fin_F * (a0_fin + a1_fin * b_fin_F) - a1_fin * h_fin
    assert cond1_fin > 0 and cond2_fin > 0 and mono_fin > 0

    # --- Step 3: Large-N Upper Bound (using y -> 0 from #4702) ---
    a0_inf, a1_inf = exact_G_linear(
        pairs_p3, cert["plaq_inf"]["weights"], 4, cert["plaq_inf"]["denom"],
        use_y0=True, u_min=b_inf_F
    )
    B_inf_b = beta * (a0_inf + a1_inf * b_inf_F)
    h_inf = 1 - b_inf_F * b_inf_F
    J0_inf = b_inf_F + p_u * h_inf / 2
    cond1_inf = B_inf_b * (1 - 4 * p_u) - 3 * p_u
    cond2_inf = J0_inf * J0_inf - B_inf_b * h_inf
    mono_inf = 2 * b_inf_F * (a0_inf + a1_inf * b_inf_F) - a1_inf * h_inf
    assert cond1_inf > 0 and cond2_inf > 0 and mono_inf > 0

    # --- Step 4: Lower-bound Plaquette B(U) ---
    a0_low, a1_low = exact_G_linear(
        pairs_p3, cert["plaq_low"]["weights"], 4, cert["plaq_low"]["denom"],
        use_y0=True, u_min=l_F
    )
    B_low_U = beta * (a0_low + a1_low * U_F)

    # --- Step 5: Loop stencils (w6, w8, wc) at md=2 ---
    loop_defs = [
        ("w6", (2, 1, 4, -1, -2, -4)),
        ("w8", (2, 1, -2, 4, 2, -1, -2, -4)),
        ("wc", (2, 1, -2, 4, 3, -1, -3, -4)),
    ]
    loop_summary = {}
    for name, ldirs in loop_defs:
        lc = cert["loops"][name]
        rows_l = build_stencil_for_loop(ldirs, max_dist=2)
        span_l = verify_torus_embedding(rows_l, min_L=10)
        pairs_l = extract_pairs(rows_l, maxcost=4)
        a0_l, a1_l = exact_G_linear(
            pairs_l, lc["ci"], len(ldirs), lc["denom"], use_y0=True, u_min=l_F
        )
        B_l = beta * (a0_l + a1_l * U_F)
        p_l = F(lc["p_l"])
        z_re = F(lc["z_re"])
        z_rms = F(lc["z_rms"])
        assert B_l * (1 - 4 * p_l) > 3 * p_l
        hz = 1 - z_re * z_re
        Jz = z_re + p_l * hz / 2
        assert Jz * Jz > B_l * hz
        assert z_rms * z_rms > B_l / (B_l + 1)
        loop_summary[name] = dict(edges=len(rows_l), pairs=len(pairs_l), span=span_l,
                                  B_U=fmt_dec(B_l, 6), z_re=str(z_re), z_rms=str(z_rms))

    # --- Step 6: Exact rational bivariate Bernstein certificate for Q(u) ---
    bq = cert["biv_Q"]
    c1_F, c2_F = F(bq["c1"]), F(bq["c2"])
    kap_F, gam_F = F(bq["kappa"]), F(bq["gamma"])
    a0p_F, a1p_F, a2p_F, L1_F = F(bq["a0p"]), F(bq["a1p"]), F(bq["a2p"]), F(bq["L1"])
    assert kap_F > 0

    PX, PC, P1 = {(1, 0): F(1)}, {(0, 1): F(1)}, {(0, 0): F(1)}
    PT = poly_add_2d(PC, PX, F(-1))
    PT2 = poly_mul_2d(PT, PT)
    PT3 = poly_mul_2d(PT2, PT)
    POMC2 = poly_add_2d(P1, {(0, 2): F(-1)})
    PH = poly_add_2d(P1, {(2, 0): F(-1)})
    P_poly = poly_add_2d(poly_add_2d(P1, PT, c1_F), PT2, c2_F)
    P_poly2 = poly_mul_2d(P_poly, P_poly)
    P_D = poly_add_2d(PX, poly_add_2d(PT2, PH, F(-1, 2)), c1_F)
    P_D = poly_add_2d(P_D, poly_add_2d(poly_mul_2d({(1, 0): F(2)}, PT2), PT3), c2_F)
    P_xU = poly_add_2d(PX, {(0, 0): -U_F})
    P_aX = {(1, 0): -2 * (1 - kap_F * B_low_U)}
    P_aX = poly_add_2d(P_aX, PH, -2 * kap_F * B_low_U * c1_F)
    P_aX = poly_add_2d(P_aX, P1, a0p_F)
    P_aX = poly_add_2d(P_aX, P_xU, a1p_F)
    P_aX = poly_add_2d(P_aX, poly_mul_2d(P_xU, P_xU), a2p_F)
    P_inner = poly_add_2d({k: v * B_low_U for k, v in poly_mul_2d(POMC2, P_poly2).items()}, P_D, -2 * gam_F)
    P_inner = poly_add_2d(P_inner, P1, gam_F * gam_F)
    P_Phi = poly_add_2d(POMC2, P_inner, -kap_F)
    P_Phi = poly_add_2d(P_Phi, poly_mul_2d(P_aX, PT), F(-1))
    P_Phi = poly_add_2d(P_Phi, PX, -L1_F)

    nx, nc = bq["nx"], bq["nc"]
    L0_exact = None
    for ix in range(nx):
        x0 = l_F + (m_F - l_F) * F(ix, nx)
        x1 = l_F + (m_F - l_F) * F(ix + 1, nx)
        for ic in range(nc):
            c0 = z0_F + (1 - z0_F) * F(ic, nc)
            c1 = z0_F + (1 - z0_F) * F(ic + 1, nc)
            mb = bernstein_min_2d(P_Phi, x0, x1, c0, c1)
            if L0_exact is None or mb < L0_exact:
                L0_exact = mb
    assert L0_exact is not None
    slope_Q = 1 - beta * L1_F
    assert slope_Q > 0
    Q_U = slope_Q * U_F - beta * L0_exact

    # --- Step 7: Differentiated-word cost D(U) and site/bond elimination ---
    w6_re = F(cert["loops"]["w6"]["z_re"])
    w6_rms = F(cert["loops"]["w6"]["z_rms"])
    w8_re = F(cert["loops"]["w8"]["z_re"])
    wc_re = F(cert["loops"]["wc"]["z_re"])
    ex2_U = (l_F + m_F) * U_F - l_F * m_F
    m_rms = F(cert["elim"]["m_rms"])
    assert m_rms * m_rms > ex2_U
    D_U = 4 * (2 * w8_re + 2 * m_rms * w6_rms + F(1, 5) * (3 * w6_re + 3 * ex2_U)
               + F(4, 25) * U_F + F(1, 125)) + 12 * wc_re

    R = F(cert["elim"]["R"])
    assert 4 * l_F - 2 * Q_U > 0
    assert 4 * l_F - R > 0
    site_gap = R * R - (4 * U_F - 2 * R) * (Q_U - R)
    bond_gap = (4 * U_F - R) ** 2 - Q_U * (D_U + R)
    deriv_at_U = 8 * (4 * U_F - R) - slope_Q * (D_U + R)
    assert site_gap > 0, f"Site elimination failed: {site_gap}"
    assert bond_gap > 0, f"Bond elimination failed: {bond_gap}"
    assert deriv_at_U < 0, f"Bond monotonicity failed: {deriv_at_U}"

    # --- Step 8: Negative controls ---
    # NC1: Upper bound at 0.9750 must fail (true planar value is ~0.9746)
    b_bad = F("0.9750")
    B_bad = beta * (a0_inf + a1_inf * b_bad)
    h_bad = 1 - b_bad * b_bad
    J0_bad = b_bad + p_u * h_bad / 2
    assert J0_bad * J0_bad - B_bad * h_bad < 0, "NC1 failed"

    # NC2: Lower bound at 0.9710 must fail
    U_bad = F("0.9710")
    Q_bad = slope_Q * U_bad - beta * L0_exact
    assert (4 * U_bad - R) ** 2 - Q_bad * (D_U + R) < 0, "NC2 failed"

    # NC3: Frame-ordering violation must be detected
    bad_rows = list(rows_p3)
    bad_rows[0], bad_rows[10] = bad_rows[10], bad_rows[0]
    rank_bad = {r[3]: idx for idx, r in enumerate(bad_rows)}
    caught = False
    for idx, (frame, d, v, k) in enumerate(bad_rows):
        cur = (0, 0, 0, 0)
        for step in frame:
            if rank_bad.get(edge_key(cur, step), -1) >= idx:
                caught = True
                break
            cur = move(cur, step)
        if caught:
            break
    assert caught, "NC3 failed"

    # NC4: Torus wrap-around at L=8 must be detected
    wrap_caught = False
    try:
        verify_torus_embedding(rows_p3, min_L=8)
    except AssertionError:
        wrap_caught = True
    assert wrap_caught, "NC4 failed"

    # NC5: Under-tuned v1 parameters (tuned only up to 0.97524) must fail on full #4702 range [0.949, 0.9757]
    v1_c1, v1_c2 = F(3433, 2000), F(-3477, 500)
    v1_kap, v1_gam = F(3701, 500000), F(2227, 2500)
    v1_a0p, v1_a1p, v1_a2p, v1_L1 = F(-99, 50000), F(3, 10000), F(1, 1000), F(-80539, 50000)
    v1_poly = poly_add_2d(poly_add_2d(P1, PT, v1_c1), PT2, v1_c2)
    v1_poly2 = poly_mul_2d(v1_poly, v1_poly)
    v1_D = poly_add_2d(PX, poly_add_2d(PT2, PH, F(-1, 2)), v1_c1)
    v1_D = poly_add_2d(v1_D, poly_add_2d(poly_mul_2d({(1, 0): F(2)}, PT2), PT3), v1_c2)
    v1_aX = {(1, 0): -2 * (1 - v1_kap * B_low_U)}
    v1_aX = poly_add_2d(v1_aX, PH, -2 * v1_kap * B_low_U * v1_c1)
    v1_aX = poly_add_2d(v1_aX, P1, v1_a0p)
    v1_aX = poly_add_2d(v1_aX, P_xU, v1_a1p)
    v1_aX = poly_add_2d(v1_aX, poly_mul_2d(P_xU, P_xU), v1_a2p)
    v1_inner = poly_add_2d({k: v * B_low_U for k, v in poly_mul_2d(POMC2, v1_poly2).items()}, v1_D, -2 * v1_gam)
    v1_inner = poly_add_2d(v1_inner, P1, v1_gam * v1_gam)
    v1_Phi = poly_add_2d(POMC2, v1_inner, -v1_kap)
    v1_Phi = poly_add_2d(v1_Phi, poly_mul_2d(v1_aX, PT), F(-1))
    v1_Phi = poly_add_2d(v1_Phi, PX, -v1_L1)
    v1_L0 = None
    for ix in range(nx):
        x0 = l_F + (m_F - l_F) * F(ix, nx)
        x1 = l_F + (m_F - l_F) * F(ix + 1, nx)
        for ic in range(nc):
            c0 = z0_F + (1 - z0_F) * F(ic, nc)
            c1 = z0_F + (1 - z0_F) * F(ic + 1, nc)
            mb = bernstein_min_2d(v1_Phi, x0, x1, c0, c1)
            if v1_L0 is None or mb < v1_L0:
                v1_L0 = mb
    v1_Q = (1 - beta * v1_L1) * U_F - beta * v1_L0
    v1_R = F(1747, 5000)
    assert v1_R * v1_R - (4 * U_F - 2 * v1_R) * (v1_Q - v1_R) < 0, "NC5 site check failed"
    assert (4 * U_F - v1_R) ** 2 - v1_Q * (D_U + v1_R) < 0, "NC5 bond check failed"

    elapsed_ms = int((time.perf_counter_ns() - t0) // 1_000_000)
    width = b_inf_F - U_F
    width_6761 = F("0.9755") - F("0.9685")
    width_4702 = F("0.9757") - F("0.9662")
    assert width < width_6761 < width_4702

    out = {
        "status": "ALL_CHECKS_PASSED",
        "elapsed_sec": fmt_dec(F(elapsed_ms, 1000), 3),
        "plaquette_stencil": {"edges": len(rows_p3), "pairs": len(pairs_p3), "span": span_p3, "min_L": 10},
        "finite_N_upper_bound": {
            "exact": str(b_fin_F),
            "decimal": fmt_dec(b_fin_F, 6),
            "B_at_b": fmt_dec(B_fin_b, 6),
            "cond1_gap": fmt_dec(cond1_fin, 6),
            "cond2_gap": fmt_dec(cond2_fin, 6),
            "mono_gap": fmt_dec(mono_fin, 6),
            "uses_4702": False,
        },
        "large_N_enclosure": {
            "random_trace_range_4702": [str(l_F), str(m_F)],
            "lower_exact": str(U_F),
            "lower_decimal": fmt_dec(U_F, 6),
            "upper_exact": str(b_inf_F),
            "upper_decimal": fmt_dec(b_inf_F, 6),
            "width_exact": str(width),
            "width_decimal": fmt_dec(width, 6),
            "reduction_vs_6761_pct": fmt_dec(100 * (1 - width / width_6761), 2) + "%",
            "reduction_vs_4702_pct": fmt_dec(100 * (1 - width / width_4702), 2) + "%",
            "B_inf_at_b": fmt_dec(B_inf_b, 6),
            "B_low_at_U": fmt_dec(B_low_U, 6),
            "Q_U": fmt_dec(Q_U, 6),
            "slope_Q": fmt_dec(slope_Q, 6),
            "D_U": fmt_dec(D_U, 6),
            "R": str(R),
            "site_gap": fmt_dec(site_gap, 6),
            "bond_gap": fmt_dec(bond_gap, 6),
            "deriv_at_U": fmt_dec(deriv_at_U, 6),
        },
        "loops": loop_summary,
        "negative_controls_passed": 5,
    }
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    verify_all()
