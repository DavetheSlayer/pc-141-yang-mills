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
    raise RuntimeError("Refusing to run under -O / -OO (asserts must stay enabled).")

CERT_ZLIB_B64 = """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"""

def load_cert():
    raw = zlib.decompress(base64.b64decode(CERT_ZLIB_B64))
    return json.loads(raw.decode("utf-8"))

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
    t0 = time.time()
    cert = load_cert()
    beta = F(10)
    l_F = F("0.949")
    z0_F = F("0.73")
    U_F = F(cert["U_lower"])
    b_fin_F = F(cert["b_finite_N"])
    b_inf_F = F(cert["b_large_N"])
    p_u = F(cert["p_upper"])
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
                                  B_U=f"{float(B_l):.6f}", z_re=str(z_re), z_rms=str(z_rms))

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
        x0 = l_F + (b_inf_F - l_F) * F(ix, nx)
        x1 = l_F + (b_inf_F - l_F) * F(ix + 1, nx)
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
    ex2_U = (l_F + b_inf_F) * U_F - l_F * b_inf_F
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

    elapsed = time.time() - t0
    width = b_inf_F - U_F
    width_6761 = F("0.9755") - F("0.9685")
    width_4702 = F("0.9757") - F("0.9662")
    assert width < width_6761 < width_4702

    out = {
        "status": "ALL_CHECKS_PASSED",
        "elapsed_sec": round(elapsed, 3),
        "plaquette_stencil": {"edges": len(rows_p3), "pairs": len(pairs_p3), "span": span_p3, "min_L": 10},
        "finite_N_upper_bound": {
            "exact": str(b_fin_F),
            "decimal": f"{float(b_fin_F):.6f}",
            "B_at_b": f"{float(B_fin_b):.6f}",
            "cond1_gap": f"{float(cond1_fin):.6f}",
            "cond2_gap": f"{float(cond2_fin):.6f}",
            "mono_gap": f"{float(mono_fin):.6f}",
            "uses_4702": False,
        },
        "large_N_enclosure": {
            "lower_exact": str(U_F),
            "lower_decimal": f"{float(U_F):.6f}",
            "upper_exact": str(b_inf_F),
            "upper_decimal": f"{float(b_inf_F):.6f}",
            "width_exact": str(width),
            "width_decimal": f"{float(width):.6f}",
            "reduction_vs_6761_pct": f"{100.0 * float(1 - width / width_6761):.2f}%",
            "reduction_vs_4702_pct": f"{100.0 * float(1 - width / width_4702):.2f}%",
            "B_inf_at_b": f"{float(B_inf_b):.6f}",
            "B_low_at_U": f"{float(B_low_U):.6f}",
            "Q_U": f"{float(Q_U):.6f}",
            "slope_Q": f"{float(slope_Q):.6f}",
            "D_U": f"{float(D_U):.6f}",
            "R": str(R),
            "site_gap": f"{float(site_gap):.6f}",
            "bond_gap": f"{float(bond_gap):.6f}",
            "deriv_at_U": f"{float(deriv_at_U):.6f}",
        },
        "loops": loop_summary,
        "negative_controls_passed": 4,
    }
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    verify_all()
