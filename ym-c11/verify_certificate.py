#!/usr/bin/env python3
"""
Standalone zero-trust exact-rational certificate verifier for PC-141 block YM-C11.

Certifies the two-sided normalized plaquette expectation enclosure for 4D SU(3)
Wilson lattice gauge theory at b = 2 (beta_W = 6, action b * sum_p Re Tr U_p):

  Primary theorem (all periodic hypercubes L >= 5, both odd and even L,
  and hence every periodic hypercube subsequential limit):
      0.45528  <  E[Re Tr U_p / 3]  <  0.6762
      (exact rationals: 5691/12500 < u < 3381/5000, width 0.22092)

  Bonus theorem (all periodic hypercubes L >= 3, including L = 3, 4):
      0.45515  <  E[Re Tr U_p / 3]  (9103/20000)

Uses ONLY Python 3 standard library exact rational arithmetic (fractions.Fraction).
No floating-point solver outputs, no external libraries, no data files, no network.
Run with: python3 -I -B verify_certificate.py
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, isqrt, prod
import time


def check(ok, context):
    if not ok:
        raise ArithmeticError(f"Certificate check failed: {context}")


# =============================================================================
# PART 1: SCORE TABLE POLYNOMIALS (BERNSTEIN EXACT POSITIVITY)
# =============================================================================
# Each row (C, m, b, coeffs) certifies the affine upper bound
#   m(cost) <= m + 2 * (cost - C) / b
# via a strictly decreasing polynomial t(x) on [-1, 1] (t'(x) < 0) and
#   p(x) = (b*m - 2*C) - (2+b)*x + 2*x*t(x) - (3/8)*(1-x^2)*(t(x)^2 + t'(x)) > 0.
SCORE_ROWS = [
    # Improved degree-5 rows at basic costs 5, 5/3, 1.25 and dense interior grid
    ("5", "0.90160", "135.282221",
     "16.380695 -4.541664 0.966717 -0.184168 0.037881 -0.003181"),
    ("2.5", "0.8417", "51.026530",
     "10.162286 -3.850597 1.552989 -0.323339"),
    ("5/3", "0.79988", "31.303740",
     "7.722453 -2.793079 1.110449 -0.261373 0.025233 -0.004763"),
    ("1.25", "0.76870", "22.840710",
     "6.377246 -1.924526 0.432631 -0.021920 0.042416 -0.009210"),
    ("2.021", "0.8204", "39.108522",
     "8.771952 -3.286422 1.334731 -0.282663"),
    ("1.65", "0.79891", "31.040888",
     "7.666215 -2.608996 0.754161 -0.051933 0.029924 -0.008884"),
    ("1.40", "0.78105", "25.667757",
     "6.887170 -2.375604 0.857195 -0.175959 0.024422 -0.006305"),
    ("1.12", "0.75657", "20.360235",
     "6.053784 -2.072349 0.749116 -0.131600 0.007731 -0.008337"),
    ("1.026", "0.7471", "18.680241",
     "5.792648 -2.060892 0.845562 -0.187471"),
    ("0.96", "0.73974", "17.604889",
     "5.539929 -1.784643 0.677987 -0.301913 0.117299 0.011108"),
    ("0.88", "0.73344", "18.851153",
     "5.869512 -2.298413 1.117751 -0.304260 0.565069 -0.557109"),
    ("0.80", "0.71992", "14.868560",
     "5.107687 -1.908090 1.021136 -0.402984 0.068736 -0.004236"),
]


def prove_positive(p, max_depth=14):
    """Exact Bernstein subdivision certificate that polynomial p(x) > 0 on [-1, 1]."""
    n = len(p) - 1
    power = [sum(p[i] * comb(i, j) * (2 ** j) * ((-1) ** (i - j))
                 for i in range(j, n + 1))
             for j in range(n + 1)]
    bern = [sum(power[j] * F(comb(i, j), comb(n, j)) for j in range(i + 1))
            for i in range(n + 1)]

    def split(c, remaining):
        if min(c) > 0:
            return
        check(remaining > 0 and c[0] > 0 and c[-1] > 0, "Bernstein positivity failed")
        left, right = [c[0]], [c[-1]]
        while len(c) > 1:
            c = [(x + y) / 2 for x, y in zip(c, c[1:])]
            left.append(c[0])
            right.append(c[-1])
        split(left, remaining - 1)
        split(right[::-1], remaining - 1)

    split(bern, max_depth)


def verify_score_rows():
    lines = []
    for c_str, m_str, b_str, coeff_str in SCORE_ROWS:
        C, m, b = F(c_str), F(m_str), F(b_str)
        check(b > 0, ("nonpositive slope", c_str))
        t = [F(s) for s in coeff_str.split()]
        dt = [i * t[i] for i in range(1, len(t))]
        prove_positive([-v for v in dt])
        h = [F(0)] * (2 * len(t) - 1)
        for i, x in enumerate(t):
            for j, y in enumerate(t):
                h[i + j] += x * y
        for i, v in enumerate(dt):
            h[i] += v
        p = [b * m - 2 * C, -2 - b] + [F(0)] * len(h)
        for i, v in enumerate(t):
            p[i + 1] += 2 * v
        for i, v in enumerate(h):
            p[i] -= F(3, 8) * v
            p[i + 2] += F(3, 8) * v
        prove_positive(p)
        lines.append((C, m, b))
    M_base = (F(1), lines[0][1], lines[1][1], lines[2][1], lines[3][1])
    check(M_base == (F(1), F("0.90160"), F("0.8417"), F("0.79988"), F("0.76870")),
          "basic M table")
    print(f"[Track B] Verified {len(lines)} exact score-table polynomial inequalities (Bernstein).")
    return lines, M_base


# =============================================================================
# PART 2: UPPER BOUND — MODULAR TORUS & HYBRID LEVEL-2 AUXILIARY CONTRACTION
# =============================================================================
DIRECTIONS = (-4, -3, -2, -1, 1, 2, 3, 4)


def key(e):
    return (e[0], e[1]) if e[0] <= e[1] else (e[1], e[0])


def edges(path):
    return frozenset(key(e) for e in path)


def path_of(f):
    e = min(f)
    p = [e]
    used = {e}
    while len(p) < 4:
        x = p[-1][1]
        g = next(g for g in f if g not in used and x in g)
        p.append((x, g[0] if g[1] == x else g[1]))
        used.add(g)
    check(edges(p) == f and p[-1][1] == p[0][0], "path_of circuit")
    return tuple(p)


P_ORIGIN = (
    ((0, 0, 0, 0), (1, 0, 0, 0)),
    ((1, 0, 0, 0), (1, 1, 0, 0)),
    ((1, 1, 0, 0), (0, 1, 0, 0)),
    ((0, 1, 0, 0), (0, 0, 0, 0)),
)


def ceil_1e9(x):
    v = F(-(-x * 10**9 // 1), 10**9)
    check(v >= x, "ceil_1e9")
    return v


def make_score_fn(lines):
    def score(cost):
        return ceil_1e9(min(m + 2 * (cost - c) / b for c, m, b in lines))
    return score


class TorusCertifier:
    """Exact rational modular/lifted geometry and Hybrid Level-2 auxiliary bounds."""

    AUX1_PARAMS = {
        2: (F("0.054"), F("0.064"), F("0.064")),
        3: (F("0.038"), F("0.045"), F("0.044")),
        4: (F("0.027"), F("0.033"), F("0.029")),
    }
    AUX2_PARAMS = {
        2: (F("0.054"), F("0.065"), F("0.065")),
        3: (F("0.0385"), F("0.046"), F("0.045")),
        4: (F("0.0275"), F("0.034"), F("0.030")),
    }

    def __init__(self, length, M_base, A_val, score_fn):
        self.length = length
        self.M = M_base
        self.A = A_val
        self.score = score_fn
        self.step = lru_cache(None)(self.step)
        self.faces = lru_cache(None)(self.faces)
        self.star = lru_cache(None)(self.star)
        self.base_layers = lru_cache(None)(self.base_layers)
        self.aux1_cached = lru_cache(None)(self._aux1_cached)
        self.aux2_cached = lru_cache(None)(self._aux2_cached)

    def step(self, x, d):
        y = tuple(v + (i == abs(d)) * (1 if d > 0 else -1)
                  for i, v in enumerate(x, 1))
        if self.length:
            return tuple(v % self.length for v in y)
        # For L >= 16 lifted verification, all generated coordinates stay in [-7, 7],
        # ensuring injective reduction mod L with no spurious unit adjacencies.
        check(all(abs(v) <= 7 for v in y), ("lifted coordinate exceeded 7", y))
        return y

    def direction(self, e):
        ds = [i for i in DIRECTIONS if self.step(e[0], i) == e[1]]
        check(len(ds) == 1, ("unique direction", e))
        return ds[0]

    def turns(self, e):
        x, y = e
        d = self.direction(e)
        for z in DIRECTIONS:
            if abs(z) == abs(d):
                continue
            a, b = self.step(x, z), self.step(y, z)
            circ = ((x, a), (a, b), (b, y), (y, x))
            check(len({x, y, a, b}) == 4, ("degenerate square", circ))
            yield z, circ

    def faces(self, e):
        fs = frozenset(edges(p) for _, p in self.turns(e))
        check(len(fs) == 6, ("six incident faces", e))
        check(all(f & g == {e} for f in fs for g in fs if f != g),
              ("distinct faces share only e", e))
        return fs

    def star(self, e):
        return frozenset().union(*self.faces(e))

    def base_layers(self, f):
        path = path_of(f)
        plane = {abs(self.direction(e)) for e in path}
        check(len(plane) == 2 and len(f) == 4, "valid focus face")
        check(all(f in self.faces(e) for e in f), "focus in own edge stars")
        detours = []
        motion = set(f)
        det_faces = set()
        for side in path:
            ks = key(side)
            for z, child in self.turns(side):
                h = edges(child)
                if h == f:
                    continue
                check(h not in det_faces, ("duplicate detour", h))
                det_faces.add(h)
                kind = "D" if abs(z) in plane else "T"
                which = (0, 1, 2) if kind == "D" else (1,)
                chosen = frozenset(key(child[i]) for i in which)
                check(not (motion & chosen), ("disjoint motion", chosen))
                motion.update(chosen)
                detours.append((ks, h, kind, child, chosen))
        check(len(detours) == 20, "20 detours for unpinned face")
        touched = set().union(*(self.faces(e) for e in motion))
        check((det_faces | {f}) <= touched, "touched contains detours")
        outer = frozenset(touched - det_faces - {f})
        check(not any(h & f for h in outer), "outer disjoint from focus")
        all_edges = frozenset().union(f, *det_faces, *outer)
        return tuple(detours), outer, all_edges

    def layers(self, path, pins):
        focus = edges(path)
        det_list, _, _ = self.base_layers(focus)
        direct = focus - pins
        detours = {}
        motion = set(direct)
        for ks, h, kind, child, full_chosen in det_list:
            if ks not in direct:
                continue
            chosen = frozenset() if (pins & full_chosen) else full_chosen
            check(not (motion & chosen), "disjoint motion")
            motion.update(chosen)
            detours[h] = (kind, child, chosen)
        check(len(detours) == len(direct) * 5, "5 detours per direct edge")
        check((motion & focus) == direct and not (pins & motion), "motion/pin disjoint")
        for h, (_, child, chosen) in detours.items():
            check((h & motion) == (chosen | {key(child[-1])}), "detour membership")
        touched = set().union(*(self.faces(e) for e in motion))
        check((set(detours) | {focus}) <= touched, "touched check")
        outer = touched - detours.keys() - {focus}
        check(not any(h & focus for h in outer), "outer disjoint from focus")
        return detours, outer

    def aux1(self, f, pins):
        _, _, all_edges = self.base_layers(f)
        return self.aux1_cached(f, pins & all_edges)

    def _aux1_cached(self, f, rel_pins):
        k = len(f - rel_pins)
        if k <= 1:
            return self.M[k]
        known = f | rel_pins
        det_list, full_outer, _ = self.base_layers(f)
        x, y, z = self.AUX1_PARAMS[k]
        r = F(1, k)
        weights, frames = {}, {}
        total = F(0)
        for ks, h, kind, child, full_chosen in det_list:
            if ks in rel_pins:
                continue
            chosen = frozenset() if (rel_pins & full_chosen) else full_chosen
            w = (x, y, x) if kind == "D" else (F(0), z, F(0))
            coeff = r
            for j, e in enumerate(child[:3]):
                ke = key(e)
                if ke in chosen:
                    coeff -= w[j]
                    weights[ke] = w[j]
                    frames[ke] = edges(child[:j])
            total += self.M[len(h - known)] * coeff * coeff
        earlier = set()
        for e in weights:
            check((frames[e] & weights.keys()) <= earlier, "aux1 triangular frame")
            earlier.add(e)
        for h in full_outer:
            hits = [e for e in h if e in weights]
            if not hits:
                continue
            m = len(h - known)
            check(all(not (frames[e] & h) for e in hits), "aux1 frame exclusion")
            check(m >= len(hits), "aux1 free count")
            vm = self.M[m]
            total += sum(weights[e] * weights[e] * vm for e in hits)
            if len(hits) > 1:
                ab = self.M[2 if m == 4 else 1]
                total += sum(weights[e] * weights[g] * ab
                             for e in hits for g in hits if e != g)
        return min(self.M[k], self.score(total))

    def aux2(self, f, pins):
        return self.aux2_cached(f, pins)

    def _aux2_cached(self, f, pins):
        k = len(f - pins)
        if k <= 1:
            return self.M[k]
        known = f | pins
        det_list, full_outer, _ = self.base_layers(f)
        x, y, z = self.AUX2_PARAMS[k]
        r = F(1, k)
        weights, frames = {}, {}
        total = F(0)
        for ks, h, kind, child, full_chosen in det_list:
            if ks in pins:
                continue
            chosen = frozenset() if (pins & full_chosen) else full_chosen
            w = (x, y, x) if kind == "D" else (F(0), z, F(0))
            coeff = r
            for j, e in enumerate(child[:3]):
                ke = key(e)
                if ke in chosen:
                    coeff -= w[j]
                    weights[ke] = w[j]
                    frames[ke] = edges(child[:j])
            total += self.aux1(h, known) * coeff * coeff
        earlier = set()
        for e in weights:
            check((frames[e] & weights.keys()) <= earlier, "aux2 triangular frame")
            earlier.add(e)
        for h in full_outer:
            hits = [e for e in h if e in weights]
            if not hits:
                continue
            m = len(h - known)
            check(all(not (frames[e] & h) for e in hits), "aux2 frame exclusion")
            check(m >= len(hits), "aux2 free count")
            total += sum(weights[e] * weights[e] * self.aux1(h, known | frames[e])
                         for e in hits)
            if len(hits) > 1:
                ab = self.M[2 if m == 4 else 1]
                total += sum(weights[e] * weights[g] * ab
                             for e in hits for g in hits if e != g)
        return min(self.M[k], self.score(total))

    def pair(self, f, known, a, b, aux_fn):
        group, x, v = a
        group2, y, w = b
        check(group == group2, "same family")
        frames = {v, w} - {None}
        check(not (f & frames), "connector outside face")
        free = f - known
        k = len(free)
        check(k in (3, 4), ("outer free count", k))
        if x == y:
            return "N", aux_fn(f, known | frames)
        check(group != "C" and v != w and v and w, "distinct connectors")
        answer = self.M[2 if k == 4 else 1]
        category = "arc"
        if key((x, y)) not in f:
            if not (known & frames):
                check(w not in self.star(v), "separated connectors")
                for e, g in ((v, w), (w, v)):
                    pins = known | self.star(e) | f
                    check(g not in pins, "second connector free")
                    q = 2 * sum(aux_fn(h, pins) for h in self.faces(g))
                    # Exact outward rational ceiling for sqrt(q / (q + 6))
                    t = F(1 + isqrt((q * 10**14) // (q + 6)), 10**7)
                    check(t * t * (q + 6) >= q, "sqrt ceiling")
                    answer = min(answer, self.A * t)
                    category = "opposite"
        else:
            for z, e in ((x, v), (y, w)):
                if e in known:
                    continue
                arc = frozenset(g for g in f if z not in g)
                check(len(arc) == 2, "2-edge arc")
                pins = known | self.star(e) | (f - arc) | frames
                if not (pins & arc):
                    rho = aux_fn(f, pins)
                    answer = min(answer, self.A * rho)
                    category = "adjacent"
        return category, answer

    def inspect_two_ended(self, path, pins, near_aux_fn, outer_aux_fn):
        known = edges(path) | pins
        detours, outer = self.layers(path, pins)
        atoms = {}
        table, v = Counter(), Counter()
        for h, (kind, child, chosen) in detours.items():
            l, m, r = child[:3]
            if key(l) in chosen:
                atoms[key(l)] = (("C", l[0], None),)
            if key(r) in chosen:
                atoms[key(r)] = (("C", r[1], None),)
            if key(m) in chosen:
                atoms[key(m)] = ((kind, m[0], key(l)), (kind, m[1], key(r)))
            v[kind + "near"] += near_aux_fn(h, known)
        for pair_a in atoms.values():
            for _, _, conn in pair_a:
                if conn in atoms:
                    check(len(atoms[conn]) == 1, "connector atom order")
        for f in outer:
            hits = [(a, F(1, len(atoms[e]))) for e in f if e in atoms
                    for a in atoms[e]]
            for (a, ha), (b, hb) in product(hits, repeat=2):
                name, factor = self.pair(f, known, a, b, outer_aux_fn)
                table[a[0], name] += ha * hb
                v[a[0]] += ha * hb * factor
        return table, v, detours


def orbit_of(g, path):
    out = set()
    for a in (0, 1):
        for b in (0, 1):
            for signs in product((-1, 1), repeat=4):
                def img(v):
                    w = (v[a], v[1 - a], v[2 + b], v[3 - b])
                    return tuple(((1 - x) if (i < 2 and s < 0) else (s * x))
                                 % g.length if g.length else
                                 ((1 - x) if (i < 2 and s < 0) else (s * x))
                                 for i, (x, s) in enumerate(zip(w, signs)))
                out.add(frozenset(key((img(x), img(y))) for x, y in path))
    return out


def eval_two_ended_cost(v, r, weights):
    c, d, t = weights
    return (v["Dnear"] * (r - 2 * c - d) ** 2
            + v["Tnear"] * (r - t) ** 2
            + v["C"] * c * c + v["D"] * d * d + v["T"] * t * t)


# =============================================================================
# PART 3: EXACT OUTWARD-ROUNDED PRODUCT QUADRATURE (MARGINAL UPPER INTEGRAL)
# =============================================================================
QUAD_SEEDS = (
    ("0.095012509837637440185319335", "0.094725305227534248142698362"),
    ("0.281603550779258913230460501", "0.091301707522461794433381834"),
    ("0.458016777657227386342419443", "0.084578259697501269094656040"),
    ("0.617876244402643748446671764", "0.074797994408288366040750865"),
    ("0.755404408355003033895101195", "0.062314485627766936026238141"),
    ("0.865631202387831743880467898", "0.047579255841246392404962554"),
    ("0.944575023073232576077988416", "0.031126761969323946431421918"),
    ("0.989400934991649932596154173", "0.013576229705877047425890286"),
)
Q_SCALE = 10 ** 24
Q_ONE = (Q_SCALE, Q_SCALE)
T_PANELS, H_PANELS = 10, 6
MAX_MODULUS = 4096


def certify_upper_integral(eta, upper):
    eta, upper = F(eta), F(upper)
    check(F("0.74") <= eta <= F("0.81"), "eta domain")
    check(F("0.67") <= upper <= F("0.685"), "upper domain")
    check(4 ** 46 * Q_SCALE < factorial(46), "cosine Taylor remainder")
    check(2 ** 33 * Q_SCALE < factorial(33), "exp Taylor remainder")

    half = [(F(x), int(w.replace(".", ""))) for x, w in QUAD_SEEDS]
    raw = [(sgn * x, w) for x, w in half for sgn in (-1, 1)]
    mass = sum(w for _, w in raw)
    check(all(-1 < x < 1 and w > 0 for x, w in raw), "quadrature rule")
    defects = []
    for j in range(32):
        mom = sum(w * (x ** j) for x, w in raw) / mass
        exact = F(1, j + 1) if j % 2 == 0 else F(0)
        defects.append(abs(mom - exact))
    check(max(defects) < F(1, 10 ** 25), "moment defect")

    def err(panels, radius):
        z = F(1, 2 * panels * radius)
        check(0 < z < 1, "Taylor disk")
        return MAX_MODULUS * (sum(d * (z ** j) for j, d in enumerate(defects))
                              + 2 * (z ** 32) / (1 - z))

    remainder = err(T_PANELS, F(1, 5)) + err(H_PANELS, F(1, 3))

    def point(x): return (x * Q_SCALE) // 1, -((-x * Q_SCALE) // 1)
    def add(a, b): return a[0] + b[0], a[1] + b[1]
    def sub(a, b): return a[0] - b[1], a[1] - b[0]
    def times(a, n): return a[0] * n, a[1] * n
    def divide(a, n): return a[0] // n, -(-a[1] // n)
    def mul(a, b):
        lo, hi = a
        l2, r2 = b
        cs = (lo * l2, lo * r2, hi * l2, hi * r2)
        return min(cs) // Q_SCALE, -(-max(cs) // Q_SCALE)

    # pi/4 = atan(1/2) + atan(1/3)
    pi_lo = pi_hi = F(0)
    for d in (2, 3):
        lower = sum(F((-1) ** k, (2 * k + 1) * (d ** (2 * k + 1))) for k in range(48))
        pi_lo += lower
        pi_hi += lower + F(1, 97 * (d ** 97))
    pi_iv = (point(4 * pi_lo)[0], point(4 * pi_hi)[1])

    def cosine(a):
        check(0 <= a[0] <= a[1] <= 4 * Q_SCALE, "cosine domain")
        z = mul(a, a)
        p = Q_ONE
        for n in range(44, 0, -2):
            p = sub(Q_ONE, divide(mul(z, p), n * (n - 1)))
        return p[0] - 1, p[1] + 1

    def exp_minus(a):
        x = divide(a, 32)
        check(0 <= x[0] <= x[1] <= 2 * Q_SCALE, "exp domain")
        p = Q_ONE
        for n in range(32, 0, -1):
            p = sub(Q_ONE, divide(mul(x, p), n))
        p = (p[0] - 1, p[1] + 1)
        for _ in range(5):
            p = mul(p, p)
        return p

    def grid(panels):
        return [(point((2 * i + 1 + x) / (2 * panels)), w)
                for i in range(panels) for x, w in raw]

    eta_i, upper_i = point(eta), point(upper)
    hs = grid(H_PANELS)
    lo = hi = 0
    for t, wt in grid(T_PANELS):
        r = mul(pi_iv, t)
        cr = cosine(r)
        first = mul(t, sub(Q_ONE, mul(cr, cr)))
        rr = times(mul(r, r), 2)
        for h, wh in hs:
            s = divide(mul(r, h), 3)
            cs = cosine(s)
            cs2 = mul(cs, cs)
            c2 = sub(times(cs2, 2), Q_ONE)
            c3 = mul(cs, sub(times(cs2, 4), times(Q_ONE, 3)))
            gap = sub(c3, cr)
            jac = mul(first, mul(gap, gap))
            trace = add(times(mul(cr, cs), 2), c2)
            distance = add(rr, times(mul(s, s), 6))
            z = add(sub(times(Q_ONE, 6), times(trace, 2)), mul(eta_i, distance))
            signed = sub(divide(trace, 3), upper_i)
            lower, higher = mul(mul(jac, signed), exp_minus(z))
            lo += wt * wh * lower
            hi += wt * wh * higher
    denom = Q_SCALE * T_PANELS * H_PANELS * (mass ** 2)
    return F(lo, denom) - remainder, F(hi, denom) + remainder


def verify_upper_bound():
    t0 = time.time()
    lines, M_base = verify_score_rows()
    score_fn = make_score_fn(lines)
    A_val = F("0.80205")
    check(A_val > 0 and A_val * A_val * (12 * M_base[1] + 6) >= 12 * M_base[1],
          "connector adjoint bound A")

    params_D = (F("0.0384"), F("0.0466"), F("0.0461"))
    params_T = (F("0.0383"), F("0.0465"), F("0.0451"))
    params_P = (F("0.02751"), F("0.03517"), F("0.03066"))
    limit_D = F("0.74686")
    limit_T = F("0.74786")
    eta_cap = F("0.77552")

    print("[Track B] Verifying Hybrid Level-2 torus bounds for L = 5..15 and lifted L >= 16...")
    print("  L, D_cost, m_D, T_cost, m_T, eta (ceilings in units of 10^-9)")
    max_eta = F(0)
    for length in [*range(5, 16), None]:
        g = TorusCertifier(length, M_base, A_val, score_fn)
        counts_P, vP, detours = g.inspect_two_ended(P_ORIGIN, frozenset(), g.aux2, g.aux2)
        check(counts_P == Counter({
            ("C", "N"): 48, ("D", "N"): 10, ("D", "adjacent"): 10,
            ("T", "N"): 48, ("T", "adjacent"): 64, ("T", "opposite"): 16,
        }), ("P incidence counts", length, counts_P))

        rec = []
        for tag, n, w_q, lim in (("D", 4, params_D, limit_D), ("T", 16, params_T, limit_T)):
            family = {h: q for h, (kind, q, _) in detours.items() if kind == tag}
            rep = next(iter(family.values()))
            check(len(family) == n and orbit_of(g, rep) == set(family),
                  ("neighbor orbit", length, tag))
            counts_q, vq, _ = g.inspect_two_ended(rep, edges(P_ORIGIN), g.aux2, g.aux1)
            extra = int(tag == "T")
            check(counts_q == Counter({
                ("C", "N"): 34, ("D", "N"): F(15, 2), ("D", "adjacent"): F(15, 2),
                ("T", "N"): 34, ("T", "adjacent"): 42 - F(9 * extra, 2),
                ("T", "opposite"): 8 - 2 * extra, ("T", "arc"): F(13 * extra, 2),
            }), ("q incidence counts", length, tag, counts_q))
            cq = eval_two_ended_cost(vq, F(1, 3), w_q)
            mq = score_fn(cq)
            check(mq <= lim, ("neighbor contraction limit", length, tag, float(mq)))
            vP[tag + "near"] = n * lim
            rec.extend([cq, mq])

        eta = eval_two_ended_cost(vP, F(1, 4), params_P)
        check(eta <= eta_cap, ("eta cap", length, float(eta)))
        max_eta = max(max_eta, eta)
        lbl = str(length) if length else ">=16"
        print(f"  {lbl:>4s}  " + "  ".join(str(-(-x * 10**9 // 1)) for x in (*rec, eta)))

    # Certify marginal integral for u < 0.6762 at eta_cap = 0.77550
    u_target = F("0.6762")
    lo, hi = certify_upper_integral(eta_cap, u_target)
    check(lo <= hi < 0, ("upper integral not negative", float(lo), float(hi)))
    print(f"[Track B] eta <= {eta_cap}, target u = {u_target}: "
          f"signed integral * 10^24 in ({lo * 10**24 // 1}, {-(-hi * 10**24 // 1)}) < 0  [PASS]")

    # Control at 0.6761
    c_lo, c_hi = certify_upper_integral(eta_cap, F("0.6761"))
    check(0 < c_lo <= c_hi, "upper control expected positive")
    print(f"[Track B] Control at 0.6761 is strictly positive as expected.  (dt={time.time()-t0:.1f}s)")
    return M_base[1], limit_D, limit_T, max_eta, u_target


# =============================================================================
# PART 4: LOWER BOUND — SCHUR BLOCKS + SEPARATE (6, 8) IRREPS + DEG-3 TRIAL g
# =============================================================================
DIM_SMALL = (1, 3, 3, 6, 6, 8)
LAM_FLOOR = tuple(map(F, ("1", ".422531", ".422531", ".135961", ".135961", ".162259")))
LAM_FUND_UP = F(".422532")


def corners_su3(i, j):
    if i == j:
        return (1, 8) if i else (1,)
    if not i:
        return (3,) if j == 1 else (-3,)
    if not j:
        return (-3,) if i == 1 else (3,)
    return (-6, 3) if i == 1 else (6, -3)


def targets_su3(i, sign):
    if i == 0:
        return (sign,)
    if i == sign:
        return (sign + 2, 3 - sign)
    return (0, 5)


def corner_norm(i, j, x, y, k):
    u, v = DIM_SMALL[x], DIM_SMALL[y]
    if i == j == 0:
        return F(3)
    if i == 0 or j == 0:
        return F(u if i else v, 3)
    if i == j:
        if k == 1:
            return F(u if x == y else 0, 3)
        return F(u * v - (u if x == y else 0), 24)
    if u in (1, 8):
        u, v = v, u
    check(u in (3, 6) and v in (1, 8), "opposite arrows")
    j0 = int(u == abs(k))
    return F(j0 if v == 1 else u - j0, 3)


def sqrt_up(x, scale=10**8):
    m = isqrt(x.numerator * scale * scale // x.denominator)
    if F(m * m, scale * scale) < x:
        m += 1
    v = F(m, scale)
    check(v * v >= x and (m == 0 or F((m - 1) ** 2, scale * scale) < x), "sqrt_up")
    return v


def schur_routes(z, tau):
    out = {}
    for s in (1, 2):
        total_norm = F(0)
        for y in product(*(targets_su3(j, s) for j in z)):
            R = prod(corner_norm(z[i - 1], z[i], y[i - 1], y[i], tau[i])
                     * DIM_SMALL[z[i]] / DIM_SMALL[y[i]] for i in range(4))
            total_norm += R
            if not R:
                continue
            check(y not in out, "two signs collide")
            l = prod((LAM_FUND_UP if i else 1) / LAM_FLOOR[j] for i, j in zip(z, y))
            out[y] = sqrt_up(l * R / 36)
        if 0 in z:
            check(total_norm == 1, ("normalization", z, tau, s, total_norm))
    return out


def exact_posdef_min_pivot(M):
    check(M == [list(col) for col in zip(*M)], "matrix symmetry")
    pivots = []
    while M:
        d = M[0][0]
        check(d > 0, ("nonpositive pivot", float(d)))
        pivots.append(d)
        M = [[M[i][j] - M[i][0] * M[0][j] / d for j in range(1, len(M))]
             for i in range(1, len(M))]
    return min(pivots)


def shift_su3(D, signs):
    out = defaultdict(int)
    for (i, j), v in D.items():
        for s, weight in enumerate(signs):
            if not weight:
                continue
            for u, v1 in ((1, 0), (-1, 1), (0, -1)):
                x, y = i + (1 - 2 * s) * u, j + (1 - 2 * s) * v1
                if x >= 0 and y >= 0:
                    out[(x, y)] += weight * v
    return out


def dim_su3(p, q):
    return (p + 1) * (q + 1) * (p + q + 2) // 2


def build_kernel_exact(N=36):
    scale = factorial(N)
    D = {(0, 0): 1}
    K = defaultdict(int)
    for j in range(N + 1):
        check(sum(dim_su3(*z) * v for z, v in D.items()) == 6 ** j, "tensor dim")
        for z, v in D.items():
            K[z] += v * (scale // factorial(j))
        D = shift_su3(D, (1, 1))
    tail = F(6 ** (N + 1), factorial(N + 1)) * F(N + 2, N - 4)
    for z, idx in (((1, 0), 1), ((2, 0), 3), ((1, 1), 5)):
        check(K[z] >= (K[(0, 0)] + scale * tail) * dim_su3(*z) * LAM_FLOOR[idx],
              ("eigenvalue floor", z))
    check(K[(1, 0)] + scale * tail <= 3 * K[(0, 0)] * LAM_FUND_UP,
          "fundamental ceiling")
    return scale, K, tail


def signed_product(K, P):
    out = defaultdict(F)
    for (i, j), v in P.items():
        check(j % 2 == 0, "even y power")
        H = K
        for _ in range(i):
            H = shift_su3(H, (1, 1))
        for _ in range(j):
            H = shift_su3(H, (1, -1))
        sc = ((-1) ** (j // 2)) * v / (6 ** (i + j))
        for z, hv in H.items():
            out[z] += sc * hv
    return out


def poly_lin(*terms):
    out = defaultdict(F)
    for k, P in terms:
        kf = F(k)
        for e, v in P.items():
            out[e] += kf * v
    return {e: v for e, v in out.items() if v}


def poly_mult(P, *args):
    for Q in args:
        R = defaultdict(F)
        for (i, j), v in P.items():
            for (l, m), h in Q.items():
                R[(i + l, j + m)] += v * h
        P = R
    return P


def poly_dx(P):
    return {(i - 1, j): v * i for (i, j), v in P.items() if i}


def poly_dy(P):
    return {(i, j - 1): v * j for (i, j), v in P.items() if j}


UNIT_P = {(0, 0): F(1)}
X_P = {(1, 0): F(1)}
Y_P = {(0, 1): F(1)}
X2_P = {(2, 0): F(1)}
Y2_P = {(0, 2): F(1)}
XY_P = {(1, 1): F(1)}
G_MET = poly_lin((F(1, 6), UNIT_P), (F(1, 3), X_P), (F(-1, 2), X2_P), (F(1, 6), Y2_P))
U_MET = poly_lin((F(1, 6), UNIT_P), (F(-1, 3), X_P), (F(1, 6), X2_P), (F(-1, 2), Y2_P))
V_MET = poly_lin((F(-1, 3), Y_P), (F(-2, 3), XY_P))


def gamma_su3(P, Q):
    return poly_lin(
        (1, poly_mult(G_MET, poly_dx(P), poly_dx(Q))),
        (1, poly_mult(U_MET, poly_dy(P), poly_dy(Q))),
        (1, poly_mult(V_MET, poly_dx(P), poly_dy(Q))),
        (1, poly_mult(V_MET, poly_dy(P), poly_dx(Q))),
    )


def lap_su3(P):
    return poly_lin(
        (1, poly_mult(G_MET, poly_dx(poly_dx(P)))),
        (1, poly_mult(U_MET, poly_dy(poly_dy(P)))),
        (2, poly_mult(V_MET, poly_dx(poly_dy(P)))),
        (F(-8, 3), poly_mult(X_P, poly_dx(P))),
        (F(-8, 3), poly_mult(Y_P, poly_dy(P))),
    )


def verify_lower_certificate(label, params_str, g_terms, coeff_Gg,
                             target_str, control_str, slope_str, kernel_data):
    a, t, r6, r8, w, b0, c = map(F, params_str)
    alpha = 4 * t + 8 * w + 2 * b0
    z6 = 4 * (t + r6)
    z8 = 4 * (t + r8)
    r_min = min(r6, r8)
    zhi = 4 * (t + r_min)

    def cost_fn(z, tau):
        n = sum(i != 0 for i in z)
        h6 = sum(i in (3, 4) for i in z)
        h8 = sum(i == 5 for i in z)
        pair = [z[i - 1] == z[i] and z[i] in (1, 2) for i in range(4)]
        corner1 = [pair[i] and tau[i] == 1 for i in range(4)]
        j = sum(pair[i - 1] and pair[i] for i in range(4))
        q = sum(corner1[i - 1] and corner1[i] for i in range(4))
        return (a + t * n + r6 * h6 + r8 * h8
                + w * (9 * q - j) + b0 * (3 * sum(corner1) - sum(pair)))

    # Floor over all configurations containing at least one higher label (p+q >= 2)
    high_floor = min(
        a + t * sum(i != 0 for i in z) + r_min * sum(i == 3 for i in z)
        - w * sum((z[i - 2] == z[i - 1] == z[i] and z[i] in (1, 2)) for i in range(4))
        - b0 * sum((z[i - 1] == z[i] and z[i] in (1, 2)) for i in range(4))
        for z in product(range(4), repeat=4) if 3 in z
    )
    check(high_floor > c, ("higher label floor", label, float(high_floor), float(c)))

    boxes = defaultdict(dict)
    for z in product(range(3), repeat=4):
        for tau in product(*(corners_su3(z[i - 1], z[i]) for i in range(4))):
            if cost_fn(z, tau) < c:
                boxes[tau][z] = schur_routes(z, tau)

    counts, smallest, min_row = Counter(), F(10), c
    for tau, rows in boxes.items():
        active = sorted(rows)
        outside = sorted(set().union(*rows.values()).difference(active))
        n = len(active)
        counts[n] += 1
        check(n <= 3 and all(cost_fn(y, tau) > c for y in outside), ("gap", tau))
        D_map = {y: cost_fn(y, tau) for y in active + outside}
        B = [[c * (i == j) - rows[i].get(j, F(0)) for j in active] for i in active]
        min_row = min(min_row, min(map(sum, B)))
        check(min_row > 0, "nonpositive row sum of B")
        Q = [[sum(B[i][k] * B[j][k] / (c - D_map[v]) for k, v in enumerate(active))
              - c * (i == j)
              - sum(rows[u].get(v, F(0)) * rows[z].get(v, F(0)) / (D_map[v] - c)
                    for v in outside)
              for j, z in enumerate(active)] for i, u in enumerate(active)]
        smallest = min(smallest, exact_posdef_min_pivot(Q))

    check(smallest > F("0.00005") and min_row > F("0.81"),
          ("Schur margins", label, float(smallest), float(min_row)))

    g = {e: F(v) for e, v in g_terms.items()}
    h_g, l_g = gamma_su3(g, g), gamma_su3(g, X_P)
    P_g = poly_lin(
        (1, X2_P), (-2, l_g), (-1, gamma_su3(g, lap_su3(g))),
        (F(1, 2), lap_su3(h_g)), (-6, gamma_su3(g, l_g)),
        (3, gamma_su3(X_P, h_g)), (F(coeff_Gg), h_g),
    )

    scale, K, tail = kernel_data

    def eval_charge(tgt_str):
        target, slope, eps = F(tgt_str), F(slope_str), F("0.00001")
        Pstar = poly_lin((1, P_g), (-c * (2 + slope), X_P))
        D_char = signed_product(K, Pstar)

        def z_const(R):
            if R == (0, 0):
                return F(0)
            if R in ((1, 0), (0, 1)):
                return alpha
            if R in ((2, 0), (0, 2)):
                return z6
            if R == (1, 1):
                return z8
            return zhi

        max_c = max(abs(c * (a + slope * target + z) + eps)
                    for z in (F(0), alpha, z6, z8, zhi))
        for z, v in K.items():
            D_char[z] += (c * (a + slope * target + z_const(z)) + eps) * v
        pos_mass = sum((v * dim_su3(*z) for z, v in D_char.items() if v > 0), F(0)) / scale
        rem = tail * (sum(map(abs, Pstar.values())) + max_c)
        return pos_mass, rem, pos_mass + rem < eps

    pm, rem, ok = eval_charge(target_str)
    check(ok and pm == 0, ("lower character check failed", label, float(pm), float(rem)))
    pm_c, _, ok_c = eval_charge(control_str)
    check(not ok_c and pm_c > 0, ("lower control expected failure", label))
    print(f"[Track A | {label}] active matrices {dict(sorted(counts.items()))}, "
          f"min pivot = {float(smallest):.6f} > 5e-5, min row sum = {float(min_row):.4f}")
    print(f"[Track A | {label}] target l = {target_str}: pos_mass = 0 (exact), "
          f"tail = {float(rem):.3e} < 1e-5  [PASS]  (control at {control_str} fails as expected)")


def verify_all():
    if not __debug__:
        raise RuntimeError("Run without -O so all checks remain active.")
    t_start = time.time()
    print("=== YM-C11 Exact Rational Certificate Verification ===")

    # Track B: Upper bound (L >= 5) + certified conditional neighbor norms
    m1, m_D, m_T, max_eta, u_target = verify_upper_bound()

    # Build exact SU(3) character kernel at N = 36 once for Track A
    t_a = time.time()
    kernel_data = build_kernel_exact(N=36)
    print(f"[Track A] Exact SU(3) character kernel (N=36) verified in {time.time()-t_a:.2f}s.")

    # Couple Track B certified neighbor norms directly into Track A (L >= 5)
    coeff_Gg_L5 = F(2, 16) * (4 * m_D + 16 * m_T) + m1 / 2
    check(coeff_Gg_L5 <= F("2.320"), ("coeff_Gg_L5", float(coeff_Gg_L5)))
    print(f"[Track A] Coupled L>=5 neighbor/connector coefficient: "
          f"2*(4*{m_D}+16*{m_T})/16 + {m1}/2 = {coeff_Gg_L5} <= 2.320")

    # Primary Track A certificate (L >= 5): l = 0.45528 (5691/12500)
    verify_lower_certificate(
        label="L>=5 (primary)",
        params_str=("0.34331", "0.17677", "0.57217", "0.52153", "0.08372", "0.04551", "0.91697"),
        g_terms={(1, 0): "0.2494", (2, 0): "-0.0996", (0, 2): "0.0177",
                 (3, 0): "0.0295", (1, 2): "-0.0101"},
        coeff_Gg="2.320",
        target_str="0.45528",
        control_str="0.45530",
        slope_str="8.3914",
        kernel_data=kernel_data,
    )

    # Bonus Track A certificate (L >= 3, elementary score bounds 0.81 and 0.91): l = 0.45515
    for free, v in ((3, F("0.81")), (1, F("0.91"))):
        check(F(8, 3) * v * v > 2 * (1 - v * v) * (v + F(5, free)) and F(16, 3) * v > 2,
              ("elementary score bound", free))
    check(F(2 * 20, 16) * F("0.81") + F("0.91") / 2 == F("2.48"), "L>=3 coeff_Gg")
    verify_lower_certificate(
        label="L>=3 (bonus)",
        params_str=("0.34174", "0.17806", "0.57843", "0.52745", "0.08490", "0.04535", "0.92184"),
        g_terms={(1, 0): "0.2412", (2, 0): "-0.0951", (0, 2): "0.0170",
                 (3, 0): "0.0282", (1, 2): "-0.0102"},
        coeff_Gg="2.48",
        target_str="0.45515",
        control_str="0.45518",
        slope_str="8.4775",
        kernel_data=kernel_data,
    )

    l_primary = F("0.45528")
    width = u_target - l_primary
    print("=" * 72)
    print(f"CERTIFIED ENCLOSURE (all L >= 5, odd & even, and all periodic limits):")
    print(f"  [{l_primary}, {u_target}] = [{float(l_primary):.5f}, {float(u_target):.4f}], width = {float(width):.5f}")
    print(f"  Bonus L >= 3 lower bound: {F('0.45515')} = 0.45515")
    print(f"Total verification time: {time.time() - t_start:.2f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    verify_all()
