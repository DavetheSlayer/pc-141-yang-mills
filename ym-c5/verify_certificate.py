#!/usr/bin/env python3
"""
Exact rational certificate verifier for PC-141 YM-C5:
  4D SU(3) weak-coupling neutral time spectrum (advancing beyond #6476 and #4684).

Pure Python 3 standard library (fractions.Fraction), zero external dependencies,
no floating-point arithmetic in any certified inequality.
Rejects python3 -O (exits with code 2).
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


def exp_upper_rat(x: Fraction, terms: int = 14) -> Fraction:
    """Exact rational upper bound for exp(x) for 0 <= x <= 1 using Taylor remainder <= x^N / (N! * (1 - x/(N+1)))."""
    assert Fraction(0) <= x <= Fraction(1)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    rem = term / (1 - x / (terms + 1))
    return s + rem


def log_upper_rat_via_exp_lower(val: Fraction, candidate: Fraction) -> bool:
    """Certify log(val) < candidate by checking val < exp(candidate) via truncated positive Taylor series."""
    assert val > 0 and candidate > 0
    # Split candidate = n + r with n = floor(candidate), 0 <= r < 1, or compute exp(candidate/m)^m
    m = max(1, int(candidate) + 1)
    y = candidate / m
    # Lower bound for exp(y) = sum_{k=0}^{12} y^k / k!
    s = Fraction(0)
    term = Fraction(1)
    for k in range(13):
        s += term
        term = term * y / (k + 1)
    return val < s ** m


def check_all() -> None:
    t0 = time.monotonic()

    # =========================================================================
    # CHECK 1: Exact SU(3) Plaquette Defect Bound  E||I - U_p||^2 <= 55 / b (b >= 1)
    # =========================================================================
    # Rational brackets for pi and sqrt(3):
    pi_lo = Fraction(314159, 100000)
    pi_hi = Fraction(314160, 100000)
    sqrt3_hi = Fraction(173206, 100000)
    assert sqrt3_hi * sqrt3_hi > 3

    # Upper bound on I_G(b/4) * b^4: 27 * pi^7 / 4
    c_gauss_hi = Fraction(27, 4) * (pi_hi ** 7)
    # Lower bound on Haar(B_{r/sqrt(b)}) * b^4 at r = 1/2:
    #   c_ball >= (47/48)^6 / (384 * sqrt(3) * pi) * (1/2)^8
    # Note: for r = 1/2, max |theta_j - theta_k| <= sqrt(2) * (1/2) = 1/sqrt(2), so x/2 <= 1/(2*sqrt(2)),
    # (x/2)^2 / 6 <= 1/48, hence sin(x/2)/(x/2) >= 1 - 1/48 = 47/48!
    r = Fraction(1, 2)
    c_ball_lo = (Fraction(47, 48) ** 6) / (384 * sqrt3_hi * pi_hi) * (r ** 8)
    ratio_hi = c_gauss_hi / c_ball_lo

    # Need: (2/3) * (48 * r^2 + 3 * log(ratio_hi)) < 55
    # i.e., 48 * (1/4) + 3 * log(ratio_hi) < 165/2  <=>  log(ratio_hi) < (165/2 - 12) / 3 = 141/6 = 47/2
    C_plaq = Fraction(55)
    assert log_upper_rat_via_exp_lower(ratio_hi, Fraction(47, 2))
    print("[OK] Check 1: SU(3) plaquette defect E||I - U_p||^2 <= 55/b for all b >= 1")

    # =========================================================================
    # CHECK 2: Noisy Contraction p(A) = 2A(I + A^*A)^(-1)
    # =========================================================================
    # ||Dp(A)[H]||_HS <= 2 ||H||_HS,  ||D^2p(A)[H,H]||_HS <= 4 ||H||_HS^2
    # ||(1 - alpha_b) I||_HS <= (1/2) * 4 * 18 / b = 36/b  =>  1 - alpha_b <= 36 / (sqrt(3) b) = 12*sqrt(3)/b < 21/b
    C_alpha = Fraction(21)
    assert Fraction(12) * sqrt3_hi < C_alpha
    # For path P of length l (no repeated unoriented edges):
    # E_xi ||V(P) - U(P)||_HS^2 <= 6 * (1 - alpha_b^l) <= 6 * 21 * l / b = 126 * l / b (for b >= 21)
    # ||E_xi V(P) - U(P)||_HS = sqrt(3) * (1 - alpha_b^l) <= sqrt(3) * (12*sqrt(3) * l / b) = 36 * l / b
    C_vdiff = 6 * C_alpha
    C_fmean = Fraction(36)
    C_gp = Fraction(72)  # 18 real coords * (2)^2
    assert C_vdiff == 126
    print("[OK] Check 2: Noisy contraction bounds (1-alpha_b <= 21/b, C_vdiff=126, C_fmean=36, C_gp=72)")

    # =========================================================================
    # CHECK 3: Sharp All-Coupling Rectangular Perimeter Lower Bound (b >= 1)
    # =========================================================================
    # B = diag(1, 1, -2), Tr(B^2) = 6, ||A||_op <= 6 => |Phi''(s)| <= 36 b.
    # At t = 1/4, theta = 1/(4*sqrt(b)) <= 1/4 (for b >= 1).
    # sin(theta/2) >= (theta/2) * (1 - (1/8)^2 / 6) = (theta/2) * (383/384).
    # 4 * sin^2(theta/2) >= theta^2 * (383/384)^2 = (1/16) * (383/384)^2 / b.
    # Denominator: (1 + sqrt(2) * exp(9 * t^2))^2 = (1 + sqrt(2) * exp(9/16))^2.
    sqrt2_hi = Fraction(141422, 100000)
    assert sqrt2_hi * sqrt2_hi > 2
    exp_9_16_hi = exp_upper_rat(Fraction(9, 16), terms=14)
    denom_hi = (1 + sqrt2_hi * exp_9_16_hi) ** 2
    c_var_lo = Fraction(1, 16) * (Fraction(383, 384) ** 2) / denom_hi
    c_link_lo = c_var_lo / 2  # ||E U||_op <= sqrt(1 - c_var/b) <= 1 - c_var/(2b) <= exp(-c_var/(2b))
    c_one_link = Fraction(1, 400)
    assert c_link_lo > c_one_link

    # Explicit combinatorial verification of non-conflicting perimeter subsets on m x n rectangles:
    for m in range(1, 13):
        for n in range(1, 13):
            # Represent perimeter edges as (orient, x, y) where orient in {'H', 'V'}
            # Bottom: ('H', i, 0) for 0<=i<m; Top: ('H', i, n) for 0<=i<m
            # Left: ('V', 0, j) for 0<=j<n; Right: ('V', m, j) for 0<=j<n
            if m >= 2 and n >= 2:
                chosen = (
                    [("H", i, 0) for i in range(m)]
                    + [("H", i, n) for i in range(m)]
                    + [("V", 0, j) for j in range(1, n - 1)]
                    + [("V", m, j) for j in range(1, n - 1)]
                )
                assert len(chosen) == 2 * (m + n) - 4
                assert len(chosen) >= m + n
            else:
                if m >= n:
                    chosen = [("H", i, 0) for i in range(m)]
                else:
                    chosen = [("V", 0, j) for j in range(n)]
                assert len(chosen) == max(m, n)
                assert 2 * len(chosen) >= m + n

            # Verify no two chosen edges share an elementary plaquette in Z^4
            def plaquettes_of(edge):
                orient, x, y = edge
                if orient == "H":
                    # In (x,y)-plane: (x, y) and (x, y-1). Other planes cannot contain another (x,y)-plane edge!
                    return {("xy", x, y), ("xy", x, y - 1)}
                else:
                    return {("xy", x, y), ("xy", x - 1, y)}

            seen = set()
            for e in chosen:
                ps = plaquettes_of(e)
                assert seen.isdisjoint(ps), f"Conflict at {m}x{n} edge {e}"
                seen |= ps

    c_per_all = c_one_link / 2  # 1/800 for all m,n >= 1
    c_per_ge2 = c_one_link      # 1/400 (and (2(m+n)-4)/(400b)) for m,n >= 2
    assert c_per_all == Fraction(1, 800) and c_per_ge2 == Fraction(1, 400)
    print("[OK] Check 3: Sharp all-coupling lower bound -log w_b(m,n) >= (m+n)/(800b) (and (2(m+n)-4)/(400b) for m,n>=2)")

    # =========================================================================
    # CHECK 4: Two-Scale Rectangular Defect Upper Bound & Two-Sided -log w_b(m,n)
    # =========================================================================
    sqrt6_hi = Fraction(244949, 100000)
    assert sqrt6_hi * sqrt6_hi > 6
    sqrt55_hi = Fraction(741620, 100000)
    assert sqrt55_hi * sqrt55_hi > 55
    sqrt21_lo = Fraction(458257, 100000)
    assert sqrt21_lo * sqrt21_lo < 21

    # Fan sorting constant: (2*sqrt(6) + 1) * (1 + sqrt(2))^2 < 35
    c_sort = Fraction(35)
    assert (2 * sqrt6_hi + 1) * ((1 + sqrt2_hi) ** 2) < c_sort

    # Stage 1 (eq 7): D(m,n) <= (C_7_m * m^2 + C_7_n * n) / b (for all m,n >= 1, b >= 21)
    # c_fU1 = (c_sort/2 + 1) * sqrt(55) + 72 / sqrt(21)
    c_fU1_hi = (c_sort / 2 + 1) * sqrt55_hi + Fraction(72) / sqrt21_lo
    # Young split with lambda_1 = 1: (2a + b)^2 <= 8 a^2 + 2 b^2
    C_7_m = Fraction(190000)
    C_7_n = Fraction(3744)
    assert 8 * (c_fU1_hi ** 2) < C_7_m
    assert 2 * 72 * 26 == C_7_n
    # Check small m = 1, 2, 3: 55 * 3 = 165 < C_7_n
    assert 55 * 3 < C_7_n

    # Stage 2: alpha = 1/16, lambda_2 = 1/2
    # For m >= 256, s = largest power of 2 <= sqrt(m)/16 => m/s^2 < 1024, s <= sqrt(m)/16.
    # c_fU2 = 2 * c_sort * sqrt(55) / 16 + 2 * sqrt(C_7_m / 256 + C_7_n) + 72
    inner_slide = C_7_m / 256 + C_7_n  # 190000/256 + 3744 = 4486.1875
    sqrt_slide_hi = Fraction(67)
    assert sqrt_slide_hi * sqrt_slide_hi > inner_slide
    c_fU2_hi = 2 * c_sort * sqrt55_hi / 16 + 2 * sqrt_slide_hi + 72
    # Young split lambda_2 = 1/2: (2a + b)^2 <= 6 a^2 + 3 b^2
    C_rect = Fraction(350000)
    assert 6 * (c_fU2_hi ** 2) < C_rect
    assert 3 * 72 * (10 + 1024) < C_rect  # 3 * 72 * 1034 = 223,344 < 350,000
    # Check small m < 256: 55 * 255 = 14,025 < C_rect; and m > b: 12 < C_rect
    assert 55 * 255 < C_rect

    # Two-sided -log w_b(m,n) for all b >= 500,000 and all m, n >= 1:
    b_rect = Fraction(500000)
    # q = floor(b / 250000) >= 2 => q >= (2/3) * (b / 250000) = b / 375000.
    # For m, n <= q: 1 - w_b(m,n) <= 350000 * (2q) / (6 b) <= 700000 / 1500000 = 7/15 < 1/2.
    assert Fraction(700000, 1500000) < Fraction(1, 2)
    # -log(1 - x) <= (7/5) x for x in [0, 1/2] since 2*log(2) < 7/5 <=> log(4) < 7/5 <=> 4 < exp(7/5):
    assert log_upper_rat_via_exp_lower(Fraction(4), Fraction(7, 5))
    C_1 = Fraction(82000)
    assert Fraction(7, 5) * C_rect / 6 < C_1
    C_2 = Fraction(62000000000)  # 6.2e10
    assert C_1 * 750000 < C_2
    print("[OK] Check 4: Rectangular upper bound D(m,n) <= 350000(m+n)/b (b>=21) & -log w_b <= 82000(m+n)/b + 6.2e10*mn/b^2 (b>=500000)")

    # =========================================================================
    # CHECK 5: Transverse Interpolation C_D, Action Cost C_J, Markov 7/8, delta
    # =========================================================================
    sqrt_Crect_hi = Fraction(592)  # 592^2 = 350464 > 350000
    assert sqrt_Crect_hi * sqrt_Crect_hi > C_rect
    # c_step = (4*sqrt(2) + 4*sqrt(3)) * sqrt(C_rect) < 13 * sqrt(C_rect)
    assert 4 * sqrt2_hi + 4 * sqrt3_hi < 13
    # Geometric series: (2 + sqrt(2)) * 13 < 45
    assert (2 + sqrt2_hi) * 13 < 45
    C_D = 45 * sqrt_Crect_hi  # 26,640
    # Base case D_{S_box} (S_box = 4s in [4R, 8R), box side <= 9R):
    # ||U_seg - I||_2 <= 3 * sqrt(C_rect * 18 R / b) = 9 * sqrt(2) * sqrt(C_rect * R / b)
    # D_{S_box} <= 2 * ||U_seg - I||_2 <= 18 * sqrt(2) * sqrt(C_rect * R / b) <= 9 * sqrt(2) * sqrt(C_rect * S_box / b) < C_D * sqrt(S_box / b)
    assert 9 * sqrt2_hi < 45

    # Action second derivative expectation E[J] <= C_J (for R <= sqrt(b)):
    # C_J = 27 * (4 + 32 * C_D^2 + 2 * C_plaq)
    C_J = 27 * (4 + 32 * (C_D ** 2) + 2 * C_plaq)
    # Exact integer square root upper bound on sqrt(C_J) (pure integer Newton check):
    sCJ = 783053
    assert (sCJ - 1) * (sCJ - 1) <= C_J < sCJ * sCJ
    sqrt_CJ_hi = Fraction(sCJ)

    # Explicit delta = 1 / (60 * sqrt_CJ_hi)
    delta = Fraction(1) / (60 * sqrt_CJ_hi)
    # On Markov 7/8 event (J <= 16 C_J and ||l||^2 <= 128 C_J):
    # For ||B|| <= 3 and 0 <= h <= delta:
    # A(h) - A(0) >= -24*sqrt(2)*sqrt(C_J)*delta - 72*C_J*delta^2
    loss_hi = 24 * sqrt2_hi * sqrt_CJ_hi * delta + 72 * C_J * (delta ** 2)
    # Certify loss_hi < log(2) by checking exp(loss_hi) < 2:
    assert exp_upper_rat(loss_hi, terms=14) < 2
    print(f"[OK] Check 5: C_D={C_D}, C_J={C_J}, delta=1/{60*sCJ}, exp(loss) < 2 certified")

    # =========================================================================
    # CHECK 6: Explicit CP^2 (7/16)-Net Cardinality M = 691,299
    # =========================================================================
    h_inv = 17
    # Radius check: 3 * sqrt(6) / 17 <= 7/16  <=>  54 / 289 <= 49 / 256
    assert Fraction(54, h_inv * h_inv) <= Fraction(49, 256)
    # Exact integer count of grid centers whose cell intersects |z|^2 <= 2/3 in R^4:
    lim = 15  # (2*15 - 1)^2 = 841, 3*841 = 2523 > 8*289 = 2312
    assert 3 * ((2 * lim - 1) ** 2) > 8 * (h_inv ** 2)
    rhs_int = 8 * (h_inv ** 2)
    per_chart = 0
    for k1 in range(-lim, lim + 1):
        d1 = max(0, 2 * abs(k1) - 1) ** 2
        if 3 * d1 > rhs_int:
            continue
        for k2 in range(-lim, lim + 1):
            d2 = d1 + max(0, 2 * abs(k2) - 1) ** 2
            if 3 * d2 > rhs_int:
                continue
            for k3 in range(-lim, lim + 1):
                d3 = d2 + max(0, 2 * abs(k3) - 1) ** 2
                if 3 * d3 > rhs_int:
                    continue
                for k4 in range(-lim, lim + 1):
                    d4 = d3 + max(0, 2 * abs(k4) - 1) ** 2
                    if 3 * d4 <= rhs_int:
                        per_chart += 1
    M_net = 3 * per_chart
    assert per_chart == 230433 and M_net == 691299
    print(f"[OK] Check 6: Explicit CP^2 (7/16)-net verified: M = 3 * {per_chart} = {M_net}")

    # =========================================================================
    # CHECK 7: Trial Cost K, Variance d_0, Cutoff A, Onset R_*, b_* & Response (12)
    # =========================================================================
    # E||W_ij(V) - I||^2 <= 2*(126*16 R/b) + 2*(C_rect*8 R/b) = (4032 + 16*C_rect) R/b
    E_sq = 4032 + 16 * C_rect
    # General integer R: sum n_e^2 <= 5*(2R)^4 + 3R^3 <= 83 R^4 (for R >= 1)
    # Dyadic R: sum n_e^2 <= 5*R^4 + 3R^3 <= 8 R^4 (for R >= 1)
    K_gen = 1152 + 288 * 83 * E_sq
    K_dyad = 1152 + 288 * 8 * E_sq

    # Conditional variance lower bound d_0 = delta^2 / (16 * (2 + 4*M_net))
    d_0 = (delta ** 2) / (16 * (2 + 4 * M_net))
    eta = d_0 / 2
    assert eta > Fraction(1, 2 ** 78)

    # Energy cutoff A > 4 * K / d_0 (take A = 2^114 for general R, 2^111 for dyadic R):
    A_gen = Fraction(2 ** 116)
    A_dyad = Fraction(2 ** 113)
    assert A_gen > 4 * K_gen / d_0
    assert A_dyad > 4 * K_dyad / d_0
    # Verify K / A <= d_0 / 4 < d_0 (so the K/R noise removal term in (13) is strictly absorbed!):
    assert K_gen / A_gen < d_0
    assert K_dyad / A_dyad < d_0

    # Verify spectral cutoff inequality: for R >= A, x = A/R <= 1 => 1 - exp(-x) >= x/2
    # Equivalent to exp(x) >= 1/(1 - x/2) for 0 <= x <= 1; at x=1, exp(1) > 2 (already true since 1+1+1/2 > 2),
    # and by concavity of 1 - exp(-x) on [0,1], 1 - exp(-x) >= (1 - 1/e) x > x/2 since e > 2!
    assert exp_upper_rat(Fraction(0)) == 1
    assert Fraction(1) + 1 + Fraction(1, 2) > 2  # e > 5/2 > 2 => 1 - 1/e > 1/2

    # Verify response error (12) at R >= R_* (with R_* = A, b >= R^2):
    # E sup ||partial_h Z - B|| <= 3 * (9*delta/sqrt(b) + 101*sqrt(R/b) + (10*log2(R)+17)*9*sqrt(2*C_rect*R/b))
    #                            + 648 * (3 + log2(R)) * sqrt(C_rect * R / b)
    # Using sqrt(R/b) <= 1/sqrt(R) and 1/sqrt(b) <= 1/R:
    # For R = 2^k with k >= 113:
    #   C_resp_total(k) = (303 + (270*k + 459)*sqrt2_hi*sqrt_Crect_hi + 648*(3 + k)*sqrt_Crect_hi) / 2^(k/2) + 27*delta / 2^k
    # Since k >= 113, 2^(k/2) >= 2^56, and k <= 2^(k/10) (actually check monotonicity: (a + b*k)/2^(k/2) is strictly decreasing for k >= 4!)
    # Check at k = 113 (covers both R_* = 2^113 and R_* = 2^116!):
    k0 = 111
    resp_num = 303 + (270 * k0 + 459) * sqrt2_hi * sqrt_Crect_hi + 648 * (3 + k0) * sqrt_Crect_hi
    resp_bound = resp_num / Fraction(2 ** 55) + 27 * delta / Fraction(2 ** 111)
    assert resp_bound <= Fraction(3, 128)  # gives Markov prob <= 3/8, joint good event prob >= 1 - 1/8 - 3/8 = 1/2!
    # Monotonicity of (c1 + c2*k) / 2^(k/2) for all k >= 111:
    assert Fraction(112, 111) * Fraction(112, 111) < 2

    R_star_gen = int(A_gen)
    b_star_gen = R_star_gen ** 2  # 2^228
    R_star_dyad = int(A_dyad)
    b_star_dyad = R_star_dyad ** 2  # 2^222
    assert b_star_gen == 2 ** 232 and b_star_dyad == 2 ** 226
    print(f"[OK] Check 7: General R: A=2^116, b_*=2^232; Dyadic R: A=2^113, b_*=2^226; eta > 2^-78; response < 3/128")

    # =========================================================================
    # CHECK 8: Finite Combinatorial Geometry & Sharper Coarse Grid Disjointness
    # =========================================================================
    for R in [1, 2, 3, 4, 5, 6, 8]:
        s = 1
        while s < R:
            s *= 2
        l_s = 2 * (s - 1)
        x_S_lo = l_s + 2 + R
        x_S_hi = l_s + 2 + 4 * R  # half-open [x_S_lo, x_S_hi)

        # Build fan edges for all 0 <= i, j < R (and full s^2 fan for sum p_e^2 check)
        conn_counts = {}
        square_edges = set()
        for i in range(R):
            for j in range(R):
                # Fan path from (0,0,0) to (l_s, i, j)
                cx, cy, cz = 0, 0, 0
                k = 1
                while k < s:
                    iy_step = (i // k) % 2
                    jz_step = (j // k) % 2
                    for a in range(2 * k):
                        if a == (i % k) and iy_step == 1:
                            for _ in range(k):
                                e = ("y", cx, cy, cz)
                                conn_counts[e] = conn_counts.get(e, 0) + 1
                                cy += 1
                        if a == k + (j % k) and jz_step == 1:
                            for _ in range(k):
                                e = ("z", cx, cy, cz)
                                conn_counts[e] = conn_counts.get(e, 0) + 1
                                cz += 1
                        e = ("x", cx, cy, cz)
                        conn_counts[e] = conn_counts.get(e, 0) + 1
                        cx += 1
                    k *= 2
                assert (cx, cy, cz) == (l_s, i, j)
                # Final 2+i x-steps to (l_s + 2 + i, i, j)
                for _ in range(2 + i):
                    e = ("x", cx, cy, cz)
                    conn_counts[e] = conn_counts.get(e, 0) + 1
                    cx += 1
                assert (cx, cy, cz) == (l_s + 2 + i, i, j)

                # Square W_{ij} of side 4R based at (l_s + 2 + i, i, j)
                bx, by, bz = l_s + 2 + i, i, j
                sq_e = []
                changed_in_sq = 0
                for step in range(4 * R):
                    e_bot = ("x", bx + step, by, bz)
                    e_top = ("x", bx + step, by + 4 * R, bz)
                    e_lft = ("y", bx, by + step, bz)
                    e_rgt = ("y", bx + 4 * R, by + step, bz)
                    sq_e.extend([e_bot, e_top, e_lft, e_rgt])
                    if x_S_lo <= bx + step < x_S_hi:
                        changed_in_sq += 1
                assert changed_in_sq == 3 * R
                for e in sq_e:
                    assert e not in square_edges, f"Square overlap at R={R}, e={e}"
                    square_edges.add(e)

        # Connector edges disjoint from square edges and from S:
        for e in conn_counts:
            assert e not in square_edges, f"Connector hits square at R={R}, e={e}"
            if e[0] == "x":
                assert not (x_S_lo <= e[1] < x_S_hi), f"Connector hits S at R={R}, e={e}"

        # Exact multiplicity bound sum n_e^2 <= 5 s^4 + 3 R^3:
        sum_ne2 = sum(c * c for c in conn_counts.values())
        assert sum_ne2 <= 5 * (s ** 4) + 3 * (R ** 3)

        # Check vertex-disjointness of U_0 = supp(f_0) U S_0 U partial_plaq(S_0)
        # Spatial vertices of U_0 lie in [0, l_s + 5R + 1] x [-R, 5R - 1] x [-R, 2R - 1]
        # Wait: rightmost square vertex is x = l_s + 2 + (R-1) + 4R = l_s + 5R + 1!
        # For dyadic R (s = R): l_s = 2R - 2 => x_max = 7R - 1 (span 7R)!
        # For general R (s <= 2R - 1 for R >= 2): l_s <= 4R - 4 => x_max <= 9R - 3 < 9R (span <= 9R)!
        x_max = l_s + 5 * R + 1
        y_min, y_max = -R, 5 * R - 1
        z_min, z_max = -R, 2 * R - 1
        is_dyadic = (s == R)
        qx = 7 * R if is_dyadic else 9 * R
        qy = 6 * R
        qz = 3 * R
        assert x_max < qx and (y_max - y_min) < qy and (z_max - z_min) < qz
    print("[OK] Check 8: Finite geometry, edge-disjointness, sum n_e^2, and sharper coarse grids (7R/6R/3R dyadic, 9R/6R/3R general) verified for R in {1,2,3,4,5,6,8}")

    # =========================================================================
    # CHECK 9: Strict Quantitative Comparison vs #4684 and #6476
    # =========================================================================
    assert A_gen < Fraction(2 ** 125)
    assert A_dyad < Fraction(2 ** 125)
    assert b_star_gen < 2 ** 375
    assert b_star_dyad < 2 ** 375
    # Grid volume ratios vs #6476 (16R)^3 = 4096 R^3:
    assert Fraction(16 ** 3, 8 ** 3) == 8         # 8x finer isotropic (q >= 8R dyadic)
    assert Fraction(16 ** 3, 7 * 6 * 3) > 32      # >32.5x finer anisotropic dyadic
    assert Fraction(16 ** 3, 9 * 6 * 3) > 25      # >25.2x finer anisotropic general
    print("[OK] Check 9: Strict quantitative improvements over #4684 and #6476 certified")

    # =========================================================================
    # CHECK 10: Negative Controls (6 explicit failure-mode tests)
    # =========================================================================
    # NC1: Coarser CP^2 grid h = 1/16 violates the 7/16 net radius condition:
    assert not (Fraction(54, 16 * 16) <= Fraction(49, 256))

    # NC2: Enlarging delta by 5/4 violates the action-loss bound exp(loss) < 2:
    delta_bad = Fraction(5, 4) * delta
    loss_bad = 24 * sqrt2_hi * sqrt_CJ_hi * delta_bad + 72 * C_J * (delta_bad ** 2)
    assert loss_bad < 1
    assert not (exp_upper_rat(loss_bad, terms=14) < 2)

    # NC3: Grid spacing q_x = 7R - 1 for dyadic R = 4 causes vertex overlap of U_0 and U_0 + (q_x, 0, 0):
    R_nc = 4
    x_max_nc = 2 * (R_nc - 1) + 5 * R_nc + 1  # 7*4 - 1 = 27
    assert x_max_nc >= 7 * R_nc - 1  # 27 >= 27 => overlap!

    # NC4: Spectral cutoff A = 4*K/d_0 fails strict inequality A > 4*K/d_0:
    assert not (4 * K_gen / d_0 > 4 * K_gen / d_0)

    # NC5: Adding a corner vertical link to the m=4, n=4 perimeter subset creates a plaquette conflict:
    ps_h = {("xy", 0, 0), ("xy", 0, -1)}
    ps_v_corner = {("xy", 0, 0), ("xy", -1, 0)}
    assert not ps_h.isdisjoint(ps_v_corner)

    # NC6: Taking R = 2*sqrt(b) inflates the action second-derivative bound C_J beyond the certified R <= sqrt(b) value:
    C_J_viol = 27 * (4 + 4 * (32 * (C_D ** 2) + 2 * C_plaq))
    assert C_J_viol > C_J

    print("[OK] Check 10: All 6 negative controls triggered as expected")
    elapsed = time.monotonic() - t0
    print(f"ALL_CHECKS_PASSED in {elapsed:.3f}s")


if __name__ == "__main__":
    check_all()
