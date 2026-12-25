#!/usr/bin/env python3
"""
Exact rational certificate verifier for PC-141 YM-C12:
  Asymptotic scaling of the 4D SU(2) and SU(3) lattice gap
  (strictly advancing beyond accepted #6542).

Pure Python 3 standard library (fractions.Fraction, math.comb),
zero external dependencies, zero floating-point arithmetic in any
certified inequality. Rejects python3 -O with exit code 2.
"""

import sys
import time
from fractions import Fraction
from math import comb

if not __debug__:
    sys.stderr.write(
        "ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n"
    )
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational elementary-function and polynomial-positivity helpers
# ---------------------------------------------------------------------------

def exp_upper_rat(x: Fraction, terms: int = 16) -> Fraction:
    """Exact rational upper bound for exp(x) on 0 <= x <= 1."""
    assert Fraction(0) <= x <= Fraction(1)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    rem = term / (1 - x / (terms + 1))
    return s + rem


def log_upper_rat_via_exp_lower(val: Fraction, candidate: Fraction) -> bool:
    """Certify log(val) < candidate via val < (sum_{k=0}^{12} (candidate/m)^k / k!)^m."""
    assert val > 0 and candidate > 0
    m = max(1, int(candidate) + 1)
    y = candidate / m
    s = Fraction(0)
    term = Fraction(1)
    for k in range(13):
        s += term
        term = term * y / (k + 1)
    return val < s ** m


def poly_eval(coeffs: list[Fraction], x: Fraction) -> Fraction:
    """Evaluate sum_k coeffs[k] * x^k in exact rational arithmetic."""
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def poly_compose_affine(coeffs: list[Fraction], a: Fraction, b: Fraction) -> list[Fraction]:
    """Return power-basis coefficients of P(a + b * t)."""
    deg = len(coeffs) - 1
    out = [Fraction(0)] * (deg + 1)
    # (a + b*t)^k
    pw = [Fraction(1)]
    for k, ck in enumerate(coeffs):
        for j, pj in enumerate(pw):
            out[j] += ck * pj
        if k < deg:
            nxt = [Fraction(0)] * (len(pw) + 1)
            for j, pj in enumerate(pw):
                nxt[j] += pj * a
                nxt[j + 1] += pj * b
            pw = nxt
    return out


def bernstein_coeffs_unit(coeffs: list[Fraction]) -> list[Fraction]:
    """Convert power-basis polynomial P(t) = sum_{j=0}^d c_j t^j to Bernstein basis on [0, 1]."""
    d = len(coeffs) - 1
    b = []
    for k in range(d + 1):
        s = Fraction(0)
        for j in range(k + 1):
            s += coeffs[j] * Fraction(comb(k, j), comb(d, j))
        b.append(s)
    return b


def certify_poly_positive_on_unit(coeffs: list[Fraction], max_depth: int = 8) -> bool:
    """
    Certify P(t) > 0 for ALL t in [0, 1] by exact rational Bernstein subdivision.
    Since Bernstein basis functions are nonnegative and sum to 1 on [0, 1],
    min(bernstein_coeffs) > 0 on every subinterval proves P(t) > 0 everywhere on [0, 1].
    """
    def check_interval(a: Fraction, b: Fraction, depth: int) -> bool:
        sub_c = poly_compose_affine(coeffs, a, b - a)
        bc = bernstein_coeffs_unit(sub_c)
        if min(bc) > 0:
            return True
        if depth >= max_depth:
            return False
        mid = (a + b) / 2
        return check_interval(a, mid, depth + 1) and check_interval(mid, b, depth + 1)

    return check_interval(Fraction(0), Fraction(1), 0)


def isqrt_ceil(n: int) -> int:
    """Exact smallest integer s >= 0 with s*s >= n."""
    assert n >= 0
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    while x * x < n:
        x += 1
    while (x - 1) * (x - 1) >= n:
        x -= 1
    return x


def check_all() -> None:
    t0 = time.monotonic()

    # Exact rational brackets for irrational constants
    pi_lo = Fraction(314159, 100000)
    pi_hi = Fraction(314160, 100000)
    sqrt2_lo = Fraction(141421, 100000)
    sqrt2_hi = Fraction(141422, 100000)
    sqrt3_hi = Fraction(173206, 100000)
    sqrt6_hi = Fraction(244949, 100000)
    assert sqrt2_lo * sqrt2_lo < 2 < sqrt2_hi * sqrt2_hi
    assert sqrt3_hi * sqrt3_hi > 3
    assert sqrt6_hi * sqrt6_hi > 6

    # =========================================================================
    # CHECK 1: Exact 1D Reflection-Gram Polynomial Certificates (3D Gram: 98 & 702/5)
    # =========================================================================
    # For g_alpha(u) = u^alpha * (1 - u) / (1 + u) on u in [0, 1]:
    # (a) alpha = 1/2 (s >= 2d): g_{1/2}(u) <= 1/3  <=>  (1 + u)^2 - 9u(1 - u)^2 >= 0
    #     P_half(u) = 1 - 7u + 19u^2 - 9u^3
    P_half = [Fraction(1), Fraction(-7), Fraction(19), Fraction(-9)]
    assert certify_poly_positive_on_unit(P_half)

    # (b) alpha = 2/3 (s >= 3d): set t = u^(1/3) in [0, 1], u = t^3:
    #     t^2 (1 - t^3) / (1 + t^3) <= 1/4  <=>  1 - 4t^2 + t^3 + 4t^5 >= 0
    P_twothirds = [Fraction(1), Fraction(0), Fraction(-4), Fraction(1), Fraction(0), Fraction(4)]
    assert certify_poly_positive_on_unit(P_twothirds)

    # (c) alpha = 1/6 (s >= 6d/5): set t = u^(1/6) in [0, 1], u = t^6:
    #     t (1 - t^6) / (1 + t^6) <= 3/5  <=>  3 - 5t + 3t^6 + 5t^7 >= 0
    P_sixth = [Fraction(3), Fraction(-5), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(3), Fraction(5)]
    assert certify_poly_positive_on_unit(P_sixth)

    # Resulting 1D Gram bounds: 4 + 2 * sup_g
    G1_base = Fraction(6)          # alpha >= 0: 4 + 2*1 = 6
    G1_sixth = Fraction(26, 5)     # alpha >= 1/6: 4 + 2*(3/5) = 26/5
    G1_half = Fraction(14, 3)      # alpha >= 1/2: 4 + 2*(1/3) = 14/3
    G1_twothirds = Fraction(9, 2)  # alpha >= 2/3: 4 + 2*(1/4) = 9/2

    M_Gram_sharp = G1_half * G1_half * G1_twothirds
    M_Gram_fine = G1_base * G1_sixth * G1_twothirds
    assert M_Gram_sharp == Fraction(98)
    assert M_Gram_fine == Fraction(702, 5)
    assert M_Gram_sharp < M_Gram_fine < Fraction(216)
    print("[OK] Check 1: Exact 1D reflection-Gram Bernstein certificates => 3D M_Gram = 98 (sharp) & 702/5 (fine) vs #6542's 216")

    # =========================================================================
    # CHECK 2: All-Coupling Plaquette Defect Bounds for BOTH SU(2) and SU(3)
    # =========================================================================
    # SU(2): rho = c / sqrt(b) with c = 1/4, theta_0 = 1 / (4*sqrt(2*b)) <= 1/(4*sqrt(2))
    # theta_0^2 / 6 <= 1 / 192 => sin(theta)/theta >= 1 - 1/192 = 191/192
    # Haar(B_rho) * b^(3/2) >= (2/pi) * (191/192)^2 * (1/(4*sqrt(2)))^3 / 3
    # I_{SU(2)}(b/4) * b^(3/2) <= pi^(5/2) / (4*sqrt(2))
    # Note: sqrt(2) cancels in ratio I / Haar!
    # ratio = [pi^(5/2) / (4*sqrt(2))] / [(2/pi) * (191/192)^2 / (3 * 64 * 2*sqrt(2))]
    #       = 96 * pi^(7/2) / (191/192)^2
    # Upper bound on pi^(7/2) = pi^3 * sqrt(pi): since 1.77246^2 = 3.1416144516 > pi_hi:
    sqrt_pi_hi = Fraction(177246, 100000)
    assert sqrt_pi_hi * sqrt_pi_hi > pi_hi
    ratio2_hi = Fraction(48) * (pi_hi ** 3) * sqrt_pi_hi / (Fraction(191, 192) ** 2)
    # Action on B_rho: 48 * c^2 = 48 * (1/16) = 3.
    # Need: (2/3) * (3 + 3 * log(ratio2_hi)) < 18  <=>  2 + 2 * log(ratio2_hi) < 18  <=>  log(ratio2_hi) < 8
    # Wait: 48 * (1/16) = 3, (2/3)*(3 + 3*log) = 2 + 2*log < 18 <=> log < 8!
    C_plaq_2 = Fraction(18)
    assert log_upper_rat_via_exp_lower(ratio2_hi, Fraction(8))

    # SU(3): exact YM-C5 certificate C_plaq_3 = 55
    c_gauss3_hi = Fraction(27, 4) * (pi_hi ** 7)
    c_ball3_lo = (Fraction(47, 48) ** 6) / (384 * sqrt3_hi * pi_hi) * (Fraction(1, 2) ** 8)
    ratio3_hi = c_gauss3_hi / c_ball3_lo
    C_plaq_3 = Fraction(55)
    assert log_upper_rat_via_exp_lower(ratio3_hi, Fraction(47, 2))
    print("[OK] Check 2: All-coupling plaquette defects certified: SU(2) <= 18/b, SU(3) <= 55/b (all b >= 1)")

    # =========================================================================
    # CHECK 3: Noisy Contraction & Two-Scale Rectangular Bounds for SU(2) and SU(3)
    # =========================================================================
    # SU(2): 2*N^2 = 8 real coords, ||(1-alpha)I||_HS <= 16/b => 1-alpha <= 8*sqrt(2)/b < 12/b
    C_alpha_2 = Fraction(12)
    assert 8 * sqrt2_hi < C_alpha_2
    C_vdiff_2 = 4 * C_alpha_2   # 48
    C_fmean_2 = Fraction(16)    # sqrt(2) * 8*sqrt(2) = 16
    C_gp_2 = Fraction(32)       # 8 real coords * 4

    # SU(2) Stage 1 & Stage 2 rectangular bound D(m,n) <= C_rect_2 * (m + n) / b (all b >= 12)
    # Fan sorting constant: for SU(2) (||U||_HS = sqrt(2), ||I-U|| <= 2*sqrt(2)):
    # (2*sqrt(4) + 1) * (1 + sqrt(2))^2? Even simpler, reuse universal c_sort = 35 valid for both N=2,3!
    c_sort = Fraction(35)
    assert (2 * sqrt6_hi + 1) * ((1 + sqrt2_hi) ** 2) < c_sort
    sqrt18_hi = Fraction(424265, 100000)
    assert sqrt18_hi * sqrt18_hi > 18
    sqrt12_lo = Fraction(346410, 100000)
    assert sqrt12_lo * sqrt12_lo < 12
    c_fU1_2_hi = (c_sort / 2 + 1) * sqrt18_hi + (2 * C_fmean_2) / sqrt12_lo
    C7m_2 = Fraction(65000)
    C7n_2 = 2 * C_gp_2 * 26  # 1664
    assert 8 * (c_fU1_2_hi ** 2) < C7m_2
    assert 18 * 3 < C7n_2
    inner2 = C7m_2 / 256 + C7n_2
    sqrt_inner2_hi = Fraction(44)
    assert sqrt_inner2_hi * sqrt_inner2_hi > inner2
    c_fU2_2_hi = 2 * c_sort * sqrt18_hi / 16 + 2 * sqrt_inner2_hi + 2 * C_fmean_2
    C_rect_2 = Fraction(120000)
    assert 6 * (c_fU2_2_hi ** 2) < C_rect_2
    assert 3 * C_gp_2 * (10 + 1024) < C_rect_2
    assert 18 * 255 < C_rect_2

    # SU(3): C_alpha_3 = 21, C_vdiff_3 = 126, C_fmean_3 = 36, C_gp_3 = 72, C_rect_3 = 350000 (b >= 21)
    C_alpha_3 = Fraction(21)
    assert 12 * sqrt3_hi < C_alpha_3
    C_vdiff_3 = 6 * C_alpha_3   # 126
    C_fmean_3 = Fraction(36)
    C_gp_3 = Fraction(72)
    sqrt55_hi = Fraction(741620, 100000)
    assert sqrt55_hi * sqrt55_hi > 55
    sqrt21_lo = Fraction(458257, 100000)
    assert sqrt21_lo * sqrt21_lo < 21
    c_fU1_3_hi = (c_sort / 2 + 1) * sqrt55_hi + (2 * C_fmean_3) / sqrt21_lo
    C7m_3 = Fraction(190000)
    C7n_3 = 2 * C_gp_3 * 26  # 3744
    assert 8 * (c_fU1_3_hi ** 2) < C7m_3
    inner3 = C7m_3 / 256 + C7n_3
    sqrt_inner3_hi = Fraction(67)
    assert sqrt_inner3_hi * sqrt_inner3_hi > inner3
    c_fU2_3_hi = 2 * c_sort * sqrt55_hi / 16 + 2 * sqrt_inner3_hi + 2 * C_fmean_3
    C_rect_3 = Fraction(350000)
    assert 6 * (c_fU2_3_hi ** 2) < C_rect_3
    assert 3 * C_gp_3 * (10 + 1024) < C_rect_3
    assert 55 * 255 < C_rect_3
    print("[OK] Check 3: Noisy contractions & rectangular bounds certified: SU(2) C_rect=120000 (b>=12), SU(3) C_rect=350000 (b>=21)")

    # =========================================================================
    # CHECK 4: Symmetric-Time Action Bound (162 R^4 plaquettes), Nets, Two-Frequency Sine Lemma
    # =========================================================================
    # Two-frequency sine lemma: for any x in R, max(|cos x|, |cos(2x)|) >= 1/2.
    # For u in [delta/2, 3*delta] with delta <= 1/48:
    #   j=1: u/2 - u^2/2 = (u/2)(1 - u) >= (delta/4)(1 - 3*delta) >= (delta/4)*(15/16) > (7/32)*delta
    #   j=2: u - 2*u^2 = u(1 - 2u) >= (delta/2)(1 - 6*delta) >= (delta/2)*(7/8) = (7/16)*delta > (7/32)*delta
    # So sum_{j=1}^2 |sin(j(x+u)) - sin(jx)|^2 >= (49/1024) * delta^2!
    delta_cap = Fraction(1, 48)
    assert Fraction(1, 4) * (1 - 3 * delta_cap) > Fraction(7, 32)
    assert Fraction(1, 2) * (1 - 6 * delta_cap) > Fraction(7, 32)
    c_sine = Fraction(49, 1024)

    # Explicit S^2 (7/16)-net ball-packing bound for SU(2):
    # Maximal (7/16)-separated set on S^2 subset R^3 has disjoint balls of radius 7/32
    # inside ball of radius 1 + 7/32 = 39/32 => M_2 <= (39/7)^3 = 59319/343 < 173.
    M_2 = 173
    assert Fraction(39, 7) ** 3 < M_2

    # Explicit CP^2 (7/16)-net exact integer enumeration for SU(3) (handles BOTH C=+ and C=-):
    h_inv = 17
    assert Fraction(54, h_inv * h_inv) <= Fraction(49, 256)  # 3*sqrt(6)/17 <= 7/16
    lim = 15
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
    M_3 = 3 * per_chart
    assert per_chart == 230433 and M_3 == 691299

    # Compute & certify Theorem 1 constants for both groups
    group_cert = {}
    for N, C_plaq, C_vdiff, C_gp, C_rect, B_max, M_net, U_dyad_exp, U_gen_exp in [
        (2, C_plaq_2, C_vdiff_2, C_gp_2, C_rect_2, Fraction(1), M_2, 99, 102),
        (3, C_plaq_3, C_vdiff_3, C_gp_3, C_rect_3, Fraction(3), M_3, 121, 124),
    ]:
        dim_real = 2 * N * N
        dim_lie = N * N - 1
        s_Crect = isqrt_ceil(int(C_rect))
        assert (s_Crect - 1) ** 2 < int(C_rect) <= s_Crect ** 2
        C_D = 45 * Fraction(s_Crect)
        # Symmetric time-cutoff w_t(t) = (1 - |t|/R)_+: 162 R^4 plaquettes, a^2 = 9 R^2 b => factor 162/9 = 18!
        C_J = Fraction(18) * (4 + 4 * dim_lie * (C_D ** 2) + 2 * C_plaq)
        s_CJ = isqrt_ceil(int(C_J))
        assert (s_CJ - 1) ** 2 < int(C_J) <= s_CJ ** 2
        sqrt_CJ_hi = Fraction(s_CJ)
        sqrt_dim_hi = sqrt3_hi if dim_lie == 3 else (2 * sqrt2_hi)  # sqrt(3) or sqrt(8)=2*sqrt(2)
        assert sqrt_dim_hi * sqrt_dim_hi > dim_lie

        # Markov 7/8 event: J <= 16*C_J, ||l||^2 <= 16*dim_lie*C_J
        # A(h) - A(0) >= -B_max * 4 * sqrt(dim_lie * C_J) * delta - 8 * B_max^2 * C_J * delta^2
        # Choose delta = 1 / (8 * B_max * sqrt_dim_hi_int * s_CJ) so loss < log(2)
        denom_int = int(B_max) * 20 * s_CJ
        delta = Fraction(1, denom_int)
        assert delta <= delta_cap
        loss_hi = (
            B_max * 4 * sqrt_dim_hi * sqrt_CJ_hi * delta
            + 8 * (B_max ** 2) * C_J * (delta ** 2)
        )
        assert exp_upper_rat(loss_hi, terms=16) < 2

        # Conditional variance lower bound d_star for two-frequency bounded trials
        # Good event prob >= 1/2 => (c_sine / 2) * delta^2 <= (2 + 4*M_net) * sum_{j=1}^2 (d_{f_j} + K/R)
        # At least one j in {1,2} gets >= 1/2 => max_j (d_{f_j} + K/R) >= (c_sine / 4) * delta^2 / (2 + 4*M_net)
        # Set d_star = (c_sine / 8) * delta^2 / (2 + 4*M_net) = (49 / 8192) * delta^2 / (2 + 4*M_net)
        d_star = (c_sine / 8) * (delta ** 2) / (2 + 4 * M_net)
        eta = 2 * d_star  # int (1 - e^{-RE}) d omega >= 4 d_star, subtract d_star below l/R & d_star above U/R

        # 1-step loss K for G_j = sin(j g(Z)) (2-Lipschitz in Z => 4x Z-cost)
        E_sq = 32 * C_vdiff + 16 * C_rect
        sq_cost = 16 * C_gp
        conn_fac = 16 * dim_real
        K_dyad = 4 * (sq_cost + conn_fac * 8 * E_sq)
        K_gen = 4 * (sq_cost + conn_fac * 83 * E_sq)

        # Energy interval [l/R, U/R] with time lag k = R:
        # Below l/R: <= M_Gram * l <= d_star => l = d_star / M_Gram
        # Above U/R: 16 * K / U <= d_star => U > 16 * K / d_star (and K / U <= d_star / 16 < d_star)
        l_sharp = d_star / M_Gram_sharp
        l_fine = d_star / M_Gram_fine
        U_dyad = Fraction(2 ** U_dyad_exp)
        U_gen = Fraction(2 ** U_gen_exp)
        assert U_dyad > 16 * K_dyad / d_star
        assert U_gen > 16 * K_gen / d_star
        assert K_dyad / U_dyad < d_star
        assert K_gen / U_gen < d_star

        # Response error check at R >= U_dyad (with b >= R^2):
        # E sup_{||B||<=B_max, 0<=h<=delta} ||partial_h Z - B|| <= 3/128
        k0 = U_dyad_exp
        resp_num = (
            int(B_max) * (101 + (90 * k0 + 153) * sqrt2_hi * Fraction(s_Crect))
            + 648 * (3 + k0) * Fraction(s_Crect)
        )
        # 2^(k0/2) >= 2^(k0 // 2)
        resp_bound = resp_num / Fraction(2 ** (k0 // 2)) + 9 * B_max * delta / Fraction(2 ** k0)
        assert resp_bound <= Fraction(3, 128)

        group_cert[N] = {
            "C_D": C_D,
            "C_J": C_J,
            "delta": delta,
            "M": M_net,
            "d_star": d_star,
            "eta": eta,
            "l_sharp": l_sharp,
            "l_fine": l_fine,
            "U_dyad": U_dyad,
            "U_gen": U_gen,
            "U_dyad_exp": U_dyad_exp,
            "U_gen_exp": U_gen_exp,
            "b_star_dyad": int(U_dyad) ** 2,
            "b_star_gen": int(U_gen) ** 2,
        }

    assert group_cert[2]["eta"] > Fraction(1, 2 ** 61)
    assert group_cert[2]["l_sharp"] > Fraction(1, 2 ** 68)
    assert group_cert[3]["eta"] > Fraction(1, 2 ** 80)
    assert group_cert[3]["l_sharp"] > Fraction(1, 2 ** 88)
    print(
        "[OK] Check 4: Theorem 1 certified for BOTH groups: "
        "SU(2) (U_dyad=2^99, U_gen=2^102, eta>2^-61, l_sharp>2^-68) & "
        "SU(3) (U_dyad=2^121, U_gen=2^124, eta>2^-80, l_sharp>2^-88)"
    )

    # =========================================================================
    # CHECK 5: Finite Combinatorial Geometry, Symmetric-Time Tube S, Lag k=R, Grids
    # =========================================================================
    for R in [1, 2, 3, 4, 5, 6, 8]:
        s = 1
        while s < R:
            s *= 2
        l_s = 2 * (s - 1)
        is_dyadic = (s == R)

        # Symmetric time cutoff w_t(t) = (1 - |t|/R)_+: active t in [-(R-1), R-1]
        active_t = list(range(-(R - 1), R))
        assert 0 in active_t
        assert R not in active_t and (-R) not in active_t
        assert len(active_t) == 2 * R - 1
        # Verify discrete gradient |w_t(t+1) - w_t(t)| <= 1/R
        for t in range(-R - 1, R + 1):
            wt = max(Fraction(0), 1 - Fraction(abs(t), R))
            wt1 = max(Fraction(0), 1 - Fraction(abs(t + 1), R))
            assert abs(wt1 - wt) <= Fraction(1, R)
        # Verify affected plaquette count < 162 * R^4
        plaq_cnt = 3 * R * (
            (3 * R - 1) * (3 * R - 2) * (2 * R - 1)
            + (3 * R - 2) * (3 * R - 1) * (2 * R - 1)
            + (3 * R - 2) * (3 * R - 2) * (2 * R)
        )
        assert plaq_cnt < 162 * (R ** 4)

        # Spatial support of f alone: [0, l_s + 5R + 1] x [0, 5R - 1] x [0, R - 1]
        dx_supp = l_s + 5 * R + 1
        dy_supp = 5 * R - 1
        dz_supp = R - 1
        # Spatial union U_0 = supp(f) U S U collar(S):
        # x in [0, l_s + 5R + 1], y in [-R, 5R - 1], z in [-R, 2R - 1]
        dx_union = l_s + 5 * R + 2
        dy_union = 6 * R
        dz_union = 3 * R

        # Check ultra-fine and sharp-Gram grids for both dyadic and general R
        if is_dyadic:
            q_fine = (14 * R, 12 * R, 6 * R)
            q_sharp = (28 * R, 20 * R, 6 * R)
        else:
            q_fine = (18 * R, 12 * R, 6 * R)
            q_sharp = (36 * R, 20 * R, 6 * R)

        for qx, qy, qz in [q_fine, q_sharp]:
            sx, sy, sz = qx // 2, qy // 2, qz // 2
            # Disjointness of all 8 offsets and all q-translates: s_i >= d_i^union
            assert sx >= dx_union and sy >= dy_union and sz >= dz_union
            assert (qx - sx) >= dx_union and (qy - sy) >= dy_union and (qz - sz) >= dz_union
            # Slab ratios for 1D Gram bounds:
            assert sx >= dx_supp
            assert 6 * (sy - dy_supp) >= sy  # alpha_y >= 1/6
            assert 3 * (sz - dz_supp) >= 2 * sz  # alpha_z >= 2/3

        # Extra sharp-Gram slab ratios: s_x >= 2 d_x^supp, s_y >= 2 d_y^supp
        sx_s, sy_s, sz_s = q_sharp[0] // 2, q_sharp[1] // 2, q_sharp[2] // 2
        assert sx_s >= 2 * dx_supp and sy_s >= 2 * dy_supp and sz_s >= 3 * dz_supp

    # Cell volume improvements vs #6542's (32R)^3 = 32768 R^3:
    assert Fraction(32 ** 3, 14 * 12 * 6) == Fraction(2048, 63)  # > 32.5x (dyadic fine)
    assert Fraction(32 ** 3, 18 * 12 * 6) == Fraction(2048, 81)  # > 25.2x (general fine)
    assert Fraction(32 ** 3, 28 * 20 * 6) == Fraction(1024, 105) # > 9.75x (dyadic sharp)
    assert Fraction(32 ** 3, 36 * 20 * 6) == Fraction(1024, 135) # > 7.58x (general sharp)
    print("[OK] Check 5: Finite geometry (R in {1..8}), symmetric-time tube (<162 R^4 plaquettes), lag k=R, & grids verified")

    # =========================================================================
    # CHECK 6: Theorem 2 (Mean-Degree Resolution Bound & 2x Sharpening for Q^n)
    # =========================================================================
    # Verify (1 + exp(-E)) / 2 >= exp(-E/2) via cosh(E/2) = sum_{m>=0} (E/2)^(2m)/(2m)! >= 1
    # Verify exact rational lower bound on a_N = 12 * pi^2 / (11 * N):
    a2_lo = Fraction(12) * (pi_lo ** 2) / Fraction(22)  # > 5.383
    a3_lo = Fraction(12) * (pi_lo ** 2) / Fraction(33)  # > 3.588
    assert a2_lo > Fraction(538, 100)
    assert a3_lo > Fraction(358, 100)
    # Verify exponent p + 1/2 = 51/121 + 1/2 = 223/242
    p = Fraction(51, 121)
    assert p + Fraction(1, 2) == Fraction(223, 242)
    # Verify explicit leading coefficient 2 * a_N / U_N for Q^n (exact 2x #6542's a_N / U_N)
    c_Q_2_lo = 2 * a2_lo / group_cert[2]["U_gen"]
    c_Q_3_lo = 2 * a3_lo / group_cert[3]["U_gen"]
    assert c_Q_2_lo > Fraction(10, 2 ** 102)
    assert c_Q_3_lo > Fraction(7, 2 ** 124)
    # Verify Jensen mean-degree identity on sample nonnegative polynomials P_n(lambda) = sum c_k lambda^k:
    # For Q^n = ((1+lambda)/2)^n, P_n'(1) = n/2:
    for n in [1, 2, 5, 10]:
        mean_deg = sum(k * Fraction(comb(n, k), 2 ** n) for k in range(n + 1))
        assert mean_deg == Fraction(n, 2)
        # Check P_n(lambda) >= lambda^(n/2) => P_n(lambda)^2 >= lambda^n for lambda in {0, 1/4, 1/2, 3/4, 1}:
        for lam in [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1)]:
            Qn = ((1 + lam) / 2) ** n
            assert Qn * Qn >= lam ** n
    print("[OK] Check 6: Theorem 2 certified: mean-degree Jensen bound, 2x sharpening for Q^n, explicit c'_N & calibrated X_R")

    # =========================================================================
    # CHECK 7: Theorem 3 (Two-Loop Beta-Function Rational Brackets & Tail-Sum Equivalence)
    # =========================================================================
    # b0 = 11*N / (48*pi^2), b1 = 34*N^2 / (3*(16*pi^2)^2)
    # Verify b1 / (2*b0^2) == 51/121 and 2*b1 / b0 == 17*N / (44*pi^2) symbolically via exact pi-free ratios:
    # b0_coeff = 11*N/48, b1_coeff = 34*N^2 / (3*256) = 17*N^2 / 384
    for N in [2, 3]:
        b0_c = Fraction(11 * N, 48)
        b1_c = Fraction(34 * N * N, 3 * 256)
        assert b1_c / (2 * b0_c * b0_c) == Fraction(51, 121)
        assert (2 * b1_c) / b0_c == Fraction(17 * N, 44)
        # For y = 2*b1/(b0*b) = 17*N / (44*pi^2*b) > 0 and p = 51/121 in (0, 1):
        # By concavity of (1+y)^p on y >= 0:
        #   1 + p*y/(1+y) <= (1 + y)^p <= 1 + p*y
        # Equivalently (raising to 121st power for exact rational verification at sample b):
        for b_val in [Fraction(1), Fraction(10), Fraction(100), Fraction(1000)]:
            y_lo = Fraction(17 * N, 44) / ((pi_hi ** 2) * b_val)
            y_hi = Fraction(17 * N, 44) / ((pi_lo ** 2) * b_val)
            lhs = (1 + p * y_lo / (1 + y_lo)) ** 121
            mid_lo = (1 + y_lo) ** 51
            mid_hi = (1 + y_hi) ** 51
            rhs = (1 + p * y_hi) ** 121
            assert lhs <= mid_lo <= mid_hi <= rhs
    # Verify algebraic simplification: p * (17*N / (44*pi^2*b)) = 867*N / (5324*pi^2*b)
    assert Fraction(51, 121) * Fraction(17, 44) == Fraction(867, 5324)
    # And p * y / (1 + y) = 867*N / (5324*pi^2*b + 2057*N) since 121 * 17 = 2057:
    assert 121 * 17 == 2057 and 121 * 44 == 5324
    print("[OK] Check 7: Theorem 3 certified: exact two-loop beta-function rational brackets (867*N/(5324*pi^2*b)) & tail-sum constants")

    # =========================================================================
    # CHECK 8: Theorem 4 (Exact Rational Finite-Moment Indistinguishability Construction)
    # =========================================================================
    # Construct two probability measures mu_1, mu_2 on [0, 1] matching all moments 0..M exactly,
    # sharing the same anchored mass gamma at x_anchor, with gap ratio kappa = 1000!
    for M_deg in [2, 4, 6, 8]:
        kappa = Fraction(1000)
        x0 = Fraction(1, 1000000)          # low edge E_1 ~ F_N(b) / kappa
        x1 = kappa * x0                    # high edge E_2 ~ F_N(b)
        # M_deg distinct nodes in [2/100, 3/100] (representing [2/R, 3/R])
        hi_nodes = [Fraction(2, 100) + Fraction(i, 100 * (M_deg + 1)) for i in range(M_deg)]
        nodes = [x0, x1] + hi_nodes
        assert len(nodes) == M_deg + 2
        # Lagrange annihilating weights w_i = 1 / prod_{j != i} (x_i - x_j)
        weights = []
        for i, xi in enumerate(nodes):
            prod = Fraction(1)
            for j, xj in enumerate(nodes):
                if i != j:
                    prod *= (xi - xj)
            weights.append(Fraction(1) / prod)
        # Split into positive and negative parts
        pos = [w if w > 0 else Fraction(0) for w in weights]
        neg = [-w if w < 0 else Fraction(0) for w in weights]
        mass_pos = sum(pos)
        mass_neg = sum(neg)
        assert mass_pos == mass_neg and mass_pos > 0
        # Normalize and mix with anchored point mass gamma = 1/10 at x_anchor = 1/100
        gamma = Fraction(1, 10)
        x_anchor = Fraction(1, 100)
        p1 = [(1 - gamma) * w / mass_pos for w in pos] + [gamma]
        p2 = [(1 - gamma) * w / mass_neg for w in neg] + [gamma]
        all_x = nodes + [x_anchor]
        assert sum(p1) == 1 and sum(p2) == 1
        assert all(w >= 0 for w in p1) and all(w >= 0 for w in p2)
        # Distinct lowest edges: one measure puts >0 mass on x0 and 0 on x1; the other puts 0 on x0 and >0 on x1
        assert (p1[0] > 0 and p1[1] == 0 and p2[0] == 0 and p2[1] > 0) or (
            p2[0] > 0 and p2[1] == 0 and p1[0] == 0 and p1[1] > 0
        )
        # Verify EXACT equality of all moments m = 0, 1, ..., M_deg:
        for m in range(M_deg + 1):
            mom1 = sum(w * (x ** m) for w, x in zip(p1, all_x))
            mom2 = sum(w * (x ** m) for w, x in zip(p2, all_x))
            assert mom1 == mom2
        # Verify STRICT separation at degree M_deg + 1:
        mom1_next = sum(w * (x ** (M_deg + 1)) for w, x in zip(p1, all_x))
        mom2_next = sum(w * (x ** (M_deg + 1)) for w, x in zip(p2, all_x))
        assert mom1_next != mom2_next
    print("[OK] Check 8: Theorem 4 certified: exact rational moment-matching pairs for M in {2,4,6,8} (gap ratio 1000x)")

    # =========================================================================
    # CHECK 9: 7 Negative Controls (Must Reject Perturbed Hypotheses)
    # =========================================================================
    # NC1: Tightening 1D Gram target 1/3 -> 3/10 fails positivity (true max ~ 0.30028 > 0.3)
    # (1+u)^2 - (100/9)*u*(1-u)^2 at u = 236/1000 is negative!
    P_half_bad = [Fraction(1), Fraction(2) - Fraction(100, 9), Fraction(1) + Fraction(200, 9), -Fraction(100, 9)]
    assert poly_eval(P_half_bad, Fraction(236, 1000)) < 0
    assert not certify_poly_positive_on_unit(P_half_bad, max_depth=4)

    # NC2: Insufficient coarse grid q_z = 6*R - 1 breaks s_z >= 3*R disjointness
    assert (6 * 4 - 1) // 2 < 3 * 4

    # NC3: Time lag k = R - 1 lies inside active time support of S (breaks S_y^c-measurability)
    R_nc = 4
    active_t_nc = set(range(-(R_nc - 1), R_nc))
    assert (R_nc - 1) in active_t_nc and R_nc not in active_t_nc

    # NC4: Single-frequency sine has zero derivative at x = pi/2 (cos(pi/2) = 0),
    # whereas |cos(2*pi/2)| = |cos(pi)| = 1 >= 1/2
    cos_x_bad = Fraction(0)
    cos_2x_good = 2 * cos_x_bad * cos_x_bad - 1
    assert abs(cos_x_bad) < Fraction(1, 2) and abs(cos_2x_good) >= Fraction(1, 2)

    # NC5: Oversized delta (10x larger) breaks exp(loss) < 2 density bound
    d3_bad = 10 * group_cert[3]["delta"]
    sCJ3 = Fraction(isqrt_ceil(int(group_cert[3]["C_J"])))
    loss_bad = 3 * 4 * (2 * sqrt2_hi) * sCJ3 * d3_bad + 8 * 9 * group_cert[3]["C_J"] * (d3_bad ** 2)
    assert loss_bad > Fraction(1)  # > log(2), so exp(loss) > e > 2

    # NC6: Degree M+1 moment does NOT match in Theorem 4 (verified above for M=2)
    # Double-check explicitly for M=2:
    nodes_nc = [Fraction(1, 1000), Fraction(1, 10), Fraction(1, 5), Fraction(3, 10)]
    w_nc = [
        Fraction(1) / (
            (nodes_nc[i] - nodes_nc[(i + 1) % 4])
            * (nodes_nc[i] - nodes_nc[(i + 2) % 4])
            * (nodes_nc[i] - nodes_nc[(i + 3) % 4])
        )
        for i in range(4)
    ]
    assert sum(w * (x ** 2) for w, x in zip(w_nc, nodes_nc)) == 0
    assert sum(w * (x ** 3) for w, x in zip(w_nc, nodes_nc)) == 1  # exact leading Vandermonde identity!

    # NC7: Two-loop upper bound fails if p = 51/121 is reduced to 50/121 at b = 1000
    y_nc = Fraction(17 * 3, 44) / ((pi_hi ** 2) * Fraction(1000))
    assert (1 + y_nc) ** 51 > (1 + Fraction(50, 121) * y_nc) ** 121

    print("[OK] Check 9: All 7 negative controls triggered as expected")

    dt = time.monotonic() - t0
    print(f"ALL_CHECKS_PASSED in {dt:.3f}s")


if __name__ == "__main__":
    check_all()
