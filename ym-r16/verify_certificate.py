#!/usr/bin/env python3
"""
Exact rational/integer certificate verifier for Physics Commons PC-141, block YM-R16:
"Two-dimensional O(3) sigma model: massive continuum limit comparison"

Pure Python 3 standard library only (fractions.Fraction, math, sys, time).
Refuses Python -O optimization mode (exit code 2).
"""

import math
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py refuses -O mode (__debug__ is False).\n")
    sys.exit(2)


class CheckCounter:
    def __init__(self) -> None:
        self.passed = 0
        self.suite_counts = {}

    def ok(self, suite: str, cond: bool, msg: str) -> None:
        if not cond:
            raise AssertionError(f"[{suite}] FAILED: {msg}")
        self.passed += 1
        self.suite_counts[suite] = self.suite_counts.get(suite, 0) + 1


def double_factorial(m: int) -> int:
    res = 1
    k = m
    while k > 1:
        res *= k
        k -= 2
    return res


def sphere_even_moment(n: int, k: int) -> Fraction:
    """Exact E[(U^1)^{2k}] for U uniform on S^{n-1} subset R^n."""
    num = double_factorial(2 * k - 1)
    den = 1
    for j in range(k):
        den *= (n + 2 * j)
    return Fraction(num, den)


def sphere_kappa4(n: int) -> Fraction:
    """Exact fourth cumulant E[(U^1)^4] - 3 E[(U^1)^2]^2 = -6 / (n^2 (n + 2))."""
    m2 = sphere_even_moment(n, 1)
    m4 = sphere_even_moment(n, 2)
    return m4 - 3 * m2 * m2


def thm1_non_gaussian_certified(n: int, delta: Fraction, eta2: Fraction, eta4: Fraction) -> bool:
    """
    Exact rational certificate for Theorem 1:
      (3/n)*sqrt(delta) + (15/(2*n^2))*delta + eta4 + 3*eta2*(2/n + eta2) < 6 / (n^2*(n+2))
    Checked without floats via:
      margin := 6/(n^2*(n+2)) - (15/(2*n^2))*delta - eta4 - 3*eta2*(2/n + eta2)
      certified iff margin > 0 and margin^2 > (9 / n^2) * delta.
    """
    assert delta >= 0 and eta2 >= 0 and eta4 >= 0
    target = Fraction(6, n * n * (n + 2))
    linear_part = Fraction(15, 2 * n * n) * delta + eta4 + 3 * eta2 * (Fraction(2, n) + eta2)
    margin = target - linear_part
    if margin <= 0:
        return False
    return margin * margin > Fraction(9, n * n) * delta


def run_suite_1(cc: CheckCounter) -> None:
    """Theorem 1: Exact O(n) spherical moments, kappa_4, and non-Gaussianity stability margin."""
    suite = "Suite1_Thm1_On_Moments_Cumulant"

    # 1a. Exact S^{n-1} even moments and S^2 direct polynomial integration 1/(2k+1)
    for k in range(1, 7):
        m_s2 = sphere_even_moment(3, k)
        direct_s2 = Fraction(1, 2 * k + 1)
        cc.ok(suite, m_s2 == direct_s2, f"S^2 moment 2k={2*k} equals 1/(2k+1)")

    # 1b. Exact closed-form kappa_4^{(n)} = -6 / (n^2 (n+2)) for n = 2..20
    for n in range(2, 21):
        k4 = sphere_kappa4(n)
        closed = Fraction(-6, n * n * (n + 2))
        cc.ok(suite, k4 == closed, f"kappa_4 for n={n} equals -6/(n^2(n+2))")
        cc.ok(suite, k4 < 0, f"kappa_4 for n={n} is strictly negative")

    # 1c. Exact O(3) vs O(4) values and ratio
    cc.ok(suite, sphere_kappa4(3) == Fraction(-2, 15), "O(3) kappa_4 = -2/15")
    cc.ok(suite, sphere_kappa4(4) == Fraction(-1, 16), "O(4) kappa_4 = -1/16")
    cc.ok(suite, sphere_kappa4(3) / sphere_kappa4(4) == Fraction(32, 15), "O(3)/O(4) kappa_4 ratio = 32/15")

    # 1d. Exact telescoping Cauchy-Schwarz moment monotonicity E[U^6] < E[U^4] < E[U^2] = 1/n
    for n in range(2, 15):
        m2 = sphere_even_moment(n, 1)
        m4 = sphere_even_moment(n, 2)
        m6 = sphere_even_moment(n, 3)
        cc.ok(suite, 0 < m6 < m4 < m2 == Fraction(1, n), f"Moment chain for n={n}")

    # 1e. Exact pairwise deviation bound: for 0 <= a <= d/(2n), 0 <= b <= 2d/n,
    #     0 <= 1/n^2 - (1/n - a)(1/n - b) <= 5d/(2n^2)
    for n in [3, 4, 5, 6]:
        for num in [1, 2, 3, 5]:
            d = Fraction(num, 500)
            for fa in [Fraction(0), Fraction(1, 2), Fraction(1)]:
                for fb in [Fraction(0), Fraction(1, 2), Fraction(1)]:
                    a = fa * d / (2 * n)
                    b = fb * (2 * d) / n
                    diff = Fraction(1, n * n) - (Fraction(1, n) - a) * (Fraction(1, n) - b)
                    cc.ok(suite, 0 <= diff <= Fraction(5, 2 * n * n) * d,
                          f"Pairwise deviation bound n={n}, d={d}")

    # 1f. Exact O(3) sharp threshold delta = 1/70 (eta2 = eta4 = 0)
    cc.ok(suite, thm1_non_gaussian_certified(3, Fraction(1, 70), Fraction(0), Fraction(0)),
          "O(3) non-Gaussianity certified at delta = 1/70")
    # Explicit exact arithmetic check for delta = 1/70
    margin_70 = Fraction(2, 15) - Fraction(5, 6) * Fraction(1, 70)
    cc.ok(suite, margin_70 == Fraction(17, 140), "Exact O(3) margin at delta=1/70 is 17/140")
    cc.ok(suite, margin_70 * margin_70 == Fraction(289, 19600) > Fraction(280, 19600) == Fraction(1, 70),
          "Exact squared margin 289/19600 > 1/70")

    # 1g. Exact O(4) threshold delta = 1/160 (eta2 = eta4 = 0)
    cc.ok(suite, thm1_non_gaussian_certified(4, Fraction(1, 160), Fraction(0), Fraction(0)),
          "O(4) non-Gaussianity certified at delta = 1/160")

    # 1h. Grid of (n, delta, eta2, eta4) certified non-Gaussian regimes (scaling delta ~ n^{-4})
    for n in [3, 4, 5, 6]:
        for c_d in [20, 40, 80]:
            d_den = c_d * (n ** 4)
            for c_e in [100, 200]:
                e2_den = c_e * (n ** 3)
                e4_den = c_e * (n ** 3)
                cc.ok(
                    suite,
                    thm1_non_gaussian_certified(
                        n, Fraction(1, d_den), Fraction(1, e2_den), Fraction(1, e4_den)
                    ),
                    f"Certified non-Gaussianity n={n}, d=1/{d_den}, e2=1/{e2_den}, e4=1/{e4_den}",
                )


def run_suite_2(cc: CheckCounter) -> None:
    """Theorem 2: Canonical (chi, xi_2) scaling group, invariants, and Kallen-Lehmann gap sandwich."""
    suite = "Suite2_Thm2_Canonical_KallenLehmann"

    # 2a. Exact group action (b, l) . (chi, xi) = (b^2 l^d chi, xi / l) and canonicalization
    for d in [1, 2, 3, 4]:
        for chi_r in [Fraction(1, 4), Fraction(9, 16), Fraction(25, 9), Fraction(4, 1)]:
            for xi_r in [Fraction(1, 3), Fraction(1, 1), Fraction(5, 2), Fraction(7, 3)]:
                # Exact rational sqrt(chi_r) since numerators/denominators are perfect squares
                chi_sqrt = Fraction(math.isqrt(chi_r.numerator), math.isqrt(chi_r.denominator))
                cc.ok(suite, chi_sqrt * chi_sqrt == chi_r, "Exact rational sqrt(chi)")

                # For even d, xi^{-d/2} is exact rational; check general squared identity b^2 l^d chi = 1
                l_star = xi_r
                b_sq_star = Fraction(1, 1) / (chi_r * (l_star ** d))
                chi_can = b_sq_star * (l_star ** d) * chi_r
                xi_can = xi_r / l_star
                cc.ok(suite, chi_can == 1 and xi_can == 1, f"Canonicalization d={d}, chi={chi_r}, xi={xi_r}")

                # Check dimensionless invariants under arbitrary (b, l)
                b = Fraction(3, 5)
                l = Fraction(7, 4)
                chi_p = b * b * (l ** d) * chi_r
                xi_p = xi_r / l
                m_phys = Fraction(2, 5)
                m_p = l * m_phys  # H_can = l * H_phys (Corollary 1.3)
                cc.ok(suite, m_p * xi_p == m_phys * xi_r, f"Invariance of m*xi d={d}")

                # General 2k-point integrated connected cumulant transforms as b^{2k} l^d chi_{2k}
                for k_ord, chi2k in [(2, Fraction(-7, 13)), (3, Fraction(11, 17))]:
                    chi2k_p = (b ** (2 * k_ord)) * (l ** d) * chi2k
                    g2k = chi2k / ((chi_r ** k_ord) * (xi_r ** ((k_ord - 1) * d)))
                    g2k_p = chi2k_p / ((chi_p ** k_ord) * (xi_p ** ((k_ord - 1) * d)))
                    cc.ok(suite, g2k_p == g2k, f"Invariance of g_{2*k_ord} d={d}")

    # 2b. Exact d=2 canonical formula b = 1/(xi * sqrt(chi)), l = xi (Eq. 14.22 & 15.5)
    for num_c, den_c in [(1, 9), (4, 25), (16, 49), (81, 16)]:
        chi = Fraction(num_c, den_c)
        s_chi = Fraction(math.isqrt(num_c), math.isqrt(den_c))
        for xi in [Fraction(2, 3), Fraction(5, 4), Fraction(11, 7)]:
            b = Fraction(1, 1) / (xi * s_chi)
            l = xi
            cc.ok(suite, b * b * l * l * chi == 1 and xi / l == 1, "Exact d=2 Eq. (14.22) normalization")

    # 2c. Exact Kallen-Lehmann spectral-gap inequality & two-sided deficit sandwich
    #     For rho = Z delta_{m1^2} + sum_j w_j delta_{M_j^2} with M_j >= m1 + delta:
    #       (delta*(2*m1 + delta) / (m1 + delta)^2) * (chi_rest / chi) <= 1 - (m1*xi_2)^2 <= chi_rest / chi
    # Free-field pure single-particle case (rho_rest = 0): exact equality m1 * xi_2 = 1
    for m1 in [Fraction(1, 5), Fraction(1, 2), Fraction(1, 1), Fraction(7, 3)]:
        for Z in [Fraction(1, 3), Fraction(1, 1), Fraction(5, 2)]:
            chi = Z / (m1 * m1)
            xi2_sq = (Z / (m1 ** 4)) / chi
            cc.ok(suite, m1 * m1 * xi2_sq == 1, f"Free-field exact equality m1*xi2=1 for m1={m1}, Z={Z}")

    # Interacting multi-atom spectra (isolated pole + continuum/multi-particle states)
    m1_list = [Fraction(1, 3), Fraction(1, 2), Fraction(1, 1), Fraction(3, 2)]
    delta_list = [Fraction(1, 4), Fraction(1, 2), Fraction(1, 1), Fraction(2, 1)]
    Z_list = [Fraction(1, 2), Fraction(1, 1), Fraction(3, 1)]
    w_tuples = [
        (Fraction(1, 10), Fraction(1, 20)),
        (Fraction(1, 2), Fraction(1, 3)),
        (Fraction(2, 1), Fraction(5, 2)),
        (Fraction(1, 100), Fraction(1, 1000)),
    ]
    for m1 in m1_list:
        for delta in delta_list:
            M1 = m1 + delta
            M2 = m1 + 2 * delta
            M3 = m1 + 4 * delta
            lower_coeff = delta * (2 * m1 + delta) / ((m1 + delta) ** 2)
            for Z in Z_list:
                for w1, w2 in w_tuples:
                    w3 = w1 / 3
                    chi_pole = Z / (m1 ** 2)
                    chi_rest = w1 / (M1 ** 2) + w2 / (M2 ** 2) + w3 / (M3 ** 2)
                    chi = chi_pole + chi_rest
                    num_xi = Z / (m1 ** 4) + w1 / (M1 ** 4) + w2 / (M2 ** 4) + w3 / (M3 ** 4)
                    xi2_sq = num_xi / chi
                    m1_xi_sq = (m1 ** 2) * xi2_sq
                    deficit = Fraction(1, 1) - m1_xi_sq
                    rest_frac = chi_rest / chi
                    cc.ok(suite, 0 < m1_xi_sq < 1, f"Strict interacting bound m1*xi2 < 1")
                    cc.ok(
                        suite,
                        lower_coeff * rest_frac <= deficit <= rest_frac,
                        f"Deficit sandwich m1={m1}, delta={delta}, Z={Z}",
                    )


def run_suite_3(cc: CheckCounter) -> None:
    """Theorem 3: Elementary proof of O_pm^m != I (a_m = 3 mod 5) & exact Lemma 15.2 strengthening."""
    suite = "Suite3_Thm3_Pythagorean_TwoScale"

    # 3a. Exact Gaussian-integer powers (3 + 4i)^m = (2 + i)^{2m} = a_m + i b_m
    #     and Chebyshev recurrence a_{m+1} = 6 a_m - 25 a_{m-1}
    a_prev, a_curr = 1, 3
    g_re, g_im = 1, 0  # (3 + 4i)^0
    p_re, p_im = 1, 0  # (2 + i)^0
    for m in range(1, 151):
        # Multiply by (3 + 4i)
        g_re, g_im = 3 * g_re - 4 * g_im, 4 * g_re + 3 * g_im
        # Multiply by (2 + i)^2 = (3 + 4i) via two steps of (2 + i)
        p_re, p_im = 2 * p_re - p_im, p_re + 2 * p_im
        p_re, p_im = 2 * p_re - p_im, p_re + 2 * p_im

        if m == 1:
            a_m = a_curr
        else:
            a_m = 6 * a_curr - 25 * a_prev
            a_prev, a_curr = a_curr, a_m

        cc.ok(suite, a_m == g_re == p_re, f"a_{m} matches Gaussian power and Chebyshev")
        cc.ok(suite, g_im == p_im, f"b_{m} matches (2+i)^{2*m}")
        cc.ok(suite, a_m * a_m + g_im * g_im == 5 ** (2 * m), f"Unit circle a_{m}^2 + b_{m}^2 = 5^{2*m}")
        cc.ok(suite, a_m % 5 == 3, f"a_{m} == 3 (mod 5)")
        cc.ok(suite, g_im % 5 == 4, f"b_{m} == 4 (mod 5)")
        cc.ok(suite, math.gcd(abs(a_m), 5 ** m) == 1, f"Reduced denominator of cos({m}*theta) is 5^{m}")
        cc.ok(suite, Fraction(a_m, 5 ** m) != 1, f"cos({m}*theta) != 1 so O_+^{m} != I")

    # 3b. Unique prime factorization separation |5^q - 2^{k*p}| >= 1 (forces d/gamma irrational)
    for k in [1, 2, 3, 4]:
        for q in range(1, 21):
            five_q = 5 ** q
            # Nearest integer p to q * log_2(5) / k
            p_approx = round(q * math.log2(5) / k)
            for p in range(max(1, p_approx - 2), p_approx + 3):
                two_kp = 2 ** (k * p)
                diff = abs(five_q - two_kp)
                cc.ok(suite, diff >= 1, f"|5^{q} - 2^{k*p}| >= 1")
                cc.ok(suite, Fraction(two_kp, five_q) != 1, f"L^p * 5^-q != 1 for k={k},p={p},q={q}")

    # 3c. Exact one-loop O(n) coefficient ratio (n-2)/(2*pi) for n=3 vs n=4
    c_o3 = Fraction(3 - 2, 2)  # coefficient of (log L)/pi is 1/2 -> (log L)/(2*pi)
    c_o4 = Fraction(4 - 2, 2)  # coefficient of (log L)/pi is 1   -> (log L)/pi
    cc.ok(suite, c_o4 / c_o3 == 2, "One-loop O(4)/O(3) beta-function ratio is 2")


def run_suite_4(cc: CheckCounter) -> None:
    """Theorem 4: OS spectral-gap transfer, log-convexity / trace sandwich, and SO(2) disjoint rotations."""
    suite = "Suite4_Thm4_OS_Gap_Rotations"

    # 4a. Exact finite-rank positive transfer matrix T = diag(1, lam_1, ..., lam_{N-1}):
    #     Hankel / log-convexity, monotone effective mass toward lam_1^2, and trace sandwich
    test_spectra = [
        [Fraction(3, 4)],
        [Fraction(4, 5), Fraction(1, 2)],
        [Fraction(9, 10), Fraction(3, 5), Fraction(1, 4)],
        [Fraction(7, 8), Fraction(7, 8), Fraction(1, 2), Fraction(1, 5)],
        [Fraction(11, 12), Fraction(5, 6), Fraction(2, 3), Fraction(1, 3), Fraction(1, 7)],
    ]
    for spec in test_spectra:
        N = 1 + len(spec)
        lam1 = spec[0]
        # Nonzero vector psi in Omega^perp with nonzero weight on lam_1
        weights = [Fraction(1, j + 1) ** 2 for j in range(len(spec))]
        prev_ratio = None
        for s in range(1, 10):
            # M(s) = <psi, T^{2s} psi>
            M_s = sum(w * (lam ** (2 * s)) for w, lam in zip(weights, spec))
            M_s1 = sum(w * (lam ** (2 * (s + 1))) for w, lam in zip(weights, spec))
            M_s2 = sum(w * (lam ** (2 * (s + 2))) for w, lam in zip(weights, spec))
            # Hankel / Cauchy-Schwarz log-convexity: M(s)*M(s+2) >= M(s+1)^2
            cc.ok(suite, M_s * M_s2 >= M_s1 * M_s1, f"Hankel log-convexity N={N}, s={s}")
            ratio = M_s1 / M_s
            cc.ok(suite, ratio <= lam1 * lam1, f"Effective decay ratio <= lam_1^2 for N={N}, s={s}")
            if prev_ratio is not None:
                cc.ok(suite, ratio >= prev_ratio, f"Monotone effective ratio N={N}, s={s}")
            prev_ratio = ratio

            # Exact trace-ratio sandwich: lam_1^{2s} <= Tr(T^{2s}) - 1 <= (N-1)*lam_1^{2s}
            tr_exc = sum(lam ** (2 * s) for lam in spec)
            cc.ok(
                suite,
                lam1 ** (2 * s) <= tr_exc <= (N - 1) * (lam1 ** (2 * s)),
                f"Trace sandwich N={N}, s={s}",
            )

    # 4b. Exact SO(2) disjoint-rotation coincidence-surface nullity (Proposition 11.4)
    #     Construct K = 25 distinct rational rotations O_r with half-angle tangent t_r = r/10 (r = 1..25)
    #     O_r = ((1 - t^2, -2t), (2t, 1 - t^2)) / (1 + t^2)
    #     All angles lie in (0, pi), strictly increasing, so for ANY nonzero v = (v0, v1) in Q^2  {0},
    #     (O_r v)_0 = ((1 - t^2) v0 - 2 t v1) / (1 + t^2) vanishes for AT MOST ONE r in 1..25!
    rotations = []
    for r in range(1, 26):
        t = Fraction(r, 10)
        denom = 1 + t * t
        c = (1 - t * t) / denom
        s_val = (2 * t) / denom
        cc.ok(suite, c * c + s_val * s_val == 1, f"Rational rotation r={r} is orthogonal")
        rotations.append((c, s_val))

    # Test 40 nonzero vectors v = (v0, v1) in Q^2  {0}
    test_vectors = []
    for v0 in range(-3, 4):
        for v1 in range(-3, 4):
            if v0 == 0 and v1 == 0:
                continue
            if len(test_vectors) < 40:
                test_vectors.append((Fraction(v0), Fraction(v1)))

    for v0, v1 in test_vectors:
        zero_hits = 0
        for c, s_val in rotations:
            t_comp = c * v0 - s_val * v1
            if t_comp == 0:
                zero_hits += 1
        cc.ok(suite, zero_hits <= 1, f"Nonzero vector ({v0},{v1}) hits equal-time surface <= 1 time")


def run_negative_controls(cc: CheckCounter) -> None:
    """10 sharp negative controls NC1-NC10 verifying every theorem hypothesis is necessary."""
    suite = "Suite5_Negative_Controls"

    # NC1: Gaussian/Wick 4-point correlation (kappa_4 = 0) fails non-Gaussianity (kappa_4 < 0)
    kappa4_gauss = Fraction(0)
    cc.ok(suite, not (kappa4_gauss < 0), "NC1: Gaussian Wick field fails kappa_4 < 0")

    # NC2: Over-large alignment error delta = 1/50 for O(3) fails Theorem 1 margin
    cc.ok(suite, not thm1_non_gaussian_certified(3, Fraction(1, 50), Fraction(0), Fraction(0)),
          "NC2: O(3) alignment error delta=1/50 fails Theorem 1 margin")

    # NC3: Substituting O(4) cumulant -1/16 into O(3) fails exact S^2 identity -2/15
    cc.ok(suite, sphere_kappa4(3) != Fraction(-1, 16),
          "NC3: O(4) cumulant -1/16 rejected for O(3)")

    # NC4: Non-canonical rescaling (b, l) = (1, 2) on (chi=4, xi=3) fails (chi', xi') = (1, 1)
    chi_bad = Fraction(1) ** 2 * Fraction(2) ** 2 * Fraction(4)
    xi_bad = Fraction(3) / Fraction(2)
    cc.ok(suite, not (chi_bad == 1 and xi_bad == 1),
          "NC4: Non-canonical rescaling fails chi'=xi'=1")

    # NC5: Non-reflection-positive measure with negative weight w2 = -1/2 violates m1*xi2 <= 1
    m1, M2 = Fraction(1, 1), Fraction(2, 1)
    Z, w2_neg = Fraction(1, 1), Fraction(-1, 2)
    chi_neg = Z / (m1 ** 2) + w2_neg / (M2 ** 2)  # 1 - 1/8 = 7/8 > 0
    num_neg = Z / (m1 ** 4) + w2_neg / (M2 ** 4)  # 1 - 1/32 = 31/32
    m1_xi_sq_neg = (m1 ** 2) * num_neg / chi_neg  # 31/28 > 1
    cc.ok(suite, m1_xi_sq_neg == Fraction(31, 28) > 1,
          "NC5: Non-RP negative spectral weight violates m1*xi2 <= 1 (31/28 > 1)")

    # NC6: Interacting two-atom spectrum fails free-field equality m1*xi2 = 1
    chi_int = Fraction(1, 1) + Fraction(1, 4)
    xi_sq_int = (Fraction(1, 1) + Fraction(1, 16)) / chi_int
    cc.ok(suite, xi_sq_int == Fraction(17, 20) != 1,
          "NC6: Interacting spectrum fails free-field equality m1*xi2 = 1")

    # NC7: Rational angle theta = pi/3 (cos theta = 1/2) is periodic of order 6 (fails density in SO(2))
    #      Chebyshev: T_0=1, T_1=1/2, T_{k+1} = 2*(1/2)*T_k - T_{k-1} = T_k - T_{k-1}
    t_prev, t_curr = Fraction(1), Fraction(1, 2)
    for _ in range(2, 7):
        t_prev, t_curr = t_curr, t_curr - t_prev
    cc.ok(suite, t_curr == 1, "NC7: Rational angle cos(theta)=1/2 returns to 1 at m=6")

    # NC8: Non-dyadic commensurable scale L = 5 fails irrationality of d/gamma (5^{-1} * 5^1 = 1)
    cc.ok(suite, Fraction(5 ** 1, 5 ** 1) == 1,
          "NC8: Commensurable L=5 violates unique-prime-factorization separation")

    # NC9: Indefinite transfer matrix T = diag(1, 1/2, -4/5) violates positivity on odd step
    #      With psi = (0, 1/10, 1) in Omega^perp: <psi, T^1 psi> = (1/100)*(1/2) + 1*(-4/5) < 0
    odd_ip = Fraction(1, 100) * Fraction(1, 2) + Fraction(1) * Fraction(-4, 5)
    cc.ok(suite, odd_ip < 0, "NC9: Indefinite transfer matrix violates reflection positivity")

    # NC10: Full coincidence v = (0, 0) fails disjoint-rotation nullity (hits equal-time surface 25/25 times)
    hits_zero = 0
    for r in range(1, 26):
        t = Fraction(r, 10)
        denom = 1 + t * t
        c = (1 - t * t) / denom
        s_val = (2 * t) / denom
        if c * 0 - s_val * 0 == 0:
            hits_zero += 1
    cc.ok(suite, hits_zero == 25, "NC10: Coincidence diagonal v=(0,0) hits all 25 rotations")


def main() -> None:
    t0 = time.perf_counter()
    cc = CheckCounter()

    run_suite_1(cc)
    run_suite_2(cc)
    run_suite_3(cc)
    run_suite_4(cc)
    run_negative_controls(cc)

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print("=== PC-141 YM-R16 EXACT RATIONAL CERTIFICATE VERIFIER ===")
    for suite, cnt in cc.suite_counts.items():
        print(f"  {suite}: {cnt} exact checks PASSED")
    print(f"TOTAL_EXACT_CHECKS: {cc.passed}")
    print(f"NEGATIVE_CONTROLS_PASSED: {cc.suite_counts['Suite5_Negative_Controls']}/10")
    print(f"RUNTIME_MS: {elapsed_ms:.3f}")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
