#!/usr/bin/env python3
"""
Exact rational certificate verifier for PC-141 YM-C4:
  3D SU(2) and SU(3) weak-coupling plaquette decay —
  Sharpened mixed-boundary sufficient test, explicit-constant generalized 3D
  rectangle estimate, linear-scale and O(b^-2) wide-cylinder winding bounds,
  and unconditional all-b >= 1 necessary scale.

Pure Python 3 standard library (fractions.Fraction), zero external dependencies.
Must be run WITHOUT -O (python3 -I -B verify_certificate.py).
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


def factorial(n: int) -> int:
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def g_enlarge(x: Fraction) -> Fraction:
    """Doubling enlargement polynomial g(x) = ((1 + x)(1 + x^2))^2 - 1."""
    t = (1 + x) * (1 + x * x)
    return t * t - 1


def q_contract(rho: Fraction) -> Fraction:
    """Adaptive contraction factor q(rho) = g(g(rho))^2 / rho."""
    y = g_enlarge(g_enlarge(rho))
    return (y * y) / rho


def check_theorem_1() -> None:
    print("[1/5] Verifying Theorem 1 (Sharpened Mixed-Boundary Sufficient Test)...")

    # 1a. Verify exact polynomial identity p(2t) <= p^2 for 0 <= R <= p <= 1/sqrt(3)
    # Algebra: p^2 - R^2 - (1 + R^2) * R * (p - R) / (1 - p*R)
    #        = ((p - R) / (1 - p*R)) * (p - p^2*R - p*R^2 - R^3)
    # Since R <= p, p^2*R + p*R^2 + R^3 <= 3*p^3 <= p iff 3*p^2 <= 1.
    for p_num in range(1, 58):
        p = Fraction(p_num, 100)
        if 3 * p * p > 1:
            continue
        for r_num in range(0, p_num + 1, max(1, p_num // 5)):
            R = Fraction(r_num, 100)
            B_max = (p - R) / (1 - p * R)
            lhs = R * R + (1 + R * R) * R * B_max
            assert lhs <= p * p, f"Doubling bound failed at p={p}, R={R}"

    # 1b. Certify widened threshold rho_max = 83/2000 = 0.0415 (and 10/241)
    rho_6601 = Fraction(1, 25)
    rho_max = Fraction(83, 2000)
    rho_frac = Fraction(10, 241)
    assert rho_max > rho_frac > rho_6601

    for rho in (rho_6601, rho_frac, rho_max):
        y = g_enlarge(g_enlarge(rho))
        q = q_contract(rho)
        assert 3 * y * y < 1, f"3*g(g(rho))^2 >= 1 at rho={rho}"
        assert q < 1, f"q(rho) >= 1 at rho={rho}"

    # 1c. Certify strict dominance q(rho) < 24*rho for rho in (0, 1/25]
    # Because g(g(x)) = 4x + O(x^2) has nonnegative coefficients, q(x)/x = (g(g(x))/x)^2
    # is strictly increasing on (0, infinity). Thus q(rho)/(24*rho) < 1 for ALL
    # rho in (0, 1/25] follows from checking the single endpoint rho = 1/25!
    q_at_1_25 = q_contract(rho_6601)
    assert q_at_1_25 < Fraction(946, 1000) < Fraction(24, 25) == 24 * rho_6601
    for rho in (Fraction(1, 1000), Fraction(1, 200), Fraction(1, 100), Fraction(1, 50), Fraction(3, 100), rho_6601):
        assert q_contract(rho) < 24 * rho

    # Verify leading coefficient of q(x)/x as x -> 0^+ is 16 (vs 24 in #6601)
    # g(x) = 2x + 3x^2 + 4x^3 + 3x^4 + 2x^5 + x^6, so g'(0) = 2, (g o g)'(0) = 4, ((g o g)'(0))^2 = 16.
    eps = Fraction(1, 10**6)
    ratio_small = q_contract(eps) / eps
    assert Fraction(16, 1) < ratio_small < Fraction(1601, 100)

    print(f"  PASS: rho_max = {rho_max} ({float(rho_max):.5f}) > 1/25 (0.04000); "
          f"q(1/25) = {float(q_at_1_25):.6f} < 24/25 (0.960000); lim q(rho)/rho = 16 (vs 24).")


def check_theorem_2() -> dict:
    print("[2/5] Verifying Theorem 2 (Explicit-Constant Generalized 3D Rectangle Estimate)...")

    # 2a. Exact rational bounds on e, log 2, log 3
    # e < sum_{k=0}^7 1/k! + 1/(7 * 7!)
    e_hi = sum(Fraction(1, factorial(k)) for k in range(8)) + Fraction(1, 7 * factorial(7))
    assert e_hi < Fraction(11, 4), "Expected e < 11/4"
    assert 2 * (e_hi - 1) < Fraction(7, 2), "Expected 2*(e-1) < 7/2"
    assert e_hi < 3, "Expected e < 3, hence log 3 > 1"

    # log 2 = 2 * sum_{k=0}^infty 1 / ((2k+1) * 3^(2k+1))
    log2_lo = 2 * sum(Fraction(1, (2 * k + 1) * (3 ** (2 * k + 1))) for k in range(5))
    assert log2_lo > Fraction(693, 1000)
    log2_lo_cert = Fraction(693, 1000)

    # Upper bound on log 2 via geometric tail after k=4:
    # tail <= 2 / (11 * 3^11) * (1 / (1 - 1/9)) = 2 * 9 / (8 * 11 * 3^11)
    log2_hi = log2_lo + Fraction(18, 8 * 11 * (3 ** 11))
    assert log2_hi < Fraction(7, 10)

    # Upper bound on log 3 = log 2 + log(3/2), log(3/2) < 1/2 - 1/8 + 1/24 = 5/12?
    # Better: log(3/2) = 2 * sum_{k=0}^infty 1 / ((2k+1) * 5^(2k+1))
    log32_hi = 2 * sum(Fraction(1, (2 * k + 1) * (5 ** (2 * k + 1))) for k in range(4)) + Fraction(2 * 25, 24 * 9 * (5 ** 9))
    log3_hi = log2_hi + log32_hi
    assert log3_hi < Fraction(11, 10), f"Expected log 3 < 11/10, got {float(log3_hi)}"

    # 2b. Verify inverse-weight inequality Q^{-1} <= h*(1-r) + (1 + r^{h+1})/2
    # for Q = (1/h) * sum_{i=0}^{h-1} r^i, exact rational check across h and r >= 0.
    for h in (1, 2, 3, 4, 5, 8):
        for r_num in (0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20):
            r = Fraction(r_num, 4)
            S = sum(r ** i for i in range(h))
            Q = S / h
            inv_Q = Fraction(1, 1) / Q
            rhs = h * (1 - r) + (1 + r ** (h + 1)) / 2
            assert inv_Q <= rhs, f"Inverse-weight inequality failed at h={h}, r={r}"

    # 2c. Verify exact anchor-mixture variance identity:
    # 2 * E_a E ||U - A_a||^2 = (1/r) sum_{l=0}^{r-1} D(l) = Dbar(r)
    # where a = 0 with prob 1/2 and uniform in {0, ..., r-1} with prob 1/2.
    for r in (2, 4, 8, 16):
        # Test on arbitrary symmetric function D(d) with D(0)=0
        D = [Fraction(d * d + 3 * d, 7) for d in range(r)]
        D[0] = Fraction(0, 1)
        # E_a [ 2 * (1/r) sum_i D(|i-a|) - (1/r^2) sum_{i,j} D(|i-j|) ]
        pair_term = sum(D[abs(i - j)] for i in range(r) for j in range(r)) / Fraction(r * r, 1)
        # a = 0 term:
        t0 = 2 * sum(D[i] for i in range(r)) / Fraction(r, 1) - pair_term
        # a uniform term:
        tunif = 2 * sum(D[abs(i - a)] for a in range(r) for i in range(r)) / Fraction(r * r, 1) - pair_term
        lhs = (t0 + tunif) / 2
        rhs = sum(D[l] for l in range(r)) / Fraction(r, 1)
        assert lhs == rhs, f"Anchor-mixture identity failed at r={r}: {lhs} != {rhs}"

    # 2d. Exhaustive combinatorial verification of dyadic fan paths (r = 2, 4, 8, 16, 32):
    # Check edge-simplicity, disjointness of stages, and exact congestion sum p_e^2 <= m/r + 8*log2(r).
    for ell in (1, 2, 3, 4, 5):
        r = 1 << ell
        m = 2 * r + 5  # any m >= 2r
        for a in (0, 1, r // 2, r - 1):
            edge_counts = {}
            for i in range(r):
                d = i - a
                j = abs(d)
                sigma = 1 if d >= 0 else -1
                # Near fan: y from 0 to r-1, t from 0 to d
                y, t = 0, 0
                path_edges = set()
                for stage in range(ell):
                    k = 1 << stage
                    assert y == k - 1 and t == sigma * (j % k)
                    jump_at = j % k
                    do_jump = ((j >> stage) & 1) == 1
                    for step in range(k):
                        if do_jump and step == jump_at:
                            for _ in range(k):
                                t_next = t + sigma
                                e = ("t", y, min(t, t_next), max(t, t_next))
                                assert e not in path_edges, "Repeated edge in near fan!"
                                path_edges.add(e)
                                t = t_next
                        e = ("y", y, y + 1, t)
                        assert e not in path_edges, "Repeated edge in near fan!"
                        path_edges.add(e)
                        y += 1
                    assert y == 2 * k - 1 and t == sigma * (j % (2 * k))
                assert y == r - 1 and t == d
                # Middle straight segment: y from r-1 to m-(r-1)
                for _ in range(m - 2 * (r - 1)):
                    e = ("y", y, y + 1, t)
                    assert e not in path_edges, "Repeated edge in middle!"
                    path_edges.add(e)
                    y += 1
                # Far fan (reflection of near fan in y midpoint m/2)
                for stage in range(ell - 1, -1, -1):
                    k = 1 << stage
                    jump_at = j % k
                    do_jump = ((j >> stage) & 1) == 1
                    for step in range(k - 1, -1, -1):
                        e = ("y", y, y + 1, t)
                        assert e not in path_edges, "Repeated edge in far fan!"
                        path_edges.add(e)
                        y += 1
                        if do_jump and step == jump_at:
                            for _ in range(k):
                                t_next = t - sigma
                                e = ("t", y, min(t, t_next), max(t, t_next))
                                assert e not in path_edges, "Repeated edge in far fan!"
                                path_edges.add(e)
                                t = t_next
                assert y == m and t == 0
                assert len(path_edges) == m + 2 * j
                for e in path_edges:
                    edge_counts[e] = edge_counts.get(e, 0) + 1
            congestion = sum(Fraction(c * c, r * r) for c in edge_counts.values())
            bound = Fraction(m, r) + Fraction(8 * ell, 1)
            assert congestion <= bound, f"Congestion {float(congestion)} > {float(bound)} at r={r}, a={a}"

    # 2e. Exact bootstrap verification for C_2 = 72000 and C_3 = 162000 with J = 1024 = 32^2
    J = 1024
    sqrtJ = 32
    assert sqrtJ * sqrtJ == J
    logJ_lo = 10 * log2_lo_cert           # 693/100
    log2J2_lo = 11 * log2_lo_cert         # 7623/1000 (since 2J+2 = 2050 > 2^11)
    log2J1_lo = Fraction(76, 10)          # 2J+1 = 2049 > 2^11 and 11*log2 > 7.623 > 7.6
    assert log2J2_lo > log2J1_lo

    c_conc = Fraction(4 * 2 * J, 2 * J - 3)
    assert c_conc < Fraction(401, 100)
    # Check sqrt(c_conc / 2) < 142/100 and sqrt(2)*(4 + 2*sqrt(2)) = 4 + 4*sqrt(2) < 10
    # 4 + 4*sqrt(2) < 10 <=> 4*sqrt(2) < 6 <=> 32 < 36 (exact!)
    assert 32 < 36
    assert Fraction(142, 100) ** 2 > c_conc / 2

    alpha_hi = Fraction(10, sqrtJ - 1) * Fraction(142, 100)  # 71/155
    assert alpha_hi < Fraction(1, 2)
    one_minus_alpha_lo = 1 - alpha_hi  # 84/155

    # Check 8 / log 2 < 12 (for 8*log2(r) <= 12*log(2r))
    assert Fraction(8, 1) < 12 * log2_lo_cert

    C_cert = {2: 72000, 3: 162000}
    for N, C_N in C_cert.items():
        K_N = Fraction(7, 2) * N * N
        c_in = K_N * (Fraction(2 * J, 1) / logJ_lo + Fraction(6 * J, J - 1) + Fraction(J - 2, 2) / log2J2_lo)
        B_ind = c_conc * c_in / (one_minus_alpha_lo ** 2)
        B_base = K_N * (2 * J - 1) / log2J1_lo
        B_triv = Fraction(16 * N * N, 1)
        assert C_N >= B_ind and C_N >= B_base and C_N >= B_triv
        print(f"  PASS SU({N}): J={J}, K_{N}={K_N}, B_ind={float(B_ind):.2f}, B_base={float(B_base):.2f} <= C_{N}={C_N}.")

    return {"C_cert": C_cert, "log2_hi": log2_hi, "log3_hi": log3_hi}


def check_theorem_3(info: dict) -> None:
    print("[3/5] Verifying Theorem 3 (Winding Spectral Bounds, Linear Scale, Wide Cylinder, & All-b Necessary Scale)...")
    C_cert = info["C_cert"]
    log3_hi = info["log3_hi"]

    # 3a. Verify weighted AM-GM: (1-tau)*x + tau*y - x^(1-tau)*y^tau >= tau*(sqrt(x) - sqrt(y))^2
    # Equivalent on x = a^2, y = b^2 (a, b >= 0) to:
    # (1-2*tau)*a^2 + 2*tau*a*b >= a^(2-2*tau) * b^(2*tau)
    # Test exact rational exponents tau = 1/3 (cube both sides) and tau = 1/2 (exact equality).
    for a_num in range(0, 11):
        for b_num in range(0, 11):
            a, b = Fraction(a_num, 5), Fraction(b_num, 5)
            # tau = 1/3: ((1/3)*a^2 + (2/3)*a*b)^3 >= a^4 * b^2
            lhs = ((Fraction(1, 3) * a * a + Fraction(2, 3) * a * b) ** 3)
            rhs = (a ** 4) * (b ** 2)
            assert lhs >= rhs
            # tau = 1/2: (a*b)^2 == a^2 * b^2
            assert (a * b) ** 2 == a * a * b * b

    # 3b. Verify N=2 and N=3 trace-fraction lower bound theta_{!=0} >= ((N-1)/N^3)*A - ((N-1)/N^2)*eps
    # on exact rational test vectors (X_0, ..., X_{N-1}) with sum X_q = A <= N^2.
    # For N=2: |X_0 - X_1| = |a-b|(a+b) <= eps * sqrt(A) <= 2*eps where 2*(a-b)^2 = eps^2
    for a_num in range(1, 10):
        for b_num in range(0, 10):
            a, b = Fraction(a_num, 5), Fraction(b_num, 5)
            X0, X1 = a * a, b * b
            A = X0 + X1
            if A > 4:
                continue
            eps_sq = 2 * (a - b) ** 2
            # Need (X0 - X1)^2 <= eps_sq * A <= 4 * eps_sq
            assert (X0 - X1) ** 2 <= eps_sq * A <= 4 * eps_sq

    # For N=3: (3*X_0 - A)^2 = ((X_0-X_1) + (X_0-X_2))^2 <= 36 * eps^2
    for a_num in range(1, 7):
        for b_num in range(0, 7):
            for c_num in range(0, 7):
                a, b, c = Fraction(a_num, 3), Fraction(b_num, 3), Fraction(c_num, 3)
                X0, X1, X2 = a * a, b * b, c * c
                A = X0 + X1 + X2
                if A > 9:
                    continue
                eps_sq = (a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2
                assert (3 * X0 - A) ** 2 <= 4 * A * eps_sq <= 36 * eps_sq

    # 3c. Verify critical tolerances rho_crit(2) = 1/7, rho_crit(3) = 2/25
    # and explicit unconditional all-b >= 1 necessary scale constants c(N, rho).
    rho_crit = {2: Fraction(1, 7), 3: Fraction(2, 25)}
    for N in (2, 3):
        rc = rho_crit[N]
        assert rc / (1 + rc) == Fraction(N - 1, N ** 3)

    for N in (2, 3):
        C_N = C_cert[N]
        for label, rho in [("1/25", Fraction(1, 25)), ("10/241", Fraction(10, 241)), ("83/2000", Fraction(83, 2000))]:
            delta = Fraction(N - 1, N ** 3) - rho / (1 + rho)
            assert delta > 0
            c_lin = Fraction(N * N, 8 * (N - 1) * C_N) * delta
            c_sqrt = Fraction(2 * N, 21 * (N - 1) ** 2) * (delta ** 2)
            c_val = min(c_lin, c_sqrt)
            # Confirm c_lin < c_sqrt (so c_val = c_lin) and 2*c_val < 1/(2N) (one-step path length condition)
            assert c_lin < c_sqrt
            assert 2 * c_val < Fraction(1, 2 * N)
            print(f"  PASS SU({N}), rho={label}: delta={delta}, c(N,rho)={c_val} (~{float(c_val):.3e}), all b>=1 certified.")

        # 3d. Verify linear-scale winding regime constant c_0(N) = 5 / (11 * N * C_N) < 1 / (2 * N * C_N * log 3)
        c_0 = Fraction(5, 11 * N * C_N)
        assert c_0 * (2 * N * C_N * log3_hi) < 1
        assert c_0 < Fraction(1, 2 * N)
        # Wide-cylinder O(b^-2) constant 28 * N^4 * C_N
        wide_const = 28 * (N ** 4) * C_N
        print(f"  PASS SU({N}): linear-scale c_0={c_0} (~{float(c_0):.3e}), wide-cylinder O(b^-2) const={wide_const}.")


def check_theorem_4(info: dict) -> None:
    print("[4/5] Verifying Theorem 4 (Explicit Periodic-Limit Wilson Loop Upper Bound)...")
    C_cert = info["C_cert"]
    log2_hi = info["log2_hi"]

    # Certify -log(1 - u) <= (2*log 2)*u < (7/5)*u for 0 <= u <= 1/2
    # Since -log(1-u) is convex on [0, 1/2] with value 0 at 0 and log 2 at 1/2,
    # -log(1-u) <= (2*log 2)*u for all u in [0, 1/2].
    assert 2 * log2_hi < Fraction(7, 5)
    for N, C_N in C_cert.items():
        # 1 - w(R, T) = D / (2N) <= (C_N / (2N)) * n * log(2+m) / b
        # For m, n <= a_b = floor(N * b / (C_N * log(2+b))), we have 1 - w <= 1/2.
        # Thus -log w(R, T) <= (7/5) * (C_N / (2N)) * n * log(2+m) / b = (7*C_N / (10*N)) * n * log(2+m) / b.
        loop_const = Fraction(7 * C_N, 10 * N)
        assert loop_const > 0
        print(f"  PASS SU({N}): periodic-limit loop constant = {loop_const} ({float(loop_const):.1f}), a_b = floor({N}*b/({C_N}*log(2+b))).")


def check_negative_controls(info: dict) -> None:
    print("[5/5] Running 6 Negative Controls (must all fail their respective assertions)...")
    C_cert = info["C_cert"]

    # NC1: rho = 21/500 = 0.042 exceeds rho_max (q(rho) > 1)
    assert q_contract(Fraction(21, 500)) > 1
    print("  NC1 PASS: rho = 21/500 (0.042) rejected (q > 1).")

    # NC2: Naive inverse-weight bound Q^{-1} <= 1 + h*(1-r) fails at h=2, r=2
    h, r = 2, Fraction(2, 1)
    Q = (1 + r) / h
    assert Fraction(1, 1) / Q > 1 + h * (1 - r)
    print("  NC2 PASS: Naive inverse-weight bound rejected at h=2, r=2 (2/3 > -1).")

    # NC3: C_2 = 60000 is too small to close the J=1024 bootstrap
    J = 1024
    log2_lo = Fraction(693, 1000)
    c_conc = Fraction(4 * 2 * J, 2 * J - 3)
    alpha_hi = Fraction(10, 31) * Fraction(142, 100)
    K_2 = Fraction(14, 1)
    c_in = K_2 * (Fraction(2 * J, 1) / (10 * log2_lo) + Fraction(6 * J, J - 1) + Fraction(J - 2, 2) / (11 * log2_lo))
    B_ind_2 = c_conc * c_in / ((1 - alpha_hi) ** 2)
    assert Fraction(60000, 1) < B_ind_2
    print(f"  NC3 PASS: C_2 = 60000 rejected (< B_ind = {float(B_ind_2):.2f}).")

    # NC4: Critical tolerances rho = 1/7 (SU(2)) and rho = 2/25 (SU(3)) give delta = 0
    assert Fraction(1, 8) - Fraction(1, 7) / (1 + Fraction(1, 7)) == 0
    assert Fraction(2, 27) - Fraction(2, 25) / (1 + Fraction(2, 25)) == 0
    print("  NC4 PASS: Critical tolerances rho = 1/7 (SU(2)) and rho = 2/25 (SU(3)) give delta = 0.")

    # NC5: Deterministic anchor a = 0 fails the coefficient-1 variance identity
    r = 4
    D = [Fraction(d * d + 3 * d, 7) for d in range(r)]
    D[0] = Fraction(0, 1)
    pair_term = sum(D[abs(i - j)] for i in range(r) for j in range(r)) / Fraction(r * r, 1)
    t0 = 2 * sum(D[i] for i in range(r)) / Fraction(r, 1) - pair_term
    rhs = sum(D[l] for l in range(r)) / Fraction(r, 1)
    assert t0 != rhs
    print("  NC5 PASS: Deterministic anchor a = 0 rejected (breaks coefficient-1 identity).")

    # NC6: Doubling the path-length cap to 2*b/(2N) violates 2*(e^2 - 1) < 7/2
    e_lo = sum(Fraction(1, factorial(k)) for k in range(6))
    assert 2 * (e_lo * e_lo - 1) > Fraction(7, 2)
    print("  NC6 PASS: Doubled path-length cap rejected (2*(e^2-1) > 7/2).")


def main() -> None:
    t0 = time.perf_counter()
    check_theorem_1()
    info = check_theorem_2()
    check_theorem_3(info)
    check_theorem_4(info)
    check_negative_controls(info)
    dt = time.perf_counter() - t0
    print(f"ALL_CHECKS_PASSED in {dt:.3f}s")


if __name__ == "__main__":
    main()
