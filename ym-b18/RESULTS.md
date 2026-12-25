# YM-B18 Results Summary

**Block:** Physics Commons PC-141 **YM-B18** (*3D $U(1)$ Wilson-action confinement at every coupling*)  
**Status:** Four exact-rational-verified theorems advancing YM-B18 beyond `#4338` and Tomar (2026) (`ALL_CHECKS_PASSED`, 0 floats, 0 `math.*`, 8/8 negative controls). Bridging intermediate coupling $b \in (0.0424, b_0(K))$ and reducing Tomar's Section 5 Peierls factor $m = 6$ inside the full multiscale proof remain **open**.

---

## Quantitative Comparison Against `#4338` and Tomar (2026)

| Axis | Prior Baseline (`#4338` / Tomar `9f8ec8a`) | Our Advance (YM-B18) | Strict Improvement |
| :--- | :--- | :--- | :--- |
| **Strong-coupling string tension ($0 < b \le 0.0424$)** | `#4338`: existential only (`AreaLaw`). Tomar `AreaLawExplicit`: freezes $\sigma(b) = \sigma(b_0) < 10^{-400}$ for $b < b_0(K)$ with $R_1(b_0) \gg 1$ and $c = c_N + 10$ | **Theorem 1:** $\langle\cos\theta_{C_{R,T}}\rangle_{\Lambda,b} \le \frac{729}{1024}(\alpha_9 S(b))^{RT}$ ($\alpha_9 = 9^9/8^8$) for all $R, T \ge 1$, **$c = 0$**, **$R_1 = 1$**, uniform in all free boxes $\Lambda$; e.g. $\sigma(0.01) > 1.25$, $\sigma(0.001) > 3.75$ | $> 400$ orders of magnitude sharper at $b = 0.01$; removes perimeter term ($c = 0$) and threshold scale ($R_1 = 1$); $1/\alpha_9$ is **$> 53\%$ wider** than Kotecký–Preiss $1/(13e)$ |
| **Universal upper bound & Wilson-vs-Villain** | Not quantified in `#4338` | **Theorem 2:** All-$b$ upper bound $\sigma_{3D}^W(b) \le -\ln(I_1(b)/I_0(b))$; exact 3D unit-cube bound $\langle\cos\theta_{C_{1,1}}\rangle_{\Lambda,b} \ge \langle\cos\theta_{C_{1,1}}\rangle_{Q,b} > I_1(b)/I_0(b)$; exact crossover brackets $b_{\mathrm{cross}}(1) \in [0.2308, 0.2309]$, $b_{\mathrm{cross}}(2) \in [0.6905, 0.6906]$, $b_{\mathrm{cross}}(3) \in [1.4657, 1.4658]$ | Exact two-sided framing of $\sigma_{3D}^W(b)$ and exact sign-reversal locus between Wilson and Villain character weights |
| **Weak-coupling $K_* = 377.38$ audit & bottleneck** | `#4338`: `AreaLawExplicit` and `KStar.lean` not independently audited | **Theorem 3:** Independent exact-rational certification of $K_*^{\mathrm{root}} \in [377.36345, 377.36355]$, $G_{\mathrm{sp}}(t_*(377.38)) > 14.9663$, Olver Debye residual $< 10^{-11}$, and full Peierls-multiplier sensitivity ($m = 6 \to 1$: $K_* = 377.36 \to 8.42$) | Proves Bessel/Stirling sharpening cannot lower $K_*$ below $377.36$; identifies Section 5 Peierls factor $m = 6$ as $100\%$ of the exponential bottleneck |
| **Frozen Villain non-submodularity (Prop. E.12)** | Tomar Prop. E.12: $\tau \ge 3$ only (unaudited in `#4338`) | **Theorem 4:** Proves $g_\tau(\{p,p'\}) g_\tau(\emptyset) > g_\tau(\{p\}) g_\tau(\{p'\})$ for **all $\tau > 0$** (Regime 1: $q \in (0, 4/5]$ via exact polynomial + 478 exact rational subintervals; Regime 2: $\tau \ge 2$ via Poisson summation) | Closes the entire missing regime $0 < \tau < 3$ |

---

## Verifier Summary

- **Command:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-b18/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED (exact Fraction arithmetic, 0 floats, 0 math.*, 8/8 negative controls, 29573 ms)`
- **`-O` guard:** `python3 -O verify_certificate.py` exits with code `2`
- **AST audit:** `FLOATS: []`, `IMPORTS: ['sys', 'time', 'fractions']`
- **Negative controls (8/8 passed):**
  1. `NC1`: $b = 43/1000 > b_{\mathrm{sc}}$ breaches $\alpha_9 S(b) < 1$.
  2. `NC2`: Naive growth constant $\alpha = 8$ violates exact $m = 6$ tree count $R_9[6] = 881496$.
  3. `NC3`: Wilson-vs-Villain ordering reverses across $b_{\mathrm{cross}}(1)$ ($u_1^W > u_1^V$ at $b = 1/10$, $u_1^W < u_1^V$ at $b = 1$).
  4. `NC4`: Claiming 3D unit-cube loop $\le$ 2D single plaquette fails at $b = 1$.
  5. `NC5`: $K = 377.36 < K_*^{\mathrm{root}}$ fails Tomar's $F_{\mathrm{sp}} \ge 14.9662$ threshold.
  6. `NC6`: Rounded Coulomb threshold $14.9664$ fails at $K_* = 377.38$.
  7. `NC7`: Naive submodularity $g_\tau(\{p,p'\}) g_\tau(\emptyset) \le g_\tau(\{p\}) g_\tau(\{p'\})$ fails at $\tau = 1/2 < 3$.
  8. `NC8`: Reversed Turán inequality $I_1(1)^2 \le I_0(1) I_2(1)$ fails.

---

## Deliverable Files

- `/workspace/yang-mills/rmpr4/pc141/ym-b18/proof.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-b18/verify_certificate.py`
- `/workspace/yang-mills/rmpr4/pc141/ym-b18/check_output.txt`
- `/workspace/yang-mills/rmpr4/pc141/ym-b18/RESULTS.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-b18/log.md`
