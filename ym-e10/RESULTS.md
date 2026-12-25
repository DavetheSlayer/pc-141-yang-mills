# PC-141 YM-E10 — Results Summary

**Block:** YM-E10 (*Mixed-limit to selected-phase spectral estimate*)  
**Status:** Partial result strictly advancing beyond accepted [#5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) (G. I. Rubtsov) and [#6429](https://github.com/OpenRSI-Foundation/physics-commons/issues/6429) (D. Titov). No claim of an unconditional positive physical Yang–Mills mass gap, finite-sample regulator construction, or YM-D15 conventional matching.

---

## Main Certified Theorems

1. **Theorem 1 — First-Difference Exact Spectral Transfer & Sharp $O(\Delta_1^{2/3})$ Gap-Free Inversion:**
   Using the first forward time-difference $\Delta_h(A, t) := K(A, t) - K(A, t + h)$ instead of [#5096]'s second difference $K(DA, t) = \Delta_h(A, t) - \Delta_h(A, t+h)$:
   - Preserves the exact finite-time supremum equality $\sup_A \Delta_h(A, t)/\Delta_h(A, 0) = \sup_{x \in X} \|e^{-t H_x}|_{\mathcal{K}_x}\| = e^{-t \gamma_{\min}}$.
   - Strictly increases signal on every observable ($\Delta_h \ge (1 - e^{-h E_{\max}})^{-1} K(DA, t)$ on $H_x \le E_{\max}$) while cutting additive noise in half ($2\varepsilon$ vs. $4\varepsilon$).
   - Under only [#5096]'s unconditional density bound $W_{\mathrm{mix}}(A; E) \le \frac{1}{2} B_A E^2$ (no mass gap assumed), proves the sharp gap-free inversion
     $$c_{\mathrm{mix}}(A, t) \le \Delta_1 + \frac{3}{2} (B_A / h^2)^{1/3} \Delta_1^{2/3},$$
     strictly improving on [#5096]'s second-difference exponent $O(\Delta_2^{1/2})$ ($+33.3\%$), plus an explicit noisy finite-time ratio bound $\rho_{\mathrm{eff}}$.

2. **Theorem 2 — Bounded-Region Tikhonov Stationary Regression & Finite-Precision Phase-Mean Recovery:**
   Replaces [#6429]'s ill-posed unregularized infimum $P(Y) = \inf_C K(Y + DC)$ with $P_\lambda(Y) := \inf_C (K(Y + DC) + \lambda K(C))$ inside the same bounded region $(-8h, 8h)$:
   - Proves the exact spectral identity $P_\lambda(Y) = P(Y) + \langle w, \lambda(D^2 + \lambda I)^{-1} w \rangle$ and sharp minimizer norm bound $\|c_*\|^2 \le \frac{1}{4\lambda} K_\perp(Y)$.
   - Proves exact gapped bias $\le \frac{\lambda}{(1-e^{-h\gamma_{\min}})^2 + \lambda} K_\perp(Y)$ and, via exact boundary-term cancellation in integration by parts, the gap-free bias bound
     $$0 \le P_\lambda(Y) - P(Y) \le \frac{B_Y \lambda}{2 c_*^2 h^2} \log\!\left(1 + \frac{2 c_*^2 h^2 K_\perp(Y)}{B_Y \lambda}\right) = O(\lambda \log(1/\lambda)).$$
   - Proves explicit finite-precision stability under relative error $\eta$ and additive error $\varepsilon$ on the ball $K(C) \le \frac{1}{4\lambda} K(Y)$, and tightens polarization bias by a factor of $2$: $|L_{A,\lambda}(Y) - L_A(Y)| \le \frac{1}{4}\max(\beta_+, \beta_-)$.

3. **Theorem 3 — Resolution of [#6429]'s Gap Discontinuity & Sharp Chebyshev Majorants:**
   - Proves $x \mapsto W_x(A; E) = \|\mathbf{1}_{(0, E]}(H_x) w_x(A)\|^2$ is upper semicontinuous on $X$, so $\sup_{F_n} W_x(A; E) \to \max_F W_x(A; E)$ for nested outer approximations $F_n \downarrow F$.
   - Proves the **$\delta$-effective spectral gap** $\gamma_\delta(x; A)$ is stable under marker noise ($\liminf_n \inf_{F_n} \gamma_\delta(x; A) \ge \gamma_-$), and on [#6429]'s free-field discontinuity control $\Phi_x = A + xB$ certifies $\gamma_\delta(x; \Phi) = 2$ **identically** for all $\eta \le \frac{\delta}{1 - \delta} \frac{G_2(s)}{G_0(s)}$ (even though $\inf_{F_\eta} \gamma(x) = 0$).
   - Constructs the exact degree-$2d$ Chebyshev majorant $Q_d(u; r_0, r) = (T_d(2u/r_0 - 1) / T_d(2r/r_0 - 1))^2 \ge \mathbf{1}_{[r, 1]}(u)$ on $[0, 1]$, strictly dominating the monomial $(u/r)^{2d}$ on $H_x \ge \gamma_0$ by $289/16 = 18.0625\times$ ($d=2$), $9801/64 = 153.14\times$ ($d=3$), and $332929/256 > 1300\times$ ($d=4$) at $r_0 = 1/4, r = 1/2$.

4. **Theorem 4 — Support-Only Localized Transfer & $O(T^{-2})$ Finite-Separation Train Error:**
   - Removes the global full-support assumption $\operatorname{supp}(\nu) = X$ (requiring only $x_* \in \operatorname{supp}(\nu)$) and transfers localized mixed decay bounds to $x_*$ even when $X \setminus U$ is completely gapless, with explicit leakage factor $1 + \Delta_{\mathrm{out}}/\Delta_{\mathrm{in}}$.
   - Proves the explicit gap-free finite-separation train error $|S((\theta Y)\tau_T Z) - \int_X \overline{m_x(Y)} m_x(Z)\,d\nu(x)| \le \sqrt{c_{\mathrm{mix}}(Y, T) c_{\mathrm{mix}}(Z, T)} \le \sqrt{B_Y B_Z} / T^2$.

---

## Quantitative Comparison vs. #5096 and #6429

| Feature / Metric | #5096 (Rubtsov) | #6429 (Titov) | This Work (YM-E10) |
|---|---|---|---|
| Time-difference observable | 2nd diff $K(DA, t)$ ($4\varepsilon$ noise) | 2nd diff / exact infimum | **1st diff $\Delta_h(A, t)$ ($2\varepsilon$ noise, $2\times$ cleaner, strictly larger signal)** |
| Gap-free inversion to $c_{\mathrm{mix}}(A, t)$ | $O(\Delta_2^{1/2})$ (implicit) | Not given | **Sharp $O(\Delta_1^{2/3})$ (+33.3% exponent), explicit constant $\frac{3}{2}(B_A/h^2)^{1/3}$** |
| Bounded-region stationary regression $P(Y)$ | Uses $t \to \infty$ ($O(t^{-2})$) | Exact unregularized $\inf_C K(Y+DC)$ (ill-posed under noise) | **Tikhonov $P_\lambda(Y)$: sharp $\|c_*\|^2 \le \frac{K_\perp}{4\lambda}$, $O(\lambda\log(1/\lambda))$ gap-free bias, noisy stability** |
| Polarization bias bound | N/A | Exact only (zero noise) | **$\frac{1}{4}\max(\beta_+, \beta_-)$ (2$\times$ tighter than $\frac{1}{4}(\beta_+ + \beta_-)$)** |
| Stability under marker noise $F_n \downarrow F$ | Not addressed | Proved $\inf_{F_n} \gamma$ can jump $2 \to 0$ | **Resolved via upper semicontinuous $W_x(A; E)$ & stable $\gamma_\delta(x; A)$ ($= 2$ identically on $\Phi_x$ for $\eta \le \frac{\delta}{1-\delta}\frac{G_2}{G_0}$)** |
| Polynomial majorant for $W_x(A; E)$ | Monomial Laplace $e^{t E} c_x(A, t)$ | Exact infimum | **Chebyshev $Q_d$: $18.06\times$ ($d=2$), $153.14\times$ ($d=3$), $>1300\times$ ($d=4$) sharper on $H_x \ge \gamma_0$** |
| Full-support assumption $\operatorname{supp}(\nu) = X$ | Required | Required | **Relaxed to $x_* \in \operatorname{supp}(\nu)$ with explicit leakage factor $1 + \Delta_{\mathrm{out}}/\Delta_{\mathrm{in}}$** |
| Train-identity separation error | Asymptotic ($T \to \infty$) | Auxiliary $T \to \infty$ | **Explicit finite-$T$ gap-free bound $\le \sqrt{B_Y B_Z} / T^2$** |
| Machine-checked exact verifier | Lean 4.32.0 (Thm 1) | Python rational controls | **Pure Python 3 stdlib `Fraction` (zero floats, `-O` rejected, 6/6 negative controls)** |

---

## Verification

- **Command:** `python3 -I -B verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED` (see `check_output.txt`)
- **`-O` guard:** `python3 -O -I -B verify_certificate.py` exits with code `2`
- **Negative controls:** 6/6 triggered as expected (NC1–NC6)
