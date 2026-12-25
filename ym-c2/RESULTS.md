# YM-C2 Results Summary

## Main Theorems Proved & Certified

1. **Theorem 1 — Unconditional Logarithmic Perimeter Gain up to $\beta_W^{3/10}$ & Sharp Haar TV Prefactor $10$:**
   For every $\beta = \beta_W = 2b \ge 1$, every free-box subsequential thermodynamic limit (and every infinite-volume Wilson Gibbs state) $\mu$ of 3D isotropic defining $SU(2)$ Wilson theory, and all positive integers $R, T \ge 1$ ($P = 2(R+T)$, $m = \min(R, T)$),
   $$
    \max\!\left\{|\mu W(R, T)|,\; \tfrac{1}{10}\|\mathcal{L}_\mu(U_{\partial(R, T)}) - \mathrm{Haar}_{SU(2)}\|_{\mathrm{TV}}\right\}
    \le \exp\!\left[-\frac{P}{\beta}\left(\frac{3}{4\pi}\log\min(m, \beta^{3/10}) - C\right)\right].
   $$
   - Strictly improves the cutoff from $\beta^{1/4}$ (#4731) and $\beta^{2/7}$ (#6645) to **$\beta^{3/10}$** (pure, no $\log\log\beta$ loss), increasing the saturated $\log\beta$ coefficient from $\frac{3}{14\pi}$ to **$\frac{9}{40\pi}$** ($+\frac{1}{70}\log\beta$ over #6645, $+\frac{1}{20}\log\beta$ over #4731).
   - Cuts the Haar total-variation prefactor from $27$ (#6645) to **$10$** ($2.7\times$ tighter).

2. **Theorem 2 — Sharpened Conditional Area-Law Criterion:**
   Under #6645's three ordinary $2s \times 2s$ mixed-boundary ratios ($s \ge 3$) bounded by $1 + \rho$, the admissible range widens from $0 < \rho \le \frac{1}{25}$ ($0.04000$) to **$0 < \rho \le \frac{10}{241}$ ($\approx 0.04149$)**, and the decay factor sharpens from $24\rho$ to **$q(\rho) = g(g(\rho))^2/\rho < 1$** (strictly smaller than $24\rho$ on all of $(0, 1/25]$, approaching $16\rho$ as $\rho \to 0^+$):
   $$
    0 \le \mu W(R, T) \le q(\rho)^{RT / (4 s^2)}.
   $$

## Quantitative Comparison vs. Accepted Baselines

| Metric | #4731 (accepted) | #6645 (accepted) | **This work** |
|---|---:|---:|---:|
| Cutoff $L(\beta)$ | $\beta^{1/4}$ ($0.2500$) | $\beta^{2/7}$ ($0.2857$) | **$\beta^{3/10}$ ($0.3000$)** |
| Saturated $\log\beta$ coeff. | $3/(16\pi) \approx 0.05968$ | $3/(14\pi) \approx 0.06821$ | **$9/(40\pi) \approx 0.07162$** |
| Cell threshold | — | $\beta \ge A d^7$ | **$\beta \ge A d^5$** |
| Haar TV prefactor | — | $27$ | **$10$** |
| Conditional $\rho$ threshold | — | $1/25 = 0.04000$ | **$10/241 \approx 0.04149$** |
| Conditional decay factor $q$ | — | $24\rho$ | **$g(g(\rho))^2/\rho < 24\rho$** |

## Exact Verification Output

Command: `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c2/verify_certificate.py` (exit 0; `-O` rejected with exit 2):

```text
PASS [Check 1]: Exact 3D discrete Gaffney identity (curl^2 + div^2 == grad_mixed^2) & DOF count for d=2..5
PASS [Check 2]: Exact 3D mixed-BC Sobolev bound C_Sob^6 <= 256/21 < (8/5)^6; (Q^-1)_ee <= 64/25
PASS [Check 3]: Exact quaternion Hessian, sine-coordinate Jacobian det==1/s, skew trace==0, tr(Ad(W)-I)==-4|y|^2
PASS [Check 4]: Exact exponent & scaling closure for L(beta) = beta^(3/10) (gap +1/70 over #6645, +1/20 over #4731)
PASS [Check 4b]: Step 2 uniqueness (Dirichlet Sobolev + L^3 interp) & existence (uniform vertical gauge, E_c<=C*d*tau) close at beta>=A*d^5
PASS [Check 5]: Sharp Haar TV prefactor 10 (vs #6645's 27): exp(57/25)<97767/10000<10, L2^2/B1^2<=5116/25<400
PASS [Check 6]: Sharpened conditional area-law (rho <= 10/241, q(rho)=g(g(rho))^2/rho < 24*rho; induction closes for all C>=16)
PASS [Check 7]: All 8 negative controls properly rejected
ALL_CHECKS_PASSED in 0.037s
```

## Revision 1 (#7221 Review Resolution)

- **Proposition 3.1, Step 2 (Uniqueness):** Replaced the path-integration bound $C d(\sqrt{\tau} + \sqrt{dm})$ (which failed at $\beta = A d^5$ for $m \sim \tau$) by the 3D discrete Dirichlet Sobolev inequality $\|h - 1\|_\infty \le C_{\mathrm{Sob}, D}\|\nabla h\|_2 \le C d\sqrt{\tau} = O(d^{5/2}\beta^{-1/2}) \ll 1/4$ on $\{Y \in \Sigma_{U^0} : \|Y\|_6 \le C_1\sqrt{\tau}\}$, combined with the $\ell^3$ interpolation $\|U^0 - 1\|_3 \le C d^{5/6}\sqrt{m} = O(d^{-1/6}) \ll 1$ and geodesic Hessian coercivity $\operatorname{Hess}\mathcal{F}(W(r)) \ge \frac{1}{4}(-\Delta_D)$.
- **Proposition 3.1, Step 2 (Existence path bound):** Replaced the unproved $E_c(U(t)) \le C\tau$ claim along $e^{t Y_{\mathrm{for}}} U^0$ by an explicit uniform vertical gauge $g_{\mathrm{unif}}$ (spreading each vertical column holonomy evenly across all $d$ links) satisfying $\|Y^{\mathrm{unif}}\|_4^4 \le C d^3\tau^2 = C A_0 (d^6/\beta)\tau$, proving $E_c(U(t)) \le 15\tau + 384\|Y^{\mathrm{unif}}\|_4^4 \le C_0(1 + A_0 d^6/\beta)\tau =: C_0\tilde\tau$ ($O(d\tau)$ at $\beta = A d^5$) along $U(t) = e^{t Y^{\mathrm{unif}}} U^0$, and verifying that every continuity-bootstrap smallness condition closes at $\beta \ge A d^5$ ($d^{1/2}\sqrt{\tilde\tau} \le \sqrt{A_0/A}\, d^{-1/2} + A_0/A \ll 1$).
- **Main theorem preservation:** All main exponents and constants in Theorems 1 and 2 ($L(\beta) = \beta^{3/10}$, $\beta \ge A d^5$, Haar TV prefactor $10$, conditional $\rho \le 10/241$) remain completely intact.
