# YM-D11 Results Summary: Sharp Exact-Rational Upgrades over #4736, #5946, and #6832

## Existing Physics Commons YM-D11 Submissions Inspected
1. **#4736 (Huai-Ming Yu, accepted):** Deterministic local regularity on $Q_R$ ($\epsilon_* = 2^{-44}$, $f_p \le 2^{14}/R^2$, $|G_e| \le 2^{56}/R^3$), plaquette/force PDE inequalities ($64 f_*^2$, $48 f_* g_*$), initial Wilson Gibbs MGF $(1 - 2\lambda_p/\beta)^{-3/4}$ and energy bound $9 N^4/\beta$, giving unconditional control on spatial scale $\beta^{1/4}$.
2. **#5946 (Jinchen He, accepted):** Two stationary quantized-flux comparison laws matching all local polynomial link tests with $\sum R_i d_i \le K_N$ ($K_N \ge N^{2-\delta}$) while having opposite area-$1/4$ Wilson-circle limits $+1$ and $-1$, plus a fixed-plane tail determinacy threshold at $\gamma = 1$.
3. **#6832 (Denis Titov, accepted 2026-12-25):** Unconditional 4D $SU(2)$ Wilson-flow dissipation $N^{-4}\mathbb{E}_\beta E(s) \le C \beta^{-10/7}$ for $s \ge \beta^{2/7}$ (extending unconditional loop scale from $\beta^{1/4}$ to $\beta^{5/14}$), conditional single-site curvature-jet recovery (Theorem B), and asymptotic sharp shrinking-box trace budget $(d_N R_N / N^2) r_N^k \to \infty$ (Theorem C).

No newer YM-D11 issues exist beyond `#4736`, `#5946`, and `#6832`.

## Quantitative Comparison Table

| Quantity / Result | Prior Best (`#4736` / `#5946` / `#6832`) | This Work (Exact Rational) | Strict Improvement |
|---|---|---|---|
| Plaquette PDE $(\partial_s - \Delta) f_p$ | $\le 64 f_*^2$ (`#4736` Eq. 8) | $\le 24 f_*^2 + 6 f_p f_*^2 \le 36 f_*^2$ (Thm 1) | **$2.67\times$** leading ($1.78\times$ global) |
| Link-force PDE $(\partial_s - \Delta) g_e$ | $\le 48 f_* g_*$ (`#4736` Eq. 8) | $\le 18 f_* g_* + 12 f_*^2 g_* \le 42 f_* g_*$ (Thm 1) | **$2.67\times$** leading ($1.14\times$ global) |
| 4D heat-kernel $\ell^2$ bound $\|p_u\|_2$ | $\le 4 / u$ (`#4736` Eq. 11) | $\le \frac{1}{10 u}$ (Lemma 2.1) | **$40\times$** sharper |
| Stopped-walk exit bound $\Pr(\sigma_d \le u)$ | $\le 8u / d^2$ (`#4736` Eq. 11) | $\le \min(\frac{8u}{d^2},\, \frac{48 u^2 + 8u}{d^4})$ (Lemma 2.1) | Quadratic in $u/d^2$ for $u \ll d^2$ |
| Local regularity energy threshold $\epsilon_*$ | $2^{-44} \approx 5.68 \times 10^{-14}$ (`#4736` Eq. 2) | $2^{-15} = \frac{1}{32768} \approx 3.05 \times 10^{-5}$ (Thm 2) | **$2^{29} = 5.37 \times 10^8\times$** wider |
| Interior plaquette chord $C_f / R^2$ | $2^{14}/R^2 = 16384/R^2$ (`#4736` Eq. 2) | $2^{10}/R^2 = 1024/R^2$ (Thm 2) | **$16\times$** sharper |
| Interior link force $C_g / R^3$ | $2^{56}/R^3 \approx 7.21 \times 10^{16}/R^3$ (`#4736` Eq. 2) | $2^{24}/R^3 = 16{,}777{,}216/R^3$ (Thm 2) | **$2^{32} = 4.29 \times 10^9\times$** sharper |
| Order-$k$ commutator box radius | $(k+2)m$ (`#6832` `6-tests.md`) | $\lceil \frac{(k+1)m}{2} \rceil \le \frac{k+2}{2} m$ (Thm 3.1) | **$2\times$** smaller radius |
| Finite-$N$ local trace budget for $\exp(u X_I)$ | $m = \lfloor R/(k+2) \rfloor$ (`#6832` Thm C) | $m = \lfloor 2R/(k+2) \rfloor$ (Thm 3.1) | **$\ge 2^{k+1}\times$** fewer steps |
| Finite-$N$ stationary flux obstruction | Asymptotic Ingham construction (`#5946`) | Exact rational Vandermonde parity split, gap $\pm 1$ at any finite $N, K$ (Thm 3.2) | Explicit exact-rational finite-$N$ certificate |
| Single-plaquette Gibbs mean $\mathbb{E}_b[v]$ | $< \frac{3}{2b}$ (`#4736` §7.2) | $< \min(1,\, \frac{6}{4b+1})$ (Thm 4.1) | Exact through $O(b^{-2})$, finite at $b \to 0^+$ |
| Initial Gibbs MGF base ($0 \le \lambda_p < \beta/2$) | $(1 - 2\lambda_p/\beta)^{-3/4}$ (`#4736` Eq. 26) | $(1 - \frac{8\lambda_p}{4\beta+1})^{-3/4}$ (Thm 4.2) | Strictly tighter $\forall\beta>0$; finite at $\lambda_p \uparrow \beta/2$ |
| Flowed mean energy density $N^{-4}\mathbb{E}_\beta E(s)$ | $\le 9/\beta$ (`#4736` Eq. 27) | $\le \min(6,\, \frac{36}{4\beta+1})$ (Thm 4.3) | Strictly tighter $\forall\beta>0$; bounded at $\beta \to 0^+$ |

## Verification Summary
- **Command:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-d11/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED (elapsed_ms=341)` (pure `fractions.Fraction`, zero floats, zero `math.*`)
- **Optimized-mode rejection:** `python3 -O /workspace/yang-mills/rmpr4/pc141/ym-d11/verify_certificate.py` exits with code `2`
- **Negative controls:** `8/8` passed (`NC1`–`NC8`)
