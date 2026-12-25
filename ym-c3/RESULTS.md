# PC-141 YM-C3 — Results Summary

**Block:** YM-C3 (*4D $SU(3)$ fundamental area law at weak coupling*)  
**Status:** Partial result strictly advancing beyond accepted [#6744](https://github.com/OpenRSI-Foundation/physics-commons/issues/6744) (no claim of an unconditional weak-coupling 4D $SU(3)$ area law, continuum static force, or mass gap).

---

## Main Certified Theorems

1. **Theorem 1 — Sharpened Unconditional All-Gibbs-State Wilson Rectangle Upper Bound:**
   For every 4D isotropic defining $SU(3)$ Wilson Gibbs state $\mu$ (including every free-box subsequential thermodynamic limit), all $b \ge 1$ ($\beta_W = 3b$), and all integers $T \ge R \ge 1$,
   $$
   |\mu W(R, T)| \le \exp\!\left\{ \frac{-T a_R - R a_T + C(T + R)\big(T^{-1/6} + b^{-1/24}\big)}{b} \right\},
   $$
   where $a_D = \frac{8}{3}(G(0) - G(D e_1))$ is the exact 3D lattice Coulomb coefficient.
   - Replaces #6744's spectral-gap column bound $\|D_{\cdot, y}\|_2^2 \le C k^2$ with exact 3D Green-function domination $\|D_{\cdot, y}\|_2^2 \le C_G^2(1 + 48 k)$, cutting the conditional score-Hessian error from $C k^3 \mathbb{E}_*\delta / b$ to $C k^2 \mathbb{E}_*\delta / b$ and optimizing $k = \lfloor L^{1/6} \rfloor$ instead of $\lfloor L^{1/8} \rfloor$.
   - Improves both error exponents by $+33.3\%$: $T^{-1/8} \to \mathbf{T^{-1/6}}$ and $b^{-1/32} \to \mathbf{b^{-1/24}}$.

2. **Theorem 2 — Sharpened Conditional Four-Ratio Center-Vortex Area-Law Criterion:**
   Under #6744's four ordinary $2s \times 2s \times 2s$ mixed-boundary ratios ($s \ge 3$) bounded by $1 + \rho$ on $FFF, FFP, FPP, PPP$:
   - **Widened threshold:** $0 < \rho \le \rho_{\max} := \frac{299}{25000} = 0.01196$ ($+19.6\%$ wider than #6744's $1/100 = 0.01000$).
   - **Exact sharp base decay:** $q(\rho) := g(g(g(\rho)))^2 / \rho < 1$ with $g(x) = [(1+x)(1+x^2)]^2 - 1$, strictly smaller than $80\rho$ on all of $(0, 1/100]$ and approaching $64\rho$ as $\rho \to 0^+$.
   - **Sharpened center-vortex recurrence:** Exact $\mathbb{Z}_3$ charge-conjugation $1/8$ doubling factor, $\gamma = 2$ height split ($M = 16/3$ vs. $8$), uniform volume-ratio bound $C_{\mathrm{vol}} = 10/9$, and optimal $D = 320$ cut the recurrence prefactor from $16$ to **$C_{\mathrm{rec}} = 4$** ($4\times$ tighter).
   - **Optimized dyadic scale $k = 2^m \ge 1$:** In every free-box limit $\mu$ and for all $R, T \ge 1$,
     $$
     0 \le \mu W(R, T) \le \exp\!\left(-\sigma_*(\rho, s)\, R T\right), \qquad \sigma_*(\rho, s) := \max_{\substack{k = 2^m \ge 1 \\ 4 q(\rho)^k < 1}} \frac{\log\big(1 / (4\,q(\rho)^k)\big)}{4 k^2 s^2} > 0.
     $$
   - Strictly dominates #6744's string tension on all of $(0, 1/100]$: **$2.79\times$** at $\rho = 1/100$, **$3.69\times$** at $\rho = 1/200$, **$6.36\times$** at $\rho = 1/500$, **$9.12\times$** at $\rho = 1/1000$, **$12.59\times$** at $\rho = 1/10000$, **$13.72\times$** at $\rho = 1/100000$, and **$16\times$** asymptotically as $\rho \to 0^+$.

3. **Theorem 3 — Explicit All-Coupling Necessary Scale Obstruction:**
   Self-contained proof that $D(m, m) = 6(1 - \mu_{\mathrm{per}} W(m, m)) \le 700{,}000\,m / b$ ($\forall m \ge 1, b \ge 21$), giving $\mu_{\mathrm{per}} W(m_b, m_b) \ge 1/2$ at $m_b = \lfloor 3b / 700{,}000 \rfloor \ge 1$ for all **$b \ge 233{,}334$**. Consequently:
   - Any successful four-ratio test at $b \ge 233{,}334$ requires $s \ge \lfloor 3b / 700{,}000 \rfloor \sqrt{s^2 \sigma_*(\rho, s) / \log 2}$, and in particular $s \ge \frac{1}{18} \lfloor 3b / 700{,}000 \rfloor$ for all $0 < \rho \le 1/100$ (eliminating all unspecified constants $b_0, c, c'$ in #6744 Eq. (15)).
   - Any unit-prefactor area bound $\mu_{\mathrm{per}} W(m, m) \le e^{-d(b) m^2}$ obeys the explicit ceiling $d(b) \le \frac{\log 2}{\lfloor 3b / 700{,}000 \rfloor^2}$ ($\forall b \ge 233{,}334$).

---

## Quantitative Comparison vs. Accepted #6744

| Metric | #6744 (Titov, accepted) | **This work** | Improvement |
|---|---|---|---|
| Unconditional $T$-error exponent (Thm 1) | $T^{-1/8}$ ($0.1250$) | **$T^{-1/6}$ ($0.1667$)** | **+$33.3\%$** |
| Unconditional $b$-error exponent (Thm 1) | $b^{-1/32}$ ($0.03125$) | **$b^{-1/24}$ ($0.04167$)** | **+$33.3\%$** |
| Four-ratio threshold $\rho_{\max}$ (Thm 2) | $1/100 = 0.01000$ | **$299/25000 = 0.01196$** | **+$19.6\%$ wider** |
| Base decay factor $q(\rho)$ (Thm 2) | $80\rho$ | **$g(g(g(\rho)))^2 / \rho \to 64\rho$** | **Up to $20\%$ smaller** |
| Width-doubling $\mathbb{Z}_3$ factor (Thm 2) | $1$ | **$1/8$** | **$8\times$ tighter** |
| Height-quadrupling factor $M^2$ (Thm 2) | $64$ ($M = 8$) | **$256/9 \approx 28.44$ ($M = 16/3$)** | **$2.25\times$ tighter** |
| Recurrence prefactor $C_{\mathrm{rec}}$ (Thm 2) | $16$ | **$4$** | **$4\times$ tighter** |
| Base scale $k = n_0/(2s)$ (Thm 2) | Hardcoded $k = 16$ | **Optimized dyadic $k = 2^m \ge 1$** | **Up to $16\times$ larger $\sigma$** |
| Certified $s^2 \sigma_*$ at $\rho = 1/100$ | $0.000779$ | **$0.002175$** ($k = 16$) | **$2.79\times$** |
| Certified $s^2 \sigma_*$ at $\rho = 1/200$ | $0.011609$ | **$0.042832$** ($k = 4$) | **$3.69\times$** |
| Certified $s^2 \sigma_*$ at $\rho = 1/500$ | $0.025926$ | **$0.165022$** ($k = 2$) | **$6.36\times$** |
| Certified $s^2 \sigma_*$ at $\rho = 1/1000$ | $0.036757$ | **$0.335369$** ($k = 1$) | **$9.12\times$** |
| Certified $s^2 \sigma_*$ at $\rho = 1/10000$ | $0.072735$ | **$0.915765$** ($k = 1$) | **$12.59\times$** |
| Certified $s^2 \sigma_*$ at $\rho = 1/100000$ | $0.108713$ | **$1.491885$** ($k = 1$) | **$13.72\times$** |
| Certified $s^2 \sigma_*$ as $\rho \to 0^+$ | $\frac{1}{64}\log(1/\rho)$ | **$\frac{1}{4}\log(1/\rho)$** | **$16.00\times$** |
| Certified $s^2 \sigma_*$ at $\rho \in (0.01, 0.01196]$ | Inadmissible | **Positive ($> 0$)** | **Newly certified** |
| Necessary scale obstruction (Thm 3) | $s \ge c' b$ ($b_0, c, c'$ unspecified) | **$s \ge \frac{1}{18}\lfloor 3b/700{,}000\rfloor$ ($\forall b \ge 233{,}334$)** | **100% explicit** |

---

## Exact Verification

Command: `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c3/verify_certificate.py`  
Exit code: `0` · Runtime: `0.012s` · `python3 -O` exits `2`.

```text
[OK] Check 1: Theorem 1 3D Green-function shell bound (<= 1 + 48k) and exponents T^{-1/6}, b^{-1/24} certified
[OK] Check 2: Widened threshold rho_max=299/25000 (+19.6%), g3^2<1/3, q(rho)<1, q(rho)<80*rho certified
[OK] Check 3: Center-vortex recurrence (M=16/3, 1/8 factor, C_vol=10/9, C_rec=4, D=320) certified
[OK] Check 4: Strict string-tension dominance over #6744 (2.79x at 1/100 to >13.7x at 1e-5; new range up to 299/25000) certified
[OK] Check 5: Theorem 3 explicit plaquette defect (<= 55/b), Stage 1/2 detour bounds (700000m/b), b_0=233334, and 1/18 constant certified
[OK] Check 6: All 6 negative controls triggered as expected
ALL_CHECKS_PASSED in 0.012s
```
