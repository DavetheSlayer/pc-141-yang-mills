# YM-E9 Results Summary

**Block:** Physics Commons PC-141 · Track E · YM-E9 (*Common phase, local-state density and transfer-pairing convergence*)  
**Predecessor:** Accepted issue [#6341](https://github.com/OpenRSI-Foundation/physics-commons/issues/6341) (Denis Titov: proof.md, majority.md, sections.md).  
**Runtime:** rmpr4-alpha 4.0.0-alpha.5 (manifest sha256 daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627).

## Key Advances Over #6341

1. **Theorem 1 — Generalized $(\beta, r)$ Scalar Criterion & Tightened Polar–Sylvester Repair:**
   - Weakens #6341's rigid thermal power-sum hypothesis $\sum_i p_i^{1/3} < \infty$ ($r = 4$) to the full one-parameter family $\beta(r) = \frac{r - 2}{2(r - 1)} \uparrow \frac{1}{2}$ for any integer $r \ge 3$ ($\beta(8) = 3/7$, $\beta(16) = 7/15$, etc.), with exact interior-gap threshold $\alpha_*(r) = \frac{1}{2} - \frac{1}{4(r - 1)}$ and Jensen-based separated-trace domination for all integers $r \ge 3$ (not only dyadic $r = 2^m$).
   - Replaces #6341's threshold $2\epsilon_\omega$ and coarse square-root bound with threshold $(1 + \eta)\epsilon_\omega$ ($\eta > 0$) and the exact ordering-free **Sylvester square-root bound** $\|B^{1/2} - A^{1/2}\|_{\mathrm{HS}}^2 \le \|B - A\|_{\mathrm{HS}}^2 / (\sqrt{b_0} + \sqrt{a_0})^2$, cutting the one-sided repair budget from $\tau + (2d + 2)\mathcal{E}_{k,d}$ to $\tau + ((1 + \eta)d + 1)\mathcal{E}_{k,d}$ (nearly $2\times$ sharper as $\eta \downarrow 0$; $5.83\times$ sharper on the full-rank square-root term at $\eta = 1$) and the two-sided majority repair budget from $1/k + 5d E_{k,d}$ to $1/k + (3 + \eta)d E_{k,d}$.

2. **Theorem 2 — Quantitative Finite-Order Chebyshev Majority Theorem:**
   - Replaces #6341 majority.md §3's non-quantitative compactness/contradiction proof (which required all $m \ge 1$ periodic readings and all dyadic clustering orders $l = 2^j \to \infty$) with an explicit finite-order ($4m$) Chebyshev localization bound:
     $$
     \frac{|x_1 - x_2|}{M} \le \delta_m(c) = \frac{R_m(c) - 1}{R_m(c) + 1} = O(1/m), \qquad R_m(c) = \left(\frac{\sqrt{c} + \sqrt{1-c}}{\sqrt{2c-1}}\right)^{1/m},
     $$
     plus an unbounded-support criterion requiring only ONE finite higher moment $2q > 4m$ (no infinite dyadic clustering) and an explicit volumetric $\epsilon$-net bound for (M7) generalized to any $\beta \in (0, 1/2)$.

3. **Theorem 3 — Full $(0, 1/2]$ Single-Period Obstruction Family & Period-$\ell$ Vacuum-Weight Amplification:**
   - Extends #6341 majority.md §6's single $p_0 \to 1/2$ obstruction to every rational $p_0 = u/v \in (0, 1/2]$ via an explicit finite-dimensional alternating transfer family in which **every** copy carries the active slab $|1\rangle\langle 0|$ at parity-separated shifts ($\alpha_1/k$ on even $N$, $\alpha_2/k = (\alpha_1+1)/k$ on odd $N$, with $c = 2u + 2$): this gives identical normalized periodic word traces (M2) of every order, exact clustering bounds (M3) with $\lim_{k\to\infty}\lim_{N\to\infty} H_\ell / H_1^\ell = 1$ for every $\ell \ge 1$, and $\operatorname{Spec}(H_{\mathrm{even}}) \cap \operatorname{Spec}(H_{\mathrm{odd}}) = \{0\}$, ruling out any non-constant inner-limit representatives.
   - Proves that under any spectral gap $\theta = p_1/p_0 \le \theta_0 < 1$ and $p_0 \ge c_0 > 0$ (e.g., from YM-E8's two-ratio isolation test), passing to integer period multiple $\ell M$ with $\ell > 1 + \frac{\ln((1-c_0)/c_0)}{\ln(1/\theta_0)}$ strictly forces $p_0^{(\ell)} \ge \frac{c_0}{c_0 + (1-c_0)\theta_0^{\ell-1}} > 1/2$. When **(M2)**, **(M3)**, and a **thermal-sum bound** $S_\beta^{(\ell)} \le K_\beta^{(\ell)}$ also hold at period $\ell M$, Theorem 2 and the majority criterion apply at period $\ell M$. Passing to period $\ell M$ does **not** escape or break #6341's obstruction (where at period $2M$ the copies carry weights $1$ and $1/2$, so $H_1^{(2M)}$ alternates between even and odd meshes and (M2) fails).

4. **Theorem 4 — Asymptotically Exact Two-Section TV–Affinity Bound:**
   - Improves #6341 sections.md Eq. (2)'s $\delta_b \le 3\sqrt{1 - p_{0,b}}$ to
     $$
     1 - \sqrt{p_{0,b}} \le \delta_b \le \min\!\Bigl(\sqrt{1 - p_{0,b}} + (1 - p_{0,b}^2),\ \sqrt{1 - p_{0,b}^3}\Bigr),
     $$
     strictly sharper for every $p_{0,b} \in [0, 1)$, bounded by $1$ everywhere (unlike $3\sqrt{1-p_{0,b}} > 1$ for $p_{0,b} < 8/9$), and $3\times$ sharper in the leading constant as $p_{0,b} \to 1^-$. Proves asymptotic optimality of leading constant $1$ on the 2-state symmetric Markov transfer ($\delta_b = \sqrt{p_{0,b}(1 - p_{0,b})}$).

## Quantitative Comparison Table vs. #6341

| Component | Accepted Issue #6341 (Titov) | This Work (YM-E9) | Improvement |
|---|---|---|---|
| Thermal summability exponent $\beta$ | Rigid $\beta = 1/3$ ($r = 4$) | Any $\beta(r) = \frac{r-2}{2(r-1)} \uparrow \frac{1}{2}$ ($r \ge 3$) | Strictly weaker summability ($\beta \in [1/4, 1/2)$) |
| One-sided repair budget (proof.md (12)) | $\tau + (2d + 2)\mathcal{E}_{k,d}$ | $\tau + ((1+\eta)d + 1)\mathcal{E}_{k,d}$ ($\forall \eta > 0$) | Nearly $2\times$ sharper; $5.83\times$ on full-rank $\sqrt{\cdot}$ at $\eta=1$ |
| Two-sided repair budget (majority.md §5) | $1/k + 5d\, E_{k,d}$ | $1/k + (3 + \eta)d\, E_{k,d}$ ($\forall \eta > 0$) | Nearly $2\times$ sharper per window; $1.67\times$ total |
| Majority localization (M6) | Non-quantitative compactness; all $m \ge 1$ & all dyadic $l \to \infty$ | Explicit finite-order $4m$: $\delta_m(c) = O(1/m)$ + single moment $2q > 4m$ | Explicit rate, finite order, zero compactness |
| Simultaneous discrepancy (M7) | Non-quantitative $\epsilon$-net | Explicit volumetric bound (2.5) for all $\beta \in (0, 1/2)$ | Fully quantitative |
| Single-period obstruction | Single point $p_0 \to 1/2$ | Every rational $p_0 = u/v \in (0, 1/2]$ (all copies carry slabs; (M2) & (M3) verified) | Full interval sharpness |
| Period-$\ell M$ vacuum-weight boost | Not addressed | $p_0^{(\ell)} \ge \frac{c_0}{c_0+(1-c_0)\theta_0^{\ell-1}} > 1/2$; majority criterion conditional on (M2), (M3) & thermal-sum bound at $\ell M$ | Explicit period-multiple vacuum threshold (does not break #6341 obstruction) |
| Two-section TV upper bound (sections.md (2)) | $\delta_b \le 3\sqrt{1 - p_{0,b}}$ ($>1$ for $p_{0,b} < 8/9$) | $\min(\sqrt{1-p_{0,b}} + 1 - p_{0,b}^2, \sqrt{1-p_{0,b}^3}) \le 1$ | $3\times$ sharper leading constant (asymptotically optimal) |

## Exact Rational Verification

- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e9/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED` (pure Python 3 stdlib, `fractions.Fraction`, zero floats).
- **`-O` rejection:** `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-e9/verify_certificate.py` exits with code `2`.
- **Negative controls:** 9/9 passed (NC1–NC9, including NC8 verifying the zero-slab spectator (M3) violation $H_2/H_1^2 \to 3/2$ at $p_0 = 1/3$ and NC9 verifying #6341's period-$2M$ (M2) alternation).

## Scope & Open Parts

All results are conditional on the stated periodic-trace, thermal-weight, phase-identification, and clustering inputs (or exact finite-regulator identities in Theorem 4). Verifying these inputs on the physical 4D Wilson YM-D15 trajectory and closing YM-E9 unconditionally remain open.
