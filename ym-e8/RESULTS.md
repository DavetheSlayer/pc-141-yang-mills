# YM-E8 Results Summary

**Block:** PC-141 · Track E · `YM-E8` (*Periodic-time trace to spatial-ground-state correspondence*)
**Predecessors:** Accepted issues [`#4762`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762) (Yu–Qian) and [`#6436`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6436) (Titov) on `OpenRSI-Foundation/physics-commons`.

## Key Advances

1. **Theorem 1 (True Exponential, $p_0$-Independent Replica Rate & Finite-Degree Residual-Variance Sharpening — beating `#6436` Eqs. (3) & (9)):**
   - **True exponential, $p_0$-independent spectral rate:** On the compact replica support $X = 1 - p \in [0, 1]$ with relative gap $\gamma = 1 - p_1/p_0 = 1 - \theta \in (0, 1]$, proves for every $n \ge 1$:
     $$
     0 \le z_n - x_0 = p_0 - q_n \le \epsilon_n := \frac{1 - p_0}{T_n(2/\theta - 1)^2} \le 4(1 - p_0)\left(\frac{1 - \sqrt{\gamma}}{1 + \sqrt{\gamma}}\right)^{2n},
     $$
     replacing `#6436` Eq. (9)'s root-exponential $O\bigl((n/p_0)e^{-\frac{1}{2}\sqrt{n p_0 \gamma}}\bigr)$ with **true exponential** decay and **zero $1/p_0$ blowup** in the prefactor or exponent (15 orders of magnitude tighter at $p_0 = 1/2, \theta = 1/2, n = 8$: $1.13 \times 10^{-12}$ vs. $2.02 \times 10^3$).
   - **Linear-in-$\epsilon_n$ bound on $V_n - p_0$ and $1/q_n - 1/V_n$:** Eliminates `#6436` Eq. (9)'s $\sqrt{\epsilon_n}$ square-root loss completely via Chebyshev log-derivative control, certifying $\frac{1}{q_n} - \frac{1}{V_n} \le \frac{2\epsilon_n(1 + 2n/\sqrt{\gamma})}{p_0^2 - \epsilon_n^2}$.
   - **Finite-degree residual-variance / Schur-complement certificate:** Replaces $C$ with $C_{\mathrm{res},n} := C - \mathbf{w}_n^T \mathbf{G}_n^{-1} \mathbf{w}_n \in [0, C]$ at **every finite degree $n$** (not only in the $n \to \infty$ limit), proving $K_n(x_0, x_0) \ge K_n(z_n, z_n) = 1/V_n$ via strict Sturm/Cauchy interlacing and $|delta - (\Pi_n b)(x_0)|^2 \le C_{\mathrm{res},n}(1/q_n - 1/V_n)$. When $b \in \mathcal{P}_n$ and $C = \|b\|_2^2$, $C_{\mathrm{res},n} = 0$ and the enclosure width collapses from $O(\sqrt{V_n - q_n})$ to $O(V_n - q_n)$.

2. **Theorem 2 (Sharp $c^{-1/2}$ Two-Ratio Isolation Bound — strictly beating `#6436` Eq. (10)):**
   - Proves the exact replica norm identity $|m^{[l]} - d_0|^2 \le \frac{C}{p_0}\frac{e_{2l} + e_l^2}{(1 + e_l)^2}$, shown to be **attained with equality** on every spectrum $(p_i)$ and every $l \ge 0$ by $b_i = p_i^l/R_l - \delta_{i,0}/p_0$.
   - From the **exact same** two-ratio input ($Q_j \ge c > 0$, $D_j \le b < 1$, $\theta = b^{1/(j+1)}$) as `#6436` Eq. (10), proves for all $l \ge j$:
     $$
     |m^{[l]} - d_0| \le \sqrt{\frac{C\,\theta(1 + \theta)}{c}}\,\theta^l,
     $$
     dropping the $c$-dependence by a **full power of $1/c$** from $c^{-3/2} + c^{-1}$ down to $c^{-1/2}$ (e.g., **78.5× tighter** at $p_0 = 0.01, \theta = 0.9$).
   - Also proves the tighter all-$l \ge 0$ bound $\sqrt{C}\frac{\sqrt{1-c}}{c^{3/2}}\theta^l$ and the parameter-free directly measurable three-ratio bound $|m^{[l]} - d_0|^2 \le C\bigl(\frac{R_{2l}}{R_l^2} - \frac{2 Q_l^l}{R_l} + \frac{1}{Q_l}\bigr)$.

3. **Theorem 3 ($C$-Free Two-Sided Exponential Correspondence for Reflected Products $A = F^* S^u F$ — removing the 4-copy $C$ bottleneck of `#4762` §9 & `#6436`):**
   - Exploits $d_i = \langle i | F^* S^u F | i \rangle / \Lambda_i^{2r_F + u} \ge 0$ (non-negative marked measure $\nu_A$) for all OS reflection-positivity pairings $A = F^* S^u F$.
   - Certifies unconditional upper bounds $0 \le d_0 \le (1 + D_l) m^{[l]}$ and explicit two-sided Chebyshev enclosures $\mathcal{L}_k \le d_0 \le \mathcal{U}_k$ using **only** replica readings $m^{[0]}, \dots, m^{[2k]}$ of $A$ and **zero** separated 4-copy second-moment input $C$.
   - Proves explicit non-asymptotic width bounds showing $\mathcal{U}_n - \mathcal{L}_n \to 0$ **exponentially in $n$** when paired with the Theorem 1 unmarked bracket $(q_n, V_n)$.

4. **Theorem 4 (Arbitrary-Multiplicity $d \ge 1$ Ground-Subspace Cluster Correspondence — overcoming `#6436`'s $(d-1)/(d p_*)$ obstruction):**
   - Generalizes `#6436`'s $d = 1$ two-ratio isolation equivalence to **arbitrary exact top multiplicity $d \ge 1$** via $M_j := R_j / Q_j^{j+1} \ge d + (p_d/p_0)^{j+1}$, with sharp $d$-cluster replica rate $|m^{[l]} - \bar{d}_{\mathrm{cl}}| \le \frac{1}{d}\sqrt{\frac{C\,\theta_d(1 + \theta_d/d)}{c}}\,\theta_d^l$ for all $l \ge j$.
   - Proves a finite-regulator near-degenerate cluster certificate $q_{\mathrm{cl}} = E[L(X)] \le P_{\mathrm{cl}} \le V = E[P(X)^2]$ and $|\delta_{\mathrm{cl}} - W/V|^2 \le C(1/q_{\mathrm{cl}} - 1/V)$ with no exact degeneracy assumed.
   - For symmetry-invariant observables ($d_0 = \dots = d_{d-1}$, e.g. center/translation-invariant local Wilson loops across $d$ degenerate vacua), $\delta = \delta_{\mathrm{cl}}$ and the error vanishes exponentially even when $C_* > \|f\|_2^2$, removing `#6436`'s $(d-1)/(d p_*)$ obstruction.

## Quantitative Comparison vs. `#4762` and `#6436`

| Aspect | `#4762` (Yu–Qian) | `#6436` (Titov) | This Work (YM-E8) |
| :--- | :--- | :--- | :--- |
| **General finite-regulator bound** | Unsigned: $\|\delta\|^2 \le (\mathcal{P}_m^{-1} - 1) C$ | Signed: $\|\delta - W/V\|^2 \le C(1/q - 1/V)$ | Signed + finite-$n$ residual variance: $\|\delta - (\Pi_n b)(x_0)\|^2 \le C_{\mathrm{res},n}(1/q_n - 1/V_n)$ |
| **Replica rate for $z_n - x_0$** | N/A | Root-exponential: $O\bigl(\frac{n}{p_0} e^{-\frac{1}{2}\sqrt{n p_0 \gamma}}\bigr)$ | **True exponential, $p_0$-independent:** $\le 4(1-p_0)\bigl(\frac{1-\sqrt{\gamma}}{1+\sqrt{\gamma}}\bigr)^{2n}$ |
| **Replica rate for $1/q_n - 1/V_n$** | N/A | Loses $\sqrt{\epsilon_n}$: $O(\sqrt{\epsilon_n / \Delta}/p_0^2)$ | **Linear in $\epsilon_n$:** $\le \frac{2\epsilon_n(1 + 2n/\sqrt{\gamma})}{p_0^2 - \epsilon_n^2}$ |
| **Two-ratio bound on $\|m^{[l]} - d_0\|$** | N/A | $\frac{\sqrt{C}}{c}(1 + c^{-1/2})\theta^l$ ($O(c^{-3/2})$) | **$\sqrt{\frac{C\,\theta(1+\theta)}{c}}\,\theta^l$ ($O(c^{-1/2})$, $l \ge j$)** + exact sharpness |
| **Reflected products $F^* S^u F$** | Requires 4-copy $C < \infty$ | Requires 4-copy $C < \infty$ | **$C$-free** two-sided exponential bracket $\mathcal{L}_n \le d_0 \le \mathcal{U}_n$ |
| **Degenerate / cluster top ($d > 1$)** | Stuck at $\mathcal{P}_m^{-1} - 1 \ge d - 1$ | Stuck at $(d-1)/(d p_*)$ unless $C_* = \|f\|_2^2$ | **Full $d$-cluster diagnostic & certificate**; zero obstruction for symmetry-invariant $A$ |

## Exact Verification

- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e8/verify_certificate.py`
- **Result:** Exit code `0`, `ALL_CHECKS_PASSED in 0.007s`, 6/6 negative controls passed, pure Python 3 stdlib `fractions.Fraction` (zero floats in any mathematical check).
- **`-O` Guard:** `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-e8/verify_certificate.py` exits with code `2`.
- **Full Output:** Captured in `/workspace/yang-mills/rmpr4/pc141/ym-e8/check_output.txt`.

## Honest Scope

All four theorems are exact, unconditional finite-regulator inequalities for any positive self-adjoint compact transfer operator $S$ and bounded $r$-step insertion $A$ satisfying their stated hypotheses. They do not prove the physical-scale spectral gap, uniform isolation, or continuum moment convergence for 4D Yang–Mills on the YM-D15 trajectory; the full YM-E8 roadmap node remains open.
