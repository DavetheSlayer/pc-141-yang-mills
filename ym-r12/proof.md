# PC-141 `YM-R12`: Independent Audit of Misumi (`arXiv:2612.00849v1`) and Sharp Spectral-Gap, Excited-Hierarchy, Dispersion, and $SU(3)$ Center-Phase Theorems

**Roadmap block:** `YM-R12` (*Twist-induced weak-coupling gap and bound state at fixed size*)
**Primary source audited:** T. Misumi, *Glueball bound state and mass gap at weak coupling in $SU(2)$ lattice gauge theory on $\mathbb{R}^2 \times T^2$ with 't Hooft flux*, `arXiv:2612.00849v1` (`draft_MassGap_v1.tex` and ancillary scripts `anc/*.py`, `anc/appG_tableI_certified.csv`).
**Related sources inspected:** `rStation` paper 6 (3 Dec 2026), `rStation` paper 8 (4 Dec 2026), Physics Commons accepted partial result `#6909`, and Physics Commons challenge `#4208`.

---

## Part I — Independent Theorem-by-Theorem Audit of `arXiv:2612.00849v1` (Theorem 4 Synthesis)

We audited all five main theorems (Theorems 1–5), Proposition 1, Lemmas 1–19, Appendices A–H, and the six ancillary scripts in `arXiv:2612.00849v1`. Every result in Misumi's manuscript is explicitly at **fixed** integer $N \ge 2$ with $g_0 \to 0$ (no estimate uniform as $N \to \infty$ is claimed; `draft_MassGap_v1.tex` §II.C).

| Misumi result | Location in `draft_MassGap_v1.tex` | Dependencies | Fixed-$N$ audit status | Quantitative $N$-deterioration & new findings |
|---|---|---|---|---|
| **Theorem 1** (Vacuum, clustering, center symmetry, Wilson-loop area bound) | `thm:vacuum` (lines 236–243), §§IV–V, App. A–D | Lemmas 1–7, exact $\mathbb{Z}_2$ center sum eqs. (36)–(40) | Complete at fixed $N \ge 2$; all constants $c, \mu_*, g_*(N)$ implicit in $N$ | `#6909` certified $\lambda_0(N) = \frac{1}{180 N^4}$, $r_\beta(N) = \Omega(N^5\sqrt{\log N})$, $g_*(N) = O(\exp(-C N^2\log N))$, and super-exponential collapse of $L^2\sigma_{\mathrm{lower}}^{(2)} \sim 2N^2 e^{-8N^2/g_0^2}$. Our **Theorem 3** proves the exact $SU(3)$ analogue $3N^2 e^{-9N^2/g_0^2}$ with fixed-$L$ exponent $\frac{99}{8\pi^2} N^2\log N$ ($27/16\times$ faster collapse than $SU(2)$). |
| **Theorem 2** (Weak-coupling gap limits $am_{\mathrm{gap}}\to\omega_0$, $am_{\mathrm{n}}\to 2\omega_0$) | `thm:gap` (lines 244–250), §V.E | Lemmas 8–10, Theorem 1 | Complete at fixed $N \ge 2$ | At fixed physical $L = aN$, $L\omega_0/a = 2N\operatorname{arsinh}(\sin\frac{\pi}{2N}) \to \pi$ is the kinematical $1/L$ twist gap (Challenge `#4208`), not a dynamical 4D mass gap (`YM-R15`). |
| **Theorem 3** (Eight physical charged poles, $c_j = 1/\sinh\omega_0 + O(g_0^2)$) | `thm:poles` (lines 252–259), §VII, App. F | Proposition 1, Lemmas 11–16 | Complete at fixed $N \ge 2$ | Lattice Lorentz-breaking kinetic-to-rest mass ratio $\kappa(N) = \frac{\sinh\omega_0}{\omega_0} > 1$ for every finite $N$; our **Theorem 2(2)** proves the exact all-$N$ two-sided bound $1 + \frac{2}{3}s_N - \frac{4}{45}s_N^2 < \kappa(N) < 1 + \frac{2}{3}s_N$ with $\kappa(2) \approx 1.3152$ and $\kappa(N)-1 = \frac{\pi^2}{6N^2} + O(N^{-4})$. |
| **Theorem 4** (Simple glueball pole at $m_{\mathrm{gl}} = 2m_{\mathrm{ch}} - \frac{g_0^4}{L}f_N(d) + O(g_0^5/L)$) | `thm:binding` (lines 279–289), §§VIII–IX, App. E–F | Proposition 1, Theorem 3, Lemmas 17–18 | Complete at fixed $N \ge 2$ (unconditional on $\Delta_N^{(1)} > 0$). Note: `anc/appE_lemmas11_12_cut_example.py` is only a 6-variable algebraic illustration, not a proof of Lemmas 11–12 | **New finding (Theorem 1):** Misumi's uniform-in-$d$ 19-channel spectral-gap lower bound eq. (143), $\gamma_N\min\{8s_N+12s_N^2, 5-\sqrt{20}, 11/3, 4\}$, collapses as $\Theta(N^{-2})$ at $d = 0$, and we prove this collapse is **asymptotically sharp** ($\lambda_2(N,0) = \frac{\sqrt{\pi}}{4N^2}(1+O(N^{-2}))$). Combining `#6909`'s all-$N$ proof of $\Delta_N^{(1)} > 0$ with **Theorem 1(2)** shows that in the physical $d \to +\infty$ regime the true spectral gap is lifted to an **$N$-uniform** $O(1)$ value $\lambda_2(N,+\infty) = \gamma_N(6-8s_N+8s_N^2) \in (0.07755, \frac{3}{4\pi^{3/2}})$ ($> 1243\times$ larger than eq. (143) at $N=64$). **Theorem 1(3)** also makes Lemma 18(3)'s residue derivative lower bound explicit and $N,d$-uniform ($> 2/25$). |
| **Theorem 5** (Neutral gap $m_{\mathrm{n}} = m_{\mathrm{gl}}$, dispersion curvature $\frac{1}{2\sinh\omega_0} + O(g_0)$, and App. H excited states) | `thm:dispersion` (lines 290–294), §IX.C–D, App. H | Theorem 4, Lemma 18, App. F.4 | Complete at fixed $N \ge 2$ | Momentum continuation window $|P| < c g_0^2$ in lattice units corresponds to physical momentum $|P_{\mathrm{phys}}| = |P|/a < c N g_0^2 / L$, shrinking rapidly once $g_0 \le g_*(N)$. For the four Appendix H excited same-sign bound states $b_{\mathrm{ex}}(N) = 16\gamma_N^2 s_N^4$, **Theorem 2(1)** proves $R_{\mathrm{ex}}(N) = b_{\mathrm{ex}}(N)/f_N(+\infty) \le 1/25$ strictly decreasing with exact leading law $\frac{\pi^8}{576 N^8}$. |

**Independent Table I verification:** Using pure exact-rational interval arithmetic (`verify_certificate.py`, Suite 4), we independently verified all seven printed 8-digit values of $f_N(+\infty)$ in Misumi's Table I ($N \in \{2, 3, 4, 6, 8, 12, 16\}$) to within $\pm \frac{1}{2} \times 10^{-8}$.

---

## Part II — New Self-Contained Mathematical Theorems

Throughout, for integer $N \ge 2$ and $N_c \ge 2$, set
$$s_N := \sin^2\!\left(\frac{\pi}{2N}\right) \in \left(0, \tfrac{1}{2}\right], \qquad \omega_0(N) := 2\operatorname{arsinh}(\sqrt{s_N}), \qquad \sinh\omega_0(N) = 2\sqrt{s_N(1+s_N)}, \qquad \gamma_N := \frac{1}{8\big(N\sinh\omega_0(N)\big)^{3/2}}.$$
Note that $s_2 = \frac{1}{2}$, $s_3 = \frac{1}{4}$, and $s_N$ is strictly decreasing in $N$.

---

### Lemma A (Strict Monotonicity of $N\sinh\omega_0(N_c, N)$ for All $N_c \ge 2, N \ge 2$)

Let $g(\theta) := \frac{\sin\theta\sqrt{1+\sin^2\theta}}{\theta}$ for $\theta \in (0, \frac{\pi}{4}]$. Then $g$ is strictly increasing on $(0, \frac{\pi}{4}]$. Consequently, for every $N_c \ge 2$, $N \sinh\omega_0(N_c, N) = \frac{2\pi}{N_c} g\big(\frac{\pi}{N_c N}\big)$ is strictly decreasing in $N \ge 2$ with limit $\frac{2\pi}{N_c}$, and $\gamma_N^{(N_c)} := [8(N\sinh\omega_0(N_c,N))^{3/2}]^{-1}$ is strictly increasing in $N \ge 2$ with limit $\frac{N_c^{3/2}}{8(2\pi)^{3/2}}$.

**Proof.** On $(0, \frac{\pi}{4}]$,
$$\frac{g'(\theta)}{g(\theta)} = \frac{\cos\theta(1+2\sin^2\theta)}{\sin\theta(1+\sin^2\theta)} - \frac{1}{\theta} = \frac{\phi(\theta)}{\theta\sin\theta(1+\sin^2\theta)},$$
where $\phi(\theta) := \theta\cos\theta(1+2\sin^2\theta) - \sin\theta(1+\sin^2\theta)$. Direct differentiation gives
$$\phi'(\theta) = \sin\theta\big[3\theta\cos(2\theta) - \tfrac{1}{2}\sin(2\theta)\big] = \tfrac{1}{2}\sin\theta\cos(2\theta)\big[6\theta - \tan(2\theta)\big].$$
On $(0, \frac{\pi}{4})$, $u \mapsto \frac{\tan u}{u}$ is strictly increasing from $1$ to $+\infty$, so $6\theta - \tan(2\theta) = 2\theta\big(3 - \frac{\tan(2\theta)}{2\theta}\big)$ has a unique zero $\theta_0 \in (0, \frac{\pi}{4})$, being positive on $(0, \theta_0)$ and negative on $(\theta_0, \frac{\pi}{4})$. Hence $\phi$ is strictly increasing on $[0, \theta_0]$ and strictly decreasing on $[\theta_0, \frac{\pi}{4}]$. Since $\phi(0) = 0$ and
$$\phi\!\left(\frac{\pi}{4}\right) = \frac{\pi}{4}\cdot\frac{\sqrt{2}}{2}\cdot 2 - \frac{\sqrt{2}}{2}\cdot\frac{3}{2} = \frac{\sqrt{2}}{4}(\pi - 3) > 0,$$
we have $\phi(\theta) > 0$ for every $\theta \in (0, \frac{\pi}{4}]$. Thus $g'(\theta) > 0$ on $(0, \frac{\pi}{4}]$. For $N_c \ge 2$ and $N \ge 2$, $\frac{\pi}{N_c N} \in (0, \frac{\pi}{4}]$ is strictly decreasing in $N$, proving all claims. $\square$

---

### Theorem 1 (Sharp $d$-Resolved 20-Channel Spectral Gap, $d=0$ vs $d\to+\infty$ Dichotomy, and Uniform Residue Bound)

Let $M^{\mathrm{full}}(b, d) = D_d(b)^{-1} + \gamma_N \mathcal{M}^{\mathrm{full}}$ be the $20 \times 20$ leading threshold matrix of Misumi (`arXiv:2612.00849v1`, eqs. (139)–(143), Lemma 18) evaluated at the unique ground-state glueball root $b = f_N(d) > 0$, and let $\lambda_2(N, d) > 0$ denote its exact second-smallest eigenvalue.

1. **Exact $d = 0$ spectral gap, $N = 2$ vs $N \ge 3$ crossover, and $\Theta(N^{-2})$ collapse:**
   At $d = 0$, the five distinct competing eigenvalue branches of $M^{\mathrm{full}}(f_N(0), 0)$ are:
   $$e_{\mathrm{sym2}} = 2\gamma_N\sqrt{64 s_N^2 + 4}, \qquad e_{\mathrm{mix}} = \gamma_N\big(8 s_N + 12 s_N^2 + \sqrt{64 s_N^2 + 4} - 2\big),$$
   $$e_{\mathrm{same},0} = \gamma_N\big(6 + 8 s_N^2 + \sqrt{64 s_N^2 + 4}\big), \qquad e_{\mathrm{anti},0} = \gamma_N\big(12 + 8 s_N^2\big)$$
   (plus the larger flux-antisymmetric eigenvalue). For $N = 2$ ($s_2 = \frac{1}{2}$), $\lambda_2(2, 0) = e_{\mathrm{sym2}}(2) = 4\sqrt{5}\,\gamma_2 < e_{\mathrm{mix}}(2)$. For **every** integer $N \ge 3$ ($0 < s_N \le \frac{1}{4}$),
   $$\lambda_2(N, 0) = e_{\mathrm{mix}}(N) = \gamma_N\big(8 s_N + 12 s_N^2 + \sqrt{64 s_N^2 + 4} - 2\big),$$
   which is strictly decreasing in $N$ and satisfies the exact asymptotic collapse
   $$\lim_{N \to \infty} N^2 \lambda_2(N, 0) = \frac{\sqrt{\pi}}{4} \approx 0.443113.$$
   In particular, Misumi's uniform-in-$d$ lower bound eq. (143) is **asymptotically sharp in its $N^{-2}$ scaling** at $d = 0$.

2. **Exact $d \to +\infty$ $N$-uniform spectral gap lifting (physical regime $\Delta_N^{(1)} > 0$):**
   As $d \to +\infty$, all 14 channels containing a vector torelon diverge as $\sqrt{d}$ or $\sqrt{2d}$, leaving five finite competing eigenvalues in the $(\mathrm{S},\mathrm{S})$ sector: four degenerate same-sign nonzero-compact-momentum eigenvalues $e_{\mathrm{same},\infty} = \gamma_N(6 - 8 s_N + 8 s_N^2)$ and one flux-antisymmetric eigenvalue $e_{\mathrm{anti},\infty} = \gamma_N(12 - 16 s_N + 8 s_N^2)$. For **every** $N \ge 2$,
   $$\lambda_2(N, +\infty) = \gamma_N\big(6 - 8 s_N + 8 s_N^2\big) < e_{\mathrm{anti},\infty}(N),$$
   and $N \mapsto \lambda_2(N, +\infty)$ is **strictly increasing** for all $N \ge 2$, satisfying the sharp $N$-uniform two-sided bound
   $$\frac{77}{1000} < \frac{1}{4\cdot 3^{3/4}\sqrt{2}} = \lambda_2(2, +\infty) \le \lambda_2(N, +\infty) < \lim_{M\to\infty}\lambda_2(M, +\infty) = \frac{3}{4\pi^{3/2}} < \frac{135}{1000}.$$
   Already at $N = 64$, $\lambda_2(64, +\infty) / \lambda_{\mathrm{eq.143}}(64) > 1243$.

3. **Explicit $N$-uniform and $d$-uniform Lemma 18(3) residue derivative lower bound:**
   For every $N \ge 2$ and every $d \in \mathbb{R}$, the normalized null vector $v_*$ of $M_+(f_N(d), d)$ has lighter-channel weight $|v_L|^2 \ge \frac{144}{2953} > \frac{1}{21}$, and
   $$v_*^\top (\partial_b M_+)(f_N(d), d) v_* \ge \frac{1152\,\pi^{3/2}}{79731} > \frac{2}{25},$$
   with exact physical-regime limit $\lim_{N\to\infty}\lim_{d\to+\infty} v_*^\top (\partial_b M_+)(f_N(d), d) v_* = \frac{2\pi^{3/2}}{3}$.

**Proof.**
*(1)* At $d = 0$, $\sqrt{f_N(0)} = \gamma_N(6 + 12 s_N^2 + \sqrt{64 s_N^2 + 4})$ (Misumi eq. (16)). Subtracting the smaller eigenvalue of the attractive block gives $e_{\mathrm{sym2}} = 2\gamma_N\sqrt{64 s_N^2 + 4}$. The mixed-polarization $(\mathrm{V},\mathrm{S})$/$(\mathrm{S},\mathrm{V})$ tree block has smallest eigenvalue $-8(1-s_N)$, giving $e_{\mathrm{mix}} = \sqrt{f_N(0)} - 8\gamma_N(1-s_N) = \gamma_N(8s_N + 12s_N^2 + \sqrt{64s_N^2+4} - 2)$. The same-sign tree block has smallest eigenvalue $-4s_N^2$, giving $e_{\mathrm{same},0} = \gamma_N(6 + 8s_N^2 + \sqrt{64s_N^2+4})$. The flux-antisymmetric $(\mathrm{V},\mathrm{V}),(\mathrm{S},\mathrm{S})$ tree block is positive definite with eigenvalues $6 - 4s_N^2 \pm \sqrt{64s_N^2+4}$, so its smallest threshold eigenvalue is $\sqrt{f_N(0)} + \gamma_N(6 - 4s_N^2 - \sqrt{64s_N^2+4}) = \gamma_N(12 + 8s_N^2) = e_{\mathrm{anti},0}$.

Comparing $e_{\mathrm{mix}}$ with $e_{\mathrm{same},0}$ and $e_{\mathrm{anti},0}$ on $s \in (0, \frac{1}{2}]$:
$$\frac{e_{\mathrm{same},0} - e_{\mathrm{mix}}}{\gamma_N} = 4(2 - 2s - s^2) \ge 3 > 0, \qquad \frac{e_{\mathrm{anti},0} - e_{\mathrm{mix}}}{\gamma_N} = 14 - 8s - 4s^2 - \sqrt{64s^2+4} \ge 9 - 2\sqrt{5} > 0.$$
Comparing $e_{\mathrm{sym2}}$ with $e_{\mathrm{mix}}$:
$$\frac{e_{\mathrm{sym2}} - e_{\mathrm{mix}}}{\gamma_N} = \sqrt{64s^2+4} - (12s^2 + 8s - 2).$$
Using the exact polynomial identity
$$(12s^2 + 8s - 2)^2 - (64s^2 + 4) = 16s(9s^3 + 12s^2 - 3s - 2) =: 16s P(s),$$
at $N = 2$ ($s = \frac{1}{2}$), $12s^2 + 8s - 2 = 5 > 0$ and $P(\frac{1}{2}) = \frac{5}{8} > 0$, so $e_{\mathrm{sym2}}(2) < e_{\mathrm{mix}}(2)$. For every $N \ge 3$, $0 < s_N \le \frac{1}{4}$, where $P(s) \le 9(\frac{1}{64}) + 12(\frac{1}{16}) - 2 = -\frac{71}{64} < 0$; hence either $12s^2+8s-2 \le 0$ or $(12s^2+8s-2)^2 < 64s^2+4$, so $e_{\mathrm{mix}}(N) < e_{\mathrm{sym2}}(N)$ for all $N \ge 3$. Since $s_N = \frac{\pi^2}{4N^2} + O(N^{-4})$, $\sqrt{64s_N^2+4} - 2 = 16 s_N^2 + O(s_N^4)$, and $\gamma_N = \frac{1}{8\pi^{3/2}}(1 + O(N^{-2}))$, we get $N^2 \lambda_2(N,0) = \frac{1}{8\pi^{3/2}} \cdot 2\pi^2 + O(N^{-2}) = \frac{\sqrt{\pi}}{4} + O(N^{-2})$.

*(2)* As $d \to +\infty$, $\sqrt{f_N(d)} \to \gamma_N(6 - 8s_N + 12s_N^2)$. In the $(\mathrm{S},\mathrm{S})$ sector, the same-sign tree eigenvalue is $-4s_N^2$, giving $e_{\mathrm{same},\infty} = \gamma_N(6 - 8s_N + 8s_N^2)$, while the flux-antisymmetric $(\mathrm{S},\mathrm{S})$ diagonal tree entry is $6 - 8s_N - 4s_N^2$, giving $e_{\mathrm{anti},\infty} = \gamma_N(12 - 16s_N + 8s_N^2)$. Their difference is $\gamma_N(6 - 8s_N) \ge 2\gamma_N > 0$ for all $s_N \in (0, \frac{1}{2}]$. On $(0, \frac{1}{2}]$, $s \mapsto 6 - 8s(1-s)$ is strictly decreasing, so $6 - 8s_N + 8s_N^2$ is strictly increasing in $N$; by Lemma A, $\gamma_N$ is also strictly increasing in $N$. Hence $\lambda_2(N, +\infty)$ is strictly increasing in $N \ge 2$, with minimum $\lambda_2(2, +\infty) = 4\gamma_2 = \frac{1}{4\cdot 3^{3/4}\sqrt{2}}$ and limit $6\gamma_\infty = \frac{3}{4\pi^{3/2}}$.

*(3)* On $(0, \frac{1}{2}]$, $\lambda_{\max}(s) = 6 + 12s^2 + \sqrt{64s^2+4} \le 9 + 2\sqrt{5} < \frac{27}{2}$ (since $20 < \frac{81}{4}$), while $C(s) = 6 - 8s + 12s^2 = \frac{14}{3} + 12(s - \frac{1}{3})^2 \ge \frac{14}{3}$. By Misumi's null-vector inequality in Lemma 18,
$$|v_L|^2 \ge \frac{1}{1 + (\lambda_{\max}(s_N) - C(s_N))^2/4} \ge \frac{1}{1 + (\frac{53}{12})^2} = \frac{144}{2953}.$$
Since $\sqrt{f_N(d)} \le \gamma_N \lambda_{\max}(s_N) < \gamma_\infty \cdot \frac{27}{2} = \frac{27}{16\pi^{3/2}}$, we obtain
$$v_*^\top (\partial_b M_+)(f_N(d), d) v_* \ge \frac{|v_L|^2}{2\sqrt{f_N(d)}} > \frac{144}{2953} \cdot \frac{8\pi^{3/2}}{27} = \frac{1152\,\pi^{3/2}}{79731} > \frac{2}{25}. \qquad \square$$

---

### Theorem 2 (Exact All-$N$ Excited Bound-State Hierarchy & Lattice Lorentz-Breaking Dispersion Ratio)

1. **Excited nonzero-compact-momentum bound-state ratio (Misumi Appendix H):**
   For every integer $N \ge 2$, the ratio of the four Appendix H same-sign excited bound states $b_{\mathrm{ex}}(N) = 16\gamma_N^2 s_N^4$ to the ground-state glueball binding coefficient $f_N(+\infty) = \gamma_N^2(6 - 8s_N + 12s_N^2)^2$ is
   $$R_{\mathrm{ex}}(N) := \frac{b_{\mathrm{ex}}(N)}{f_N(+\infty)} = \left(\frac{2 s_N^2}{3 - 4 s_N + 6 s_N^2}\right)^2.$$
   $R_{\mathrm{ex}}(N)$ is strictly decreasing for all $N \ge 2$, attains its sharp global maximum $R_{\mathrm{ex}}(2) = \frac{1}{25}$, and obeys the exact asymptotics
   $$N^8 R_{\mathrm{ex}}(N) = \frac{\pi^8}{576}\!\left(1 + \frac{\pi^2}{3 N^2} + O(N^{-4})\right) \downarrow \frac{\pi^8}{576}, \qquad N^8 b_{\mathrm{ex}}(N) = \frac{\pi^5}{1024}\!\left(1 - \frac{5\pi^2}{6 N^2} + O(N^{-4})\right) \uparrow \frac{\pi^5}{1024}.$$

2. **Exact two-sided algebraic bounds for the lattice kinetic-to-rest mass ratio (Misumi Theorems 3 & 5):**
   For every integer $N \ge 2$, the free-limit kinetic-to-rest mass ratio $\kappa(N) := \frac{\sinh\omega_0(N)}{\omega_0(N)} = \frac{\sqrt{s_N(1+s_N)}}{\operatorname{arsinh}(\sqrt{s_N})}$ is strictly decreasing in $N$, satisfies $1 < \kappa(N) \le \kappa(2) = \frac{\sqrt{3}}{2\operatorname{arsinh}(1/\sqrt{2})} \in (1.31519, 1.31520)$, and obeys the exact two-sided algebraic inequality
   $$1 + \frac{2}{3} s_N - \frac{4}{45} s_N^2 < \kappa(N) < 1 + \frac{2}{3} s_N \qquad (\forall N \ge 2),$$
   yielding $\kappa(N) - 1 = \frac{\pi^2}{6 N^2} + O(N^{-4})$.

**Proof.**
*(1)* Write $q(s) := \frac{2 s^2}{3 - 4s + 6s^2}$ on $(0, \frac{1}{2}]$. Its derivative is $q'(s) = \frac{4s(3 - 2s)}{(3 - 4s + 6s^2)^2} > 0$, so $q(s)$ is strictly increasing on $(0, \frac{1}{2}]$; since $s_N$ is strictly decreasing in $N$, $R_{\mathrm{ex}}(N) = q(s_N)^2$ is strictly decreasing in $N \ge 2$, with $R_{\mathrm{ex}}(2) = q(\frac{1}{2})^2 = (\frac{1/2}{5/2})^2 = \frac{1}{25}$. Expanding $s_N = \frac{\pi^2}{4N^2}(1 - \frac{\pi^2}{12N^2} + O(N^{-4}))$ gives $s_N^4 = \frac{\pi^8}{256 N^8}(1 - \frac{\pi^2}{3N^2} + O(N^{-4}))$, $(1 - \frac{4}{3}s_N + 2s_N^2)^{-2} = 1 + \frac{2\pi^2}{3N^2} + O(N^{-4})$, and $\gamma_N^2 = \frac{1}{64\pi^3}(1 - \frac{\pi^2}{2N^2} + O(N^{-4}))$, giving both asymptotics immediately.

*(2)* Let $u = \sqrt{s} \in (0, \frac{1}{\sqrt{2}}]$. Define
$$h_{\mathrm{hi}}(u) := \operatorname{arsinh}(u) - \frac{u\sqrt{1+u^2}}{1 + \frac{2}{3}u^2}, \qquad h_{\mathrm{lo}}(u) := \frac{u\sqrt{1+u^2}}{1 + \frac{2}{3}u^2 - \frac{4}{45}u^4} - \operatorname{arsinh}(u).$$
Both vanish at $u = 0$. Direct differentiation yields the exact rational identities (independently checked coefficient-by-coefficient in `verify_certificate.py`):
$$h_{\mathrm{hi}}'(u) = \frac{\frac{4}{9} u^4}{\sqrt{1+u^2}\,(1 + \frac{2}{3}u^2)^2} > 0, \qquad h_{\mathrm{lo}}'(u) = \frac{\frac{8}{27} u^6 \big(1 - \frac{2}{75} u^2\big)}{\sqrt{1+u^2}\,\big(1 + \frac{2}{3}u^2 - \frac{4}{45}u^4\big)^2} > 0$$
for all $u \in (0, \frac{1}{\sqrt{2}}]$ (indeed $1 - \frac{2}{75} u^2 \ge \frac{74}{75} > 0$). Integrating from $0$ to $u = \sqrt{s_N}$ yields $h_{\mathrm{hi}}(u) > 0$ and $h_{\mathrm{lo}}(u) > 0$, which rearrange to $1 + \frac{2}{3} s_N - \frac{4}{45} s_N^2 < \kappa(N) < 1 + \frac{2}{3} s_N$. Finally, $\frac{d}{du}\frac{u\sqrt{1+u^2}}{\operatorname{arsinh} u} = \frac{(1+2u^2)\operatorname{arsinh} u - u\sqrt{1+u^2}}{\sqrt{1+u^2}\,(\operatorname{arsinh} u)^2} > 0$ since $(1+2u^2)\operatorname{arsinh} u > (1+2u^2)\frac{u\sqrt{1+u^2}}{1+\frac{2}{3}u^2} > u\sqrt{1+u^2}$, so $\kappa(N)$ is strictly decreasing in $N$. $\square$

---

### Theorem 3 (All-$N_c$ Free Spectrum, 5-Line Strict-Jensen Proof of the Sharp $SU(3)$ $\mathbb{Z}_3$ Area-Law Bound, and Fixed-$L$ Super-Exponential Collapse)

Consider pure $SU(N_c)$ ($N_c \ge 2$) Wilson lattice gauge theory on $\Lambda_2 \times T_N^2$ ($\Lambda_2 \subset \mathbb{Z}^2$ an open base rectangle, $T_N^2 = (\mathbb{Z}/N\mathbb{Z})^2$, $N \ge 2$) with minimal 't Hooft flux $n_{34} = 1 \pmod{N_c}$ and action $S_W(U) = \frac{\beta}{N_c} \sum_p \operatorname{Re}\operatorname{Tr}(\mathbf{1}_{N_c} - U_p)$, $\beta = \frac{2N_c}{g_0^2}$.

1. **All-$N_c$, all-$N$ free spectrum:**
   The $SU(N_c)$ clock-and-shift twist eaters $P, Q \in SU(N_c)$ ($PQ = e^{2\pi i/N_c} QP$) decompose $\mathfrak{su}(N_c)$ into $N_c^2 - 1$ twisted momentum sectors $(m_3, m_4) \in (\mathbb{Z}/N_c\mathbb{Z})^2 \setminus \{(0,0)\}$ with compact momenta $k_\mu = \frac{2\pi}{N}(n_\mu + \frac{m_\mu}{N_c})$, eliminating all zero modes and producing the exact free mass gap $\omega_0(N_c, N) = 2\operatorname{arsinh}(\sin\frac{\pi}{N_c N})$, attained with **exact multiplicity $8$** ($4$ minimal momenta $(\pm\frac{2\pi}{N_c N}, 0), (0, \pm\frac{2\pi}{N_c N}) \times 2$ physical polarizations) for every $N_c \ge 2, N \ge 2$.

2. **Complex $\mathbb{Z}_3$ maximization lemma & unconditional $SU(3)$ area-law bound:**
   Let $\omega = e^{2\pi i/3}$. For every $R > 0$ and every $z \in \mathbb{C}$ with $|z| \le R$,
   $$\frac{\left|\sum_{k=0}^2 \omega^k e^{\operatorname{Re}(\omega^k z)}\right|}{\sum_{k=0}^2 e^{\operatorname{Re}(\omega^k z)}} \le \frac{1 - e^{-3R/2}}{1 + 2 e^{-3R/2}},$$
   with equality iff $z = R\omega^m$ ($m \in \{0,1,2\}$). Consequently, for $SU(3)$ ($N_c = 3$, $\beta = 6/g_0^2$) and any simple closed base contour $C \subset \Lambda_2$ enclosing $A(C)$ base plaquettes at fixed compact site $\mathbf{y}$,
   $$\left|\left\langle \frac{1}{3}\operatorname{Tr} U(C)\right\rangle\right| \le \left(\frac{1 - e^{-\frac{3}{2}\beta N^2}}{1 + 2 e^{-\frac{3}{2}\beta N^2}}\right)^{A(C)},$$
   with exact lattice string-tension lower bound $\sigma_{\mathrm{lower}}^{(3)}(\beta, N) = -\log\frac{1 - e^{-\frac{3}{2}\beta N^2}}{1 + 2 e^{-\frac{3}{2}\beta N^2}} = 3 e^{-9 N^2/g_0^2}(1 + O(e^{-9N^2/g_0^2}))$.

3. **Fixed-$L$ continuum collapse (`YM-R15` / Challenge `#4208`):**
   Along fixed physical torus size $L = aN$ with 4D $SU(N_c)$ one-loop asymptotic freedom $g_0^2(N) = \frac{24\pi^2}{11 N_c \log N}(1 + o(1))$, the physical string-tension lower bound $L^2\sigma_{\mathrm{lower}}^{(N_c)}$ collapses super-exponentially:
   - For $SU(2)$: $L^2\sigma_{\mathrm{lower}}^{(2)} \sim 2N^2 \exp\!\left(-\frac{22}{3\pi^2} N^2 \log N\right) \to 0$;
   - For $SU(3)$: $L^2\sigma_{\mathrm{lower}}^{(3)} \sim 3N^2 \exp\!\left(-\frac{99}{8\pi^2} N^2 \log N\right) \to 0$ (collapse exponent ratio $\frac{99/8}{22/3} = \frac{27}{16} > 1$);
   - For general $SU(N_c)$ ($N_c \ge 2$): the $\mathbb{Z}_{N_c}$ center-phase bound at $z_p = \beta N^2$ yields leading exponent $\frac{11 N_c^2}{12\pi^2}(1 - \cos\frac{2\pi}{N_c}) N^2\log N \to \frac{11}{6} N^2\log N$ as $N_c \to \infty$.

**Proof of (2).** Write $z = r e^{i\theta}$ with $0 \le r \le R$, $a_k := r\cos\phi_k$, $\phi_k := \theta + \frac{2\pi k}{3}$, and $p_k := e^{a_k} > 0$ ($k = 0,1,2$). Since $a_0 + a_1 + a_2 = 0$, we have $p_0 p_1 p_2 = 1$, so $Q(\theta) := \sum_{k=0}^2 e^{-a_k} = p_0 p_1 + p_1 p_2 + p_2 p_0$. Let $S(\theta) := \sum_{k=0}^2 e^{a_k}$. Direct expansion gives the exact algebraic identity
$$1 - \left|\frac{p_0 + \omega p_1 + \omega^2 p_2}{p_0 + p_1 + p_2}\right|^2 = 1 - \frac{p_0^2 + p_1^2 + p_2^2 - Q(\theta)}{S(\theta)^2} = \frac{3 Q(\theta)}{S(\theta)^2}.$$
By $D_3$ symmetry ($\theta \mapsto \theta + \frac{2\pi}{3}$ and $\theta \mapsto -\theta$), it suffices to consider $\theta \in (0, \frac{\pi}{3})$, where $a_0 > a_2 > a_1$. Set $\alpha := \sin\theta > 0$ and $\beta := \sin(\frac{\pi}{3} - \theta) = \sin(\theta + \frac{2\pi}{3}) > 0$. Since $\sum_{k=0}^2 \sin\phi_k = 0$, we have $-\sin(\theta - \frac{2\pi}{3}) = \alpha + \beta$; and since $\sum_{k=0}^2 \sin\phi_k\cos\phi_k = \frac{1}{2}\sum_{k=0}^2 \sin(2\phi_k) = 0$, we have $\frac{\alpha a_0 + \beta a_1}{\alpha + \beta} = a_2$. Therefore, by **strict Jensen's inequality** for the strictly convex function $t \mapsto e^t$,
$$-\frac{S'(\theta)}{r} = \alpha e^{a_0} + \beta e^{a_1} - (\alpha + \beta) e^{a_2} = (\alpha + \beta)\!\left(\frac{\alpha}{\alpha+\beta} e^{a_0} + \frac{\beta}{\alpha+\beta} e^{a_1} - e^{\frac{\alpha a_0 + \beta a_1}{\alpha+\beta}}\right) > 0.$$
Hence $S(\theta)$ is strictly decreasing on $[0, \frac{\pi}{3}]$, so $S(\theta) \le S(0)$. Moreover, $-\cos(\theta + \frac{2\pi k}{3}) = \cos((\frac{\pi}{3}-\theta) + \frac{2\pi(2-k)}{3})$, whence $Q(\theta) = S(\frac{\pi}{3} - \theta) \ge S(\frac{\pi}{3}) = Q(0)$ for all $\theta \in [0, \frac{\pi}{3}]$. Combining both inequalities gives $\frac{3 Q(\theta)}{S(\theta)^2} \ge \frac{3 Q(0)}{S(0)^2} = 1 - \left(\frac{1 - e^{-3r/2}}{1 + 2 e^{-3r/2}}\right)^2$. Since $r \mapsto \frac{1 - e^{-3r/2}}{1 + 2 e^{-3r/2}}$ is strictly increasing on $[0, R]$, the complex maximization lemma follows.

For $SU(3)$ on an open base rectangle $\Lambda_2$, fixing a maximal tree of base edges makes the $\mathbb{Z}_3$ base-plaquette center phases $\eta_p \in \{1, \omega, \omega^2\}$ i.i.d. uniform, with $\prod_{e \in C} \eta_e = \prod_{p \in \operatorname{int}(C)} \eta_p$. Conditioned on the remaining link variables $V$, the $\eta_p$-dependent weight is $\exp(\operatorname{Re}(\eta_p z_p))$ with $z_p = \frac{\beta}{3}\sum_{\mathbf{y} \in T_N^2} \operatorname{Tr} V_p(\mathbf{y})$ satisfying $|z_p| \le \frac{\beta}{3} \cdot 3N^2 = \beta N^2$. Factoring over $p \in \operatorname{int}(C)$, applying the maximization lemma with $R = \beta N^2$, and averaging over $V$ yields the area-law bound. (Note: `rStation` paper 8 (E) independently noted an $SU(3)$ $\mathbb{Z}_3$ center sum; our contribution here is the 5-line strict-Jensen complex maximization proof and the fixed-$L$ continuum collapse comparison with $SU(2)$ and general $SU(N_c)$.) $\square$

---

## Part III — Verification Receipt & Scope Caveats

- **Exact-rational verifier:** `verify_certificate.py` uses `fractions.Fraction` ONLY (zero floats, zero `math`, zero third-party packages; refuses `-O` with exit code `2`). `python3 -I -B verify_certificate.py > check_output.txt` passes all 5 suites and `10/10` negative controls (`NC1`–`NC10`): `ALL_CHECKS_PASSED` in `0.3448s`.
- **Caveats / what remains open:** Nothing in this submission proves an $N$-uniform decompactification / fixed-$L$ continuum limit (`YM-R15`), an all-$N > 40$ analytic proof of $\Delta_N^{(1), SU(3)} > 0$, or a 4D infinite-volume continuum mass gap (`YM-E5`/`YM-E6`).
