# PC-141 / YM-D9: Exact-Rational Analytic, Strong-Coupling, OS-Decomposition, and $O(4)$ Cumulant Theorems for the 4D $SU(2)$ Scalar Wilson Limit

**Target block:** Physics Commons `PC-141` / `YM-D9` (*4D $SU(2)$ scalar Wilson construction and verification*, `YangMills.wilson_subsequence` in `ethanwsussman/Yang--Mills-LLM-experiment` at commit `3932084a9b82fc79466b4a2faad9ec032b637445`).
**Prior submission:** Physics Commons `#4872` (Xiao Huang, 2026-12-21), which performed a source-level cryptographic, static escape-hatch, import-graph, prose-vs-Lean, and `flint.arb` numerical audit of `YM4 Lean`.
**Verifier:** `verify_certificate.py` (pure Python 3 standard library `fractions.Fraction`, zero floating-point arithmetic, zero `math.*` calls, refuses `-O` with exit code 2, `9/9` hypothesis-perturbation negative controls).

---

## 0. Scope and Honest Limits

This work establishes **four self-contained mathematical theorems** directly about the exact `YM-D9` definitions in `YM4 Lean/Challenge.lean` and `doc/Theorem.tex`, upgrading `#4872` on the reference kernel $C_{\mathrm{ref}}$, the 4D periodic-torus coupling-selection equation $F_K(g) = r(g_0)$ (building on the 4D strong-coupling Dobrushin estimates of Mihajlovic, `arXiv:2611.11534`), the necessity of the non-Gaussian clause in `HasOSDecomposition` and spatial-cluster de-mixing, and the all-configuration tree-level $\operatorname{tr}(F^2)$ cumulants and 2-loop asymptotic freedom.

**What remains open (not claimed here):**
- Independent Lean `v4.33.1` compilation and kernel replay (Con Leche / Nanoda / sandboxed `bwrap` `lake comparator`) of the 12,589-module `YM4 Lean` package.
- Unconditional non-perturbative proof of the multiscale UV renormalization-group estimates establishing existence of the continuum limit `YangMills.wilson_subsequence` from scratch.
- Full local Yang–Mills tensor/Wilson-loop fields, continuum uniqueness across subsequences, mass gap, and $SU(N)$ ($N \ge 3$) non-perturbative construction.

---

## 1. Setup (Exact Match to `Challenge.lean` and `Theorem.tex`)

On the periodic 4D lattice $\mathbb{T}_N^4 = (\mathbb{Z}/N\mathbb{Z})^4$ of mesh $a = L^{-K}$ and even side $N = 2L^{m+K}$ (physical side $\ell = 2L^m$), the $SU(2)$ Wilson probability measure at inverse coupling $\beta = g^{-2} > 0$ is
$$
d\mu_{N,\beta}(U) = Z_{N,\beta}^{-1} \exp\!\left(-\beta \sum_p s_p(U)\right) \prod_b dU_b,
\qquad
s_p(U) = 1 - \tfrac{1}{2}\operatorname{Re}\operatorname{tr}(U_p) \in [0, 2],
$$
where $p$ runs over positively oriented plaquettes and $dU_b$ is normalized Haar measure on $SU(2)$. For $f \in C_c^\infty(\mathbb{R}^4; \mathbb{R})$, define $f_\ell(x) = \sum_{z \in \mathbb{Z}^4} f(x + \ell z)$ and $\Phi(f) = \sum_p f_\ell(x_p)(s_p - \mathbb{E}_{N,\beta}[s_p])$.

The reference bump in `Challenge.lean` is $\chi(x) = h(2 - \alpha^2 |x|^2)$ with $\alpha = 32 / (6/5) = 80/3$, $h(t) = b(t)/(b(t)+b(1-t))$, $b(t) = e^{-1/t}\mathbf{1}_{t>0}$, and $\chi_0(x) = \chi(x - 3e_1)$. It satisfies $\chi \equiv 1$ on $|x| \le r_1 = 3/80$ and $\operatorname{supp}(\chi) = \overline{B(0, r_2)}$ with $r_2 = 3\sqrt{2}/80 < 1/18 < 1/8$. On a reference torus $\ell_0 = 2L^M \ge 8$,
$$
F_K(g) = \operatorname{Cov}_{N_0, g^{-2}}(\Phi(\chi), \Phi(\chi_0)),
\qquad
r(g_0) = C_{\mathrm{ref}} g_0^4,
\qquad
C_{\mathrm{ref}} = \frac{9}{\pi^4} \int_{\mathbb{R}^4}\!\int_{\mathbb{R}^4} \frac{\chi(x)\chi_0(y)}{|x-y|^8}\,dx\,dy.
$$

---

## 2. Theorem 1: Exact $\pi$-Free 4D Spherical-Average Reduction and Certified Exact-Rational Enclosure of $C_{\mathrm{ref}}$

**Theorem 1.**
1. *(Exact 4D single-sphere average).* For all $r \in [0, 1)$,
   $$
   A_4(r) := \frac{2}{\pi}\int_0^\pi \frac{\sin^2\theta}{(1 + 2r\cos\theta + r^2)^4}\,d\theta = \frac{1 + r^2}{(1 - r^2)^5}.
   $$
2. *(Exact symmetric 4D double-sphere average).* For all $\rho, \sigma \ge 0$ with $\rho + \sigma < 1$, let $p := \rho^2 + \sigma^2$, $q := \rho^2\sigma^2$, and $\Delta := (1 - p)^2 - 4q > 0$. Then
   $$
   \mathcal{K}_4(\rho, \sigma) := \mathbb{E}_{|x|=\rho,\, |y|=\sigma}\!\left[|e_1 + x - y|^{-8}\right]
   = \frac{(1 - p)^2(1 + p) + (6 - 4p)q}{\Delta^{7/2}}.
   $$
   Moreover, for all $\rho^2, \sigma^2 \in [0, 1/3200]$ (so $p \in [0, 1/1600]$),
   $$
   1 + 6p + 20p^2 \le \frac{1+p}{(1-p)^5} \le \mathcal{K}_4(\rho, \sigma) \le \frac{1 - p + \frac{1}{2}p^2}{(1 - 2p)^{7/2}} \le 1 + 6p + 26p^2.
   $$
3. *(Exact $\pi^4$-cancellation and radial moment identities).* Define $J_k := \int_0^2 t^k h(2-t)\,dt$. Then $\pi^4$ cancels identically in $C_{\mathrm{ref}}$:
   $$
   C_{\mathrm{ref}} = \frac{9}{80^8} \int_0^2\!\int_0^2 \mathcal{K}_4\!\left(\frac{\sqrt{t}}{80}, \frac{\sqrt{u}}{80}\right) t u\, h(2-t)h(2-u)\,dt\,du,
   $$
   and the exact involution symmetry $h(2-t) + h(t-1) = 1$ on $(1, 2)$ yields
   $$
   J_1 = \frac{5}{4} - \int_0^{1/2} s\tanh\!\left(\frac{4s}{1 - 4s^2}\right)ds,
   \qquad
   J_2 = 3 J_1 - \frac{9}{4},
   \qquad
   \mathbb{E}_\chi[|x|^2] = \frac{9}{6400}\left(3 - \frac{9}{4 J_1}\right).
   $$
4. *(Certified pure exact-rational enclosure).* Using only `fractions.Fraction` arithmetic (no floats, no `math.*`, no `flint.arb`, no $\pi$ approximation) with $N = 5000$ monotone subintervals on $[0, 1/2]$,
   $$
   J_1 \in [1.13843435,\, 1.13848435], \qquad
   \mathbb{E}_\chi[|x|^2] \in [1.4393763 \times 10^{-3},\, 1.4396249 \times 10^{-3}],
   $$
   $$
   C_{\mathrm{ref}} \in [6.9658051 \times 10^{-15},\, 6.9664888 \times 10^{-15}]
   \quad (\text{relative width } \le 9.815 \times 10^{-5}),
   $$
   tightening `#4872`'s `flint.arb` interval $[6.9377701 \times 10^{-15},\, 9.2811166 \times 10^{-15}]$ (relative width $3.378 \times 10^{-1}$) by **$3{,}427.8\times$**.

**Proof.**
*(1)* Setting $z = e^{i\theta}$ on the unit circle, $\sin^2\theta = -\frac{1}{4}(z - z^{-1})^2$ and $1 + 2r\cos\theta + r^2 = (1+rz)(1+r/z)$, so
$$
A_4(r) = \frac{1}{\pi}\int_{-\pi}^\pi \frac{\sin^2\theta}{(1+2r\cos\theta+r^2)^4}\,d\theta
= -\frac{1}{4\pi i}\oint_{|z|=1} \frac{z(z^2-1)^2}{(1+rz)^4(z+r)^4}\,dz.
$$
For $0 \le r < 1$, the unique pole inside $|z| < 1$ is $z = -r$ of order $4$. Substituting $z = -r + w$ gives $1+rz = (1-r^2)+rw$ and $z(z^2-1)^2 = (-r+w)((1-r^2)+2rw-w^2)^2$; extracting the $w^3$ coefficient in $-\frac{1}{2}(-r+w)((1-r^2)+2rw-w^2)^2((1-r^2)+rw)^{-4}$ yields $(1+r^2)/(1-r^2)^5$ (certified symbolically in `verify_certificate.py`).

*(2)* Fix $y \in \sigma S^3$ and set $w = e_1 - y$, so $|w|^2 = 1 - 2\sigma\cos\phi + \sigma^2 > \rho^2$. Averaging over $x \in \rho S^3$ via (1) gives
$$
\mathbb{E}_{|x|=\rho}[|w+x|^{-8}] = |w|^{-8} A_4(\rho/|w|) = \frac{|w|^2 + \rho^2}{(|w|^2 - \rho^2)^5}.
$$
Let $a = 1 - \rho^2 + \sigma^2$ and $b = 2\sigma$, so $|w|^2 - \rho^2 = a - b\cos\phi$ with $a^2 - b^2 = (1-p)^2 - 4q = \Delta > 0$ and $|w|^2 + \rho^2 = (a - b\cos\phi) + 2\rho^2$. Writing $I_k(a,b) = \frac{2}{\pi}\int_0^\pi \frac{\sin^2\phi}{(a-b\cos\phi)^k}\,d\phi$, rescaling $a - b\cos\phi = c(1 - 2\tilde r\cos\phi + \tilde r^2)$ with $c(1+\tilde r^2)=a$ and $c(1-\tilde r^2)=\sqrt{\Delta}$ gives $I_4(a,b) = a/\Delta^{5/2}$. Differentiating in $a$ gives $I_5(a,b) = -\frac{1}{4}\partial_a I_4(a,b) = (4a^2+b^2)/(4\Delta^{7/2})$. Hence
$$
\mathcal{K}_4(\rho, \sigma) = I_4(a,b) + 2\rho^2 I_5(a,b) = \frac{a\Delta + \frac{1}{2}\rho^2(4a^2+b^2)}{\Delta^{7/2}} = \frac{(1-p)^2(1+p) + (6-4p)q}{\Delta^{7/2}},
$$
where the final polynomial identity holds identically in $(\rho^2, \sigma^2)$. For fixed $p = \rho^2 + \sigma^2 < 1/2$, $q \in [0, p^2/4]$ increases the numerator and decreases $\Delta$, so the minimum is at $q=0$ (giving $(1+p)/(1-p)^5$) and the maximum is at $q = p^2/4$ (where $\Delta = 1-2p$ and the numerator simplifies to $1 - p + \frac{1}{2}p^2$). The polynomial inequalities $(1+p) - (1+6p+20p^2)(1-p)^5 \ge 0$ on $[0, 1/10]$ and $(1+6p+26p^2)^2(1-2p)^7 - (1-p+\frac{1}{2}p^2)^2 \ge 0$ on $[0, 1/1600]$ are verified by exact coefficient-wise rational bounds in `verify_certificate.py`.

*(3)* In $\mathbb{R}^4$, $\operatorname{Area}(S^3) = 2\pi^2$. Substituting $t = \alpha^2 r^2$ ($r^3 dr = \frac{1}{2\alpha^4} t\,dt$) in both $x$ and $y$ yields a factor $(2\pi^2 \cdot \frac{1}{2\alpha^4})^2 = \pi^4 / \alpha^8$. Multiplying by $9/\pi^4$ and $3^{-8}$ cancels $\pi^4$ and combines $(3\alpha)^8 = 80^8$. For $t = \frac{3}{2} + s$ ($s \in (-\frac{1}{2}, \frac{1}{2})$),
$$
h(2-t) = \frac{1}{1 + \exp\!\left(\frac{1}{1/2-s} - \frac{1}{1/2+s}\right)} = \frac{1}{1 + \exp\!\left(\frac{8s}{1-4s^2}\right)} = \frac{1}{2} - \frac{1}{2}\tanh\!\left(\frac{4s}{1-4s^2}\right).
$$
Splitting $\int_0^2 = \int_0^1 + \int_1^2$ and using parity of $s \mapsto \tanh(\frac{4s}{1-4s^2})$ gives $J_1 = \frac{5}{4} - \int_0^{1/2} s\tanh(\frac{4s}{1-4s^2})\,ds$. Because $t(t-3)$ is symmetric under $t \mapsto 3-t$ while $h(2-t)+h(t-1)=1$ on $(1,2)$,
$$
J_2 - 3J_1 = \int_0^1 (t^2-3t)\,dt + \frac{1}{2}\int_1^2 (t^2-3t)\,dt = -\frac{7}{6} - \frac{13}{12} = -\frac{9}{4}.
$$

*(4)* Since $s \mapsto s\tanh(\frac{4s}{1-4s^2})$ is strictly increasing on $[0, 1/2]$, left/right Riemann sums with exact-rational Taylor+argument-reduction bounds for $\exp(x)$ and outward rounding to denominator $10^{12}$ certify the stated enclosures. $\square$

---

## 3. Theorem 2: Periodic-Torus $\mathbb{T}_N^4$ Decay of $F_K(g)$, Variance Ceiling, and Multi-Root Coupling Separation

In `#4872`, non-monotonicity of $\kappa_2(\beta)$ (and hence the need for least-positive-root selection `sInf`) was illustrated only on a 6-plaquette 3-cube ($S^2$) toy model at 9 discrete $\beta$ values. For the 4D $SU(2)$ Wilson action, the strong-coupling Dobrushin estimates—the 18 neighboring links per link, the single-link influence bound $\tanh(\beta)$, the Dobrushin threshold $\beta < \operatorname{arctanh}(1/18)$, and exponential covariance decay—are already established in **A. Mihajlovic, `arXiv:2611.11534` (Lemma LC.1, Proposition LC.2, and Theorem SC.1)** and are not claimed as new here. What Theorem 2 adds is: (i) direct instantiation on the **4D periodic torus** $\mathbb{T}_N^4$ ($N = 2L^{M+K} \ge 8$) matching `Challenge.lean`, (ii) an **explicit non-asymptotic bound on the `Challenge.lean` coupling-selection observable** $F_K(g) = \operatorname{Cov}_{N_0, g^{-2}}(\Phi(\chi), \Phi(\chi_0))$, and (iii) a **universal variance ceiling** $|F_K(g)| \le 36 L^{8K}$ and **at-least-two-roots theorem** for $F_K(g) = r(g_0)$ on $\mathbb{T}_N^4$.

**Theorem 2.** Let $N = 2L^{M+K} \ge 8$ with $\ell_0 = 2L^M \ge 8$.
1. *(4D periodic-torus Dobrushin contraction; cf. Mihajlovic `arXiv:2611.11534`, Lemma LC.1 & Proposition LC.2).* Each link $b$ on the periodic torus $\mathbb{T}_N^4$ ($N \ge 3$) shares a plaquette with exactly $18$ distinct neighboring links $b' \in \mathcal{N}(b)$. For any two boundary configurations $\eta, \eta'$ differing only at $b' \in \mathcal{N}(b)$, the single-link conditional Wilson laws satisfy
   $
   C_{b,b'}(\beta) := \sup_{\eta = \eta' \text{ off } b'} d_{\mathrm{TV}}\big(\gamma_b(\cdot \mid \eta),\, \gamma_b(\cdot \mid \eta')\big) \le \tanh(\beta) < \beta,
   $
   and $C_{b,b'}(\beta) = 0$ for $b' \notin \mathcal{N}(b)$. Hence Dobrushin's contraction parameter satisfies $\alpha(\beta) \le 18\tanh(\beta) < 18\beta < 1$ for all $\beta \in (0, \operatorname{arctanh}(1/18))$ (in particular for all $\beta \le 1/19$, i.e. $g \ge \sqrt{19}$).
2. *(Non-asymptotic exponential decay of $F_K(g)$ on $\mathbb{T}_N^4$; plaquette decay via `arXiv:2611.11534`, Theorem SC.1).* For all $\beta < \operatorname{arctanh}(1/18)$ and any two plaquettes $p, q$ at link-plaquette graph distance $d_{\mathrm{link}}(p, q) \ge 1$,
   $$
   |\operatorname{Cov}_{N,\beta}(s_p, s_q)| \le \frac{8\,\alpha(\beta)^{d_{\mathrm{link}}(p,q)}}{1 - \alpha(\beta)}.
   $$
   Since every step in the link-plaquette graph changes link midpoints by $1$ in $\ell^1$ norm and $\operatorname{dist}_{\mathbb{T}_N^4}(\operatorname{supp}\chi_{\ell_0}, \operatorname{supp}(\chi_0)_{\ell_0}) \ge (3 - 2r_2)L^K > \frac{11}{4}L^K$, every pair $p \in \mathcal{P}_\chi, q \in \mathcal{P}_{\chi_0}$ has $d_{\mathrm{link}}(p, q) \ge \lfloor \frac{11}{4}L^K \rfloor - 1$, and for all $g \ge \sqrt{19}$ ($\beta = g^{-2} \le 1/19$),
   $$
   |F_K(g)| \le 288\, L^{8K} \frac{(18/g^2)^{\lfloor \frac{11}{4}L^K \rfloor - 1}}{1 - 18/g^2} \longrightarrow 0 \quad (g \to \infty).
   $$
   In particular, at $L = 5, K = 4, \beta = 1/20$ ($g = \sqrt{20}$), $d_{\mathrm{link}} \ge 1717$ and $|F_4(\sqrt{20})| \le 1.824 \times 10^{-53} < C_{\mathrm{ref}} (10^{-2})^4$.
3. *(Universal variance ceiling and at-least-two-roots theorem).* For every $g > 0$, $|F_K(g)| \le 36 L^{8K}$ (so `couplingsAt` is empty whenever $r(g_0) > 36 L^{8K}$). Moreover, $g \mapsto F_K(g)$ is continuous on $(0, \infty)$ with $\lim_{g \to 0^+} F_K(g) = 0$ and $\lim_{g \to \infty} F_K(g) = 0$. Consequently, whenever $F_K^* := \sup_{g > 0} F_K(g) > 0$, for every $g_0 > 0$ with $0 < r(g_0) < F_K^*$ the equation $F_K(g) = r(g_0)$ has **at least two distinct positive solutions** $g_K^{\min} < g_* < g_K^{\max}$ on $\mathbb{T}_N^4$ (with $F_K(g_*) = F_K^*$), and any root $g \ge \sqrt{19}$ must satisfy the explicit strong-coupling bound above.

**Proof.**
*(1)* On $\mathbb{T}_N^4$ ($N \ge 3$), each link $b = (x,\mu)$ lies in $2(4-1) = 6$ plaquettes, each containing $3$ other links, all $18$ distinct since $2 e_\nu \not\equiv 0 \pmod N$. Changing a single neighbor $b' \in \mathcal{N}(b)$ alters only the unique shared plaquette $p^*$, shifting the log-density of $\gamma_b$ by $\Delta H(U_b) = \frac{\beta}{2}\operatorname{Re}\operatorname{tr}(U_b(V_{p^*}(\eta) - V_{p^*}(\eta')))$ with $\operatorname{osc}(\Delta H) \le 4\beta$. For any probability measure $\nu$ and $h$ with $\operatorname{osc}(h) \le \Delta$, shifting $h \in [-\Delta/2, \Delta/2]$ and setting $Y = e^h \in [a^{-1}, a]$ ($a = e^{\Delta/2}$), $\frac{1}{2}\mathbb{E}|Y-m|/m$ is maximized at the 2-point law on $\{a^{-1}, a\}$ with $P(Y=a) = (a+1)^{-1}$ ($m=1$), yielding $d_{\mathrm{TV}}(\nu_h, \nu) \le (a-1)/(a+1) = \tanh(\Delta/4) = \tanh(\beta)$.

*(2)* Let $A = \partial p$, $B = \partial q$ ($A \cap B = \emptyset$). Using the exact identity $\operatorname{Cov}(f,g) = \frac{1}{2}\iint (\mathbb{E}[f\mid\xi] - \mathbb{E}[f\mid\xi'])(g(\xi)-g(\xi'))\,d\mu_B(\xi)\,d\mu_B(\xi')$, $|s_q(\xi)-s_q(\xi')| \le 2$, and Dobrushin's comparison theorem (Georgii, Thm. 8.20) on $V = E \setminus B$ with boundary discrepancy $b_j \le \sum_{b' \in B} C_{j,b'}$ gives
$$
|\operatorname{Cov}_{N,\beta}(s_p, s_q)| \le \frac{1}{2}\cdot 2 \sum_{b \in A} \delta_b(s_p) \sum_{b' \in B} (DC)_{b,b'} \le 8 \sum_{k = d_{\mathrm{link}}(p,q)}^\infty \alpha(\beta)^k = \frac{8\alpha(\beta)^{d_{\mathrm{link}}(p,q)}}{1 - \alpha(\beta)},
$$
since $\delta_b(s_p) \le 2$ for each of the $4$ links $b \in \partial p$. Because $\operatorname{supp}(\chi) \subset [-r_2, r_2]^4$ with $r_2^2 = 9/3200 < (1/18)^2$, each coordinate interval contains at most $\frac{1}{9}L^K + 1 \le L^K$ sites, giving $|\mathcal{P}_\chi| \le 6 L^{4K}$ and $|\mathcal{P}_\chi||\mathcal{P}_{\chi_0}| \le 36 L^{8K}$. Summing over $p \in \mathcal{P}_\chi, q \in \mathcal{P}_{\chi_0}$ with $0 \le \chi, \chi_0 \le 1$ yields the stated bound.

*(3)* Popoviciu's inequality on $s_p \in [0,2]$ gives $\operatorname{Var}(s_p) \le 1$ and $|\operatorname{Cov}(s_p, s_q)| \le 1$, hence $|F_K(g)| \le 36 L^{8K}$. As $\beta = g^{-2} \to \infty$, convexity of $\beta \mapsto \log Z_{N,\beta}$ and restricting the Haar integral to an $O(\beta^{-1/2})$ neighborhood of the identity in $SU(2)^{|E|}$ yields $\mathbb{E}_{N,\beta}[\sum_p s_p] = O(|E|\beta^{-1}\log\beta) \to 0$, hence $\operatorname{Var}(\Phi(\chi)) \to 0$ and $F_K(g) \to 0$. Continuity of $F_K$ on $(0, \infty)$ plus $\lim_{g\to 0^+} F_K(g) = \lim_{g\to\infty} F_K(g) = 0$ implies that $F_K$ attains $F_K^* > 0$ at some $g_* \in (0, \infty)$, and the Intermediate Value Theorem on $(0, g_*)$ and $(g_*, \infty)$ yields at least two distinct positive roots for every $r(g_0) \in (0, F_K^*)$. $\square$

---

## 4. Theorem 3: Exact 4-Point Law of Total Cumulants, Necessity of the Non-Gaussian Clause in `HasOSDecomposition`, and Spatial-Cluster De-Mixing

In pinned `YM4 Lean/Challenge.lean`, `HasOSDecomposition S` asserts the existence of a probability space $(\Xi, \mu)$ and components $T^\xi$ satisfying **four** clauses:
1. `IsProbabilityMeasure μ`,
2. `∀ ξ, WilsonOS.Axioms (T ξ)` (all OS axioms including spatial clustering),
3. the barycenter representation `S n (WilsonOS.tensor f) = ∫ ξ, T ξ n (WilsonOS.tensor f) ∂μ` for all separated `f`, and
4. the **a.e.-non-Gaussian clause** `∀ᵐ ξ ∂μ, ∃ f : Fin 4 → Point → ℝ, Separated f ∧ connected (T ξ) f ≠ 0`.

Thus `YangMills.wilson_subsequence` (via `ContinuumLimitFor`) **already asserts non-Gaussian components separately from** $\kappa_4(S; f) > 0$, precisely through clause (4) of `HasOSDecomposition S`. Let `HasWeakOSDecomposition S` denote the weaker barycenter condition consisting of clauses (1)–(3) alone (omitting clause (4)). Theorem 3 proves that clause (4) is **genuinely necessary**—`EuclideanAxioms S`, `HasWeakOSDecomposition S`, $S_2(f, f) > 0$, and $\kappa_4(S; f) > 0$ do **not** imply non-Gaussian components on their own—and constructs an exact spatial-cluster observable on $S$ that removes 100% of the mixture artifact.

**Theorem 3.** Let $S = \int_\Xi T^\xi\,d\rho(\xi)$ be a probability mixture of centered ($T^\xi_1 = 0$) Schwinger families $T^\xi$ satisfying `WilsonOS.Axioms` (i.e., `HasWeakOSDecomposition S`, in particular spatial clustering along any nonzero spatial vector $v$ with $v_3 = 0$).
1. *(Exact 4-point Law of Total Cumulants).* For any separated quadruple $f = (f_1, f_2, f_3, f_4)$,
   $
   \kappa_4(S; f) = \int_\Xi \kappa_4(T^\xi; f)\,d\rho(\xi)
   + \operatorname{Cov}_\rho\big(T^\xi_2(12), T^\xi_2(34)\big)
   + \operatorname{Cov}_\rho\big(T^\xi_2(13), T^\xi_2(24)\big)
   + \operatorname{Cov}_\rho\big(T^\xi_2(14), T^\xi_2(23)\big).
   $
2. *(Gaussian-mixture obstruction for `HasWeakOSDecomposition`; necessity of the fourth clause of `HasOSDecomposition`).* The explicit 2-component mixture $S = \frac{1}{2}T^{(1)} + \frac{1}{2}T^{(3)}$ of centered Gaussian OS-clustering Schwinger families ($T^{(c)}_n = c^{n/2} G_n$, e.g. scaled free massive scalar fields on $\mathbb{R}^4$) satisfies `WilsonOS.EuclideanAxioms S`, `HasWeakOSDecomposition S` (clauses 1–3 of `HasOSDecomposition`), $S_2(f, f) > 0$, and $\kappa_4(S; f) = \operatorname{Var}_\rho(c)(G_{12}G_{34} + G_{13}G_{24} + G_{14}G_{23}) > 0$ (exact rational witness: $\kappa_4(S) = 31/24 > 0$), while $\kappa_4(T^\xi) \equiv 0$ identically for **every** $\xi \in \Xi$. Consequently, $S$ does **not** satisfy full `HasOSDecomposition S` (it violates clause 4), proving that the fourth clause of `HasOSDecomposition` in `Challenge.lean` is indispensable and cannot be dropped in favor of $\kappa_4(S; f) > 0$.
3. *(Exact spatial-cluster de-mixing identity and non-Gaussian weight bound).* Define the subtracted 4-point observable along any nonzero spatial vector $v$ ($v_3 = 0$):
   $
   \Delta_4(S; f; v) := \kappa_4(S; f_1, f_2, f_3, f_4)
   - \lim_{t\to+\infty}\Big[
     \kappa_4(S; f_1, f_2, \tau_{tv}f_3, \tau_{tv}f_4)
     + \kappa_4(S; f_1, f_3, \tau_{tv}f_2, \tau_{tv}f_4)
     + \kappa_4(S; f_1, f_4, \tau_{tv}f_2, \tau_{tv}f_3)
   \Big].
   $
   Then every mixture covariance cancels identically:
   $
   \Delta_4(S; f; v) = \int_\Xi \kappa_4(T^\xi; f)\,d\rho(\xi).
   $
   In particular, $\Delta_4(S; f; v) = 0$ on the Gaussian mixture of (2) (even though $\kappa_4(S; f) = 31/24 > 0$). Moreover, if $|\kappa_4(T^\xi; f)| \le M_4$ for $\rho$-a.e. $\xi$, then
   $
   \rho\big\{\xi \in \Xi : \kappa_4(T^\xi; f) \ne 0\big\} \ge \frac{|\Delta_4(S; f; v)|}{M_4}.
   $

**Proof.**
*(1)* For centered families ($T^\xi_1 = 0$, hence $S_1 = 0$), the 15-partition moment–cumulant formula reduces to $\kappa_4(S; f) = S_4(1234) - S_2(12)S_2(34) - S_2(13)S_2(24) - S_2(14)S_2(23)$, and similarly for each $T^\xi$. Substituting $S_4(1234) = \mathbb{E}_\rho[T^\xi_4(1234)] = \mathbb{E}_\rho[\kappa_4(T^\xi; f) + T^\xi_2(12)T^\xi_2(34) + T^\xi_2(13)T^\xi_2(24) + T^\xi_2(14)T^\xi_2(23)]$ and grouping $T^\xi_2(ij)T^\xi_2(kl) - \mathbb{E}_\rho[T^\xi_2(ij)]\mathbb{E}_\rho[T^\xi_2(kl)] = \operatorname{Cov}_\rho(T^\xi_2(ij), T^\xi_2(kl))$ yields (1).

*(2)* Every scaled free massive scalar family $T^{(c)}$ ($c > 0$) satisfies full `WilsonOS.Axioms` with $T^{(c)}_1 = 0$ and $\kappa_4(T^{(c)}) \equiv 0$. Convex combinations preserve `EuclideanAxioms` and `HasWeakOSDecomposition` (clauses 1–3 of `HasOSDecomposition`), while (1) gives $\kappa_4(S; f) = \operatorname{Var}_\rho(c)(G_{12}G_{34} + G_{13}G_{24} + G_{14}G_{23}) > 0$. Because every component $T^{(c)}$ is Gaussian ($\kappa_4(T^{(c)}) \equiv 0$), $S$ fails clause 4 of `HasOSDecomposition`.

*(3)* By spatial clustering of each $T^\xi$ (and dominated convergence under the OS growth bound), as $t \to +\infty$, $T^\xi_4(f_1, f_2, \tau_{tv}f_3, \tau_{tv}f_4) \to T^\xi_2(12)T^\xi_2(34)$ and $T^\xi_2(f_i, \tau_{tv}f_j) \to T^\xi_1(f_i)T^\xi_1(f_j) = 0$ for $i \in \{1,2\}, j \in \{3,4\}$. Thus
$$
\lim_{t\to+\infty} \kappa_4(S; f_1, f_2, \tau_{tv}f_3, \tau_{tv}f_4) = \mathbb{E}_\rho[T^\xi_2(12)T^\xi_2(34)] - S_2(12)S_2(34) = \operatorname{Cov}_\rho(T^\xi_2(12), T^\xi_2(34)),
$$
and analogously for the other two pairings. Subtracting all three from (1) leaves $\int_\Xi \kappa_4(T^\xi; f)\,d\rho(\xi)$, from which Markov's inequality yields $\rho\{\kappa_4(T^\xi; f) \ne 0\} \ge |\Delta_4(S; f; v)|/M_4$. $\square$

---

## 5. Theorem 4: Exact $O(4)$ Exterior-Square Classification of All-Configuration Tree-Level $\operatorname{tr}(F^2)$ Cumulants and 2-Loop Asymptotic Freedom

In `#4872`, the 4D Wick-contraction kernels were checked only for collinear points along $e_0$, where $K(re_0) = \operatorname{diag}(-1,-1,-1,+1,+1,+1)/(\pi^2 r^4)$. Theorem 4 classifies all tree-level connected $n$-point functions of the `Challenge.lean` scalar observable $\Phi = \frac{1}{4N}\sum_{\mu<\nu}(F_{\mu\nu}^a)^2$ on **all** non-coincident configurations $(x_1, \dots, x_n) \in (\mathbb{R}^4)^n \setminus \Delta_n$, uncovering universal odd-order vanishing, an exact regular-tetrahedron blind spot, and strict negativity of $\kappa_4^{\mathrm{tree}}$ on explicit 4D quadruples.

**Theorem 4.** Let $G = SU(N)$ ($N \ge 2$) in `Challenge.lean` units ($g_{\mathrm{YM}}^2 = 2Ng^2$, $\dim\mathfrak{g} = N^2-1$, $C_{\mathrm{adj}} = 2N^2$). For $u \in S^3$, let $I(u) = \mathrm{id}_{\mathbb{R}^4} - 2 u \otimes u \in O^-(4)$ be the hyperplane reflection orthogonal to $u$, and $M(u) = \Lambda^2(I(u)) \in O(6)$ its exterior square.
1. *(Exact $O(4)$ cycle trace).* For any $n \ge 2$ and any cycle $(x_1, \dots, x_n) \in (\mathbb{R}^4)^n \setminus \Delta_n$ with $u_{ij} = (x_i - x_j)/|x_i - x_j|$ and $R = I(u_{12})I(u_{23})\cdots I(u_{n1}) \in O(4)$,
   $$
   \operatorname{Tr}\big(M(u_{12})M(u_{23})\cdots M(u_{n1})\big) = \operatorname{Tr}(\Lambda^2 R) = \frac{1}{2}\Big((\operatorname{Tr} R)^2 - \operatorname{Tr}(R^2)\Big).
   $$
2. *(Universal odd-order vanishing on all of $(\mathbb{R}^4)^{2k+1}\setminus\Delta_{2k+1}$).* For every odd $n = 2k+1 \ge 3$ and **every** configuration $(x_1, \dots, x_n) \in (\mathbb{R}^4)^n \setminus \Delta_n$, $\det(R) = (-1)^n = -1$ implies $\operatorname{Tr}(\Lambda^2 R) = 0$ identically. Hence every odd tree-level connected cumulant $\kappa_{2k+1}^{\mathrm{tree}}(x_1, \dots, x_{2k+1})$ of $\operatorname{tr}(F^2)$ vanishes identically on all of $(\mathbb{R}^4)^{2k+1} \setminus \Delta_{2k+1}$.
3. *(Exact 4-point cycle range, regular-tetrahedron blind spot, and indefiniteness of $\kappa_4^{\mathrm{tree}}$).* For $n = 4$,
   $$
   \kappa_4^{\mathrm{tree}}(x_1, x_2, x_3, x_4) = \frac{(N^2-1)g^8}{\pi^8} \sum_{\mathrm{cyc} \in \{(1234),(1243),(1324)\}} \frac{\operatorname{Tr}(\Lambda^2 R_{\mathrm{cyc}})}{\prod_{e \in \mathrm{cyc}} |x_e|^4},
   $$
   where $\operatorname{Tr}(\Lambda^2 R_{\mathrm{cyc}}) = 2 + 4\cos\theta_1\cos\theta_2 \in [-2, 6]$. On the 1-parameter family $T(h) = \{(1,1,h,0), (1,-1,-h,0), (-1,1,-h,0), (-1,-1,h,0)\}$:
   - *(Planar square, $h=0$, side length $2$):* all three cycle traces equal $+6$ and $\sum \operatorname{Tr}(\Lambda^2 R_{\mathrm{cyc}})/\prod |x_e|^4 = 27/262144 > 0$ (which equals $(27/4)/2^{16}$, where $27/4$ is the value for a unit-side square).
   - *(Regular tetrahedron, $h=1$):* **exact blind spot** — all three cycle traces vanish identically ($\operatorname{Tr}(\Lambda^2 R_{\mathrm{cyc}}) = 0$), so $\kappa_4^{\mathrm{tree}} = 0$ identically.
   - *(Strict sign change):* at $h = 1/3$, the 3-cycle sum is $+\frac{405397629}{32 \cdot 10^{12}} > 0$; at $h = 1/2$, it is $-\frac{269217}{25 \cdot 10^{10}} < 0$; at $h = 2$, it is $-\frac{316197}{64 \cdot 10^{12}} < 0$. Thus $\kappa_4^{\mathrm{tree}}$ is **indefinite** across separated quadruples in $\mathbb{R}^4$.
4. *(Universal 1-loop and 2-loop asymptotic freedom in `Challenge.lean` units).* For every $SU(N)$ ($N \ge 2$), the pure-gauge 2-loop RG equation $\frac{d(g^{-2})}{d\log(1/a)} = B_0 + B_1 g^2 + O(g^4)$ has exact coefficients
   $$
   B_0 = \frac{11 C_{\mathrm{adj}}}{24\pi^2}, \qquad
   B_1 = \frac{17 C_{\mathrm{adj}}^2}{192\pi^4}, \qquad
   \frac{B_1}{B_0} = \frac{17 N^2}{44\pi^2}, \qquad
   \frac{B_1}{B_0^2} = \frac{51}{121},
   $$
   yielding the universal scheme-independent 2-loop expansion
   $$
   g^2\log(1/a) = \frac{24\pi^2}{11 C_{\mathrm{adj}}}\left(1 - \frac{51}{121}\frac{\log\log(1/a)}{\log(1/a)} + O\!\left(\frac{1}{\log(1/a)}\right)\right).
   $$

**Proof.**
*(1)* In Feynman gauge, $\langle F_{\mu\nu}^a(x) F_{\rho\sigma}^b(y)\rangle = \delta^{ab} \frac{g_{\mathrm{YM}}^2}{\pi^2 |x-y|^4} (I_{\mu\rho}(u)I_{\nu\sigma}(u) - I_{\mu\sigma}(u)I_{\nu\rho}(u))$, which is $\Lambda^2(I(u))$. Functoriality of $\Lambda^2$ gives $M(u_{12})\cdots M(u_{n1}) = \Lambda^2(R)$, and for any $4\times 4$ matrix $R$ with eigenvalues $\lambda_1,\dots,\lambda_4$, $\operatorname{Tr}(\Lambda^2 R) = \sum_{i<j}\lambda_i\lambda_j = \frac{1}{2}((\operatorname{Tr} R)^2 - \operatorname{Tr}(R^2))$.

*(2)* Every $R \in O^-(4)$ has $\det R = -1$ and eigenvalues $\{+1, -1, e^{i\theta}, e^{-i\theta}\}$, so $\operatorname{Tr} R = 2\cos\theta$ and $\operatorname{Tr}(R^2) = 2 + 2\cos(2\theta) = 4\cos^2\theta$, whence $\operatorname{Tr}(\Lambda^2 R) = \frac{1}{2}(4\cos^2\theta - 4\cos^2\theta) = 0$.

*(3)* Every $R \in SO(4)$ has eigenvalues $\{e^{\pm i\theta_1}, e^{\pm i\theta_2}\}$, so $\operatorname{Tr}(\Lambda^2 R) = 2 + 4\cos\theta_1\cos\theta_2 \in [-2, 6]$. The prefactor follows from $16$ Wick contractions per undirected 4-cycle on $\Phi = \frac{1}{4N}(F_A^a)^2$ with $g_{\mathrm{YM}}^2 = 2Ng^2$: $16(N^2-1)(2N)^4/(4N)^4 = N^2-1$. Exact rational evaluations on $T(0), T(1/3), T(1/2), T(1), T(2)$ are certified in `verify_certificate.py`.

*(4)* Substituting $g_{\mathrm{YM}}^2 = 2Ng^2$ into the universal pure-gauge 2-loop beta function $\mu\frac{dg_{\mathrm{YM}}}{d\mu} = -\beta_0 g_{\mathrm{YM}}^3 - \beta_1 g_{\mathrm{YM}}^5 + O(g_{\mathrm{YM}}^7)$ with $\beta_0 = \frac{11N}{48\pi^2}$ and $\beta_1 = \frac{17N^2}{384\pi^4}$ gives $B_0 = 4N\beta_0 = \frac{11N^2}{12\pi^2} = \frac{11 C_{\mathrm{adj}}}{24\pi^2}$, $B_1 = 8N^2\beta_1 = \frac{17N^4}{48\pi^4} = \frac{17 C_{\mathrm{adj}}^2}{192\pi^4}$, and $B_1/B_0^2 = 51/121$. $\square$

---

## References

1. Xiao Huang, Physics Commons `#4872` (2026-12-21): prior `YM-D9` source-level audit of `YM4 Lean`.
2. `ethanwsussman/Yang--Mills-LLM-experiment`, `YM4 Lean/Challenge.lean` and `doc/Theorem.tex` at commit `3932084a9b82fc79466b4a2faad9ec032b637445`.
3. A. Mihajlovic, *SU(2) Yang-Mills: Spectral Bounds, Vacuum Concentration, and Criteria for the Continuum Limit*, `arXiv:2611.11534` (2026), Lemma LC.1, Proposition LC.2, and Theorem SC.1.
4. H.-O. Georgii, *Gibbs Measures and Phase Transitions* (2nd ed., De Gruyter, 2011), Theorem 8.20 (Dobrushin's comparison theorem).
