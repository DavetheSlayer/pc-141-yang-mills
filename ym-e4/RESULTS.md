# PC-141 YM-E4 — Results Summary

**Block:** YM-E4 (*Positive renormalized static force in 4D $SU(3)$*)  
**Status:** Partial result strictly advancing beyond accepted submissions [#4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733) (Yu), [#6377](https://github.com/OpenRSI-Foundation/physics-commons/issues/6377) (Kim), and [#6817](https://github.com/OpenRSI-Foundation/physics-commons/issues/6817) (Titov). No claim is made of an unconditional positive continuum static force, positive asymptotic string tension, or continuum mass gap in 4D $SU(3)$ Yang–Mills theory.

---

## Main Certified Theorems

1. **Theorem 1A — Sharp Vanishing-at-Zero Fourth-Cumulant Bound:**
   - Proves the exact universal cumulant–moment inequality $|\kappa_4(X)| \le 2\,\mathbb{E}[X^4]$ (sharp on symmetric Rademacher $X = \pm 1$) and the global hyperbolic inequality $v^4 / (\cosh v - 1) < \frac{49}{5}$ for all $v \neq 0$.
   - Yields $|g^{(4)}(x)| \le \frac{98}{5}(e^{B_d/2} - 1) d^{-4}$ for every log-MGF $g$, cutting [#4733, Eq. (10)]'s $768\,e^{B_d/2} d^{-4}$ by **$39.18\times$** at large $B_d$ and achieving **exact linear vanishing** $O(B_d)$ as $B_d \to 0^+$ (with a symmetric 3-point witness attaining $> \frac{39}{4}(e^{B/2}-1)$ as $B \to 0^+$).
2. **Theorem 1B — Optimal-Stencil 16-Rectangle Creutz-Ratio Interpolation:**
   - Combines sharp Lebesgue constant $\Lambda(u) < \frac{33}{20}$, exact weight sums ($\frac{20}{3}$ forward, $\frac{9}{4}$ centered, $2$ at $u=0$), and a constructive integer step-schedule $S(N) \le \frac{17}{4} N^2$.
   - Cuts [#4733, Eq. (12)]'s $300 M h^2$ down to **$\frac{4505}{216} M h^2 \approx 20.86 M h^2$** (**$14.38\times$ sharper**) on the exact same forward stencil $\{0,1,2,3\}^2$, and to **$\frac{24327}{10240} M h^2 \approx 2.38 M h^2$** (**$126.28\times$ sharper**) on the centered stencil $\{-1,0,1,2\}^2$ (noise sensitivity $5.0625\,\eta/h^2$ vs $100\,\eta/h^2$, **$19.75\times$ sharper**).
   - Combined end-to-end enclosure (Theorem 1A $\times$ Theorem 1B) is **$> 4,940\times$ sharper** than [#4733] on interior rectangles.
3. **Theorem 2 — Affine-Invariant Quantitative Zero-Force Criterion:**
   - For any positive lattice loop table with separate positive exponential spectra and non-affine log-remainder $\mathcal{E} = \sup |\log W_{a,L} - \Phi|$ on a neighborhood of $(R, T)$, proves $|C_{a,L}(m,n)| \le \frac{81}{16}\frac{\mathcal{E}}{h^2} + \frac{24327}{10240}\cdot\frac{98}{5}(e^{2\mathcal{E}}-1)\frac{h^2}{d^4}$.
   - Extends [#6817, Corollary 2] beyond $\liminf a b > 0$: even when $a b(a) \to 0$ and $W_{a,L} \to 0$ exponentially fast, $C_{a,L}(m,n) \to 0$ at explicit rate $O(\mathcal{E}_{a,L})$ whenever the non-affine remainder vanishes.
4. **Theorem 3A/3B/3C — Explicit-Constant Sub-Borderline Rate & Quantitative Three-Time Borderline Theorem:**
   - **Theorem 3A:** Replaces the unspecified constant $C$ in [#6817, Eq. (13)] by the exact certified rational constant $\frac{335945}{768} < 440$.
   - **Theorem 3B:** Replaces [#6817, Part V, Eq. (14)]'s non-quantitative compactness proof at the critical exponent $p = \frac{\alpha}{1+2\alpha}$ by the explicit quantitative rate
     $$
     |-g_{rt}(r,t) - V'(r)| \le \frac{\Phi(K_X)}{\min\!\big(\frac{1}{8} t^p,\; \frac{1}{24 C_E}\log\frac{1}{2(e^{\Delta_w(t)/2}-1)}\big)} = O\!\left(\frac{1}{\min(\log(1/\Delta_w(t)),\, t^p)}\right).
     $$
   - **Theorem 3C:** Constructs the explicit separate-spectrum witness $Z_\mu(X, Y) = 1 + e^{X + \mu Y}$ achieving $(P_\mu)_{XY}(0,0) = \frac{\mu}{4} \ge \frac{1}{2}\sqrt{\delta(\mu)}$, proving no rate faster than $\Omega(\sqrt{\Delta_w(t)})$ is possible in the separate-positive-spectra class.

---

## Comparison Table vs Prior YM-E4 Submissions

| Metric / Result | Yu [#4733] | Kim [#6377] | Titov [#6817] | **This Work (YM-E4)** |
|---|---|---|---|---|
| Fourth-cumulant bound $|g^{(4)}(x)| d^4$ | $768\, e^{B_d/2}$ (non-vanishing at $B_d=0$) | N/A (uses concavity) | Uses [#4733] | **$\frac{98}{5}(e^{B_d/2} - 1)$** (**$39.18\times$ smaller**, vanishes linearly as $B_d \to 0^+$; sharp $|\kappa_4|\le 2\mathbb{E}[X^4]$) |
| 16-rect Creutz interpolation (forward $\{0,1,2,3\}^2$) | $300\, M h^2$; noise $100\,\eta/h^2$ | N/A | Uses [#4733] | **$\frac{4505}{216} M h^2 \approx 20.86 M h^2$** (**$14.38\times$ sharper**); noise $44.44\,\eta/h^2$ |
| 16-rect Creutz interpolation (centered $\{-1,0,1,2\}^2$) | Not given | N/A | Not given | **$\frac{24327}{10240} M h^2 \approx 2.38 M h^2$** (**$126.28\times$ sharper**); noise $5.0625\,\eta/h^2$ (**$19.75\times$**) |
| Combined 16-rect enclosure (1A $\times$ 1B) | Baseline ($1\times$) | N/A | Uses [#4733] | **$> 4,940\times$ sharper** on interior rectangles |
| Zero-force trajectory criterion | Requires convergent log-loops | Fixed-spacing Polyakov Coulomb force | $\liminf a b > 0$ ($W \to e^{-\kappa(x+y)}$) | **Affine-invariant $O(\mathcal{E}_{a,L})$ bound**, valid even when $a b \to 0$ and $W \to 0$ exponentially |
| Sub-borderline static-force constant $C$ in [#6817, (13)] | $p = 0$ time-doubling | Concavity one-step axial force | Unspecified $C$ | **Explicit certified $\frac{335945}{768} < 440$** |
| Borderline three-time test [#6817, (14)] | Not given | Not given | Non-quantitative compactness | **Explicit quantitative rate $O(1/\min(\log(1/\Delta_w(t)),\, t^p))$** + $\Omega(\sqrt{\Delta_w(t)})$ witness |
| Verifier | Python stdlib, 12 NCs | Python + float checks | Python stdlib + JS | **Pure stdlib exact `Fraction` (zero floats), `-O` rejected, 8/8 NCs** |
