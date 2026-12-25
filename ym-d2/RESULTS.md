# PC-141 Block YM-D2 — Results Summary

**Block:** `YM-D2` (*4D $SU(2)$ ultraviolet construction with an infrared cutoff*)  
**Prior Physics Commons issues for YM-D2:** None (`0` existing issues).  
**Status:** Five exact-rational-certified quantitative, algebraic, and comparison theorems advancing Magnen–Rivasseau–Sénéor (1993, CMP **155**, 325–383); **full non-perturbative multi-scale UV convergence for all $n$-point Schwinger functions, full non-perturbative Slavnov limit $E_\rho \to 0$, OS reflection positivity, and IR cutoff removal remain open**.

## Exact Comparison Against Prior Baselines ([MRS93], [Bal89])

| Aspect | Prior Baseline ([MRS93], [Bal89]) | New YM-D2 Certified Results |
|---|---|---|
| **One-loop $A^4$ & $A^2$ counterterms (§III, Lemma III.1)** | Hand-computed $SU(2)$ graphs $G_1$–$G_4, G'_1$–$G'_3$; plateau $h=\frac{1}{2}$ claimed "$> 17/20$"; qualitative "$\eta$ small enough depending on $\tau$" | **Theorem 1:** Independent first-principles determinant derivation over $\mathbb{Q}$ + exact $k^\top V_1 k \equiv 0$ proof of $u^3, u^4$ cancellation + $SU(N)$ Cartan scaling ($\frac{N}{2}, \frac{N+6}{8}$); exact factorization $W(u,\kappa) = \kappa^2(1-\kappa)(P_1 - P_{34}\kappa)$ with sharp threshold $\kappa_*(u) \in [\frac{2}{3}, 1)$; exact **attained** minimum $\frac{153}{160}$ at $\zeta = \frac{5}{2}$; optimal plateau $\kappa_{\mathrm{opt}}(0) \in (0.385, 0.386)$ (+23% stronger); **complete phase diagram** proving heat-kernel ($243<256$) and Pauli–Villars $m\ge 2$ ($-\frac{9}{35}$) are **destabilizing in Feynman gauge** yet **stabilizing in Landau gauge** ($3^{40}>2^{63}$); **universal profile-independent $\eta \le \frac{1}{9}$** ($11^{27} > 2^{91}$) via exact SOS $\frac{64}{27}W(u,\frac{1}{2}) - \frac{4}{3}(2+u) = \frac{10}{9}u^2$ |
| **Constant-background large-field stability (§II, §VI, Lemma VI.1)** | Qualitative large-field stability bound for constant background; axial-gauge $\lambda^2 p^2$ domination argued asymptotically | **Theorem 2:** Exact Gram identity $V_{\mathrm{YM}}(B) = \frac{1}{4}((\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2))$, sharp envelope $0 \le V_{\mathrm{YM}}(B) \le \frac{1}{6}|B|^4$ with codimension-$6$ Abelian flat cone in $\mathbb{R}^{12}$; exact pointwise axial-gauge Young bound $\frac{1}{2}\lambda^2 p^2|A|^2 - \frac{c_4\lambda^4}{24}|A|^4 \le \frac{3}{2c_4}p^4$; exact algebraic bridge Lemma III.1 $\equiv \partial_\phi^4\Gamma_{\mathrm{1loop}}(0)$ of Lemma VI.1 |
| **Truncated gauge defect & Slavnov/BRST identities (§II, §IV, §VIII)** | Eq. (IV.2) states $M(A,\gamma) = O(\lambda^2)$; §VIII Slavnov limit announced as a "sketch of proof" | **Theorem 3:** Exact Lagrange-extracted order: $M^{\mathrm{mrs2}}, M^{\mathrm{exp2}} = O(\lambda^3)$ at fixed $(A,\gamma)$ (**one order sharper** than Eq. IV.2) and $O(\lambda^{1/2})$ in MRS scaling $A,\gamma \sim \lambda^{-1/2}$ (whereas `lin1` fails at $\Theta(1)$); exact Grassmann nilpotency $s^2 = 0$; exact finite-cutoff BRST defect $\Delta_{\mathrm{BRST}}^\rho$ with $0$ tree defect on $|p_{\mathrm{ext}}| \le \Lambda_0 < M^\rho$ and $\le M^{-2\rho}$ one-loop UV tail |
| **Multiscale RG convergence & Lemma II.1 box bound (§II, §V, §VIII)** | Asymptotic 1-loop running; Lemma II.1 Eq. (II.28) stated for "$\lambda_i$ small enough" | **Theorem 4:** Exact $\pi$-free 4D $SU(2)$ 2-loop RG envelope ($b_0=\frac{44}{3}, b_1=\frac{272}{3}, b_1/b_0^2=\frac{51}{121}$); exact uniform $\sum x_i^2 \le x_0^2 + x_0^2/A$ and $O(1/N)$ Cauchy tail bound vs. $\sum x_i = \infty$ divergence; explicit non-asymptotic rational Lemma II.1 threshold $K\lambda_i^{3\varepsilon/4} \le \frac{1}{2} \implies \le 2^{-P_i}$ |
| **Gauge-invariant comparison with lattice Wilson action** | Open (`contribute` prompt in `yangmills.json`: "identify a rigorously controlled gauge-invariant comparison") | **Theorem 5:** Strict non-asymptotic plaquette sandwich $0 \le S_{\mathrm{YM}}^{\mathrm{cont}} - S_W^{(a)} \le \frac{a^4\lambda^2}{192}\sum_{\mu\ne\nu}|F_{\mu\nu}|^4$ on constant Abelian-curvature $SU(2)$ fields; exact mode-by-mode $\zeta$-independence and axial-vs-covariant equivalence of tree-level rectangular Wilson loops $W(C_{R,T})$ on $\mathbb{T}^4$; exact infrared propagator discrepancy $\le a^2 p^2 / 11$ for $a|p| \le 1$ |

## Verification Summary
- **Command:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-d2/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED` in `0.253s` (5 theorems, 8/8 hypothesis-perturbation negative controls, pure `fractions.Fraction`, zero floats, zero `math.*` imports).
- **`-O` guard check:** `python3 -O /workspace/yang-mills/rmpr4/pc141/ym-d2/verify_certificate.py` exits with code `2` (`ERROR: verify_certificate.py refuses to run under -O (assertions disabled).`).

## Deliverables
- `/workspace/yang-mills/rmpr4/pc141/ym-d2/proof.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-d2/verify_certificate.py`
- `/workspace/yang-mills/rmpr4/pc141/ym-d2/check_output.txt`
- `/workspace/yang-mills/rmpr4/pc141/ym-d2/RESULTS.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-d2/log.md`
