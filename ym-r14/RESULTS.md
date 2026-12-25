# PC-141 / YM-R14 — Results Summary

**Block:** `YM-R14` (*2D non-Abelian Yang–Mills–Higgs invariant orbit measure*)  
**Primary source:** Bringmann, Cao, Hairer, Zhao, `arXiv:2611.03640v1` (2 Nov 2026)  
**Builds on:** Accepted PC-141 issue [`#4878`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4878) (Tier A/B audit + errata repairs F1–F8)  
**Claim:** `partial result`

## 1. Independent Tier-C Audit Findings
- Audited **Sections 4, 6–10** of `Yang-Mills_Global.tex` (19,549 lines), which were explicitly left unaudited as Tier C in issue `#4878`: covariant monotonicity & heat-kernel pointwise bounds (Props. 4.1, 4.8, 4.9), parallel transport & parametrix (Prop. 4.39, Cor. 4.41), perturbation near Yang–Mills connections (Prop. 4.51), covariant Littlewood–Paley / solution spaces / Schauder & paraproduct estimates (Sec. 6.2–7.3), covariant LWP self-map (Prop. 8.3 / Thm. 2.19), resonant high$\times$high explicit integrals (Lemma 9.27), and refined stochastic decay estimates (Sec. 10.1–10.3, including AI-assisted formula typing in Prop. 10.6).
- **No fatal errors** were found in the audited Tier-C statements; one **structural sharpening** was discovered in Proposition 10.6 (`pr:decay_mechanism_expectation`, `L12677–12805`): Case 1 and Case 2 cancel identically, removing the $\tau\to 0^+$ divergence and doubling the leading exponential decay constant.

## 2. Four New Self-Contained Theorems Proved (`proof.md`)
1. **Theorem 1 (Non-Abelian Mehler Trace Cancellation):** Proves the exact identity $I(X,\tau) = -\frac{1}{\pi}\sum_j \lambda_j^2\cosh(2\lambda_j\tau) = -\frac{1}{2\pi}\operatorname{Tr}_{\mathfrak{g}}((-\operatorname{ad}_X^2)\cosh(2\tau\sqrt{-\operatorname{ad}_X^2}))$, eliminating the $\tau\to 0^+$ singularity of Case 1/Case 2 in Prop. 10.6 and strictly doubling the leading decay constant from $-\frac{1}{4\pi}$ to $-\frac{1}{2\pi}$, with exact Casimir instantiations for $SU(2)$, $SU(3)$, and $U(1)$.
2. **Theorem 2 (Covariant LWP Self-Map Polytope & Dimensional Sharpness):** Proves the exact necessary and sufficient polytope $\mathcal{P}_{\mathrm{LWP}} = \{2\lambda_1 < \lambda_2,\; \gamma_0^{-1} < \frac{1-\lambda}{2}-\lambda_2,\; 4\lambda_1 < \frac{1}{2}+\gamma_0^{-1}+\lambda_2\}$ for Section 8.5 (`local:eq-main-self-map`), certifies `prelim:eq-parameters` for $\varkappa \in (0, 1/2)$, and quantifies the $d=2$ vs. $d=3, 4$ parabolic subcriticality obstruction.
3. **Theorem 3 (Non-Abelian 2D Lattice YMH DeTurck–Langevin Invariance & $O(\varepsilon^2)$ Matching):** Proves exact gauge invariance, vertical orthogonality $V_\omega F \equiv 0$, $\omega$-independent orbit-measure invariance & reversibility of $\pi_*\mu_{\mathrm{YMH},\varepsilon}$ on $\mathcal{M}_N/\mathcal{G}_N$ for arbitrary connected compact $G$ and state-dependent DeTurck drift $\omega$ (while showing $\operatorname{div}(V_\omega) \neq 0$ breaks unquotiented invariance), plus exact $O(\varepsilon^2)$ BCH continuum action matching.
4. **Theorem 4 (Orbit-Space Moment Transfer & Harris–Hairer–Mattingly Boundary):** Proves Krylov–Bogoliubov moment inheritance, Doob–Khasminskii uniqueness, and the exact weighted-TV contraction rate $\bar{\alpha} = \max(1-(\alpha-\alpha_0), \frac{2+\beta\gamma_0 R}{2+\beta R}) < 1$, pinpointing uniform Doeblin minorization on $\{V\le R\} \subset \mathfrak{O}_\kappa^{\mathrm{YMHs}}$ as the open bridge to a spectral gap.

## 3. Verification Certificate (`verify_certificate.py`)
- Pure Python 3 standard library only (`fractions.Fraction`, exact $\mathbb{Q}(i)$ matrices for $SU(3)$, exact rational unit quaternions for $SU(2)$); refuses `-O` with exit code `2`.
- **59 exact positive checks + 10/10 sharp negative controls (`NC1`–`NC10`) passed in `0.0644s`**, ending with `ALL_CHECKS_PASSED` (`check_output.txt`).

## 4. Open Caveats Preserved
- Weak convergence of 2D lattice YMH Gibbs orbit measures $\pi_*\mu_{\mathrm{YMH},\varepsilon} \Rightarrow \mu_{\mathrm{YMH}}$ as $\varepsilon\downarrow 0$ for $V\neq\{0\}$ remains **open**.
- Osterwalder–Schrader reflection positivity, physical Hilbert-space reconstruction, uniform Doeblin minorization / exponential mass gap on $\mathfrak{O}_\kappa^{\mathrm{YMHs}}$, and the 3D Yang–Mills–Higgs analogue remain **open**.
