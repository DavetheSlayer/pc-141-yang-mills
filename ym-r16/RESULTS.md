# Results Summary — PC-141 Block `YM-R16`

**Block:** `YM-R16` (*Two-dimensional $O(3)$ sigma model: massive continuum limit comparison*)  
**Status:** Verified partial result (independent audit + 4 new self-contained quantitative theorems + exact rational verifier)  
**Builds on:** Accepted PC-141 issue `#4873` (`no-checker`)

## 1. Independent Primary-Source Audit
- Directly fetched, hashed, and audited all 4 primary references (`massive-continuum-o3.pdf`, 122 pp.; `o4-paper.pdf` `[28]`, 102 pp.; `o3-particle-pole.pdf`, 26 pp.; `lean/docs/215.md`) plus `lean/ComparatorChallenges/ClassicalON.lean`.
- Verified the theorem chain **Theorem 1.1 → Theorem 1.2 → Corollary 1.3 → §15.3**, the three-tier `[28]` import boundary in **§3.4** (`163` direct `[28]` citations in `massive-continuum-o3.pdf`), the $n=3$ vs $n=4$ one-loop beta-function ratio (`2:1`, $\frac{\log L}{2\pi}$ vs $\frac{\log L}{\pi}$) and single-spin fourth-cumulant ratio (`32:15`, $-2/15$ vs $-1/16$), the OS reconstruction / full-gap proof in **§11.1–11.3**, and the canonical uniqueness mechanism in **§14.5 & §15.1–15.3**.
- Confirmed verbatim from `lean/docs/215.md` and `ClassicalON.lean` that the Lean formalization covers only finite-volume free-boundary spin-correlation decay for $n \ge 3$, not the periodic infinite-volume limit, continuum construction, full transfer gap, or isolated particle pole.

## 2. Four New Self-Contained Quantitative Theorems (`proof.md`, Part II)
1. **Theorem 1 (Exact $O(n)$ spherical moments & non-Gaussianity stability margin):** Proves $\kappa_4^{(n)} = -\frac{6}{n^2(n+2)}$ and an explicit non-asymptotic deviation bound under finite alignment error $\delta$ and Cauchy transfer errors $(\eta_2, \eta_4)$, giving a sharp certified $O(3)$ threshold $\delta \le 1/70$ (at $\eta_2 = \eta_4 = 0$) and revealing the $O(n^{-4})$ alignment scaling for higher $n$.
2. **Theorem 2 (Canonical $(\chi,\xi_2)$ scaling-group uniqueness & Källén–Lehmann mass-gap sandwich):** Proves simple transitivity of $(b, l) \cdot (\chi, \xi) = (b^2 l^d \chi, l^{-1}\xi)$, invariance of $m\xi$ and all $g_{2k} = \chi_{2k}/(\chi^k \xi^{(k-1)d})$, the sharp spectral inequality $m_1\xi_2 \le 1$ (equality iff pure single-particle free field), and the exact two-sided deficit sandwich $\frac{\delta(2m_1+\delta)}{(m_1+\delta)^2}\frac{\chi_{\mathrm{rest}}}{\chi} \le 1 - (m_1\xi_2)^2 \le \frac{\chi_{\mathrm{rest}}}{\chi}$ linking `YM-R16` to `o3-particle-pole.pdf` Eq. (1.2).
3. **Theorem 3 (Elementary non-periodicity of $O_\pm$ & exact exponential strengthening of Lemma 15.2):** Gives an algebraic-integer-free proof that $5^m\cos(m\vartheta) \equiv 3 \pmod 5$ and $5^m\sin(m\vartheta) \equiv 4 \pmod 5$ for all $m \ge 1$ (reduced denominator exactly $5^m$), and proves that Lemma 15.2's hypotheses uniquely force $d/\gamma = -\log_L 5$ and $\tilde{\ell}(x) = \tilde{\ell}(0) L^{x/\gamma}$ identically on $\mathbb{R}$ (giving $d = -\frac{\log 5}{2\pi}$ and $\tilde{\ell}(x) = \tilde{\ell}(0)e^{2\pi x}$ for $O(3)$), with explicit Diophantine bound $|q\frac{\log 5}{k\log 2} - p| \ge (k\log 2 \cdot \max(5^q, 2^{kp}))^{-1}$.
4. **Theorem 4 (OS spectral-gap transfer, log-convexity / trace sandwich, and disjoint-rotation nullity):** Proves prefactor-free gap transfer from uniform slab clustering on a dense core to $H|_{\Omega^\perp} \ge m\mathbf{1}$, finite-time Hankel log-convexity $M(s)M(s+2) \ge M(s+1)^2$, the finite-rank trace sandwich $\lambda_1^{2s} \le \mathrm{Tr}(T^{2s}) - 1 \le (N-1)\lambda_1^{2s}$, and constructive finite-additivity nullity $\mu_k(A_{ij}) = 0$ via $K$ pairwise-disjoint rational Pythagorean rotations.

## 3. Exact Verification Verdict (`check_output.txt`)
- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Result: **`3,033` exact rational/integer checks PASSED**, **`10/10` negative controls (`NC1`–`NC10`) PASSED**, runtime **`27.072 ms`**, terminating with `ALL_CHECKS_PASSED`.
- `-O` refusal check: `python3 -O -I -B verify_certificate.py` exits with code **`2`**.

## 4. Open Caveats Preserved
- Does not re-prove from scratch the 122 + 102 pages of analytic RG, cluster, Morrey/Whitney, and large-field estimates in `massive-continuum-o3.pdf` and `o4-paper.pdf`.
- Exact two-loop $O(3)$ mass asymptotics ($\beta^{-1}e^{-2\pi\beta}$ and the Hasenfratz–Maggiore–Niedermayer constant) and the isolated particle pole (`o3-particle-pole.pdf`) remain separate from `YM-R16`.
- Lean formalization remains limited to finite-volume free-boundary spin-correlation decay for $n \ge 3$ (`lean/docs/215.md`).
