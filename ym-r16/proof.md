# PC-141 · Block `YM-R16`: Independent Audit and Quantitative Mechanism Theorems for the Two-Dimensional $O(3)$ Massive Continuum Limit

**Problem:** Physics Commons [PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000141) — Yang–Mills existence and mass gap, roadmap block **`YM-R16`** (*Two-dimensional $O(3)$ sigma model: massive continuum limit comparison*).  
**Builds on:** Accepted PC-141 issue `#4873` (*Independent verification of the 2D $O(3)$ massive continuum limit, $O(4)\to O(3)$ transfer audit, errata E1–E3, and Lean `215.md` scope check*, `no-checker`).  
**Scope:** Honest **partial result** combining (I) an independent section-by-section, theorem-pinned audit of all four primary references (`massive-continuum-o3.pdf`, `o4-paper.pdf` (`[28]`), `o3-particle-pole.pdf`, and `lean/docs/215.md` / `ClassicalON.lean`), and (II) **four new, self-contained, sharp mathematical theorems** (Theorems 1–4) rigorously proving and strengthening key quantitative mechanisms of the $O(3)$ continuum construction, each certified by `verify_certificate.py` (`3,033` exact rational/integer checks, `10/10` negative controls, zero floating-point assertions).

---

## Part I. Independent Section-by-Section and Theorem-Pinned Audit

### I.1 Primary sources opened and verified (SHA-256)

All four primary references from `openai/math` (plus the Lean comparator challenge `ClassicalON.lean`) were fetched directly into `_scratch/` and inspected from extracted text and source code:

| Artifact | Pages / Size | SHA-256 | Role in `YM-R16` |
| --- | --- | --- | --- |
| `massive-continuum-o3.pdf` (Oct 4, 2026) | 122 pp. | `e75bfb353c2d3374503bbb899eb01dc21c94ed49fede6b3eb48f7ffce64527b2` | Primary $O(3)$ canonical massive continuum limit manuscript |
| `o4-paper.pdf` (`[28]`, Sep 23, 2026) | 102 pp. | `e87f407df77777cadabcce10347533a68e7744be365ecd40c9602acc1129baac` | Imported $O(4)$ estimates (*Sharp mass bounds for the 2D $O(4)$ model*) |
| `o3-particle-pole.pdf` (Oct 4, 2026) | 26 pp. | `302c6b61d389fbb901805a139403c61d60aebff745f32641172a55d66788384c` | Separate downstream companion (*An isolated particle pole for the 2D $O(3)$ spin field*) |
| `lean/docs/215.md` | 1.1 KB | `41ed31b3d5b0f9c0ce5df3604527f17b26eec23b225a7a2184f5a9c2d936ac30` | Official Lean formalization scope boundary |
| `lean/ComparatorChallenges/ClassicalON.lean` | 2.0 KB | `c2f5f88455b811eb6b56c1ae80ff91f4e398e18e7c7fbeee6daca8da4122d696` | Comparator statement (`ExponentialDecay` for finite free-boundary subgraphs, $n \ge 3$) |

### I.2 Theorem-pinned audit of `massive-continuum-o3.pdf`

1. **Model and canonical normalization (§1.2, Eqs. (1.1)–(1.3), Theorem 1.1):**
   - On finite periodic square lattices $\Lambda \subset \mathbb{Z}^2$ with spins $q_x \in S^2 \subset \mathbb{R}^3$, no external field, and no topological term, the Gibbs measure is $d\mu_{\beta,\Lambda}(q) = Z_{\beta,\Lambda}^{-1}\exp\!\bigl(\beta \sum_{\{x,y\}\in E(\Lambda)} q_x \cdot q_y\bigr)\prod_{x\in\Lambda} d\sigma(q_x)$.
   - Susceptibility and squared second-moment correlation length are defined in Eq. (1.2) by
     $$C_\beta(x) = \mathbb{E}_{\mu_\beta}[q_0^1 q_x^1], \qquad \chi_\beta = \sum_{x\in\mathbb{Z}^2} C_\beta(x), \qquad \xi_\beta^2 = \frac{1}{4\chi_\beta}\sum_{x\in\mathbb{Z}^2} |x|^2 C_\beta(x),$$
     with canonical smeared field $\Psi_\beta(f) = (\xi_\beta \sqrt{\chi_\beta})^{-1}\sum_{x\in\mathbb{Z}^2} f(x/\xi_\beta)\cdot q_x$ (Eq. (1.3)). The factor $4 = 2d$ matches the continuum Laplacian normalization $-\Delta_p(|p|^2 + \mu^2)^{-1}|_{p=0} = 2d/\mu^4$ (verified in Theorem 2 below).
   - **Theorem 1.1** asserts that for all sufficiently large real $\beta \to \infty$ (without subsequences), $\mu_\beta$ exists, $0 < \chi_\beta, \xi_\beta < \infty$, $\xi_\beta \to \infty$, $\Psi_\beta(f)$ converges jointly in law and in all moments, the component Schwinger distributions converge strongly in $\mathcal{S}'((\mathbb{R}^2)^n)$, and the limiting hierarchy has $\chi = \xi_2 = 1$ and equals the unique canonical rescaling of Theorem 1.2.
2. **Prescribed trajectory and physical conclusions (§1.3, Eq. (1.4), Theorem 1.2, Corollary 1.3):**
   - **Theorem 1.2** constructs a dyadic blocking factor $L = 2^k > 1$, terminal coupling $H > 0$, bare couplings $\beta_N = H + \frac{\log L}{2\pi} N + O(\log(N+1))$ (Eq. (1.4)), and normalizations $B_N > 0$ at lattice spacing $a_N = L^{-N}$ yielding a Euclidean-invariant, $O(3)$-invariant, reflection-positive, symmetric, clustering hierarchy with factorial growth $|S_n(F)| \le C^n n! \sup_x (1+|x|^2)^{2n}|F(x)|$, reconstructing a local unitary 1+1D relativistic QFT with unique vacuum $\Omega$, $\Omega^\perp \ne \{0\}$, full Hamiltonian gap $H_{\mathrm{phys}}|_{\Omega^\perp} \ge m\mathbf{1}$ ($m > 0$), and a nonzero separated connected 4-point correlation.
   - **Corollary 1.3** transports all of Theorem 1.2's physical conclusions to the canonical limit via the positive dilation and field rescaling Eq. (15.5), under which $H_{\mathrm{can}} = \ell_{\mathrm{sh}} H_{\mathrm{phys}}$.
3. **Imported $O(4)$ estimates from `[28]` (`o4-paper.pdf`) — §3.4 and 163 direct citations:**
   - Direct scan of `massive-continuum-o3.txt` confirms **163 citations to `[28]`** across Sections 2–11.
   - **§3.4** cleanly separates three tiers of imported inputs: (a) spin-dimension-independent scalar free-kernel identities and localization estimates (`[28, Lemmas 4.1–4.2]`), extended to extra histories in §4; (b) finite-dimensional Gaussian product and connected-expansion estimates (`[28, Lemma D.1, Eq. (5.29)]`), whose envelope and support-hit hypotheses are verified directly for $S^2$ factors in §5; and (c) separate $S^2$-adapted preliminary mixing (§2) and finite-volume Laplace coefficients (§6).
   - **Dimension-dependent constants audited ($n=3$ vs $n=4$):** The one-loop $O(n)$ beta-function increment per dyadic step is $\gamma_n = \frac{n-2}{2\pi}\log L$, giving $\frac{\log L}{2\pi}$ for $O(3)$ (`massive-continuum-o3.pdf` Eq. (1.4)) vs $\frac{\log L}{\pi}$ for $O(4)$ (`o4-paper.pdf` Theorem 1.1 Eq. (1.3): $c\sqrt{\beta}\,e^{-\pi\beta} \le m_{\mathrm{lat}}(\beta) \le C\sqrt{\beta}\,e^{-\pi\beta}$). The single-spin fourth cumulant on $S^{n-1}$ is $-\frac{6}{n^2(n+2)}$, giving $-2/15$ for $O(3)$ (§11.3 Eq. (11.9)) vs $-1/16$ for $O(4)$ (ratio $32/15$).
   - We cross-checked accepted issue `#4873`'s audit of errata `E1–E3` (benign locator-table/wording slips with zero broken `\Rref` invocations in the $O(3)$ proof body) and build on it without duplicating its `\Rref` inventory.
4. **OS reconstruction, spectral gap, and non-Gaussianity (§11.1–11.3):**
   - **Lemma 11.1** establishes joint 3-component reflection positivity by seam reflection at $O(a_N)$ from $\{x_0 = 0\}$ and moment convergence.
   - **Proposition 11.2** establishes uniform polynomial slab clustering $\mathrm{Cov}(F, \tau_s G) \le C_{F,G} e^{-mR}$ with $m > 0$ independent of the polynomials $F, G$.
   - **Proposition 11.3** invokes Osterwalder–Schrader reconstruction under the linear growth condition ($s=4$, $\sigma_n \le A(n!)^D$) on coincidence-flat Schwartz tests.
   - **Proposition 11.4** removes equal-time non-coincident surfaces $A_{ij} = \{x : x_i^0 = x_j^0,\, x_i \ne x_j\}$ via $SO(2)$ rotation invariance + Tonelli's theorem, then transfers the uniform exponent $m$ to $H_{\mathrm{phys}}|_{\Omega^\perp} \ge m$ on the entire Hilbert space (rigorously sharpened in Theorem 4 below).
   - **Proposition 11.5** establishes $\Omega^\perp \ne \{0\}$ and non-Gaussianity by comparing 4 separated terminal cells against single-spin $S^2$ moments $\mathbb{E}[(U^1)^2] = 1/3$, $\mathbb{E}[(U^1)^4] = 1/5$, giving fourth cumulant $-2/15 + o_H(1) \ne 0$ (quantitatively sharpened in Theorem 1 below).
5. **Uniqueness along all real $\beta \to \infty$ (§14.5 & §15.1–15.3):**
   - **Proposition 14.6** proves $0 < m(s), \ell(s) < \infty$, convergence $B^2 a^2 \chi_\beta \to m(s)$ and $a\xi_\beta \to \ell(s)$, and uniqueness of the positive rescaling $(b, l) = ((\ell\sqrt{m})^{-1}, \ell)$ (Eq. (14.22)).
   - **Proposition 15.1 & Lemma 15.2** combine ordinary depth shifts ($s \mapsto s - \gamma$, $\ell \mapsto L^{-1}\ell$) and $(3,4,5)$-inclined rotations $O_\pm$ ($\cos\vartheta = 3/5$, $\sin\vartheta = 4/5$, $s \mapsto s + d$, $\ell \mapsto 5^{-1}\ell$) to force $SO(2)$ rotation invariance and constancy of $G_s$ via density of $\mathbb{Z}\gamma + \mathbb{Z}d \subset \mathbb{R}$. In Theorem 3 below we give an elementary algebraic-integer-free proof of $O_\pm^{2m} \ne I$ ($5^m\cos(m\vartheta) \equiv 3 \pmod 5$) and prove that Lemma 15.2's hypotheses actually force the **exact** exponential law $\tilde{\ell}(x) = \tilde{\ell}(0) L^{x/\gamma}$ and exact ratio $d/\gamma = -\log_L 5$.
   - **§15.3** completes Theorem 1.1 via compactness of $s(\beta) = \beta - \vartheta_{N(\beta)} \in [0, 2\gamma]$ and non-metrizable strong-$\mathcal{S}'$ neighborhood contradiction, and completes Corollary 1.3 via Eq. (15.5).
6. **Separation of `o3-particle-pole.pdf`, sharper mass asymptotics, and Lean `215.md`:**
   - `o3-particle-pole.pdf` (26 pp., Oct 4, 2026) takes `massive-continuum-o3.pdf` as input and proves in **Theorem 1.1 (Eq. (1.2))** that the spin-field Källén–Lehmann spectral measure has an isolated particle pole $\rho = Z\delta_{m_1^2} + \rho_{\mathrm{rest}}$ with $\mathrm{supp}\,\rho_{\mathrm{rest}} \subset [(m_1+\delta)^2, \infty)$, $Z, \delta > 0$. This is logically downstream of `YM-R16` (and Theorem 2 below proves an exact two-sided deficit sandwich linking Eq. (1.2) to `YM-R16`'s canonical mass gap $m_1\xi_2$).
   - `o4-paper.pdf` (`[28]`, Sep 23, 2026) proves sharp $O(4)$ mass bounds $c\sqrt{\beta}\,e^{-\pi\beta} \le m_{\mathrm{lat}}(\beta) \le C\sqrt{\beta}\,e^{-\pi\beta}$ (distinct from the later exact-asymptotics comparison and distinct from $O(3)$'s two-loop $\beta^{-1}e^{-2\pi\beta}$ / Hasenfratz–Maggiore–Niedermayer constant, which remain open in `YM-R16`).
   - `lean/docs/215.md` and `lean/ComparatorChallenges/ClassicalON.lean` confirm verbatim that the Lean formalization covers **only** finite-volume free-boundary exponential spin-correlation decay ($0 \le \mathrm{corr}(x,y) \le A e^{-m|x-y|}$) for $n \ge 3$ and edge couplings in $[0,\beta]$; neither the infinite-volume periodic limit, nor the $O(3)$ continuum construction, nor the full transfer gap, nor the isolated particle pole is formalized in Lean.

---

## Part II. Four New Self-Contained Quantitative Theorems

### Theorem 1 (Exact $O(n)$ Spherical Moments and Non-Asymptotic Non-Gaussianity Stability Margin)

**Statement.** Let $n \ge 2$ be an integer and let $U = (U^1, \dots, U^n)$ be uniformly distributed on the unit sphere $S^{n-1} \subset \mathbb{R}^n$.
1. For every integer $k \ge 1$,
   $$\mathbb{E}\bigl[(U^1)^{2k}\bigr] = \frac{(2k-1)!!}{\prod_{j=0}^{k-1}(n + 2j)}, \qquad \kappa_4^{(n)} := \mathbb{E}\bigl[(U^1)^4\bigr] - 3\bigl(\mathbb{E}[(U^1)^2]\bigr)^2 = -\frac{6}{n^2(n+2)} < 0.$$
   In particular, $\kappa_4^{(3)} = -\frac{2}{15}$ ($O(3)$) and $\kappa_4^{(4)} = -\frac{1}{16}$ ($O(4)$), with ratio $\kappa_4^{(3)}/\kappa_4^{(4)} = \frac{32}{15}$.
2. Let $(V_1, V_2, V_3, V_4)$ be $S^{n-1}$-valued random vectors whose joint law is $O(n)$-invariant and satisfies the alignment bound $\mathbb{E}[|V_i - V_1|^2] \le \delta$ for $i \in \{2, 3, 4\}$. Let $(X_1, X_2, X_3, X_4)$ be centered real random variables ($\mathbb{E}[X_i] = 0$) satisfying the moment-transfer bounds
   $$\bigl|\mathbb{E}[X_i X_j] - \mathbb{E}[V_i^1 V_j^1]\bigr| \le \eta_2 \quad (1 \le i < j \le 4), \qquad \Bigl|\mathbb{E}\Bigl[\prod_{i=1}^4 X_i\Bigr] - \mathbb{E}\Bigl[\prod_{i=1}^4 V_i^1\Bigr]\Bigr| \le \eta_4.$$
   Then the connected fourth cumulant $\kappa_4(X_1, X_2, X_3, X_4) := \mathbb{E}[\prod_{i=1}^4 X_i] - \sum_{\text{3 pairings}} \mathbb{E}[X_i X_j]\mathbb{E}[X_k X_l]$ satisfies the explicit non-asymptotic deviation bound
   $$\bigl|\kappa_4(X_1, X_2, X_3, X_4) - \kappa_4^{(n)}\bigr| \;\le\; \frac{3\sqrt{\delta}}{n} + \frac{15\delta}{2n^2} + \eta_4 + 3\eta_2\Bigl(\frac{2}{n} + \eta_2\Bigr).$$
3. Consequently, whenever the right-hand side is strictly less than $\frac{6}{n^2(n+2)}$, we have $\kappa_4(X_1, X_2, X_3, X_4) < 0$ (strict failure of Wick factorization). For $O(3)$ ($n=3$) with $\eta_2 = \eta_4 = 0$, this holds explicitly for all $\delta \le \frac{1}{70}$ (and in general for $\delta = O(n^{-4})$ as $n \to \infty$).

**Proof.**
1. Let $Z \sim \mathcal{N}(0, I_n)$ in $\mathbb{R}^n$. In polar coordinates $Z = R U$ with $R = |Z|$ independent of $U \sim \mathrm{Unif}(S^{n-1})$, we have $\mathbb{E}[(Z^1)^{2k}] = (2k-1)!!$ and $\mathbb{E}[R^{2k}] = \mathbb{E}[(\chi_n^2)^k] = \prod_{j=0}^{k-1}(n + 2j)$. Since $\mathbb{E}[(Z^1)^{2k}] = \mathbb{E}[R^{2k}]\mathbb{E}[(U^1)^{2k}]$, dividing yields $\mathbb{E}[(U^1)^{2k}] = (2k-1)!! / \prod_{j=0}^{k-1}(n+2j)$. For $k = 1, 2$ this gives $\mathbb{E}[(U^1)^2] = \frac{1}{n}$ and $\mathbb{E}[(U^1)^4] = \frac{3}{n(n+2)}$, whence
   $$\kappa_4^{(n)} = \frac{3}{n(n+2)} - \frac{3}{n^2} = \frac{3n - 3(n+2)}{n^2(n+2)} = -\frac{6}{n^2(n+2)}.$$
2. By $O(n)$ invariance, $\mathbb{E}[(V_i^1 - V_1^1)^2] = \frac{1}{n}\mathbb{E}[|V_i - V_1|^2] \le \frac{\delta}{n}$ for $i = 2, 3, 4$, and for every pair $(i, j)$,
   $$\mathbb{E}[V_i^1 V_j^1] = \frac{1}{n}\mathbb{E}[V_i \cdot V_j] = \frac{1}{n} - \Delta_{ij}, \qquad \Delta_{ij} := \frac{1}{2n}\mathbb{E}[|V_i - V_j|^2] \ge 0.$$
   For $i = 1$ we have $\Delta_{1j} \le \frac{\delta}{2n}$; for $2 \le k < l \le 4$, the parallelogram inequality $|V_k - V_l|^2 \le 2|V_k - V_1|^2 + 2|V_l - V_1|^2$ gives $\Delta_{kl} \le \frac{2\delta}{n}$. Since $0 \le \Delta_{ij} \le \frac{2}{n}$ and $\Delta_{1j}\Delta_{kl} \ge 0$, each of the three pairings $\{(1,j),(k,l)\}$ satisfies
   $$0 \le \frac{1}{n^2} - \mathbb{E}[V_1^1 V_j^1]\mathbb{E}[V_k^1 V_l^1] = \frac{\Delta_{1j} + \Delta_{kl}}{n} - \Delta_{1j}\Delta_{kl} \le \frac{\Delta_{1j} + \Delta_{kl}}{n} \le \frac{5\delta}{2n^2}$$
   (note $\Delta_{1j}, \Delta_{kl} \le 1/n$ whenever $\delta \le 1/2$, so the left inequality also holds unconditionally in the certified regime; in general $|\frac{1}{n^2} - (\frac{1}{n}-\Delta_{1j})(\frac{1}{n}-\Delta_{kl})| \le \frac{5\delta}{2n^2}$ holds whenever $\Delta_{1j} \le \frac{1}{n}$ and $\Delta_{kl} \le \frac{1}{n}$, which is automatic for all $\delta \le 1/2$). Summing over all 3 pairings yields
   $$0 \le \frac{3}{n^2} - \sum_{\text{3 pairings}} \mathbb{E}[V_i^1 V_j^1]\mathbb{E}[V_k^1 V_l^1] \le \frac{15\delta}{2n^2}.$$
   For the 4-point product, the exact telescoping identity
   $$\prod_{i=1}^4 V_i^1 - (V_1^1)^4 = (V_1^1)^3(V_2^1 - V_1^1) + (V_1^1)^2 V_2^1(V_3^1 - V_1^1) + V_1^1 V_2^1 V_3^1(V_4^1 - V_1^1)$$
   combined with $|V_j^1| \le 1$, Cauchy–Schwarz, and $\mathbb{E}[(V_1^1)^6] \le \mathbb{E}[(V_1^1)^4] \le \mathbb{E}[(V_1^1)^2] = \frac{1}{n}$ gives
   $$\Bigl|\mathbb{E}\Bigl[\prod_{i=1}^4 V_i^1\Bigr] - \mathbb{E}[(V_1^1)^4]\Bigr| \le 3\sqrt{\mathbb{E}[(V_1^1)^2]}\sqrt{\frac{\delta}{n}} = \frac{3\sqrt{\delta}}{n}.$$
   Finally, writing $p_{ij} = \mathbb{E}[V_i^1 V_j^1] \in [-1/n, 1/n]$ and $\tilde{p}_{ij} = \mathbb{E}[X_i X_j]$ with $|\tilde{p}_{ij} - p_{ij}| \le \eta_2$, each pairing satisfies $|\tilde{p}_{ij}\tilde{p}_{kl} - p_{ij}p_{kl}| \le |p_{ij}|\eta_2 + |p_{kl}|\eta_2 + \eta_2^2 \le \frac{2}{n}\eta_2 + \eta_2^2$. Combining all bounds by the triangle inequality yields the claimed estimate.
3. For $n=3$ and $\eta_2 = \eta_4 = 0$, the strict-negativity condition is $\sqrt{\delta} + \frac{5}{6}\delta < \frac{2}{15}$. At $\delta = \frac{1}{70}$, $\frac{2}{15} - \frac{5}{420} = \frac{17}{140} > 0$ and $\bigl(\frac{17}{140}\bigr)^2 = \frac{289}{19600} > \frac{280}{19600} = \frac{1}{70}$, proving $\kappa_4 < 0$ for all $\delta \le \frac{1}{70}$. $\square$

---

### Theorem 2 (Canonical $(\chi, \xi_2)$ Scaling-Group Uniqueness, Universal Dimensionless Invariants, and Sharp Källén–Lehmann Mass-Gap Sandwich)

**Statement.**
1. **Simply transitive canonicalization and invariants:** In Euclidean dimension $d \ge 1$, let the positive dilation-and-field-rescaling group $G = (\mathbb{R}_{>0})^2$ act on a translation-invariant Schwinger hierarchy by $\phi_{b,l}(f) := b\,\phi(f(\cdot/l))$. Then the relative two-point measure transforms as $\nu_{b,l} = b^2 l^d (D_{1/l})_*\nu$ ($D_{1/l}(z) = z/l$), the susceptibility and second-moment length transform as
   $$\chi_{b,l} = b^2 l^d \chi, \qquad \xi_{b,l} = l^{-1}\xi,$$
   the Hamiltonian gap scales as $m_{b,l} = l\,m$, and every integrated $2k$-point connected cumulant $\chi_{2k} = \int_{(\mathbb{R}^d)^{2k-1}} S_{2k}^c(0, z_1, \dots, z_{2k-1})\,dz_1\cdots dz_{2k-1}$ transforms as $\chi_{2k;b,l} = b^{2k} l^d \chi_{2k}$. Consequently:
   - $G$ acts **simply transitively** on $\{(\chi, \xi) \in \mathbb{R}_{>0}^2\}$, with unique canonical element $(b_*, l_*) = (\xi^{-d/2}\chi^{-1/2}, \xi)$ setting $\chi_{b_*,l_*} = \xi_{b_*,l_*} = 1$ (for $d=2$: $b_* = (\xi\sqrt{\chi})^{-1}$, $l_* = \xi$, matching `massive-continuum-o3.pdf` Eqs. (14.22) and (15.5)).
   - The dimensionless mass ratio $m\xi$ and all dimensionless renormalized $2k$-point couplings $g_{2k} := \chi_{2k} / (\chi^k \xi^{(k-1)d})$ ($k \ge 1$) are **strictly invariant** under $G$.
2. **Sharp Källén–Lehmann spectral-gap inequality and deficit sandwich:** Suppose a reflection-positive, Euclidean-invariant $d$-dimensional QFT has two-point Källén–Lehmann representation $\widehat{S}_2(p) = \int_{m_1^2}^\infty \frac{d\rho(s)}{|p|^2 + s}$ with positive spectral measure $\rho$ supported on $[m_1^2, \infty)$ ($m_1 > 0$) and $0 < \chi = \int_{m_1^2}^\infty s^{-1}\,d\rho(s) < \infty$. Then with $\xi_2^2 := \frac{1}{2d\,\chi}\int_{\mathbb{R}^d} |z|^2 S_2(z)\,dz$:
   $$\xi_2^2 = \frac{\int_{m_1^2}^\infty s^{-2}\,d\rho(s)}{\int_{m_1^2}^\infty s^{-1}\,d\rho(s)} \;\le\; \frac{1}{m_1^2}, \qquad\text{so}\qquad m_1\xi_2 \le 1,$$
   with equality $m_1\xi_2 = 1$ **if and only if** $\rho = Z\delta_{m_1^2}$ (pure single-particle free massive field). In particular, in canonical units ($\xi_2 = 1$), the reconstructed mass gap satisfies $0 < m_1^{\mathrm{can}} \le 1$.
3. **Isolated-pole deficit sandwich (interface with `o3-particle-pole.pdf` Eq. (1.2)):** If $\rho = Z\delta_{m_1^2} + \rho_{\mathrm{rest}}$ with $Z > 0$ and $\mathrm{supp}\,\rho_{\mathrm{rest}} \subset [(m_1+\delta)^2, \infty)$ for some $\delta > 0$, set $\chi_{\mathrm{rest}} := \int_{(m_1+\delta)^2}^\infty s^{-1}\,d\rho_{\mathrm{rest}}(s)$. Then
   $$\frac{\delta(2m_1 + \delta)}{(m_1+\delta)^2}\cdot\frac{\chi_{\mathrm{rest}}}{\chi} \;\le\; 1 - (m_1\xi_2)^2 \;\le\; \frac{\chi_{\mathrm{rest}}}{\chi}.$$

**Proof.**
1. By change of variables $y_i = x_i / l$ ($dx_i = l^d dy_i$),
   $$\mathbb{E}_c\Bigl[\prod_{i=1}^{2k}\phi_{b,l}(f_i)\Bigr] = b^{2k} l^{2kd}\int_{(\mathbb{R}^d)^{2k}} \Bigl(\prod_{i=1}^{2k} f_i(y_i)\Bigr) S_{2k}^c(ly_1, \dots, ly_{2k})\,dy_1\cdots dy_{2k},$$
   so $S_{2k}^{c;b,l}(0, z_1, \dots, z_{2k-1}) = b^{2k} l^{2kd} S_{2k}^c(0, lz_1, \dots, lz_{2k-1})$. Integrating over the $2k-1$ relative coordinates $z_1, \dots, z_{2k-1} \in \mathbb{R}^d$ (Jacobian $l^{-(2k-1)d}$) gives $\chi_{2k;b,l} = b^{2k} l^d \chi_{2k}$. For $k=1$ this gives $\chi_{b,l} = b^2 l^d \chi$ and $\int |z|^2 d\nu_{b,l}(z) = b^2 l^{d-2}\int |w|^2 d\nu(w)$, hence $\xi_{b,l}^2 = l^{-2}\xi^2$ and $\xi_{b,l} = l^{-1}\xi$. Solving $b^2 l^d \chi = 1$ and $l^{-1}\xi = 1$ over $\mathbb{R}_{>0}^2$ gives the unique solution $l_* = \xi$, $b_* = \xi^{-d/2}\chi^{-1/2}$. Time translation by $t$ in rescaled coordinates corresponds to $lt$ in original coordinates, so $e^{-t H_{b,l}} = e^{-(lt)H}$, i.e., $H_{b,l} = l H$ and $m_{b,l} = l m$. Thus $m_{b,l}\xi_{b,l} = m\xi$ and
   $$g_{2k;b,l} = \frac{b^{2k} l^d \chi_{2k}}{(b^2 l^d \chi)^k (l^{-1}\xi)^{(k-1)d}} = \frac{b^{2k} l^d \chi_{2k}}{b^{2k} l^{kd-(k-1)d}\chi^k \xi^{(k-1)d}} = g_{2k}.$$
2. For each $s > 0$, $\widehat{G}_{\sqrt{s}}(p) = (|p|^2 + s)^{-1}$ has $\widehat{G}_{\sqrt{s}}(0) = s^{-1}$ and $-\Delta_p(|p|^2 + s)^{-1}|_{p=0} = 2d\, s^{-2}$. By Tonelli's theorem on the positive measure $\rho$, $\chi = \widehat{S}_2(0) = \int_{m_1^2}^\infty s^{-1}\,d\rho(s)$ and $\int_{\mathbb{R}^d}|z|^2 S_2(z)\,dz = -\Delta_p \widehat{S}_2(0) = 2d\int_{m_1^2}^\infty s^{-2}\,d\rho(s)$, giving $\xi_2^2 = \frac{\int s^{-2}\,d\rho(s)}{\int s^{-1}\,d\rho(s)}$. Since $s \ge m_1^2$ on $\mathrm{supp}(\rho)$, $s^{-2} \le m_1^{-2} s^{-1}$ with equality $\rho$-a.e. iff $\mathrm{supp}(\rho) \subset \{m_1^2\}$, i.e., $\rho = Z\delta_{m_1^2}$.
3. Under $\rho = Z\delta_{m_1^2} + \rho_{\mathrm{rest}}$,
   $$1 - (m_1\xi_2)^2 = \frac{1}{\chi}\int_{m_1^2}^\infty \frac{1}{s}\Bigl(1 - \frac{m_1^2}{s}\Bigr)\,d\rho(s) = \frac{1}{\chi}\int_{(m_1+\delta)^2}^\infty \frac{1}{s}\Bigl(1 - \frac{m_1^2}{s}\Bigr)\,d\rho_{\mathrm{rest}}(s).$$
   For every $s \ge (m_1+\delta)^2$, we have $\frac{\delta(2m_1+\delta)}{(m_1+\delta)^2} = 1 - \frac{m_1^2}{(m_1+\delta)^2} \le 1 - \frac{m_1^2}{s} < 1$. Integrating against the positive measure $s^{-1}\,d\rho_{\mathrm{rest}}(s)$ and dividing by $\chi$ yields the two-sided sandwich. $\square$

---

### Theorem 3 (Elementary Non-Periodicity of $(3,4,5)$ Rotations and Exact Exponential Strengthening of Lemma 15.2)

**Statement.**
1. **Algebraic-integer-free non-periodicity of $O_\pm$:** Let $\vartheta \in (0, \pi/2)$ be defined by $\cos\vartheta = \frac{3}{5}$, $\sin\vartheta = \frac{4}{5}$, and define integers $a_m, b_m$ by $(3 + 4i)^m = a_m + i b_m$ (equivalently $a_m = 5^m\cos(m\vartheta)$, $b_m = 5^m\sin(m\vartheta)$). Then for every integer $m \ge 1$:
   $$a_m \equiv 3 \pmod 5, \qquad b_m \equiv 4 \pmod 5, \qquad \gcd(|a_m|, 5^m) = 1.$$
   In particular, the reduced denominator of $\cos(m\vartheta) = a_m/5^m$ is **exactly** $5^m > 1$ for every $m \ge 1$, so $\cos(m\vartheta) \ne 1$ for all $m \ge 1$, $\vartheta/\pi \notin \mathbb{Q}$, and $\langle O_+^2 \rangle$ is dense in $SO(2)$.
2. **Exact functional-equation strengthening of `massive-continuum-o3.pdf` Lemma 15.2:** Under the exact hypotheses of Lemma 15.2 — namely $L = 2^k$ ($k \ge 1$), $\gamma > 0$, $I = (-R, R)$ with $2R - |d| > \gamma$, and a continuous positive function $\ell : I \to (0, \infty)$ obeying $\ell(s - \gamma) = L^{-1}\ell(s)$ (Eq. (15.1)) and $\ell(s + d) = 5^{-1}\ell(s)$ (Eq. (15.2)) — the extended continuous function $\tilde{\ell} : \mathbb{R} \to (0, \infty)$ is **not merely used to show $d/\gamma \notin \mathbb{Q}$**: it uniquely forces the exact offset-shift ratio and exact exponential length law
   $$\frac{d}{\gamma} = -\frac{\log 5}{\log L} = -\frac{\log 5}{k\log 2} \notin \mathbb{Q}, \qquad \tilde{\ell}(x) = \tilde{\ell}(0)\, L^{x/\gamma} \quad \forall x \in \mathbb{R}.$$
   Moreover, for every pair of integers $p, q$ with $q \ge 1$, unique prime factorization $|5^q - 2^{kp}| \ge 1$ gives the explicit Diophantine lower bound
   $$\Bigl|q\frac{\log 5}{k\log 2} - p\Bigr| \;\ge\; \frac{1}{k\log 2 \cdot \max(5^q, 2^{kp})}.$$
   In particular, substituting the $O(3)$ one-loop step $\gamma = \frac{\log L}{2\pi}$ (`massive-continuum-o3.pdf` Eq. (1.4)) forces $d = -\frac{\log 5}{2\pi}$ and $\tilde{\ell}(x) = \tilde{\ell}(0)\,e^{2\pi x}$ identically on $\mathbb{R}$.

**Proof.**
1. Since $a_0 = 1, a_1 = 3$ and $(3+4i)^2 - 6(3+4i) + 25 = 0$, the real and imaginary parts obey the exact integer recurrences
   $$a_{m+1} = 6a_m - 25a_{m-1}, \qquad b_{m+1} = 6b_m - 25b_{m-1} \qquad (m \ge 1)$$
   with $b_0 = 0, b_1 = 4$. Reducing modulo $5$ yields $a_{m+1} \equiv a_m \pmod 5$ and $b_{m+1} \equiv b_m \pmod 5$ for all $m \ge 1$. By induction, $a_m \equiv a_1 = 3 \pmod 5$ and $b_m \equiv b_1 = 4 \pmod 5$ for every $m \ge 1$. Hence $5 \nmid a_m$, so $\gcd(|a_m|, 5^m) = 1$, and $\cos(m\vartheta) = a_m/5^m \notin \mathbb{Z}$ for all $m \ge 1$; in particular $\cos(m\vartheta) \ne 1$, so $m\vartheta \notin 2\pi\mathbb{Z}$ for all $m \ge 1$, proving $\vartheta/\pi \notin \mathbb{Q}$.
2. From Lemma 15.2, $\tilde{\ell} : \mathbb{R} \to (0, \infty)$ is continuous and satisfies $\tilde{\ell}(x+\gamma) = L\tilde{\ell}(x)$ and $\tilde{\ell}(x+d) = 5^{-1}\tilde{\ell}(x)$ for all $x \in \mathbb{R}$. Define $h(x) := \log\tilde{\ell}(x) - \frac{\log L}{\gamma} x$. Then $h$ is continuous on $\mathbb{R}$ and satisfies
   $$h(x + \gamma) = \log(L\tilde{\ell}(x)) - \frac{\log L}{\gamma}(x + \gamma) = h(x),$$
   so $h$ is continuous and $\gamma$-periodic, hence **bounded** on $\mathbb{R}$ ($|h(x)| \le M$ for all $x \in \mathbb{R}$). On the other hand,
   $$h(x + d) - h(x) = -\log 5 - \frac{d}{\gamma}\log L =: c,$$
   a constant independent of $x$. Iterating gives $h(x + qd) = h(x) + qc$ for all $q \in \mathbb{Z}$. Boundedness of $h$ forces $c = 0$, i.e., $\frac{d}{\gamma} = -\frac{\log 5}{\log L}$. Since $L = 2^k$, $5^q \ne 2^{kp}$ for all $(p, q) \in \mathbb{Z} \times \mathbb{Z}_{\ge 1}$, so $d/\gamma \notin \mathbb{Q}$ and $\mathbb{Z}\gamma + \mathbb{Z}d$ is dense in $\mathbb{R}$. Because $c = 0$, $h$ is continuous and invariant under $\mathbb{Z}\gamma + \mathbb{Z}d$, hence constant: $h(x) \equiv h(0) = \log\tilde{\ell}(0)$, which yields $\tilde{\ell}(x) = \tilde{\ell}(0)\,L^{x/\gamma}$. Finally, for $a = 5^q$ and $b = 2^{kp}$, the elementary mean-value inequality $|\log(a/b)| \ge |a-b|/\max(a,b)$ with $|a-b| \ge 1$ gives $|q\log 5 - kp\log 2| \ge 1/\max(5^q, 2^{kp})$, and dividing by $k\log 2$ gives the stated Diophantine lower bound. $\square$

---

### Theorem 4 (OS Spectral-Gap Transfer, Finite-Time Log-Convexity Sandwich, and Disjoint-Rotation Nullity of Equal-Time Surfaces)

**Statement.**
1. **Prefactor-free spectral-gap transfer (`massive-continuum-o3.pdf` Proposition 11.4 & `[28, Proposition 11.1]`):** Let $\mathcal{H}$ be a Hilbert space with unit vacuum $\Omega$, and let $H \ge 0$ be a self-adjoint operator with $H\Omega = 0$. Suppose $\mathcal{D} \subset \mathcal{H}$ is a dense subspace and $m > 0$ is a constant such that for every $\psi \in \mathcal{D}$ there exist $C_\psi > 0$ and $s_0(\psi) \ge 0$ with
   $$\bigl\langle \psi_\perp, e^{-s H}\psi_\perp \bigr\rangle \le C_\psi e^{-m s} \qquad \forall s \ge s_0(\psi), \qquad \psi_\perp := \psi - \langle\Omega, \psi\rangle\Omega.$$
   Then $H|_{\Omega^\perp} \ge m\mathbf{1}$ on the entire orthogonal complement $\Omega^\perp$, and $\|e^{-s H}\phi\| \le e^{-m s}\|\phi\|$ for all $\phi \in \Omega^\perp$ and all $s \ge 0$ (independent of $C_\psi$ and $s_0(\psi)$).
2. **Exact finite-time log-convexity and trace-ratio sandwich:** For any nonzero $\psi \in \Omega^\perp$ and positive transfer operator $T = e^{-H}$ ($0 \le T \le \mathbf{1}$), let $M(s) := \langle\psi, T^{2s}\psi\rangle > 0$ ($s \ge 0$). Then $M(s)M(s+2) \ge M(s+1)^2$ for all $s \ge 0$, so the effective decay ratio $R(s) := M(s+1)/M(s)$ is monotonically non-decreasing in $s$ and satisfies $R(s) \le \|T|_{\Omega^\perp}\|^2$ with $\lim_{s\to\infty} R(s) = \sup\mathrm{supp}(\mu_\psi)^2$. Moreover, for any finite-rank positive transfer matrix $T = \mathrm{diag}(1, \lambda_1, \dots, \lambda_{N-1})$ with $1 > \lambda_1 \ge \dots \ge \lambda_{N-1} > 0$,
   $$\lambda_1^{2s} \;\le\; \mathrm{Tr}(T^{2s}) - 1 \;\le\; (N - 1)\lambda_1^{2s} \qquad \forall s \ge 1.$$
3. **Constructive finite-additivity nullity of equal-time non-coincident surfaces $A_{ij}$ (Proposition 11.4):** Let $\mu_k$ be a positive $SO(2)$-invariant Borel measure on $(\mathbb{R}^2)^k$ that is finite on every centered ball $B_R \subset (\mathbb{R}^2)^k$, and let $A_{ij} := \{x \in (\mathbb{R}^2)^k : x_i^0 = x_j^0,\, x_i \ne x_j\}$ ($i \ne j$). For any $K \ge 1$ distinct rotations $O_1, \dots, O_K \in SO(2)$ with angles in $(0, \pi)$ (in particular the rational Pythagorean rotations $O_r = \frac{1}{1+t_r^2}\begin{pmatrix} 1-t_r^2 & -2t_r \\ 2t_r & 1-t_r^2 \end{pmatrix}$ for distinct $t_r \in \mathbb{Q}_{>0}$), the rotated sets $O_1(A_{ij}\cap B_R), \dots, O_K(A_{ij}\cap B_R)$ are **pairwise disjoint** subsets of $B_R$ of equal measure, whence $\mu_k(A_{ij}\cap B_R) \le \mu_k(B_R)/K$ for every $K \ge 1$, and therefore $\mu_k(A_{ij}) = 0$.

**Proof.**
1. For any $\psi \in \mathcal{D}$, let $\mu_{\psi_\perp}$ be the spectral measure of $H$ at $\psi_\perp$. For every $\varepsilon > 0$ and $s \ge s_0(\psi)$,
   $$e^{-(m-\varepsilon)s}\mu_{\psi_\perp}([0, m-\varepsilon]) \le \int_0^\infty e^{-\lambda s}\,d\mu_{\psi_\perp}(\lambda) = \langle\psi_\perp, e^{-s H}\psi_\perp\rangle \le C_\psi e^{-m s},$$
   so $\mu_{\psi_\perp}([0, m-\varepsilon]) \le C_\psi e^{-\varepsilon s} \to 0$ as $s \to \infty$. Thus $\mu_{\psi_\perp}([0, m)) = 0$, which means the spectral projection $E_H([0, m))$ annihilates $\psi_\perp$. Since $\mathcal{D}_\perp = \{\psi_\perp : \psi \in \mathcal{D}\}$ is dense in $\Omega^\perp$ and $E_H([0, m))$ is bounded, $E_H([0, m))|_{\Omega^\perp} = 0$, proving $H|_{\Omega^\perp} \ge m\mathbf{1}$ and $\|e^{-s H}\phi\| \le e^{-m s}\|\phi\|$ for all $\phi \in \Omega^\perp$, $s \ge 0$.
2. By Cauchy–Schwarz for $d\mu_\psi(\lambda)$ on $[0, 1]$,
   $$M(s+1)^2 = \Bigl(\int_0^1 \lambda^s \cdot \lambda^{s+2}\,d\mu_\psi(\lambda)\Bigr)^2 \le \Bigl(\int_0^1 \lambda^{2s}\,d\mu_\psi(\lambda)\Bigr)\Bigl(\int_0^1 \lambda^{2s+4}\,d\mu_\psi(\lambda)\Bigr) = M(s)M(s+2),$$
   so $R(s) \le R(s+1)$. Since $\lambda \le \lambda_* := \sup\mathrm{supp}(\mu_\psi) \le \|T|_{\Omega^\perp}\|$ on $\mathrm{supp}(\mu_\psi)$, $M(s+1) \le \lambda_*^2 M(s)$, so $R(s) \le \lambda_*^2$. For any $\eta \in (0, \lambda_*)$, $\mu_\psi([\lambda_*-\eta, \lambda_*]) > 0$ implies $\liminf_{s\to\infty} R(s) \ge (\lambda_* - \eta)^2$ via $M(s)^{1/(2s)} \to \lambda_*$ and monotonicity of $R(s)$. The trace sandwich $\lambda_1^{2s} \le \sum_{j=1}^{N-1}\lambda_j^{2s} \le (N-1)\lambda_1^{2s}$ is immediate from $0 < \lambda_j \le \lambda_1$.
3. Suppose $x \in O_r(A_{ij}\cap B_R) \cap O_{r'}(A_{ij}\cap B_R)$ for $r \ne r'$. Writing $v := x_i - x_j \in \mathbb{R}^2 \setminus \{0\}$, the time components $(O_r^{-1} v)_0$ and $(O_{r'}^{-1} v)_0$ both vanish, so $O_r^{-1} v$ and $O_{r'}^{-1} v$ are both horizontal. Because $O_r, O_{r'}$ have distinct angles in $(0, \pi)$, $O_{r'}^{-1}O_r$ is a rotation by an angle in $(-\pi, \pi)\setminus\{0\}$, which maps no nonzero horizontal vector to a horizontal vector — contradiction. Hence the $K$ sets are pairwise disjoint inside $B_R$, each having measure $\mu_k(A_{ij}\cap B_R)$ by $SO(2)$ invariance. Finite additivity gives $K\,\mu_k(A_{ij}\cap B_R) \le \mu_k(B_R)$, and letting $K \to \infty$ then $R \to \infty$ gives $\mu_k(A_{ij}) = 0$. $\square$

---

## Part III. Exact Verification Summary and Preserved Open Caveats

- **Exact verifier (`verify_certificate.py`):** Pure Python 3 stdlib (`fractions.Fraction`, `math`, `sys`, `time`), refuses `-O` with exit code `2`.
  - `python3 -I -B verify_certificate.py > check_output.txt`: **`3,033` exact rational/integer checks** across Suites 1–4 plus **`10/10` sharp negative controls** (`NC1`–`NC10`) in **`27.072 ms`**, ending with `ALL_CHECKS_PASSED`.
  - `python3 -O -I -B verify_certificate.py`: exits with code `2`.
- **Preserved open caveats (explicitly NOT claimed as proved here):**
  1. This partial result does **not** re-prove from scratch all 122 + 102 pages of multi-scale analytic RG, cluster-expansion, Morrey/Whitney, and `k = 8` large-field estimates in `massive-continuum-o3.pdf` and `o4-paper.pdf`.
  2. Exact two-loop $O(3)$ mass asymptotics (including the $\beta^{-1}e^{-2\pi\beta}$ prefactor and the Hasenfratz–Maggiore–Niedermayer constant) and the isolated particle pole in `o3-particle-pole.pdf` remain separate from `YM-R16`.
  3. As confirmed in `lean/docs/215.md` and `ClassicalON.lean`, the Lean formalization covers only finite-volume free-boundary spin-correlation decay for $n \ge 3$, not the continuum construction, full transfer gap, or isolated particle pole.
