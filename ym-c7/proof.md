# PC-141 / YM-C7: Independent Audit of Nissim's Center-Neutral Perimeter Preprint & Lean Formalization, Sharp Outer-Rung One-Edge Seed, $g_0$-Retaining Reflection Positivity, Torus RP Dichotomy, and Explicit Kotecký–Preiss Strong-Coupling Threshold

## 0. Scope, Notation, and Conventions

We study pure lattice Yang–Mills theory on $\mathbb{Z}^d$ ($d \ge 3$) with compact connected Lie gauge group $G$, faithful continuous unitary action representation $\sigma : G \to U(V)$ ($n := \dim_{\mathbb{C}} V \ge 1$), and center-neutral continuous unitary Wilson representation $\tau : G \to U(S)$ ($r := \dim_{\mathbb{C}} S \ge 1$, $\tau|_{Z(G)} = \mathrm{id}_S$).

- **Action convention (Nissim pinned commit `761039e`, Definition 1.4):**
  $$S_{G,\sigma,\Lambda,\beta}(Q) := \beta \sum_{p \in P_\Lambda} \chi_\sigma(Q_p) = 2\beta \sum_{p \in P_\Lambda^+} \operatorname{Re} \chi_\sigma(Q_p),$$
  where $P_\Lambda$ (resp. $P_\Lambda^+$) denotes oriented (resp. unoriented / positively oriented) plaquettes of $\Lambda$, and $\chi_\sigma(Q) = \operatorname{Tr} \sigma(Q)$.
- **OpenRSI YM-C7 convention ($b$):** $S(U) = b \sum_{p \in P_\Lambda^+} \operatorname{Re}\operatorname{Tr}\sigma(U_p)$, so the exact dictionary is **$b = 2\beta$** ($\beta = b/2$). Every formula below is stated in $\beta$ and translated into $b = 2\beta$ for $SO(3)$.
- **Normalized rectangular Wilson loop:** For a coordinate rectangle $\ell_{R,T}$ of integer side lengths $R, T \ge 1$ (perimeter $|\ell_{R,T}| = 2(R+T)$),
  $$W_{\ell_{R,T}}^\tau(Q) := \frac{1}{\dim \tau} \chi_\tau(Q_{\ell_{R,T}}), \qquad w_{R,T} := \langle W_{\ell_{R,T}}^\tau \rangle.$$

**Explicit scope and non-claims:** This work proves strictly sharper explicit all-coupling one-edge seeds and perimeter constants under Assumption 1.6, proves an exact finite-volume torus reflection-positivity dichotomy (cubic vs. diagonal-period tori), and discharges Assumption 1.6 explicitly on an exact rational strong-coupling interval $0 < \beta \le \beta_0(G,\sigma,d)$. It does **not** prove Assumption 1.6 at arbitrary weak coupling $\beta > 0$, does **not** claim a universal perimeter bound for arbitrary non-reflection-positive Gibbs states, and does **not** claim a continuum Yang–Mills mass gap.

---

## 1. Independent Verification & Audit of Pinned Primary Sources

We directly inspected all three primary sources:
1. **R. Nissim's pinned repository** `rn9801/Perimeter-law-lower-bound-for-center-neutral-Yang-Mills-theories` at commit `761039e3179793740c887f16e8b42b4b1579ce6b` (`paper/main.pdf`, `comparison/PAPER_LEAN_COMPARISON.md`, `docs/MATHEMATICAL_ASSUMPTIONS.md`, `docs/STATUS.md`, `docs/validation/2026-11-17/README.md`, `docs/validation/2026-11-17/compiled-axiom-audit.log`, and Lean source files `InfiniteVolumePerimeterLawStatement.lean`, `InfiniteVolumeQuantitative.lean`, `OneLink/CouplingLowerBound.lean`, `OneLink/CenterNeutralLowerBound.lean`).
2. **`arXiv:2605.16162v2`** (`https://arxiv.org/pdf/2605.16162v2`).
3. **Prior accepted Physics Commons YM-C7 submissions** `#4243` and `#4258`.

### 1.1 Primary-Source Identification Finding
Direct comparison of `paper/main.pdf` (1,686 text lines, 19 pages) and `arXiv:2605.16162v2` (1,506 text lines) shows that **`arXiv:2605.16162v2` is Nissim's earlier strong-coupling $SO(3)$ preprint `[Nis26]`** (*Theorem 1.1*: failure of Wilson's confinement criterion for a.e. $\beta \in (0, \beta^*(d))$ via cluster expansion + complex analysis, which belongs to YM-B17), whereas the actual YM-C7 all-coupling center-neutral perimeter-law preprint (*Theorem 1.9, Assumption 1.6, Remark 1.7, Lemma 2.20, Remark 2.26*) is `paper/main.pdf` at pinned commit `761039e`.

### 1.2 Independent Mathematical Verification of Nissim's Theorem 1.9 (`761039e`)
We independently verified every step of `paper/main.pdf`:
- **Lemma 2.4 & Lemma 2.5 (Conjugation-span intertwiner):** $\ker(\operatorname{Ad}_\sigma) = Z(G)$ by faithfulness of $\sigma$; $\mathcal{A}_\sigma$ is a unital self-adjoint point-separating subalgebra of $C(G/Z(G); \mathbb{C})$, hence uniformly dense by complex Stone–Weierstrass; for any nonzero $v \in S$, the Haar integral $T(M) = \int_{\tilde G} \langle M, \widetilde{\operatorname{Ad}}_\sigma(R)^{\otimes m} Y \rangle \tau(R)v\,dR$ is a nonzero $G$-intertwiner $W_\sigma^{\otimes m} \to S$. **Verified valid.**
- **Lemma 2.19 (Forest gauge fixing):** Fixing the edges crossing a bond hyperplane $\{x_k = 1/2\}$ in $\Lambda_L^k$ to $\mathrm{id}$ is valid because the crossing edges are pairwise vertex-disjoint (a matching, hence cycle-free). **Verified valid.**
- **Lemma 2.20 & Remark 2.21 (One-edge positivity):** Removing the $|J| = 3m+1$ comb crossing plaquettes leaves a positive kernel $w(Q,Q') = \sum_\nu f_\nu(Q)\overline{f_\nu(Q')}$. Expanding the deleted factors gives $\sum_\alpha \frac{\beta^{|\alpha|}}{\alpha!} p_\alpha(Q)\overline{p_\alpha(Q')}$; weighted Cauchy–Schwarz at homogeneous degree $D = m(m+3)$ yields $\frac{\beta^D}{C_\Phi}\iint \|\Phi(Q)\|^2 \|\Phi(Q')\|^2 w(Q,Q')\,dQ\,dQ'$. Conditioning on edges outside $J$ gives at most $2(2d-3)|J|$ half-box plaquettes of oscillation $\le 4\beta n$ plus denominator $\le e^{2\beta n|J|}$, yielding $c = \frac{a^2}{2C_\Phi}\beta^D e^{-K_{\mathrm{Nissim}}\beta}$ with $K_{\mathrm{Nissim}} = 2n(8d-11)(3m+1)$. **Verified valid** (though quantitatively loose in four respects sharpened in Theorem 1 below).
- **Lemmas 2.22–2.24 & Theorem 1.9 propagation:** Under Assumption 1.6 (common weak limit along all $d$ elongated-box exhaustions $\Lambda_L^i$), site, bond, diagonal, and anti-diagonal reflection positivity hold in $\mu$, yielding $g_n \ge c^n$, $L_{n,n} \ge c^{2n}$, $w_{n,n} \ge c^{4n}/r$, and by coordinate log-convexity/monotonicity $w_{R,T} \ge w_{\max(R,T),\max(R,T)} \ge c^{4\max(R,T)}/r \ge \exp(-C_\beta |\ell_{R,T}|)$ with $C_\beta = 2\log(1/c) + \frac{1}{4}\log r = O(1 + \beta + |\log\beta|)$. **Verified valid.**

### 1.3 Direct Audit of Nissim's Lean 4 Formalization (`761039e`)
Neither `#4243` nor `#4258` audited the Lean formalization (`#4258` explicitly noted: *"no check of the separate Lean files"*). Our direct inspection of `761039e` establishes:
1. **Axiom footprint & build status:** All 157 tracked Lean modules (2,673 project declarations) compiled under Lean 4.30.0, passed `leanchecker` kernel replay, and passed the official Lean Comparator `v4.30.0` against `headlineStatement_iff_contract`. Zero `sorry`, `admit`, `sorryAx`, `native_decide`, custom axioms, or unsafe declarations exist; the transitive axiom footprint of `centerNeutralInfiniteVolumePerimeterLaw` and `centerNeutralUniformCouplingPerimeterLaw` is strictly the three standard axioms `propext`, `Classical.choice`, `Quot.sound`.
2. **Retained native-codegen diagnostic:** The build logs retain five Lean 4.30 native-code-generation `PANIC` diagnostics on the auxiliary definition `conjSpanTraceToDual` (proof objects passed kernel replay, but native-code execution of that auxiliary definition is not certified).
3. **Exact Paper-to-Lean Correspondences & Discrepancies:**
   - **Exponential decay rate:** Paper Remark 2.26 has $K_{\mathrm{Nissim}} = 2n(8d-11)(3m+1)$ (for $SO(3)$: $192d - 264$, i.e. $312$ in $d=3$, $504$ in $d=4$), whereas Lean `OneLink/CouplingLowerBound.lean` uses the more conservative $K_{\mathrm{Lean}} = 20 d n |E| = 20 d n (3m+1)$ (for $SO(3)$: $240d$, i.e. $720$ in $d=3$, $960$ in $d=4$).
   - **Prefactor & constant assembly:** Lean's `conjSpanOneLinkPrefactor` divides by an extra $N! (2n)^N$ ($N = m(m+3)$) and sets $c_0 = |\log A_1| + N + K_1 + 1$, $C = 2c_0 + |\log r|/4$, rather than certifying Remark 2.26's sharper prefactor $a^2/(2C_\Phi)$.
   - **Degree $m=0$:** Paper Lemma 2.5 chooses $m \ge 1$; Lean permits $m = 0$ (trivial/constant screening field, harmless).
   - **Expository examples:** Paper Examples 2.7–2.9 ($SO(3)$, $SO(2N+1)$, adjoint $SU(3)$) and Appendix A's Haar integral are not in Lean's headline proof path.
   - **Thermodynamic-limit hypothesis:** Lean's `IsTranslationInvariantPaperFreeBoundaryLimit` requires weak convergence along all $d$ elongated-box directions (faithfully matching Assumption 1.6); its `.unique` lemma states uniqueness of the common local limit, not uniqueness of all DLR Gibbs states at arbitrary $\beta > 0$.

### 1.4 Relation to Prior Accepted PC-141 Submissions (`#4243`, `#4258`)
- `#4243` proved $K(b) = O(1 + \log(1/b))$ for $0 < b \le 1$ and $K(b) = O(b^{-1/(d+2)})$ for $b \ge 1$ in a constructed translation-invariant Gibbs state (mixing limits with different period lattices).
- `#4258` proved $K(b) = O_d(b^{-1/d})$ ($d \ge 5$) and $K(b) = O(b^{-1/3})$ ($d = 3, 4$) for $b \ge 1$ in the defining $SO(3)$ action in a constructed symmetric state, without auditing the Lean formalization, without sharp closed-form constants for $SO(3)$/$SO(2N+1)$/$SU(3)$-adjoint one-edge seeds, without $g_0$-retaining RP propagation, and without an explicit Kotecký–Preiss strong-coupling threshold discharging Assumption 1.6.

---

## 2. Theorem 1: Sharp Outer-Rung, Exact-Oscillation, Real-Orthogonal One-Edge Seed and $g_0$-Retaining Reflection Positivity

Let $G$ be a compact connected Lie group, $\sigma : G \to U(V)$ faithful unitary ($n = \dim V$), and $\tau : G \to U(S)$ center-neutral unitary ($r = \dim S$). Fix a nonzero intertwiner $T : W_\sigma^{\otimes m} \to S$ ($m \ge 1$) normalized so that the comb endpoint field $\Phi_x^{ij}(Q) := T(\sigma(Q_{\ell_1}) \otimes \dots \otimes \sigma(Q_{\ell_m}))$ satisfies $\|\Phi_x^{ij}(Q)\|_S \le 1$ for all $Q$. Define:
- the **exact group trace oscillation**
  $$\Delta_\sigma := \max_{g \in G} \operatorname{Re}\chi_\sigma(g) - \min_{g \in G} \operatorname{Re}\chi_\sigma(g) \le 2n,$$
- the **real-representation indicator** $\kappa_\sigma := 2$ if $\sigma(G) \subset O(n)$ in some orthonormal basis of $V$ (e.g. $SO(n)$ defining) and $\kappa_\sigma := 1$ otherwise,
- the **exact Haar second moment** $a := \int_{G^m} \|T(\sigma(U_1)\otimes\dots\otimes\sigma(U_m))\|^2\,dU_1\dots dU_m > 0$,
- the **degree** $D := m(m+3)$ and **polynomial coefficient sum** $C_\Phi := \sum_{|\alpha|=D} \alpha! \|v_\alpha\|^2 > 0$ (expanded in real entries $\sigma(Q_b)_{rs}$ when $\kappa_\sigma = 2$, and in entries plus conjugates when $\kappa_\sigma = 1$).

### Theorem 1 (Sharp All-Coupling One-Edge Seed and $g_0$-Retaining Perimeter Bound)
For every $d \ge 3$ and every $\beta > 0$:

**(1) Sharp One-Edge Lower Bound.** In every finite elongated box $\Lambda_L^k$ containing both combs (and hence in the infinite-volume limit $\mu$ whenever Assumption 1.6 holds, as well as on every even cubic torus $\mathbb{T}_{2L}^d$ with $L \ge m + 2$),
$$g_1(\beta) := \langle O_e^{ij} \rangle \ge c_{\mathrm{sharp}}(\beta) := \frac{a^2}{C_\Phi} (\kappa_\sigma \beta)^D \exp\!\big(-K_{\mathrm{sharp}} \beta\big),$$
where
$$K_{\mathrm{sharp}} := 4 \Delta_\sigma \big((2d - 4)m + 1\big) + 2n(3m + 1).$$
For all $d \ge 3$ and $m \ge 1$, $K_{\mathrm{sharp}} < K_{\mathrm{Nissim}} = 2n(8d-11)(3m+1) < K_{\mathrm{Lean}} = 20dn(3m+1)$.

**(2) $g_0$-Retaining Reflection-Positivity Propagation.** Under Assumption 1.6 (or in any translation- and axis-swap-invariant state satisfying site, bond, diagonal, and anti-diagonal RP), letting $g_0(\beta) := \langle \|\Phi_0^{ij}\|^2 \rangle \in (0, 1]$, every coordinate rectangle $\ell_{R,T}$ ($R, T \ge 1$) satisfies
$$w_{n,n} \ge \frac{g_0(\beta)}{\dim \tau} \left(\frac{g_1(\beta)}{g_0(\beta)}\right)^{4n}, \qquad w_{R,T} \ge \frac{g_0(\beta)}{\dim \tau} \left(\frac{g_1(\beta)}{g_0(\beta)}\right)^{4\max(R,T)},$$
strictly dominating $g_1(\beta)^{4\max(R,T)} / \dim\tau$ by the factor $g_0(\beta)^{-(4\max(R,T)-1)}$ whenever $g_0(\beta) < 1$. Moreover, $g_0(\beta)$ obeys the unconditional upper bound
$$g_0(\beta) \le \min\!\Big(1,\; a \exp\!\big(2\Delta_\sigma ((2d-3)m + 1)\beta\big)\Big),$$
and for $G = SO(3)$ defining also $g_0(\beta) \le 3(1 - w_{1,1}(\beta))$.

**(3) Exact Rational Instantiations (Leading-Order Sharp as $\beta \to 0^+$):**
- **$G = SO(3)$, $\sigma = \tau = \mathrm{def}$ ($m=1, D=4, n=r=3, \kappa_\sigma = 2, \Delta_\sigma = 4$):**
  $$a = \frac{1}{2}, \quad C_\Phi = \frac{81}{2}, \quad g_1(\beta) \ge \frac{8}{81} \beta^4 e^{-(32d-24)\beta} = \frac{1}{162} b^4 e^{-(16d-12)b} \quad (b = 2\beta).$$
  The prefactor $\frac{8}{81}$ is **$32\times$ larger** than Nissim Remark 2.26 ($\frac{1}{324}$) and attains **exact leading-order equality** $g_1(\beta) = \frac{8}{81}\beta^4 + O(\beta^5)$ as $\beta \to 0^+$. The exponential rate $K_{\mathrm{sharp}} = 32d - 24$ ($72$ in $d=3$, $104$ in $d=4$) is **$13/3\times$** ($d=3$), **$63/13\times$** ($d=4$), and **$6\times$** ($d \to \infty$) smaller than Nissim's $192d - 264$, and **$10\times$** ($d=3$) / **$120/13\times$** ($d=4$) smaller than Lean's $240d$. Retaining $g_0(\beta) \le \frac{1}{2} e^{16(d-1)\beta}$ yields up to an additional **$2^{4\max(R,T)-1}$** gain at small $\beta$.
- **$G = SU(3)$, $\sigma = \mathrm{def}$, $\tau = \mathrm{Ad}$ ($m=1, D=4, n=3, r=8, \kappa_\sigma = 1, \Delta_\sigma = 9/2$):**
  $$a = \frac{8}{9}, \quad C_\Phi = 72, \quad g_1(\beta) \ge \frac{8}{729} \beta^4 e^{-(36d-30)\beta},$$
  attaining **exact leading-order equality** $g_1(\beta) = \frac{8}{729}\beta^4 + O(\beta^5)$ as $\beta \to 0^+$, with $K_{\mathrm{sharp}} = 36d - 30$ ($78$ in $d=3$, $114$ in $d=4$ — **$4\times$ to $5.33\times$** smaller than Nissim's $192d - 264$).
- **$G = SO(2N+1)$, $\sigma = \tau = \mathrm{def}$ ($m=N, D=N(N+3), n=r=2N+1, \kappa_\sigma = 2, \Delta_\sigma = 4N$):**
  $$K_{\mathrm{sharp}} = 16N((2d-4)N + 1) + 2(2N+1)(3N+1) < 2(2N+1)(8d-11)(3N+1) = K_{\mathrm{Nissim}}$$
  for every $N \ge 1, d \ge 3$ (an asymptotic **$6 + 3/N$** reduction in $d$).

### Proof of Theorem 1

**Step 1 (Real-orthogonal crossing-kernel expansion).** Fix $e = (0, e_k)$ and distinct $i, j \neq k$. After gauge-fixing all edges crossing $\{x_k = 1/2\}$ to $\mathrm{id}$ (Lemma 2.19) and removing the $|J| = 3m+1$ crossing plaquettes indexed by the comb $J = C_{i,j}^m(0) \subset \{x_k = 0\}$, the remaining weight $w(Q, Q') = \sum_\nu f_\nu(Q)\overline{f_\nu(Q')}$ is a positive kernel. For each $b \in J$:
- In general ($\kappa_\sigma = 1$), $2\beta\operatorname{Re}\operatorname{Tr}(\sigma(Q_b)\sigma(Q'_b)^*) = \beta\sum_{r,s} \sigma(Q_b)_{rs}\overline{\sigma(Q'_b)_{rs}} + \beta\sum_{r,s}\overline{\sigma(Q_b)_{rs}}\sigma(Q'_b)_{rs}$, expanding as $\sum_\alpha \frac{\beta^{|\alpha|}}{\alpha!} p_\alpha(Q)\overline{p_\alpha(Q')}$.
- When $\sigma(G) \subset O(n)$ is real orthogonal ($\kappa_\sigma = 2$), $\overline{\sigma(Q_b)_{rs}} = \sigma(Q_b)_{rs}$, so $2\beta\operatorname{Re}\operatorname{Tr}(\sigma(Q_b)\sigma(Q'_b)^*) = 2\beta\sum_{r,s} \sigma(Q_b)_{rs}\sigma(Q'_b)_{rs}$, expanding as $\sum_\alpha \frac{(2\beta)^{|\alpha|}}{\alpha!} p_\alpha(Q)p_\alpha(Q')$.

Applying weighted Cauchy–Schwarz at homogeneous degree $D = \sum_{k=1}^m (2k+2) = m(m+3)$ (exact as in Lemma 2.20, keeping $\ge$ rather than introducing a factor $1/2$) gives
$$\text{Numerator} \ge \frac{(\kappa_\sigma \beta)^D}{C_\Phi} \iint \|\Phi(Q)\|^2 \|\Phi(Q')\|^2 w(Q, Q')\,dQ\,dQ'.$$
Meanwhile, each of the $|J| = 3m+1$ deleted crossing plaquettes satisfies $2\beta\operatorname{Re}\operatorname{Tr}(\sigma(Q_b)\sigma(Q'_b)^*) \le 2\beta n$, so the normalizing denominator is at most $e^{2\beta n(3m+1)} \iint w(Q, Q')\,dQ\,dQ'$.

**Step 2 (Exact outer-rung conditioning and plaquette count).** Let $J_{\mathrm{out}} := \{e_1^*, \dots, e_m^*\} \subset J$ be the $m$ outer rungs $e_r^* = (r e_i, r e_i + e_j)$ ($1 \le r \le m$). Under the probability measure proportional to $w(Q, Q')\,dQ\,dQ'$, condition on **all edges outside $J_{\mathrm{out}}$** in both halves $H_L^k$ and $(H_L^k)'$:
1. Since $J_{\mathrm{out}} \subset J$, no crossing plaquette in $w(Q, Q')$ depends on $J_{\mathrm{out}}$, so the variables $(Q_e)_{e \in J_{\mathrm{out}}}$ and $(Q'_e)_{e \in J_{\mathrm{out}}}$ are conditionally independent between the two halves.
2. Each outer rung $e_r^*$ lies in $\{x_k = 0\}$ parallel to $e_j$ and meets exactly $2(d-2) + 1 = 2d - 3$ half-box plaquettes in $H_L^k = \{x_k \le 0\}$. Adjacent rungs $e_r^*, e_{r+1}^*$ ($1 \le r \le m-1$) share exactly one half-box plaquette (the unit square $[r, r+1]\times[0,1]$ in the $(i,j)$-plane at $x_k = 0$); non-adjacent rungs share none; no three rungs share a plaquette. By exact inclusion–exclusion, the number of distinct half-box plaquettes depending on $J_{\mathrm{out}}$ is
   $$N_{\mathrm{out}}(m) = m(2d - 3) - (m - 1) = (2d - 4)m + 1.$$
3. Each unoriented plaquette contributes $2\beta \operatorname{Re}\chi_\sigma(Q_p)$ with oscillation at most $2\beta \Delta_\sigma$. For a density $\rho \propto e^H$ on a probability space with $\max H - \min H \le M$, $\rho \ge e^{-M}$ pointwise. Thus the conditional density on $G^{J_{\mathrm{out}}} \times G^{J_{\mathrm{out}}}$ relative to product Haar measure is at least $\exp(-4\beta \Delta_\sigma N_{\mathrm{out}}(m))$.
4. For each $r \in \{1, \dots, m\}$, the $r$-th nested rectangle $\ell_r$ traverses $e_r^*$ exactly once and traverses no $e_s^*$ ($s \neq r$). With all edges outside $J_{\mathrm{out}}$ fixed, $Q_{\ell_r} = A_r Q_{e_r^*} B_r$ with fixed $A_r, B_r \in G$. By left- and right-invariance of Haar measure, $\int_{G^{J_{\mathrm{out}}}} \|\Phi(Q)\|^2 \prod_{r=1}^m dQ_{e_r^*} = a$ identically.

Combining Steps 1–2 yields $g_1(\beta) \ge \frac{a^2}{C_\Phi} (\kappa_\sigma \beta)^D e^{-K_{\mathrm{sharp}}\beta}$ with $K_{\mathrm{sharp}} = 4\Delta_\sigma((2d-4)m+1) + 2n(3m+1)$. Since $\Delta_\sigma \le 2n$ and $(2d-4)m + 1 < (2d-3)(3m+1)$ for all $m \ge 1, d \ge 3$, we have $K_{\mathrm{sharp}} < K_{\mathrm{Nissim}} < K_{\mathrm{Lean}}$.

**Step 3 ($g_0$-retaining RP chain and $g_0$ upper bound).**
- *Straight line:* Site and bond RP give $g_n^2 \le g_{n-1}g_{n+1}$ ($n \ge 1$), so $g_n / g_{n-1}$ is nondecreasing and $g_n \ge g_0 (g_1/g_0)^n$.
- *L-shape:* Across $P = \{z_1 = z_2\}$ with $f = \tau(Q_{\gamma_n})\Phi_x^{32}$ and $g = \Phi_0^{31}$, $B_P(f,g) = g_n$, $B_P(f,f) = L_{n,n}$, and by ordinary Cauchy–Schwarz plus axis-swap invariance, $B_P(g,g) = \langle (\Phi_0^{31})^* \Phi_0^{32} \rangle \le \sqrt{\langle \|\Phi_0^{31}\|^2 \rangle \langle \|\Phi_0^{32}\|^2 \rangle} = g_0$. Hence $L_{n,n} \ge g_n^2 / g_0 \ge g_0 (g_1/g_0)^{2n}$.
- *Square:* Across $P = \{z_1 + z_2 = n\}$ with $f = \tau(Q_{\lambda_n})$ and $g = \Theta_P(\Phi_x^{32}(\Phi_y^{31})^*)$, $B_P(f,g) = L_{n,n}$, $B_P(f,f) = (\dim\tau) w_{n,n}$, and
  $$B_P(g,g) = \Big\langle \big((\Theta_P \Phi_x^{32})^* \Phi_x^{32}\big)\big((\Phi_y^{31})^* \Theta_P \Phi_y^{31}\big) \Big\rangle \le \langle \|\Theta_P \Phi_x^{32}\| \|\Phi_x^{32}\| \rangle \le g_0,$$
  using $\|\Phi\|_\infty \le 1$ and Cauchy–Schwarz. Hence $w_{n,n} \ge \frac{L_{n,n}^2}{(\dim\tau) g_0} \ge \frac{g_0}{\dim\tau}(g_1/g_0)^{4n}$. Coordinate monotonicity $w_{R,T} \ge w_{\max(R,T),\max(R,T)}$ gives Part (2).
- *Upper bound on $g_0$:* Conditioning on $J_{\mathrm{out}}$ in the full lattice, each outer rung meets $2d-2$ plaquettes and adjacent rungs share 1 square, giving $N_{\mathrm{full}}(m) = (2d-2)m - (m-1) = (2d-3)m + 1$ plaquettes, each of oscillation $\le 2\beta \Delta_\sigma$. Thus the conditional density relative to Haar is at most $e^{2\beta \Delta_\sigma ((2d-3)m+1)}$, giving $g_0(\beta) \le a e^{2\beta\Delta_\sigma((2d-3)m+1)}$.

**Step 4 (Exact instantiations for $SO(3)$, $SU(3)$ adjoint, and $SO(2N+1)$).**
- *$SO(3)$ defining:* Every $Q \in SO(3)$ has eigenvalues $\{1, e^{i\theta}, e^{-i\theta}\}$, so $\operatorname{Tr}(Q) = 1 + 2\cos\theta \in [-1, 3]$ and $\Delta_{\mathrm{def}}(SO(3)) = 4$. The unit-normalized endpoint field is $\Phi(Q_{p_0}) = \frac{1}{2}(Q_{23}-Q_{32}, Q_{31}-Q_{13}, Q_{12}-Q_{21})^T$, satisfying $\|\Phi(Q_{p_0})\|^2 = \sin^2\theta \le 1$ (attaining $1$ at $\theta = \pi/2$) and $\|\Phi(Q_{p_0})\|^2 = (1+\cos\theta)(1-\cos\theta) \le 2(1-\cos\theta) = 3 - \operatorname{Tr}(Q_{p_0})$, hence $g_0(\beta) \le 3(1 - w_{1,1}(\beta))$. For $Q_{p_0} = A B C^T D^T$, expanding $\Phi$ gives $3 \times 2 \times 3^3 = 162$ pairwise distinct multilinear monomials ($\alpha! = 1$), each with $\|v_\alpha\|^2 = 1/4$, so $C_\Phi = 162/4 = 81/2$. By Peter–Weyl orthogonality $\int_{SO(3)} Q_{ab} Q_{cd}\,dQ = \frac{1}{3}\delta_{ac}\delta_{bd}$, each monomial has Haar $L^2$ norm-squared $3^{-4} = 1/81$, so $a = C_\Phi / 81 = 1/2$. Thus $\frac{a^2}{C_\Phi} 2^4 = \frac{1/4}{81/2}\cdot 16 = \frac{8}{81}$. At leading order as $\beta \to 0^+$, expanding the 4 crossing plaquettes to order $1$ gives $\int_{SO(3)} Q_{rs}(2\beta \sum_{u,v} Q_{uv} Q'_{uv})\,dQ = \frac{2\beta}{3} Q'_{rs}$ per edge, so $g_1(\beta) = (2\beta/3)^4 a + O(\beta^5) = \frac{8}{81}\beta^4 + O(\beta^5)$ — **exact leading-order match**.
- *$SU(3)$ adjoint:* Eigenvalues $e^{i\theta_1}, e^{i\theta_2}, e^{-i(\theta_1+\theta_2)}$ satisfy
  $$\cos\theta_1 + \cos\theta_2 + \cos(\theta_1+\theta_2) = 2\!\left(\cos\frac{\theta_1+\theta_2}{2} + \frac{1}{2}\cos\frac{\theta_1-\theta_2}{2}\right)^2 - \frac{1}{2}\cos^2\frac{\theta_1-\theta_2}{2} - 1 \ge -\frac{3}{2},$$
  attained at the center element $e^{2\pi i/3}I_3$, so $\Delta_{\mathrm{def}}(SU(3)) = 3 - (-3/2) = 9/2$. The unit-normalized adjoint field is $\Phi(Q_{p_0}) = \frac{1}{\sqrt{3}}(Q_{p_0} - \frac{\operatorname{Tr} Q_{p_0}}{3} I_3) \in \mathfrak{sl}_3(\mathbb{C})$, with $\|\Phi\|_{\mathrm{HS}}^2 = 1 - \frac{|\operatorname{Tr} Q_{p_0}|^2}{9} \le 1$ and $a = 1 - \frac{1}{9}\int_{SU(3)} |\operatorname{Tr} Q|^2\,dQ = 8/9$. In $Q_{p_0} = A B C^* D^*$, all $9 \times 27 = 243$ multilinear monomials are distinct: $162$ off-diagonal monomials contribute $162 \times \frac{1}{3} = 54$, and $81$ diagonal monomials each contribute $\frac{1}{3}((2/3)^2 + (-1/3)^2 + (-1/3)^2) = \frac{2}{9}$, giving $81 \times \frac{2}{9} = 18$, hence $C_\Phi = 72$ and $\frac{a^2}{C_\Phi} = \frac{64/81}{72} = \frac{8}{729}$, again matching the exact leading-order Taylor coefficient $(1/3)^4 (8/9) = 8/729$.
- *$SO(2N+1)$ defining:* $\det(Q) = 1$ forces at least one eigenvalue $+1$, so $\operatorname{Tr}(Q) \in [-(2N-1), 2N+1]$ and $\Delta_{\mathrm{def}}(SO(2N+1)) = 4N$. Substituting $m = N, n = 2N+1, \Delta_\sigma = 4N$ into $K_{\mathrm{sharp}}$ gives $16N((2d-4)N+1) + 2(2N+1)(3N+1)$. $\square$

---

## 3. Theorem 2: Finite-Volume Torus RP Dichotomy & Explicit Kotecký–Preiss Strong-Coupling Threshold

### Theorem 2
**(a) Exact Finite-Volume Torus Reflection-Positivity Dichotomy.** Let $d \ge 3$ and $\beta > 0$:
1. On every even **cubic torus** $\mathbb{T}_{2L}^d = (\mathbb{Z}/2L\mathbb{Z})^d$ ($L \ge m + 2$), the two crossing bond layers $F_k = \{x_k = 1/2\} \cup \{x_k = L + 1/2\}$ form a vertex-disjoint matching (a forest) disconnecting $\mathbb{T}_{2L}^d$ into two congruent halves exchanged by $\Theta_b(x_k) = 1 - x_k \pmod{2L}$. Consequently, coordinate site and bond RP, the sharp one-edge bound $g_1(\beta) \ge c_{\mathrm{sharp}}(\beta)$, straight-line propagation $g_n \ge g_0 (g_1/g_0)^n$ ($1 \le n \le L-1$), and rectangular log-convexity/monotonicity hold **unconditionally in finite volume**. However, diagonal reflection $\Theta_d(z_1, z_2) = (z_2, z_1)$ does **not** separate $\mathbb{T}_{2L}^d$ (plaquettes crossing $z_1 - z_2 \equiv L$ are not $\Theta_d$-invariant).
2. On every **diagonal-period torus** $\mathcal{T}_L^{\mathrm{diag}} := \big(\mathbb{Z}^2 / (L(1,1)\mathbb{Z} + L(1,-1)\mathbb{Z})\big) \times (\mathbb{Z}/2L\mathbb{Z})^{d-2}$ (even $L \ge 4$, cardinality $2L^2 (2L)^{d-2}$), both diagonal reflection $\Theta_d(z_1, z_2) = (z_2, z_1)$ and anti-diagonal reflection $\Theta_a(z_1, z_2) = (n - z_2, n - z_1)$ have two disjoint fixed circles ($z_1 - z_2 \in \{0, L\}$ and $z_1 + z_2 \in \{n, n+L\} \pmod{2L}$) that disconnect $\mathcal{T}_L^{\mathrm{diag}}$ into two congruent halves and partition all $(1,2)$-plaquettes into $H^+$, $H^-$, and $2L$ reflection-invariant diagonal-symmetric plaquettes with positive crossing kernel $\exp(2\beta \operatorname{Re}\operatorname{Tr}(\sigma(A)\sigma(\Theta A)^*))$. Consequently, diagonal and anti-diagonal RP ($L_{n,n} \ge g_n^2/g_0$ and $w_{n,n} \ge L_{n,n}^2/((\dim\tau)g_0)$) hold **unconditionally in finite volume**. Conversely, coordinate bond reflection on $\mathcal{T}_L^{\mathrm{diag}}$ has only one non-separating crossing circle.

**(b) Explicit Kotecký–Preiss Strong-Coupling Threshold Discharging Assumption 1.6 (Remark 1.7).** Define
$$\beta_0(G, \sigma, d) := \frac{1}{9 \Delta_\sigma (40d - 59)}.$$
For every $0 < \beta \le \beta_0(G, \sigma, d)$, the plaquette polymer cluster expansion of the Wilson measure converges absolutely and uniformly in every finite volume $\Lambda \subset \mathbb{Z}^d$ (free or periodic). In particular:
1. Assumption 1.6 holds unconditionally for all $0 < \beta \le \beta_0(G, \sigma, d)$: all $d$ elongated-box free-boundary limits $\mu_{\Lambda_L^i}$, the cubic-torus limits $\mu_{\mathbb{T}_{2L}^d}$, and the diagonal-torus limits $\mu_{\mathcal{T}_L^{\mathrm{diag}}}$ converge weakly to the **same unique** translation- and reflection-invariant Gibbs state $\mu_\beta$.
2. Theorem 1's sharp perimeter lower bound holds **unconditionally** in $\mu_\beta$ for all $0 < \beta \le \beta_0(G, \sigma, d)$ and all $R, T \ge 1$.
3. Explicit thresholds:
   - $SO(3)$ defining ($\Delta_\sigma = 4$): $\beta_0 = \frac{1}{36(40d-59)}$ (i.e. $b_0 = \frac{1}{18(40d-59)}$; in $d=3$: $\beta_0 = \frac{1}{2196}$, $b_0 = \frac{1}{1098}$; in $d=4$: $\beta_0 = \frac{1}{3636}$, $b_0 = \frac{1}{1818}$).
   - $SU(3)$ defining ($\Delta_\sigma = 9/2$): $\beta_0 = \frac{2}{81(40d-59)}$ (in $d=3$: $\beta_0 = \frac{2}{4941}$; in $d=4$: $\beta_0 = \frac{2}{8181}$).

### Proof of Theorem 2
**Part (a):** On $\mathbb{T}_{2L}^d$ ($L \ge 2$), the two layers $F_k = \{((x', 0), (x', 1))\} \cup \{((x', L), (x', L+1))\}$ are vertex-disjoint since $0, 1, L, L+1$ are distinct mod $2L$; hence $F_k$ is a forest, and removing $F_k$ disconnects $\mathbb{T}_{2L}^d$ into $H^+ = \{1 \le x_k \le L\}$ and $H^- = \{L+1 \le x_k \le 2L-1\} \cup \{0\}$. After gauge-fixing $F_k$ to $\mathrm{id}$, the comb $J \subset \{x_k = 0\}$ is disjoint from $\{x_k = L\}$, so removing only the crossing plaquettes at $x_k = 1/2$ indexed by $J$ leaves all remaining crossing plaquettes at $x_k = 1/2$ and all crossing plaquettes at $x_k = L + 1/2$ as a positive kernel $w(Q,Q')$, giving the exact bound of Theorem 1(1). On $\mathcal{T}_L^{\mathrm{diag}}$, changing to diagonal coordinates $(u, v) = (z_1+z_2, z_1-z_2) \bmod 2L$ with $u \equiv v \pmod 2$ identifies $\mathcal{T}_L^{\mathrm{diag}}$ with $\{(u, v) \in (\mathbb{Z}/2L\mathbb{Z})^2 : u \equiv v \pmod 2\} \times (\mathbb{Z}/2L\mathbb{Z})^{d-2}$ of cardinality $2L^2(2L)^{d-2}$. In these coordinates, $\Theta_d(u, v) = (u, -v \bmod 2L)$ fixes both circles $v \in \{0, L\}$ pointwise, separates the complement into $\{1 \le v \le L-1\}$ and $\{L+1 \le v \le 2L-1\}$, and leaves every plaquette centered on $v \in \{0, L\}$ invariant with $H^+$ and $H^-$ half-paths exchanged by $\Theta_d$ (and identically for $\Theta_a(u, v) = (2n - u \bmod 2L, v)$). The topological obstructions on $\mathbb{T}_{2L}^2$ (for $\Theta_d$) and $\mathcal{T}_L^{\mathrm{diag}}$ (for $\Theta_b$) are verified directly in `verify_certificate.py` (`NC9`, `NC10`).

**Part (b):** Let $c_0(\beta) := \int_G e^{2\beta \operatorname{Re}\chi_\sigma(U)}\,dU$ and $\phi_p(U) := c_0(\beta)^{-1} e^{2\beta\operatorname{Re}\chi_\sigma(U)} - 1$. Since $\min_V e^{2\beta\operatorname{Re}\chi_\sigma(V)} \le c_0(\beta) \le \max_V e^{2\beta\operatorname{Re}\chi_\sigma(V)}$, we have $\|\phi_p\|_\infty \le e^{2\beta\Delta_\sigma} - 1 =: \varepsilon(\beta)$. Expanding $\prod_{p \in P_\Lambda^+} (1 + \phi_p(U_p))$ into edge-connected polymers $\gamma$ gives $Z_\Lambda / c_0(\beta)^{|P_\Lambda^+|} = \sum_{\text{disjoint } \{\gamma_j\}} \prod_j z(\gamma_j)$ with $|z(\gamma)| \le \varepsilon(\beta)^{|\gamma|}$. Each plaquette $p_0$ has 4 edges, each meeting $2d-3$ other plaquettes, and no two edges of $p_0$ share another plaquette, so the plaquette incidence degree is $\Delta_{\mathrm{gr}} = 4(2d-3) = 8d - 12$ ($8d - 11$ including $p_0$). By a DFS traversal of a rooted spanning tree of $\gamma \ni p'$ of size $k$, the number of edge-connected polymers of size $k$ containing $p'$ is at most $\binom{2k-2}{k-1} \Delta_{\mathrm{gr}}^{k-1} \le (4\Delta_{\mathrm{gr}})^{k-1} = (32d-48)^{k-1}$. Therefore, for any fixed polymer $\gamma_0$,
$$\sum_{\gamma \text{ incomp. } \gamma_0} |z(\gamma)| e^{|\gamma|} \le (8d-11)|\gamma_0| \sum_{k=1}^\infty (32d-48)^{k-1} (e\varepsilon)^k = |\gamma_0| \cdot \frac{(8d-11) e\varepsilon}{1 - (32d-48) e\varepsilon}.$$
This is $\le |\gamma_0|$ whenever $(40d - 59) e \varepsilon \le 1$. For $0 < \beta \le \beta_0 = \frac{1}{9\Delta_\sigma(40d-59)}$, setting $x = 2\beta\Delta_\sigma = \frac{2}{9(40d-59)} \le \frac{2}{549} < \frac{1}{3}$ gives $e^x - 1 \le x\big(1 + \frac{x}{2(1-x/3)}\big) < \frac{3}{2}x$, and with $e < 3$,
$$(40d-59) e (e^x - 1) < (40d-59) \cdot 3 \cdot \frac{3}{2} \cdot \frac{2}{9(40d-59)} = 1.$$
By the Kotecký–Preiss (1986) polymer expansion theorem, $\log Z_\Lambda$ and every local expectation $\langle f \rangle_\Lambda$ converge absolutely and uniformly as $\Lambda \uparrow \mathbb{Z}^d$, independently of boundary conditions and box shape, establishing Assumption 1.6 and uniqueness of the infinite-volume limit $\mu_\beta$. $\square$

---

## 4. Zero-Trust Exact-Rational Verification Summary

The standalone pure-Python verifier `verify_certificate.py` uses **only** `fractions.Fraction` and `int` (zero floats, zero `math` module, zero third-party packages; refuses `python3 -O` with exit code `2`) and checks:
1. Direct enumeration of all $162$ $SO(3)$ and $243$ $SU(3)$-adjoint multilinear plaquette monomials, certifying $C_\Phi = 81/2$, $a = 1/2$, exact leading-order $\beta^4$ match $8/81$ ($32\times$ Nissim's $1/324$), and $SU(3)$ $C_\Phi = 72$, $a = 8/9$, exact $\beta^4$ match $8/729$, plus exact square-completion verification of $\Delta_{\mathrm{def}}(SU(3)) = 9/2$.
2. Direct lattice enumeration of $N_{\mathrm{out}}(m) = (2d-4)m+1$, $N_{\mathrm{full}}(m) = (2d-3)m+1$, and $\Delta_{\mathrm{gr}} = 8d-12$, and strict rate ordering $K_{\mathrm{sharp}} < K_{\mathrm{Nissim}} < K_{\mathrm{Lean}}$ across $SO(3)$, $SU(3)$ adjoint, and $SO(2N+1)$ ($N = 1..6, d = 3..8$).
3. Exact $g_0$-retaining RP gain $2^{4n-1}$ and exact Kotecký–Preiss inequality $< 1$ at $\beta_0(G, \sigma, d)$.
4. Exact finite-volume torus 2-component separation and 3-way plaquette partition on $\mathbb{T}_{2L}^2$ ($L=2,3,4$) and $\mathcal{T}_L^{\mathrm{diag}}$ ($L=4,6$).
5. **10/10 negative controls** (`NC1`–`NC10`), all failing cleanly when hypotheses, constants, or torus topologies are perturbed.

---

## 5. Sources Opened and Verified

- R. Nissim, *Perimeter law lower bound for center-neutral Yang–Mills theories*, pinned repository `rn9801/Perimeter-law-lower-bound-for-center-neutral-Yang-Mills-theories` at commit `761039e3179793740c887f16e8b42b4b1579ce6b` (`paper/main.pdf`, `comparison/PAPER_LEAN_COMPARISON.md`, `docs/MATHEMATICAL_ASSUMPTIONS.md`, `docs/STATUS.md`, `docs/validation/2026-11-17/README.md`, `docs/validation/2026-11-17/compiled-axiom-audit.log`, and Lean files under `lean/GluelumpPerimeterLaw/`).
- R. Nissim, *Wilson's confinement criterion fails for $SO(3)$ lattice Yang–Mills at strong coupling*, `arXiv:2605.16162v2`.
- OpenRSI Physics Commons YM-C7 roadmap page (`https://openrsi.foundation/openrsi-physics/yang-mills/YM-C7/`) and prior accepted Physics Commons solutions `#4243` and `#4258`.
