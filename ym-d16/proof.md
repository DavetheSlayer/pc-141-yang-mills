# YM-D16: Independent Quantifier & Realization Audit and All-Order Scheme-Conversion, Color-Invariant, Triangle-Cumulant, and Inverse-Frame Theorems

**Problem:** Physics Commons PC-141 (`PC-000141`), preprint block **`YM-D16`** (*Reference-relative all-order remainder theorem — November formal submission*).  
**Pinned primary sources inspected:**
- `yang-mills-group/OpenAI-YM-20261104` at commit `c1bb5a5566b2bad9d593980d470439f815895317`:
  - `lean/Comparators/Matching/Challenge.lean` (lines 1–14) & `Solution.lean` (lines 1–15)
  - `lean/YangMills/PerturbativeMatching.lean` (lines 1–62)
  - `lean/YangMills/PerturbativeMatching/Reference.lean` (lines 1–61)
  - `lean/YangMills/PerturbativeMatching/Calibration.lean` (lines 1–99)
  - `lean/YangMills/PerturbativeMatching/Measurement.lean` (lines 1–79)
  - `lean/YangMills/PerturbativeMatching/Correlations.lean` (lines 1–74)
  - `lean/YangMills/PerturbativeMatching/OperatorProducts.lean` (lines 1–73)
  - `lean/YangMills/PerturbativeMatching/Asymptotics.lean` (lines 1–65)
  - `lean/YangMills/PerturbativeMatching/GraphCoefficients.lean` (lines 1–52)
  - `lean/FormalConversion.lean` (lines 1–99)
  - `lean/MSConversion.lean` (lines 1–142)
  - `lean/MSFormalSeries.lean` (lines 1–102)
  - `lean/MSPositionFrame.lean` (lines 1–134)
  - `lean/MSPositionPrescription.lean` (lines 1–33)
  - `lean/MSPositionLabels.lean` (lines 1–102)
  - `lean/MSPositionCubic.lean` (lines 1–93)
  - `lean/MSScalarReverse.lean` (lines 1–66)
  - `lean/YangMills/Geometry.lean` (lines 1–70)
  - `lean/YangMills/FreeFields.lean` (lines 22–42)
  - `lean/YangMills/MaxwellReference.lean` (lines 1–90)
- `yang-mills-group/submissions`:
  - `docs/assessments/november-4-assessment.pdf` (25 November 2026)
  - `reviews/openai-20261104/docs/matching/november-matching-assessment.pdf` at commit `923ac56b962c3981c9068f0b47ef47eb6ae3e9d7` (25 November 2026)

---

## Part I. Line-Pinned Lean Quantifier & Realization Audit

We directly audit the two `contribute` items of `YM-D16`: (1) *Verify common quantifiers and the matching-run realization*, and (2) *Compare the graph reference with conventional perturbation theory*.

### 1.1 Top-Level Quantifier Order and Canonical Uniqueness of `Reference g`

In `Comparators/Matching/Challenge.lean:9–11` and `Solution.lean:10–12`:
```lean
theorem perturbativeMatching (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ run : Wilson.Construction g, Nonempty (MatchedRun run)
```
Inside `structure MatchedRun (run : Wilson.Construction g)` (`YangMills/PerturbativeMatching.lean:44–54`):
1. **Before** any requested volume sequence `periods : ℕ → ℕ` (`StrictMono periods`), the record fixes a single `reference : Reference g` (line 45), a single `lattice : Wilson.WilsonData (maxwellReference g) run.family` (line 46), a single `kernels : Wilson.PeriodPointTable run.family` (line 47), a single `trajectory : Wilson.WilsonTrajectory (maxwellReference g) run.family` (line 48), and their admissibility/mesh-limit/fixed-period-return witnesses (lines 49–51).
2. **After** those common objects, the field `refinement` (lines 52–53) universally quantifies over every strictly increasing `periods : ℕ → ℕ` and produces `MatchedRefinement reference lattice kernels periods (run.refine periods increasing)`.
3. **Canonical uniqueness (`Subsingleton (Reference g)`):** In `Reference.lean:35–58`, `Reference g` is proved to be a `Subsingleton` (lines 52–58):
   - `groupMenu g` (`Calibration.lean:60–62`) fixes a single admissible `PositionPrescription` from `g` alone via `Classical.choice` (`MSPositionPrescription.lean:28–30`).
   - `msbarCoefficients g opeDetermined` (`Reference.lean:18–21`) fixes the raw graph correlations `graphCorrelation g` (`GraphCoefficients.lean:43–50`) and their uniquely determined ordinary OPE `MSbar.Ordinary.read`.
   - `Calibration.uniqueAt` (`Calibration.lean:83–96`) combines `MSbar.conversionValid_unique` (`MSConversion.lean:120–139`) with `numericalAdjustment_ext` (`Calibration.lean:73–80`) and `Calibration.adjustmentValue` (`Calibration.lean:71`) to make `scheme : PositionScheme g` unique.
   Thus the perturbative reference is not merely chosen before all volume subsequences — it is **uniquely determined** by `g` alone.

### 1.2 Realization of Continuum Existence (`MatchedRun.realizes`)

In `YangMills/PerturbativeMatching.lean:56–59`:
```lean
theorem MatchedRun.realizes {run : Wilson.Construction g} (matched : MatchedRun run) :
    run.Realizes (maxwellReference g) :=
  ⟨matched.trajectory, matched.lattice, matched.kernels, matched.fixedPeriodLimits,
    fun periods increasing => (matched.refinement periods increasing).continuum⟩
```
**Audit verdict:** `MatchedRun.realizes` is definitional projection of the **exact same** `trajectory`, `lattice`, `kernels`, `fixedPeriodLimits`, and per-sequence `continuum` limit from `MatchedRun`. It therefore genuinely witnesses that the same Wilson construction and volume refinements realize `run.Realizes (maxwellReference g)`. Consistent with accepted Physics Commons issue `#4870` (for `YM-D14`), this establishes `run.Realizes (maxwellReference g)` only — not the strengthened November review predicates (`PublicOS`, `Contacts`, `Accepted`, `ReviewedConstruction`), which do not follow from an abstract `MatchedRun` alone.

### 1.3 Commonness of $J_r$ and $g_X(r)$ and Exact Quantifier Subtleties

Inside `MatchedRefinement` (`PerturbativeMatching.lean:20–40`), **one** `measurement : Measurement (maxwellReference g) limit.hierarchy` (line 28) and **one** `positionFrame : MSbar.PositionFrames limit.hierarchy (maxwellReference g)` (line 29) are fixed **before** both `correlations : CorrelationExpansion reference measurement` (line 39) and `operatorProducts : OPEExpansion reference measurement` (line 40). In `Measurement.lean:21–26`:
- `measurement.coupling : ℝ → ℝ` ($g_X(r)$) and `measurement.frame (r : ℝ) (d : ℕ) : B.sector d ≃ₗ[ℂ] T.Field d` ($J_r^{(d)}$) have **no dependence** on perturbative order `order` ($N$), derivative order `derivativeOrder` ($j$), arity `n`, phase `phase`, center `center`, or compact set `K`.

Our line-by-line audit also identifies **four exact quantifier/scope subtleties** in the Lean specification:
1. **Center uniformity differs between `uniformOnCompact` and `shapeDerivatives`:**
   - In `Correlations.lean:39–46` (`uniformOnCompact`) and `OperatorProducts.lean:53–60`, `center : Spacetime` is quantified **outside** `∃ A : ℝ` and `∀ᶠ r : ℝ in 𝓝[>] 0`.
   - In `Correlations.lean:47–55` (`shapeDerivatives`) and `OperatorProducts.lean:61–70`, `center : Spacetime` is quantified **inside** `∀ᶠ r : ℝ in 𝓝[>] 0` (uniform in `center`). Because `ShapeDerivativeBound` at `derivativeOrder = 0` (`Asymptotics.lean:46–49`) bounds the undifferentiated difference, `shapeDerivatives` at $j=0$ supplies the center-uniform compact bound, whereas `uniformOnCompact` as stated allows `A` and $r_0$ to depend on `center`.
2. **Phase independence of OPE vs phase agreement of correlations:**
   - `OPEExpansion` (`OperatorProducts.lean:45–70`) carries **no `phase` parameter** because `T.coefficient` in `measuredOPE` (`OperatorProducts.lean:20–26`) is phase-independent.
   - `CorrelationExpansion` quantifies `phase : Option T.Character` uniformly inside `∀ᶠ r` (`Correlations.lean:41, 49`) and adds `phaseAgreement` (`Correlations.lean:56–64`), bounding differences between any two phases (or mean vs phase) by $r^{\gamma} \prod_i \|v_i\|_{\mathrm{coeff}}$ for every $0 < \gamma < 4$.
3. **Stress-tensor remainder is $o(g_X(r)^N)$ without shape derivatives:**
   - `CorrelationExpansion.stressExpansion` (`Correlations.lean:65–71`) asserts `Tendsto (fun r => (out ((measurement.frame r 4).symm ((r : ℂ)^4 • T.stress a b)) - ∑_{k=0}^N g_X(r)^k out(P k a b)) / g_X(r)^N) (𝓝[>] 0) (𝓝 0)` for each fixed linear functional `out`, rather than an explicit uniform $O(|g_X(r)|^{N+1})$ derivative bound.
4. **Non-Taylor smooth realization of `W.adjustment`:**
   - `FrameCalibration.fields` (`Measurement.lean:75–76`) links `measurement.frame r d v = positionFrame r d (scheme.adjustment.value d (measurement.coupling r) v)`, where `Calibration.adjustmentValue` (`Calibration.lean:71`) pins `scheme.adjustment.value` to the Borel-type smooth cutoff series `smoothAdjustment` (`Calibration.lean:50–56`). Thus terms flat at $t=0$ ($O(|t|^{\infty})$) are fixed by `Calibration.adjustmentValue`, not by `ConversionValid` alone (see Theorem 4(b)).

---

## Part II. Strict Self-Contained Mathematical Theorems Advancing `YM-D16`

### Theorem 1 (All-Order Scheme-Conversion Uniqueness, Group Law, and Remainder-Transfer Stability)

Let $B$ be a finite-dimensional graded free-field sector space $V = \bigoplus_{h \in H} V_h$ with engineering weights $h \in \mathbb{N}$ and $\ell^1$ coefficient norm $\|\cdot\|_1$ (`Asymptotics.lean:17–18`). Let $\mathcal{G}_{\mathrm{conv}}$ denote the set of formal conversions $S = (f, Z, Z^{-1})$ (`FormalConversion.lean:41–64`), where $f(t) = \sum_{k \ge 1} f_k t^k \in \mathbb{R}[[t]]$ satisfies $f_0 = 0, f_1 = 1$, and $Z(t) = \mathrm{Id} + \sum_{k \ge 1} t^k Z_k$, $Z^{-1}(t) = \mathrm{Id} + \sum_{k \ge 1} t^k Z_k^{-1} \in \mathrm{End}_{\mathbb{C}}(V)[[t]]$ are mutually inverse grade-preserving formal power series.

1. **(a) Exact Reversion, Uniqueness, and Sharp Characterization of `strictlyLowering`:**
   - For any formal coupling reading $\chi(g) = \sum_{k \ge 1} \chi_k g^k$ with $\chi_0 = 0$ and $\chi_1 = 1$ (enforced by `MSConversion.ConversionValid`: `freeOffset`, `signedTree`, `nonzeroTree`, `slope`, lines 95–100), there exists a **unique** formal series $f(t) = \sum_{k \ge 1} f_k t^k$ such that $(\chi \circ f)(t) = (f \circ \chi)(t) = t$, given recursively by $f_1 = 1$ and
     $$f_k = -\sum_{j=2}^{k} \chi_j \,[t^k]\big(f(t)^j\big) \qquad (k \ge 2).$$
   - Given any raw frame $L(g) = \mathrm{Id} + \sum_{k \ge 1} g^k L_k \in \mathrm{End}_{\mathbb{C}}(V)[[g]]$, set $D(t) := L(f(t))$ (`MSFormalSeries.lean:32–33`), $Z(t) := \Pi_{\mathrm{diag}}(D(t))$ (projection onto equal-weight blocks, `MSFormalSeries.lean:36–37`), and $N(t) := D(t)^{-1} Z(t)$ (`MSFormalSeries.lean:40–41`). Then $Z(t)$ has a unique two-sided inverse $Z^{-1}(t)$, $D(t) N(t) = Z(t)$, and $N_0 = \mathrm{Id}$.
   - **Sharpness of `strictlyLowering` (`MSConversion.lean:114–116`):** $N_k$ is strictly weight-lowering ($N_k(V_h) \subseteq \bigoplus_{h' < h} V_{h'}$) for **all** $k \ge 1$ **if and only if** $D_k$ is weight-non-raising ($D_k(V_h) \subseteq \bigoplus_{h' \le h} V_{h'}$) for **all** $k \ge 1$. If $D$ has a first nonzero weight-raising block $(D_{k_0})_{h' h} \ne 0$ ($h' > h$) at order $k_0 \ge 1$, then $(N_{k_0})_{h' h} = -(D_{k_0})_{h' h} \ne 0$, so `strictlyLowering` fails at that exact order $k_0$.

2. **(b) Exact Right Group Action on Correlations and OPEs:**
   Define multiplication on $\mathcal{G}_{\mathrm{conv}}$ by
   $$(S_2 \circ S_1) := \Big(f_1 \circ f_2,\; (Z_1 \circ f_2) \cdot Z_2,\; Z_2^{-1} \cdot (Z_1^{-1} \circ f_2)\Big),$$
   with identity $\mathrm{Id} = (t, \mathrm{Id}, \mathrm{Id})$ and inverse $S^{-1} = (f^{\langle -1\rangle}, Z^{-1} \circ f^{\langle -1\rangle}, Z \circ f^{\langle -1\rangle})$. Then $(\mathcal{G}_{\mathrm{conv}}, \circ)$ is a group, and the formal substitution maps $(S \cdot M)_{\mathrm{corr}}$ (`FormalConversion.lean:81–86`) and $(S \cdot M)_{\mathrm{ope}}$ (`FormalConversion.lean:90–95`) define a **strict right group action**:
   $$\big((S_2 \circ S_1) \cdot M\big)_{\mathrm{corr}} = \big(S_2 \cdot (S_1 \cdot M)\big)_{\mathrm{corr}}, \qquad \big((S_2 \circ S_1) \cdot M\big)_{\mathrm{ope}} = \big(S_2 \cdot (S_1 \cdot M)\big)_{\mathrm{ope}},$$
   and $S^{-1} \cdot (S \cdot M) = M$ identically at every order $k \ge 0$ and arity $n \ge 0$.

3. **(c) Quantitative All-Order Remainder-Transfer Theorem:**
   Fix $n \ge 1$, $N \ge 0$, and suppose on a compact separated set $K$ a correlation family $S_r$ satisfies the `YM-D16` order-$N$ remainder bound relative to $(g_X(r), J_r)$:
   $$\left|S_r(J_r v_1, \dots, J_r v_n; x) - \sum_{k=0}^N g_X(r)^k C_{n,k}^X(v; x)\right| \le A_N \left(\prod_{i=1}^n \|v_i\|_1\right) |g_X(r)|^{N+1} \qquad (0 < r < r_0).$$
   Let $\tilde{g}(r) = \sum_{k=1}^N \phi_k g_X(r)^k + R_{\phi}(r)$ ($\phi_1 = 1$, $|R_{\phi}(r)| \le B_{\phi} |g_X(r)|^{N+1}$) and $\tilde{J}_r^{(d)} = J_r^{(d)} \circ (\mathrm{Id} + \sum_{k=1}^N g_X(r)^k \Delta_{d,k} + R_{\Delta,d}(r))$ ($\|R_{\Delta,d}(r)\|_{\mathrm{op},1} \le B_{\Delta} |g_X(r)|^{N+1}$) be any smooth reparametrization, with formal conversion $S = (\phi^{\langle -1\rangle}, \Delta \circ \phi^{\langle -1\rangle}, (\Delta \circ \phi^{\langle -1\rangle})^{-1})$. Then there exist $r_1 \in (0, r_0]$ and an **explicit finite constant** $\tilde{A}_N$ (depending only on $N, n, A_N, B_{\phi}, B_{\Delta}$, $\max_k \|C_{n,k}^X\|$, and $\max_k \|\Delta_{d,k}\|_{\mathrm{op},1}$) such that for all $0 < r < r_1$ and $x \in K$,
   $$\left|S_r(\tilde{J}_r v_1, \dots, \tilde{J}_r v_n; x) - \sum_{k=0}^N \tilde{g}(r)^k (S \cdot C^X)_{n,k}(v; x)\right| \le \tilde{A}_N \left(\prod_{i=1}^n \|v_i\|_1\right) |\tilde{g}(r)|^{N+1}.$$
   The identical stability holds for `measuredOPE` (`OperatorProducts.lean:20–26`) under inverse-frame pullback $\tilde{J}_r^{-1}$.

#### Proof of Theorem 1
**(a)** Since $\chi_0 = 0, \chi_1 = 1$, for $k \ge 2$ the coefficient $[t^k](\chi(f(t)))$ is $\sum_{j=1}^k \chi_j [t^k](f(t)^j) = f_k + \sum_{j=2}^k \chi_j [t^k](f(t)^j)$, where $[t^k](f(t)^j)$ for $j \ge 2$ depends only on $f_1, \dots, f_{k-1}$ because $f_0 = 0$. Setting this to $0$ uniquely determines $f_k$ by induction, and uniqueness of the two-sided compositional inverse in the group of formal series with $f_0 = 0, f_1 = 1$ gives $f \circ \chi = t$. For $D(t) = L(f(t))$, $D_0 = L_0 = \mathrm{Id}$, so $Z_0 = \Pi_{\mathrm{diag}}(\mathrm{Id}) = \mathrm{Id}$; both $D(t)$ and $Z(t)$ are units in $\mathrm{End}_{\mathbb{C}}(V)[[t]]$ with unique two-sided inverses. For the `strictlyLowering` characterization: if $D_k$ is block-lower-triangular (non-raising) for all $k \ge 1$, then $D(t)^{-1}$ is also block-lower-triangular with diagonal blocks $(D(t)^{-1})_{\mathrm{diag}} = Z(t)^{-1}$, because the algebra of block-lower-triangular matrices is closed under multiplication and inversion and the diagonal projection is an algebra homomorphism on it. Hence $(N(t))_{\mathrm{diag}} = (D(t)^{-1})_{\mathrm{diag}} Z(t) = Z(t)^{-1} Z(t) = \mathrm{Id}$, so for every $k \ge 1$, $N_k$ is block-lower-triangular with zero diagonal blocks, i.e., strictly weight-lowering. Conversely, suppose $k_0 \ge 1$ is the smallest order where $D_{k_0}$ has a nonzero weight-raising block $(D_{k_0})_{h' h} \ne 0$ ($h' > h$). Expanding $D(t) N(t) = Z(t)$ at order $k_0$:
$$N_{k_0} + D_{k_0} + \sum_{j=1}^{k_0 - 1} D_j N_{k_0 - j} = Z_{k_0}.$$
For $1 \le j \le k_0 - 1$, $D_j$ is weight-non-raising (by minimality of $k_0$) and $N_{k_0 - j}$ is strictly weight-lowering (if $N$ were strictly lowering through $k_0 - 1$), so $(D_j N_{k_0 - j})_{h' h} = 0$ for all $h' > h$. Also $(Z_{k_0})_{h' h} = 0$ since $Z_{k_0}$ is block-diagonal. Therefore $(N_{k_0})_{h' h} = -(D_{k_0})_{h' h} \ne 0$, violating `strictlyLowering` at order $k_0$.

**(b)** Interpret $M_{\mathrm{corr}}(g)(v_1,\dots,v_n) = \sum_{j \ge 0} g^j M_j(v_1,\dots,v_n)$ and $M_{\mathrm{ope}}(g)(v_1,\dots,v_n) = \sum_{j \ge 0} g^j O_j(v_1,\dots,v_n)$ as formal power series in $g$. By multilinearity of $M_j$ and $O_j$, the coefficient formulas in `FormalConversion.lean:81–95` are the exact coefficient extractions of
$$(S \cdot M)_{\mathrm{corr}}(t)(v_1,\dots,v_n) = M_{\mathrm{corr}}(f(t))\big(Z(t) v_1, \dots, Z(t) v_n\big),$$
$$(S \cdot M)_{\mathrm{ope}}(t)(v_1,\dots,v_n) = Z^{-1}(t)\Big(M_{\mathrm{ope}}(f(t))\big(Z(t) v_1, \dots, Z(t) v_n\big)\Big).$$
Applying $S_2$ to $S_1 \cdot M$ substitutes $t \mapsto f_2(t)$, applies $Z_2(t)$ on each input leg before $Z_1(f_2(t))$, and applies $Z_2^{-1}(t)$ on the output leg after $Z_1^{-1}(f_2(t))$:
$$(S_2 \cdot (S_1 \cdot M))_{\mathrm{corr}}(t)(v) = M_{\mathrm{corr}}(f_1(f_2(t)))\big(Z_1(f_2(t)) Z_2(t) v_1, \dots, Z_1(f_2(t)) Z_2(t) v_n\big),$$
$$(S_2 \cdot (S_1 \cdot M))_{\mathrm{ope}}(t)(v) = Z_2^{-1}(t) Z_1^{-1}(f_2(t))\, M_{\mathrm{ope}}(f_1(f_2(t)))\big(Z_1(f_2(t)) Z_2(t) v_1, \dots, Z_1(f_2(t)) Z_2(t) v_n\big),$$
which equals $((S_2 \circ S_1) \cdot M)(t)(v)$ identically. Checking $S^{-1} \circ S = S \circ S^{-1} = \mathrm{Id}$ is immediate since $f \circ f^{\langle -1\rangle} = \mathrm{id}$ and $Z(f^{\langle -1\rangle}(t)) Z^{-1}(f^{\langle -1\rangle}(t)) = \mathrm{Id}$.

**(c)** Choose $r_1 \in (0, r_0]$ small enough that on $(0, r_1)$ we have $|g_X(r)| \le 1$, $|\tilde{g}(r)| \ge \frac{1}{2}|g_X(r)|$ (possible since $\phi_1 = 1$ and $g_X(r) \to 0$), and $\|\tilde{P}(r)\|_{\mathrm{op},1} \le M_P := 1 + \sum_{k=1}^N \|\Delta_k\|_{\mathrm{op},1} + B_{\Delta}$, where $\tilde{P}(r) := \mathrm{Id} + \sum_{k=1}^N g_X(r)^k \Delta_k + R_{\Delta}(r)$. Applying the original remainder bound to $w_i = \tilde{P}(r) v_i$ gives
$$\left|S_r(\tilde{J}_r v; x) - \sum_{k=0}^N g_X(r)^k C_{n,k}^X(\tilde{P}(r) v; x)\right| \le A_N M_P^n \left(\prod_{i=1}^n \|v_i\|_1\right) |g_X(r)|^{N+1}.$$
Expand $\sum_{k=0}^N g_X^k C_{n,k}^X(\tilde{P}(r) v; x)$ in powers of $g_X$: the terms involving $R_{\Delta}(r)$ are bounded by $C_1 (\prod \|v_i\|_1) |g_X|^{N+1}$, and the polynomial terms of degree $> N$ in $g_X$ are bounded by $C_2 (\prod \|v_i\|_1) |g_X|^{N+1}$. Meanwhile, by formal composition in part (b), the polynomial part of degree $\le N$ in $g_X$ matches the degree-$\le N$ part in $g_X$ of $\sum_{m=0}^N \tilde{g}_{\mathrm{poly}}(g_X)^m (S \cdot C^X)_{n,m}(v; x)$ **identically**, where $\tilde{g}_{\mathrm{poly}}(g_X) = \sum_{k=1}^N \phi_k g_X^k$. Finally, $|\tilde{g}(r)^m - \tilde{g}_{\mathrm{poly}}(g_X)^m| \le C_3 B_{\phi} |g_X|^{N+1}$ and the degree-$>N$ part of $\sum_{m=0}^N \tilde{g}_{\mathrm{poly}}^m (S \cdot C^X)_{n,m}$ is $O(|g_X|^{N+1})$. Combining all bounds and substituting $|g_X(r)| \le 2|\tilde{g}(r)|$ yields the stated bound with explicit $\tilde{A}_N = 2^{N+1}(A_N M_P^n + C_1 + C_2 + C_3)$. $\square$

---

### Theorem 2 (Exact Embedding-Dependence & RG-Invariant Bridge of `oneLoopBeta` and `Cubic.colorNorm`)

Let $G \subset U(m)$ ($m = g.n + 1$, $d_G = \dim_{\mathbb{R}} \mathfrak{g}$) be any compact simple matrix Lie group (`YangMills/Geometry.lean:25–46`) equipped with the `YM-D16` trace normalization (`YangMills/FreeFields.lean:34–35`):
$$-\operatorname{Re}\operatorname{Tr}(E_a E_b) = m\,\delta_{ab} \qquad (a, b \in \{1, \dots, d_G\}).$$
Let $f_{abc} := -\operatorname{Re}\operatorname{Tr}(E_a [E_b, E_c]) / m$ be the structure constants in this orthonormal basis. Then:

1. **Exact Identity Linking `FormalConversion.oneLoopBeta` and `Cubic.colorNorm`:**
   $$\mathrm{colorNorm}(B) := \sum_{a,b,c=1}^{d_G} f_{abc}^2 = d_G \cdot \mathrm{casimir}(B), \qquad \mathrm{oneLoopBeta}(B) = \frac{11\,\mathrm{casimir}(B)}{48\pi^2} = \frac{11\,\mathrm{colorNorm}(B)}{48\pi^2\, d_G}.$$
2. **Exact Representation-Scaling Formula:** Let $T_R > 0$ be the Dynkin index of the faithful representation $G \hookrightarrow U(m)$ and $C_2(\mathrm{adj})$ be the adjoint Casimir in the standard physics normalization ($T_{\mathrm{fund}}(SU(N)) = \frac{1}{2}$, $C_2(\mathrm{adj}_{SU(N)}) = N$). Then
   $$\mathrm{casimir}(B) = \frac{m}{T_R}\, C_2(\mathrm{adj}), \qquad \mathrm{colorNorm}(B) = \frac{m\, d_G}{T_R}\, C_2(\mathrm{adj}), \qquad \pi^2\,\mathrm{oneLoopBeta}(B) = \frac{11\, m\, C_2(\mathrm{adj})}{48\, T_R}.$$
   In particular, for the three classical simple families in their defining matrix embeddings:
   - $SU(N) \subset U(N)$ ($N \ge 2$): $\mathrm{casimir} = 2N^2$, $\mathrm{colorNorm} = 2N^2(N^2-1)$, $\pi^2\,\mathrm{oneLoopBeta} = \frac{11 N^2}{24}$.
   - $SO(N) \subset U(N)$ ($N \ge 3, N \ne 4$): $\mathrm{casimir} = N(N-2)$, $\mathrm{colorNorm} = \frac{1}{2} N^2(N-1)(N-2)$, $\pi^2\,\mathrm{oneLoopBeta} = \frac{11 N(N-2)}{48}$.
   - $Sp(2k) \subset U(2k)$ ($k \ge 1$): $\mathrm{casimir} = 4k(k+1)$, $\mathrm{colorNorm} = 4k^2(k+1)(2k+1)$, $\pi^2\,\mathrm{oneLoopBeta} = \frac{11 k(k+1)}{12}$.
3. **Exact Locally-Isomorphic Embedding Ratios:** Locally isomorphic simple Lie groups in different faithful unitary embeddings yield strictly different submission invariants:
   $$\frac{\mathrm{oneLoopBeta}(SU(2)\subset U(2))}{\mathrm{oneLoopBeta}(SO(3)\subset U(3))} = \frac{8}{3}, \qquad \frac{\mathrm{oneLoopBeta}(Sp(4)\subset U(4))}{\mathrm{oneLoopBeta}(SO(5)\subset U(5))} = \frac{8}{5}, \qquad \frac{\mathrm{oneLoopBeta}(SU(4)\subset U(4))}{\mathrm{oneLoopBeta}(SO(6)\subset U(6))} = \frac{4}{3},$$
   with the identical ratios for $\mathrm{colorNorm}(B)$ and $\mathrm{casimir}(B)$.
4. **Exact RG-Invariant Bridge to Conventional Landau-Gauge $\overline{\mathrm{MS}}$:** Under the exact coupling rescaling $g_{\mathrm{sub}} = \sqrt{T_R/m}\, g_{\mathrm{phys}}$, the `YM-D16` one-loop law `Measurement.oneLoop` (`Measurement.lean:24–25`), $g_X(r) \sqrt{2\,\mathrm{oneLoopBeta}(B)\,\log r^{-1}} \to 1$, is strictly equivalent to the conventional Yang–Mills asymptotic freedom law
   $$g_{\mathrm{phys}}(r)^2 \sim \frac{24\pi^2}{11\, C_2(\mathrm{adj})\,\log(r^{-1})} \qquad (r \downarrow 0),$$
   and the dimensionless product $g_X(r)^2\,\mathrm{casimir}(B) \sim \frac{24\pi^2}{11\log(r^{-1})}$ is universal (independent of both $G$ and $G \hookrightarrow U(m)$).

#### Proof of Theorem 2
Since $\{E_a\}$ is orthonormal under the $\mathrm{Ad}(G)$-invariant inner product $\langle X, Y \rangle := -\operatorname{Re}\operatorname{Tr}(XY)/m$, we have $[E_b, E_c] = \sum_{a=1}^{d_G} f_{bca} E_a$ with $f_{bca} = \langle E_a, [E_b, E_c] \rangle$ totally antisymmetric. Expanding `FormalConversion.lean:18–19`:
$$\mathrm{casimir}(B) = \frac{1}{m\, d_G} \sum_{b,c=1}^{d_G} -\operatorname{Re}\operatorname{Tr}([E_b, E_c]^2) = \frac{1}{d_G} \sum_{b,c=1}^{d_G} \langle [E_b, E_c], [E_b, E_c] \rangle = \frac{1}{d_G} \sum_{a,b,c=1}^{d_G} f_{abc}^2 = \frac{\mathrm{colorNorm}(B)}{d_G},$$
giving (1). If $\{E_a^{\mathrm{phys}}\}$ satisfies $-\operatorname{Re}\operatorname{Tr}(E_a^{\mathrm{phys}} E_b^{\mathrm{phys}}) = T_R \delta_{ab}$, then $E_a = \sqrt{m/T_R}\, E_a^{\mathrm{phys}}$, so $f_{abc} = \sqrt{m/T_R}\, f_{abc}^{\mathrm{phys}}$ and $\sum_{b,c} (f_{abc}^{\mathrm{phys}})^2 = C_2(\mathrm{adj})$ for each $a$ (by simplicity/Schur's lemma), yielding $\mathrm{casimir}(B) = (m/T_R) C_2(\mathrm{adj})$. For any orthogonal basis $\{X_a\}$ of $\mathfrak{g}$ with $g_a := -\operatorname{Re}\operatorname{Tr}(X_a^2)/m > 0$, $\mathrm{colorNorm}(B) = \sum_{a,b} (g_a g_b)^{-1} (-\operatorname{Re}\operatorname{Tr}([X_a, X_b]^2)/m)$, which is purely rational over $\mathbb{Q}$ and evaluated directly in `verify_certificate.py` for all 8 simple matrix groups, giving (2) and (3). Finally, $2\,\mathrm{oneLoopBeta}(B) g_X(r)^2 = \frac{11}{24\pi^2} \mathrm{casimir}(B) g_X(r)^2 = \frac{11}{24\pi^2} C_2(\mathrm{adj}) g_{\mathrm{phys}}(r)^2$, proving (4). $\square$

---

### Theorem 3 (Exact Algebraic Structure of `connectedThree`, Free-Offset Vanishing, and Abelian Exclusion)

Consider the triangle calibration `Position.Triangle` (`MSPositionLabels.lean:40–98`) with insertions $(T, U, U)$ where $T$ is the cubic self-dual operator (`cubicValue`, degree 3 in $F_0$) and $U$ is the quadratic anti-self-dual operator (`quadraticValue`, degree 2 in $F_0$), and let $K_3(g) = \sum_{k \ge 0} g^k K_3^{(k)}$ be the formal third joint cumulant `connectedThree` (`MSPositionLabels.lean:55–57`):
$$K_3(g) = M_{012}(g) - M_{01}(g) M_2(g) - M_{02}(g) M_1(g) - M_{12}(g) M_0(g) + 2 M_0(g) M_1(g) M_2(g).$$
1. **Free-Offset Vanishing (`ConversionValid.freeOffset`):** Because $T$ has odd field degree ($3$) in the centered Gaussian free Maxwell field $F_0$, every order-0 face containing slot $0$ vanishes pointwise: $M_{012}^{(0)} = M_{01}^{(0)} = M_{02}^{(0)} = M_0^{(0)} = 0$. Consequently $K_3^{(0)}(x) = 0$ **pointwise** for every separated configuration $x$ (regardless of $M_{12}^{(0)}, M_1^{(0)}, M_2^{(0)}$), forcing `triangleAmplitude M P 0 = 0` (`MSConversion.lean:95`).
2. **Exact Order-1 Cumulant Reduction:** Under the same odd-degree parity at order $0$,
   $$K_3^{(1)} = M_{012}^{(1)} - M_{01}^{(1)} M_2^{(0)} - M_{02}^{(1)} M_1^{(0)} - M_{12}^{(0)} M_0^{(1)} + 2 M_0^{(1)} M_1^{(0)} M_2^{(0)}.$$
   Moreover, for normal-ordered free Maxwell Wick moments (`MaxwellReference.lean:35–43`, which omit self-contractions so $M_1^{(0)} = M_2^{(0)} = 0$), this collapses algebraically to
   $$K_3^{(1)} = M_{012}^{(1)} - M_{12}^{(0)} M_0^{(1)},$$
   purely isolating the connected three-point function at $O(g^1)$ while cancelling any order-1 vacuum tadpole $M_0^{(1)}$.
3. **Strict Exclusion of Abelian / Free Maxwell Theories (addressing `#4220`):** For any abelian gauge group (e.g. $U(1) \subset U(1)$), $[E_b, E_c] = 0$, so $\mathrm{colorNorm}(B) = 0$, `bareTriangle B c x = 0` identically (`MSPositionCubic.lean:85–90`), and `t.cT = 0` (`MSPositionLabels.lean:76`). This violates both `Triangle.Admissible.negative` (`t.cT < 0`, line 93) and `ConversionValid.nonzeroTree` (`P.triangle.cT ≠ 0`, `MSConversion.lean:98`). Thus `YM-D16`'s triangle calibration structurally excludes free Maxwell theories.

#### Proof of Theorem 3
Direct coefficient extraction of `connectedThree` at $g^0$ and $g^1$ using $M_{012}^{(0)} = M_{01}^{(0)} = M_{02}^{(0)} = M_0^{(0)} = 0$ yields (1) and (2) immediately; substituting $M_1^{(0)} = M_2^{(0)} = 0$ kills the three middle/last terms leaving $M_{012}^{(1)} - M_{12}^{(0)} M_0^{(1)}$. Part (3) follows directly from `MSPositionCubic.lean:74–90` and `MSPositionLabels.lean:76, 93`. $\square$

---

### Theorem 4 (Sharp Inverse-Frame $\ell^1$ Operator-Norm Bounds and Flat-Perturbation Invariance)

1. **(a) Sharp Renewal Bound for `Series.inverseFrame`:** Let $Z(t) = \mathrm{Id} + \sum_{k \ge 1} t^k Z_k \in \mathrm{End}_{\mathbb{C}}(V)[[t]]$ with $\|Z_k\|_{\mathrm{op},1} \le M_k$ ($k \ge 1$) in the induced $\ell^1$ operator norm of `coefficientNorm` (`Asymptotics.lean:17–18`). Then its formal inverse $Z^{-1}(t) = \mathrm{Id} + \sum_{k \ge 1} t^k Z_k^{-1}$ (`MSFormalSeries.lean:28–29`) satisfies
   $$\|Z_k^{-1}\|_{\mathrm{op},1} \le B_k(M_1, \dots, M_k) \qquad (k \ge 0),$$
   where $B_0 := 1$ and $B_k := \sum_{j=1}^k M_j B_{k-j}$ ($k \ge 1$). This bound is **sharp** for every $k \ge 0$ and every sequence $(M_k)_{k \ge 1} \subset \mathbb{R}_{\ge 0}$, attained with equality by the scalar series $Z(t) = 1 - \sum_{k \ge 1} M_k t^k$.
2. **(b) Flat-Perturbation Invariance of `smoothAdjustment`:** Let $A(t), \tilde{A}(t) : \mathbb{R} \to \mathrm{End}_{\mathbb{C}}(V)$ be any two smooth realizations of the same formal adjustment series `W.adjustment` (`MSConversion.lean:110`) agreeing to all orders at $t = 0$, i.e., $\|A(t) - \tilde{A}(t)\|_{\mathrm{op},1} \le C_N |t|^{N+1}$ for every $N \ge 0$ and $|t| \le \delta_N$. Then replacing `smoothAdjustment` (`Calibration.lean:50–56`) by $\tilde{A}(t)$ in `FrameCalibration.fields` (`Measurement.lean:75–76`) preserves `CorrelationExpansion` and `OPEExpansion` at every finite order $N$ with the **identical** converted coefficients $C_{n,k}^X$ and $C_{\mathrm{OPE},k}^{X,\le h}$.

#### Proof of Theorem 4
**(a)** From $Z_k^{-1} = -\sum_{j=1}^k Z_j Z_{k-j}^{-1}$ ($k \ge 1$), submultiplicativity and the triangle inequality give $\|Z_k^{-1}\|_{\mathrm{op},1} \le \sum_{j=1}^k M_j \|Z_{k-j}^{-1}\|_{\mathrm{op},1}$, so induction on $k$ yields $\|Z_k^{-1}\|_{\mathrm{op},1} \le B_k$. For $Z(t) = 1 - \sum_{k \ge 1} M_k t^k$, $Z_0^{-1} = 1$ and $Z_k^{-1} = \sum_{j=1}^k M_j Z_{k-j}^{-1} = B_k \ge 0$ identically.
**(b)** Set $\Delta_k = 0$ ($1 \le k \le N$), $\phi_k = \delta_{k,1}$, $R_{\phi} = 0$, and $R_{\Delta}(r) = A(g_X(r))^{-1} \tilde{A}(g_X(r)) - \mathrm{Id} = O(|g_X(r)|^{N+1})$ for every $N$, and apply Theorem 1(c). $\square$

---

## Part III. Explicit Caveats and Open Parts

- **What remains open (`YM-D8`, `YM-D12`, `YM-D15`):** Neither the submitted `YM-D16` theorem nor this contribution proves that the submitted graph coefficients `graphCorrelation g` (`GraphCoefficients.lean:43–50`) equal independently defined conventional Landau-gauge $\overline{\mathrm{MS}}$ dimensional renormalization at all orders (including overlapping subdivergences, composite-operator mixing, evanescent lifts, and contact terms — that is `YM-D8`), nor does it prove convergence or Borel summability of the formal series, nor uniqueness of infinite-volume limits, nor the mass gap.
- **Scope of `MatchedRun.realizes`:** As confirmed here and in `#4870`, `MatchedRun.realizes` produces `run.Realizes (maxwellReference g)`; transferring the strengthened November review predicates to the `YM-D16` matching run belongs to `YM-D14`.
