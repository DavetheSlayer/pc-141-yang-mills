# YM-D16 Results Summary

## 1. Line-Pinned Lean Quantifier & Realization Audit (`OpenAI-YM-20261104@c1bb5a5`)
- **Reference fixed before volume subsequences & canonically unique:** `MatchedRun` (`PerturbativeMatching.lean:44–54`) fixes `reference : Reference g`, `lattice`, `kernels`, and `trajectory` before `∀ periods (StrictMono periods)`. Moreover, `Reference g` is a `Subsingleton` (`Reference.lean:52–58`) via `groupMenu g` + `Calibration.uniqueAt` + `conversionValid_unique`.
- **Same run realizes existence:** `MatchedRun.realizes` (`PerturbativeMatching.lean:56–59`) directly projects `run.Realizes (maxwellReference g)` from the exact same trajectory, lattice, kernels, fixed-period returns, and per-sequence continuum limits.
- **Common $J_r$ and $g_X(r)$:** `MatchedRefinement` (`PerturbativeMatching.lean:20–40`) fixes one `measurement` (`Measurement.lean:21–26`) before both `CorrelationExpansion` and `OPEExpansion`, with no dependence on order $N$, derivative order $j$, arity $n$, phase, center, or compact set $K$.
- **Four exact quantifier/scope subtleties documented:**
  1. `uniformOnCompact` (`Correlations.lean:39–46`, `OperatorProducts.lean:53–60`) quantifies `center` outside `∃ A, ∀ᶠ r`, whereas `shapeDerivatives` (`Correlations.lean:47–55`, `OperatorProducts.lean:61–70`) quantifies `center` inside `∀ᶠ r` (uniform in `center`).
  2. `OPEExpansion` has no `phase` parameter; `CorrelationExpansion` quantifies `phase` uniformly and adds `phaseAgreement` ($O(r^{\gamma})$ for $0 < \gamma < 4$).
  3. `stressExpansion` (`Correlations.lean:65–71`) gives $o(g_X(r)^N)$ per linear functional without shape derivatives.
  4. `Calibration.adjustmentValue` (`Calibration.lean:71`) pins the non-Taylor smooth realization `smoothAdjustment` (`Calibration.lean:50–56`), which is invisible to all finite-order Taylor bounds.

## 2. Four New Strict Self-Contained Theorems Proved
- **Theorem 1 (All-Order Scheme-Conversion Uniqueness, Group Law, & Remainder Transfer):** Exact reversion recurrence, sharp necessary-and-sufficient characterization of `ConversionValid.strictlyLowering` (holds iff $D_d$ is weight-non-raising), strict right group action of $\mathcal{G}_{\mathrm{conv}}$ on `Conversion.correlation` and `Conversion.ope`, and quantitative all-order remainder-transfer stability with explicit rational constant $\tilde{A}_N$.
- **Theorem 2 (Exact Embedding-Dependence & RG-Invariant Bridge of `oneLoopBeta` & `Cubic.colorNorm`):** Exact identity $\mathrm{colorNorm}(B) = d_G\,\mathrm{casimir}(B)$ and representation scaling $\mathrm{casimir}(B) = (m/T_R)C_2(\mathrm{adj})$; closed forms for $SU(N)\subset U(N)$ ($2N^2$), $SO(N)\subset U(N)$ ($N(N-2)$), and $Sp(2k)\subset U(2k)$ ($4k(k+1)$); exact locally-isomorphic embedding ratios $SU(2)/SO(3) = 8/3$, $Sp(4)/SO(5) = 8/5$, $SU(4)/SO(6) = 4/3$; and exact RG-invariant bridge to conventional Landau-gauge $\overline{\mathrm{MS}}$ ($g_{\mathrm{sub}} = \sqrt{T_R/m}\,g_{\mathrm{phys}}$).
- **Theorem 3 (Exact `connectedThree` Cumulant Reduction & Free-Maxwell Exclusion):** Exact odd-field-degree parity proof of `freeOffset` ($K_3^{(0)} = 0$ pointwise), order-1 normal-ordered reduction $K_3^{(1)} = M_{012}^{(1)} - M_{12}^{(0)} M_0^{(1)}$, and strict exclusion of abelian $U(1)$ / free Maxwell ($\mathrm{colorNorm} = 0 \implies c_T = 0$, violating `nonzeroTree`, addressing `#4220`).
- **Theorem 4 (Sharp Inverse-Frame $\ell^1$ Operator-Norm Renewal Bounds & Flat-Perturbation Invariance):** Sharp renewal bound $\|Z_k^{-1}\|_{\mathrm{op},1} \le B_k(M_1,\dots,M_k)$ attained on $1 - \sum M_k t^k$, plus invariance of finite-order matching under flat-at-0 perturbations of `smoothAdjustment`.

## 3. Zero-Trust Exact-Rational Verification
- Script: `verify_certificate.py` (pure Python 3 stdlib, `fractions.Fraction` ONLY, zero floats in math/assertions, zero `math`, refuses `-O` with exit code `2`).
- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Result: `ALL_CHECKS_PASSED` in `1.1196s`, **6/6** theorem checks and **9/9** negative controls (`NC1`–`NC9`) passed; `python3 -O -I -B verify_certificate.py` exits `2`.

## 4. Open Parts / Caveats
- All-orders identification of `graphCorrelation g` with conventional Landau-gauge $\overline{\mathrm{MS}}$ (`YM-D8`), four-leg ghost-box Lean equality (`YM-D12`), series convergence/Borel summability, and mass gap remain open.
