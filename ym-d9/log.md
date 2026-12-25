# RMPR4-Alpha Work Log — PC-141 / YM-D9

- **Date:** 2026-12-25 (America/Chicago)
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`/home/box/agent-data/workflows/rmpr4-alpha`)
- **Project Directory:** `/workspace/yang-mills/rmpr4/pc141/ym-d9/`

## Chronology

1. **Initialization & Literature/Issue Audit:**
   - Initialized fresh `rmpr4-alpha` project via `activate.py --project /workspace/yang-mills/rmpr4/pc141/ym-d9 init`.
   - Read `YM-D9` block entry in `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
   - Inspected all `YM-D9` issues on `OpenRSI-Foundation/physics-commons`: confirmed `#4872` (Xiao Huang, 2026-12-21, `CLOSED`, accepted AI-checked) is the sole prior `YM-D9` submission (no newer `YM-D9` issues posted).
   - Fetched pinned `Challenge.lean` (12,704 B) and `doc/Theorem.tex` (6,573 B) from `ethanwsussman/Yang--Mills-LLM-experiment` at commit `3932084a9b82fc79466b4a2faad9ec032b637445`.

2. **Theorem Derivation & Discovery:**
   - **Theorem 1:** Derived exact 4D spherical average $A_4(r) = (1+r^2)/(1-r^2)^5$, exact symmetric double-sphere kernel $\mathcal{K}_4(\rho,\sigma) = [(1-p)^2(1+p)+(6-4p)q]/\Delta^{7/2}$, exact $\pi^4$-cancellation in $C_{\mathrm{ref}}$, exact involution identity $J_2 = 3J_1 - 9/4$, and pure exact-rational monotone enclosure tightening `#4872` by $3{,}427.8\times$.
   - **Theorem 2:** Derived exact 4D periodic-torus Dobrushin contraction $\alpha(\beta) \le 18\tanh(\beta) < 18\beta$ on $\mathbb{T}_N^4$ ($N \ge 8$), non-asymptotic exponential decay of $F_K(g)$ for $g \ge \sqrt{19}$, universal variance ceiling $36L^{8K}$, and at-least-two-roots theorem directly on $\mathbb{T}_N^4$.
   - **Theorem 3:** Derived exact 4-point Law of Total Cumulants for centered OS-clustering mixtures, explicit Gaussian-mixture obstruction ($\kappa_4(S) = 31/24 > 0$, $\kappa_4(T^\xi) \equiv 0$), and exact spatial-cluster de-mixing identity $\Delta_4(S; f; v) = \int \kappa_4(T^\xi; f)\,d\rho(\xi)$.
   - **Theorem 4:** Derived exact $O(4)$ exterior-square trace formula $\operatorname{Tr}(\Lambda^2 R) = \frac{1}{2}((\operatorname{Tr} R)^2 - \operatorname{Tr}(R^2))$, proved universal odd-order vanishing on all of $(\mathbb{R}^4)^{2k+1}\setminus\Delta$, discovered the exact regular-tetrahedron blind spot ($h=1$, all 3 cycle traces $= 0$) and strict negativity ($h=1/2, 2$), and derived the universal 2-loop AF ratio $B_1/B_0^2 = 51/121$ in `Challenge.lean` units.

3. **Exact-Rational Verification & Hostile Self-Audit:**
   - Caught and repaired Taylor coefficient typo ($21 \to 20$, $56 \to 50$ in $(1+p)(1-p)^{-5}$) and upgraded printed intervals to guaranteed outward rounding (`fmt_sci_outward`).
   - Verified zero `float` calls, zero `math.*` imports, `-O` exit code `2`, and `8/8` negative controls passing in `0.735s`.
   - Wrote `proof.md`, `RESULTS.md`, `log.md`, and captured `check_output.txt`.

4. **Revision 1 (Addressing Physics Commons `#7331` `needs-changes` Review):**
   - **Point 1 (Theorem 3.2 & `HasOSDecomposition`):** Checked pinned `YM4 Lean/Challenge.lean` (`3932084a`), confirming the fourth clause `∀ᵐ ξ ∂μ, ∃ f : Fin 4 → Point → ℝ, Separated f ∧ connected (T ξ) f ≠ 0`. Reframed Theorem 3.2 around the weaker barycenter condition `HasWeakOSDecomposition` (clauses 1–3) to prove that clause 4 is genuinely necessary (the Gaussian mixture $S = \frac{1}{2}T^{(1)} + \frac{1}{2}T^{(3)}$ satisfies `EuclideanAxioms`, `HasWeakOSDecomposition`, $S_2(f,f) > 0$, and $\kappa_4(S) = 31/24 > 0$, while failing clause 4), and explicitly noted that `YangMills.wilson_subsequence` already asserts non-Gaussian components separately from $\kappa_4(S; f) > 0$.
   - **Point 2 (Theorem 2 strong-coupling attribution):** Added explicit citation to A. Mihajlovic, `arXiv:2611.11534` (Lemma LC.1, Proposition LC.2, Theorem SC.1) for the 4D strong-coupling Dobrushin ingredient (18 neighboring links, $\tanh(\beta)$ influence bound, $\operatorname{arctanh}(1/18)$ threshold, exponential covariance decay), removed any claim of novelty for that ingredient, and explicitly delineated what Theorem 2 adds (periodic torus $\mathbb{T}_N^4$, explicit non-asymptotic bound on $F_K(g)$, universal variance ceiling $36L^{8K}$, and at-least-two-roots theorem).
   - **Point 3 (Theorem 4.3 `h = 0` value):** Fixed $T(0)$ (side-2 square) from `27/4` to `27/262144` ($= (27/4)/2^{16}$) across `proof.md`, `RESULTS.md`, and `verify_certificate.py` (replacing the unit-side square `sq` with `tet_h(Fraction(0))`), and added negative control `NC9_T0_side2_vs_unit_square`.
   - Re-verified `python3 -I -B verify_certificate.py` (`ALL_CHECKS_PASSED`, `9/9` negative controls, zero floats, zero `math.*`) and `python3 -O -I -B verify_certificate.py` (exit code `2`).
