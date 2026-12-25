# PC-141 / YM-D9 Results Summary

**Block:** `YM-D9` (*4D $SU(2)$ scalar Wilson construction and verification*)
**Prior submission:** Physics Commons `#4872` (Xiao Huang, 2026-12-21, source-level static/cryptographic/`flint.arb` audit)
**Status:** Local exact-rational verification complete (`ALL_CHECKS_PASSED`, `0.750s`, pure `fractions.Fraction`, `9/9` negative controls, `-O` exit code `2`).

## Quantitative Comparison Against `#4872`

| Aspect | `#4872` (2026-12-21) | This Work (`ym-d9/`) | Improvement |
|---|---|---|---|
| **Reference constant $C_{\mathrm{ref}}$** | $[6.9377701, 9.2811166] \times 10^{-15}$ (rel. width $3.378 \times 10^{-1}$, via `flint.arb` + $\pi$) | $[6.9658051, 6.9664888] \times 10^{-15}$ (rel. width $\le 9.815 \times 10^{-5}$, pure `Fraction`, $\pi$-free) | **$3{,}427.8\times$ tighter**, zero floats, zero `flint`, exact $\pi^4$ cancellation |
| **4D spherical kernel $\mathcal{K}_4$ & moments** | Coarse worst-case $|x-y| \in [3\pm 2r_2]$ & Jensen lower bound | Exact closed form $\mathcal{K}_4 = \frac{(1-p)^2(1+p)+(6-4p)q}{\Delta^{7/2}}$ & exact $J_2 = 3J_1 - 9/4$ | **Exact 8D $\to$ 1D reduction** & closed-form moment law |
| **Strong-coupling & multi-root selection** | 6-plaquette 3-cube ($S^2$) toy model at 9 $\beta$ values | **Actual 4D periodic torus $\mathbb{T}_N^4$**: applies Mihajlovic `arXiv:2611.11534` (Lemma LC.1, Prop. LC.2, Thm. SC.1) on $\mathbb{T}_N^4$ to obtain explicit decay $|F_K(g)| \le 288 L^{8K} (18/g^2)^{\lfloor \frac{11}{4}L^K\rfloor - 1}/(1 - 18/g^2)$ ($|F_4(\sqrt{20})| \le 1.824 \times 10^{-53}$ at $L=5$), universal variance ceiling $36L^{8K}$, & at-least-two-roots theorem | **True 4D $\mathbb{T}_N^4$ $F_K(g)$ bound & multi-root theorem** replacing $S^2$ toy model |
| **OS component decomposition (`HasOSDecomposition`)** | Statement/definition check only | Exact 4-point Law of Total Cumulants; proves necessity of the 4th (a.e. non-Gaussian) clause of `HasOSDecomposition` via weak-OS Gaussian mixture ($\kappa_4(S)=31/24>0$, $\kappa_4(T^\xi)\equiv 0$, failing clause 4; `YangMills.wilson_subsequence` already asserts clause 4 separately); exact spatial-cluster de-mixing identity $\Delta_4(S) = \mathbb{E}_\rho[\kappa_4(T^\xi)]$ | **Necessity proof for 4th clause + exact de-mixing diagnostic** |
| **Tree-level $\operatorname{tr}(F^2)$ cumulants** | Collinear $e_0$ check only ($\operatorname{tr} K^3 = 0, \operatorname{tr} K^4 = 6$) | All-configuration $O(4)$ exterior-square theorem: universal odd-$n$ vanishing on $(\mathbb{R}^4)^{2k+1}\setminus\Delta$, exact $T(0)$ side-2 square value $27/262144 > 0$, regular-tetrahedron blind spot ($h=1$, $\kappa_4^{\mathrm{tree}}=0$), & strict negativity at $h=1/2, 2$ | **All-configuration classification** + blind spot & indefiniteness |
| **Asymptotic freedom** | 1-loop slope $24\pi^2/(11 C_{\mathrm{adj}})$ | Exact 1-loop + universal 2-loop $B_1/B_0^2 = 51/121$ in `Challenge.lean` units for all $SU(N)$ | **Exact 2-loop universal coefficient** |
| **Verifier dependencies & controls** | Requires `python-flint`, `6/6` tamper tests | Pure Python 3 stdlib `fractions.Fraction`, zero floats, refuses `-O` (exit 2), `9/9` negative controls | **Zero external deps**, `9/9` hypothesis perturbations |

## Verification Summary

- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-d9/verify_certificate.py`
- **Runtime:** `0.750s` (pure exact rationals, exit code `0`)
- **`-O` guard:** `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-d9/verify_certificate.py` exits with code `2`
- **Negative controls (`9/9` passed):**
  1. `NC1_wrong_A4_residue`
  2. `NC2_wrong_K4_numerator`
  3. `NC3_wrong_J2_identity`
  4. `NC4_dobrushin_supercritical_beta`
  5. `NC5_dobrushin_wrong_degree`
  6. `NC6_weak_OS_gaussian_mixture_obstruction`
  7. `NC7_broken_demixing_partial_subtraction`
  8. `NC8_false_universal_positivity_k4_tree`
  9. `NC9_T0_side2_vs_unit_square`

## Deliverables

- `/workspace/yang-mills/rmpr4/pc141/ym-d9/proof.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-d9/verify_certificate.py`
- `/workspace/yang-mills/rmpr4/pc141/ym-d9/check_output.txt`
- `/workspace/yang-mills/rmpr4/pc141/ym-d9/RESULTS.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-d9/log.md`
