# PC-141 `YM-D7` Results Summary

**Block:** `YM-D7` (*4D Wightman theory from subsequential Wilson limits*)
**Status:** Independent witness audit completed + 4 self-contained human-checkable theorems proved and certified by exact-rational verifier (`ALL_CHECKS_PASSED`).

## 1. Exact Witness Audit (`OpenAI-YM-20261028@3456e5e` & `assessment-1.pdf`)
- **Field-labelling & reconstruction:** Traced `YangMills.JointExistence` (`ChallengeSpec.lean:24-190`, `Solution.lean:1-13`, reconstructing only the single selected phase `T.selected`) vs. `YangMills.constructed` (`Construction.lean:16-41`, `YM/Spec/Closed.lean:20-92`, `YM/Nonperturbative/HeadlineSpec.lean:65-115`, `YM/Independent/Core.lean:17-37`, reconstructing every phase `characters (i)` on one calibrated Wilson family).
- **Translation Ward identity `(a)`:** Audited `YM/Euclid/Stress.lean:57-105` (`Conserved`, `Tensorial`, `Window`, `shellGrad`, `shellSpin`, `StressLaws.translation` matching `assessment-1.pdf` Eq. (13)).
- **Trace-anomaly asymptotic `(b)`:** Audited `TraceBridge.lean:20-38` (`award_eq`), `YM/TraceExtension/Foundation/Constant.lean:24,38-55` (`curl_squares`, `wick_norm`), `YM/TraceExtension/Chart/Nectar.lean:60-63` (`b0`, `beta_eq`, `force_b`), and `YM/TraceExtension/Verse/Day.lean:41-68` (`award`, `tagline`).
- **Running coupling `(c)`:** Audited `YM/Pert/Asymptotics/RawAxis.lean:13-48` (`comparison`), `YM/PertExtension/Running.lean:21-173` (`gLedger`, `ratio`, `vanishes`), `YM/Pert/Position/Four.lean:45-62` (`FourMeters`), and `YM/Pert/Parity/End.lean:24` (`parityEndpoint`).
- **Generalized free field boundary:** Audited `hairer/humanise-yang-mills@bd402a7` (`appendix-generalized-free-field.tex:195-389`) and Physics Commons challenge `#4204`.

## 2. New Human-Checkable Theorems Proved (`proof.md`)
1. **Theorem 1 (Exact $b_0$-Cancellation & Embedding-Invariance of $\mathcal{A}_G$):** Self-contained proof of 4D conformal-inversion orthogonality $I(x)^T I(x) = I_4$, $\sum (I_{\mu\rho}I_{\nu\sigma} - I_{\mu\sigma}I_{\nu\rho})^2 = 24$, free-Maxwell Wick norm $\langle \mathcal{O}_4(x)\mathcal{O}_4(0)\rangle = 3 d_{\mathfrak{g}}/(\pi^4 |x|^8)$, and exact $b_0$-cancellation $\mathcal{A}_G = 12 (d_2^2/b_0^2) d_{\mathfrak{g}}/\pi^4 = 3 d_{\mathfrak{g}}/\pi^4$ across all simple $G \subset U(m)$. Explicitly proves that while $C_{\mathfrak{g}}$ and $b_0(G)$ depend on the defining embedding ($C_{\mathfrak{su}(N)} = 2N^2$, $C_{\mathfrak{so}(N)} = N(N-2)$, $C_{\mathfrak{sp}(n)} = 4n(n+1)$ in the $-\frac{1}{m}\operatorname{Tr}$ convention; e.g. $b_0(SU(2) \subset U(2)) / b_0(SO(3) \subset U(3)) = 8/3$), $\mathcal{A}_G$ is strictly embedding-invariant.
2. **Theorem 2A (Every-Phase OS Positivity Obstruction for Link-Independent Wilson Families):** Proves that no constant-insertion ($I_{N,p}(\Theta,y;U)\equiv 0$) Wilson family can satisfy both every-phase OS reflection positivity and the nonzero trace-anomaly law $\mathcal{A}_G > 0$; in particular, `humanise-yang-mills@bd402a7`'s second phase $S^- = 2M - S^+$ strictly violates OS positivity ($\langle \theta f, f\rangle_{S^-} = -\langle \theta f, f\rangle_{S^+} < 0$).
3. **Theorem 2B (Non-Existence of a Local Stress Tensor on a Continuous-Mass GFF):** Self-contained 3-step proof (Wick-degree reduction + Fourier–Laplace Zariski-density vanishing of $Q_\nu(q_1,q_2) = \sum_\mu (q_1+q_2)_\mu P_{\mu\nu}(q_1,q_2) \equiv 0$ + smooth UV-regulated integration by parts) that **no** finite Wick-polynomial conserved tensor $T_{\mu\nu}$ in a continuous-mass generalized free scalar $\phi$ can satisfy the `YM-D7` translation Ward identity `(a)` (in sharp contrast with a single-mass free scalar, where $Q^{(m)}_\nu$ vanishes only on-shell).
4. **Theorem 3 (Running-Coupling Scheme-Shift Blindness & `#4204` Ratio Algebra):** Proves exact asymptotic equivalence and scheme-shift ambiguity $g_2^{-2} = g_1^{-2} + c_{12} \implies g_2/g_1 \to 1$ with arbitrary $c_{12}$, plus exact rational verification of the `#4204` leading topological-to-trace ratio $R(0^+) = 9/(121 N^2)$ (and conditional $N=3$ one-loop slope $30/121$).

## 3. Verifier Receipt
- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Result: `ALL_CHECKS_PASSED` (6 check suites + `9/9` negative controls `NC1`–`NC9`, pure `fractions.Fraction`, zero floats, zero `math`, zero third-party packages; `python3 -O -I -B verify_certificate.py` exits `2`).

## 4. Open Caveats
Infinite-volume limit uniqueness, continuum mass gap and Wilson-loop area law, all-order perturbative / $\overline{\mathrm{MS}}$ scheme matching (`YM-D8`), and uniqueness/OS-positivity of Euclidean contact extensions across diagonals remain open.
