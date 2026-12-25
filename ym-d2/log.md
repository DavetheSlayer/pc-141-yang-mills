# RMPR 4.0.0-alpha.5 Work Log — PC-141 Block YM-D2

- **Date:** 2026-12-25
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-d2`

## Timeline
1. **Initialization & Literature Check:**
   - Verified `0` existing Physics Commons issues for `YM-D2`.
   - Initialized fresh `rmpr4-alpha` (`4.0.0-alpha.5`) project and confirmed binding via `runtime --action status`.
   - Retrieved and audited Magnen–Rivasseau–Sénéor (1993, CMP **155**, 325–383) Sections I–V directly (starting ansatz, regularized axial gauge, momentum plateau cutoff (II.14), one-loop counterterms §III / Lemma III.1, propagators §IV, expansion §V).
2. **Exact-Rational Discovery & Audit:**
   - Re-derived all 7 one-loop graphs ($G_1$–$G_4$, $G'_1$–$G'_3$) from scratch via exact $4\times 4$ matrix algebra and $S^3$ angular averaging of the constant-background 1-loop determinant; confirmed exact match to MRS93 and uncovered the algebraic reason for $u^3, u^4$ cancellation ($k^\top V_1 k \equiv 0$) and the exact $SU(N)$ Cartan generalization.
   - Discovered the universal cutoff-stabilization phase diagram (heat-kernel & Pauli–Villars $m\ge 2$ destabilizing in Feynman gauge, stabilizing in Landau gauge) and the exact sum-of-squares proof of the profile-independent universal threshold $\eta \le \frac{1}{9}$ ($11^{27} > 2^{91}$).
   - Audited Theorem 2's Gram prefactor: caught and corrected a factor-of-2 draft error ($\frac{1}{4}$ and sharp bound $\frac{1}{6}|B|^4$, not $\frac{1}{2}$ and $\frac{1}{3}|B|^4$).
   - Audited Theorem 3's polynomial interpolation degree (upgraded from 7 to 11 points to eliminate aliasing on degree-10 `exp2`) and caught/fixed the BRST sign $s c^a = +\frac{\lambda}{2}\varepsilon^{abc} c^b c^c$ via exact Grassmann nilpotency $s^2(A_0^a) = 0$.
   - Audited NC3 arithmetic: corrected $W(0, \frac{3}{4}) = -\frac{81}{128}$ (not $-\frac{9}{128}$).
3. **Final Verification:**
   - `python3 verify_certificate.py` -> `ALL_CHECKS_PASSED` in `0.253s` (5 theorems, 8/8 negative controls).
   - `python3 -O verify_certificate.py` -> exit code `2`.
   - Captured output in `check_output.txt`, wrote `proof.md`, `RESULTS.md`, and `log.md`.

## Revision 1 (2026-12-25, addressing #7357 needs-changes review)
- **Point 1 (Theorem 3(a)):** Independently computed and certified the exact torus counterexample ($A_0 = 0$, $A_1 = \sin x \sin y \cos y\,e_1$, $\gamma = (\sin x, \sin y, 0)$ on $[0, 2\pi]^2$) in exact $\mathbb{Q}[i]$ Fourier-polynomial arithmetic: exact $\lambda^2$ coefficients $-\pi^2/8$ (`mrs2`), $-\pi^2/4$ (`exp2`), $+\frac{13}{8}\pi^2$ (`lin1`), staying $\Theta(1)$ in MRS scaling $A,\gamma \sim \lambda^{-1/2}$. Withdrew all general-$O(\lambda^3)$/$O(\lambda^{1/2})$ and Eq. (IV.2)-sharpening claims across title, `issue_draft.md`, `RESULTS.md`, and `proof.md`; proved and certified the exact dichotomy via $-2\lambda^2(\partial_0 A_1 - \partial_1 A_0)\cdot(\partial_0 R_1 - \partial_1 R_0)$ (added **NC9**).
- **Point 2 (Baseline attribution & Theorem 1 / 4(c)):** Explicitly credited **[MRS93]** Eq. (III.4) ($\kappa$-weighted $A^4$ polynomial), Eq. (III.6) (plateau polynomial $\frac{9}{8}(1 + u/2 + 5u^2/12)$ and bracket bound $\ge 17/20$, matching $153/160$), and Eq. (II.28) ($\sqrt{K}\,\lambda_i^{3\varepsilon/4} \le 1/e$). Separated what is new in Theorem 1 ($k^\top V_1 k \equiv 0$, $SU(N)$ scaling, factorization / $\kappa_*(u)$ / $\kappa_{\mathrm{opt}}(0)$, heat-kernel & Pauli–Villars phase diagram, universal $\eta \le 1/9$) and framed Theorem 4(c) as a purely rational variant of Eq. (II.28)'s condition.
- **Point 3 (Theorem 5(b) & Theorem 3(b)):** Explicitly stated the $p_0 \ne 0$ restriction for strict axial gauge $A_0 = 0$ and added an exact treatment and verification of the $p_0 = 0$ Polyakov modes ($|J_0(0,\mathbf{p})|^2/\mathbf{p}^2 > 0$, recovered in periodic axial gauge $\partial_0 A_0 = 0$). Removed the unsupported one-loop $\le M^{-2\rho}$ UV tail claim from Theorem 3(b) and `verify_certificate.py`, retaining only exact $s^2 = 0$ and the tree-level cutoff BRST defect.
- **Verification:** `python3 -I -B verify_certificate.py > check_output.txt` -> `ALL_CHECKS_PASSED (5 theorems, 9 negative controls, exact Fraction arithmetic, 0.188s)`; `python3 -O -I -B verify_certificate.py` exits with code `2`.
