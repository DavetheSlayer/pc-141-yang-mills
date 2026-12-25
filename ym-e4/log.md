# Research Log — PC-141 YM-E4 (rmpr4-alpha 4.0.0-alpha.5)

- **2026-12-25:** Loaded `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`). Initialized project in `/workspace/yang-mills/rmpr4/pc141/ym-e4/`.
- **Survey:** Inspected `feeds/yangmills.json`, `ym-c3/RESULTS.md`, and all prior accepted YM-E4 submissions: Yu [#4733], Kim [#6377], and Titov [#6817] (including full pinned proofs).
- **Discovery & Dead-end Pruned:**
  - Verified that Kim [#6377]'s $k^3/X$ error enters both the upper bound and the lower bound ($200 k^3$ faces), and that Kim's one-step Polyakov force uses concavity rather than log-MGF fourth cumulants because $\log C(n e_1) = -(m/b) f(n)$ rescales $B_d$ by $m/b \to \infty$. Pruned the naive log-MGF Polyakov acceleration before drafting.
  - Discovered the 2-line sum-of-squares proof of the exact sharp inequality $|\kappa_4(X)| \le 2\,\mathbb{E}[X^4]$, the global convexity proof of $v^4/(\cosh v - 1) < 49/5$, the constructive integer step-schedule $S(N) \le \frac{17}{4} N^2$, the centered-stencil weight identity $\sum |w_i^{\text{cent}}(u)| = \frac{9}{4} - (u - \frac{1}{2})^2$, the affine-invariant zero-force criterion extending [#6817] Corollary 2, the explicit constant $\frac{335945}{768} < 440$ for [#6817] Eq. (13), and the two-scale tail-splitting quantitative rate $O(1/\min(\log(1/\Delta_w(t)), t^p))$ for [#6817] Eq. (14) with $\Omega(\sqrt{\Delta_w(t)})$ witness.
- **Verification & Hostile Audit:**
  - Initial run of `verify_certificate.py` caught a hand-arithmetic typo in the rational expression for $C_{\text{sub}}$ (`167935/384` vs exact `335945/768`). Fixed in both `proof.md` and `verify_certificate.py`.
  - Audited every inequality, edge case ($t \ge 4$, $N \ge 1$, $M \ge 1$, $2M \le R_{\max}$, $h < \ell$, $B_d = 0$, $A = 0$), and normalization convention.
  - Re-ran `python3 -I -B verify_certificate.py` (`ALL_CHECKS_PASSED`, 8/8 negative controls rejected) and `python3 -O -I -B verify_certificate.py` (exit code 2).
