# YM-D10 Work Log (rmpr4-alpha 4.0.0-alpha.5)

- **Project path:** `/workspace/yang-mills/rmpr4/pc141/ym-d10/`
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest sha256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)

## Chronology

1. **Baseline inspection:** Read `YM-D10` from `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json` and checked all Physics Commons issues for `YM-D10` (`#6358` is the sole issue, accepted 2026-12-25). Read `#6358`'s full pinned files (`proof.md`, `transport.md`, `phase.md`, `controls.md`, `README.md`).
2. **Project initialization:** Initialized `rmpr4-alpha` project in `/workspace/yang-mills/rmpr4/pc141/ym-d10/` via `activate.py --project ... init`.
3. **Derivation of four advances:**
   - *Theorem 1:* Exact inversion of $d(y) = 2\log(1+R_1) - \log(1+R_2)$ on $d(y) < \log 2$, $2^{-k}$-weighted directional pressure telescoping, exact cancellation of $t^{4-j}$ in $V_j(F(x_j)-F_t)$, and the exact telescoping polynomial $f(\rho) = (8\bar r_3 + 4\bar r_2 + 2\bar r_1) - \bar r_1\rho - \bar r_2\rho^2 - \bar r_3\rho^3$ maximized at $\rho = 1/2$.
   - *Theorem 2:* Reverse Bernoulli 16th-root bound, algebraic proof of strict dominance over `#6358` Eq. (1) for all $D > 0$, scale homogeneity, pair-moment dominance, and $O(D^{2/3})$ speedup when $M_2 \le 0$. Exact verification caught and fixed a factor-of-2 typo in the $O(D^{2/3})$ constant (`3/4` vs `3/8`).
   - *Theorem 3:* Discovered an unavoidable $\Omega(L^{(d-1)/2})$ area-law divergence in `#6358` Eq. (5) on reflection-positive exponentially clustering models (verified via an exact rational 1D Ising-in-field transfer matrix $T = [[8/3, 3/4], [3/4, 2/3]]$ with eigenvalues $35/12, 5/12$), and constructed the localized adaptive-cut response bound $\mathcal{T}_{\mathrm{loc}}(A, B)$ with an explicit torus reflection-plane separation lemma.
   - *Theorem 4:* Derived the exact Pythagorean decomposition of `#6358` Eq. (9) removing continuity and full-support hypotheses, plus single-replica ($a=1$) halving for zero-integral tests.
4. **Hostile self-audit & verification:** Checked width-1 plaquette clearance ($x_\mu \le L - 3$) in Theorem 3, monotonicity of $\Phi(d)/d$ in Theorem 1, sign conventions in Theorem 2, and exact rational verification (`verify_certificate.py`, 8/8 negative controls, `-O` rejected). Removed scratch scripts and recorded `check_output.txt`.
