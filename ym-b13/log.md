# YM-B13 RMPR4-Alpha Research & Audit Log

- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-b13`
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Date:** 2026-12-25

## Chronology

1. **Intake & Baseline Audit:** Read `YM-B13` entry from `feeds/yangmills.json`, inspected Physics Commons `#4783` (accepted, including Revision 1 comments on terminal boundary, $\delta_{p_0}$ orientation sign, and Sonny v1.0.0 Zenodo `24820663` comparison), and initialized the fresh `rmpr4-alpha` project.
2. **Bottleneck Diagnosis:** Identified four structural sources of slack in `#4783`:
   - Spurious $2^m$ multi-component composition factor in Lemma 2(3) (hurting both Prop. 5 and Prop. 11) and $(1-q_S)^{-1}$ prefactor in Prop. 5.
   - Spurious $2^{|\mathcal{C}|}$ bad-plaquette subset factor in Prop. 11, removable via binomial summation $\sum_{P_0 \subseteq \mathcal{C}} \le \gamma^A (1+\varepsilon)^{|\mathcal{C}|}$.
   - Non-optimal fixed $\gamma = \gamma_{\min}$ in Prop. 11 when $N \approx N_0(d)$ (inflating $\gamma^{-(16d-23)}$) and loose revival/terminal constants ($16(d-1)$ vs $16d-24$, $2$ vs $(1-\varepsilon_0)^{-1}$).
   - Untapped exact 2D Gessel–LIS monotonicity $c_{m+1}(N) \le c_m(N)$, which yields an unconditional zero-perimeter ($C_{1,2} = 1, C_N = 1$) 2D area law for all $\beta \le 3/5 < e^{-1/2}$.
3. **Hostile Audit & Fixes Caught During Certification:**
   - Caught exact $d \to \infty$ asymptotic rank-split condition $c_B K_0 > 8$: initial test with $K_0 = 24, c_B = 0.35$ ($8.4$) failed at $d = 15$, and $K_0 = 28, c_B = 0.35$ ($9.8$) failed at $d = 55$ under the elementary factorial bound; upgrading to $c_B = 2/5, K_0 = 28$ ($11.2 > 8$) with $\gamma = 1/(85d)$ closed all $d = 2..100$ directly and all $d \ge 101$ analytically.
   - Caught and tightened the exact leading-order defect term $\frac{\beta^{2N}}{N!(N+1)!} + \frac{\beta^{2N+2} e^{\beta^2}}{(N+1)!}$ in Theorem 3's Gessel–LIS lower bound.
   - Added exact directed dyadic rational rounding ($2^{-112}$) to keep pure `Fraction` verification fast (`1.714s`) with zero floats and zero `math.*`.
4. **Final Verification:** `verify_certificate.py` passed `ALL_CHECKS_PASSED` (`exit 0`, `1.714s`, `8/8` negative controls); `python3 -O` exited `2`. Output saved to `check_output.txt`.
