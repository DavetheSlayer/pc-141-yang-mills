# Research Log — PC-141 Block YM-C10

- **Project path:** `/workspace/yang-mills/rmpr4/pc141/ym-c10/`
- **RMPR runtime:** `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Date:** 2026-12-24

## Chronology
1. **Baseline inspection:** Retrieved full text and code of accepted submission `#4702` (`[0.9662, 0.9757]`, width `0.0095`) and in-review frontier `#6761` (`[0.9685, 0.9755]`, width `0.0070`). Verified exact normalization ($N\beta \sum_p \operatorname{Re}\operatorname{Tr} U_p$ over unoriented plaquettes at $\beta = 10$).
2. **Expectation-level stencil upgrade:** Replaced #6761's almost-sure 112-edge bound ($B = 19.87$) with exact finite-$N$ expectation-level integration by parts and Hilbert–Schmidt trace-product bounds on a BFS radius-3 plaquette stencil (704 edges, 4434 face pairs, injective torus embedding for all $L \ge 10$). Achieved $B_{\text{fin}}(0.97528) \approx 19.7072$ (zero #4702 input), $B_{\infty}(0.97524) \approx 19.6723$, and $B_{\text{low}}(0.9691) \approx 19.5687$.
3. **Closed-form quartic identity for upper bound:** Proved exact identity $-g(t)/t^2 = [1 - 4pz - p^2(1-z^2)] - 2p(1-pz)t + p^2 t^2$ attains its minimum on $[-1-z, 1-z]$ at $t = 1 - z$ with exact $p^2$ cancellation to $1 - 2p(1+z) \ge 1 - 4p$. Yields unconditional finite-$N$ upper bound $u_{N,L} \le 12191/12500 = 0.97528$ ($N \ge 1, L \ge 10$) and large-$N$ upper bound $u \le 24381/25000 = 0.97524$.
4. **Loop-stencil & quadratic Bernstein upgrades for lower bound:**
   - Applied BFS radius-2 transported-derivative stencils (301/392/380 edges) + centered $p_0$ tests to the 6-link corner and two 8-link detour loops in $D_0$, plus chord-bound tightening on single-plaquette runs, dropping $D_0$ from $32.005$ to $31.714134$.
   - Introduced quadratic matrix test $J = S(I + c_1(C-xI) + c_2(C-xI)^2)$ with AM-GM linearization and exact rational bivariate Bernstein certification on $8 \times 16 = 128$ sub-rectangles of $[0.949, 0.97524] \times [0.73, 1]$, giving $Q(0.9691) \approx 0.387800$ with slope $17.1078$.
   - Site and bond elimination with $R = 1747/5000 = 0.3494$ certifies $u \ge 9691/10000 = 0.9691$ (site gap $+0.000061$, bond gap $+0.005500$, derivative $-520.32 < 0$).
5. **Hostile audit & exact verification:** Built standalone zero-dependency `verify_certificate.py` using exact `fractions.Fraction` arithmetic, verified `python3 -I -B` exit code `0` in `1.814 s`, confirmed `-O` rejection and 4 negative controls, and saved exact output to `check_output.txt`.

## Revision 1 (2026-12-25) — Addressing Physics Commons #7135 Review
- **Review finding:** Section 4.1 and 4.2 used the mean upper bound $b = 0.97524$ instead of #4702's random-trace upper limit $m = 0.9757$ in the bivariate Bernstein grid and the chord bound for $\mathbb{E}[x^2]$. Evaluated on the full range $[0.949, 0.9757]$, the v1 parameters gave `site_gap = -0.002683` and `bond_gap = -0.022199`.
- **Resolution:**
  - Updated both the bivariate Bernstein grid ($[0.949, 0.9757] \times [0.73, 1]$, $8 \times 16 = 128$ sub-rectangles) and the chord bound ($\mathbb{E}[x^2] \le (l + m)U - l m = 93928747/10^8 < (96917/100000)^2$) to use the exact #4702 upper limit $m = 9757/10000 = 0.9757$.
  - Re-tuned exact rational test parameters: $(c_1, c_2, \kappa, \gamma, a_0', a_1', a_2', L_1) = (8217/5000, -64817/10000, 3717/500000, 3589/4000, -143/100000, 277/5000, -103/250, -1609/1000)$ and $R = 7003/20000 = 0.35015$.
  - Preserved the full lower bound $U = 9691/10000 = 0.9691$ and full large-$N$ enclosure $[0.9691, 0.97524]$ (width $0.00614$, $-12.29\%$ vs #6761, $-35.37\%$ vs #4702) with strictly positive rational gaps: $Q(U) \approx 0.387693$, $S_Q = 1709/100 = 17.09$, $D(U) = 39642695241/1250000000 \approx 31.714156$, `site_gap = +0.003366`, `bond_gap = +0.003343`, `deriv_at_U = -519.768993`.
  - Eliminated all `float` calls from `verify_certificate.py`, set `-O`/`-OO` guard to exit with code `2`, and added NC5 confirming that the under-tuned v1 parameters fail on $[0.949, 0.9757]$ (5/5 negative controls pass).
