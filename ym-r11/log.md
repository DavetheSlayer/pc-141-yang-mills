# Research Log — PC-141 · YM-R11

- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-r11` (RMPR `4.0.0-alpha.5`).
- **Date:** 2026-12-24 (America/Chicago).

## Timeline
1. **Prior-art audit:** Inspected `#6372` (OPEN, hard-cutoff constant & $O(m^{5/6})$ error), `#5945` (accepted, sharp $1/6$ threshold + `24/37` four-link two-cube supplement), `#4310` (accepted, `0.97` two-cube criterion & `85/85` degrees), `#4427`, and `#4407`, plus their pinned `proof.md` and `local.md` manuscripts.
2. **Diagnostic experiments:**
   - Tested tightening `#4310`'s doubling recursion with exact $\ell(R) = \log(1+R) - \frac{1}{2}\log(1+R^2)$ and finer step sizes $K=16,64$: moved $Q_N$ only from `0.96967` to `0.96951` (bottleneck is transverse volume growth $v \in [8,64]$).
   - Identified `#6372`'s $O(m^{5/6})$ bottleneck: using only 1 opposite edge on each of the 4 coplanar first faces ($y_f = t^{5/12} \implies 5/6$).
   - Exploited all 3 outer edges (1 opposite + 2 side edges, disjoint from the 16 transverse first faces) plus minimal Layer-3 outer edges on the 4 corner squares and 0–2 wrap squares: drops $\gamma$ to exact $5/14$ ($L \ge 4$, $\le 44$ links / $\le 195$ faces) and $5/16$ ($L \ge 5$, 40 links / 185 faces) while preserving the exact unwrapped cylinder span $[-1,2]^2 \times [-1,1]^2$ and 5-step/4-step ordered eigenvalue comparison.
   - Replaced `#5945`'s single-power greedy Laurent subtraction with LP-optimized exact rational coefficients in the triangular basis $(2+\chi_1)^q \chi_k$ supported on $[j_0+1, d_S]$, certified in exact `fractions.Fraction` via adaptive rational Taylor-interval arithmetic on $s = 1+\cos\theta \in [0,2]$: reduces `(24, 37)` (`5,525` basis) to `(24, 34)` (same `0.9999` fidelity), `(22, 33)` (`4,324` basis, `-21.7%`), `(21, 34)` (`3,795` basis, `-31.3%`), and `(22, 32)` (spatial degree `-5`).
3. **Hostile audit & exact verification:**
   - Explicitly scoped $m \ge 40$ ($t = m/40 \ge 1$) for finite-$m$ $U_m^{(\gamma)}$.
   - Proved $L \ge 5$ stabilization (5 consecutive unit intervals along axes $0,1$ are pairwise distinct mod $L$) and verified all 16 tori in `{4,5}^4`, $L=6,7$, and mixed unwrapped cylinders.
   - Verified `20*r <= 1/2` ($e^{20r} < 2$) and `r0 - tail_R > 0` on every adaptive interval.
   - Ran `python3 -I -B verify_certificate.py`: `ALL_CHECKS_PASSED` (exit code `0`, 5 negative controls passed, `-O` rejected with exit code `2`).
