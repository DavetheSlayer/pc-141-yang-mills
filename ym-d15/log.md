# YM-D15 Development & Hostile Audit Log

**Project:** `/workspace/yang-mills/rmpr4/pc141/ym-d15`  
**RMPR Runtime:** `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)  
**Date:** 2026-12-25 (America/Chicago, UTC-6)

## Chronology

1. **Initialization & Feed/Issue Audit:**
   - Bound fresh `rmpr4-alpha` project in `/workspace/yang-mills/rmpr4/pc141/ym-d15`.
   - Inspected `feeds/yangmills.json` entry for `YM-D15` and Physics Commons issues `#6837` (CLOSED, DTitovAI), `#6714` (OPEN, bochencs), `#4204` (CLOSED, yuema137), `#4207` (CLOSED, yuema137). Confirmed no newer YM-D15 issues were posted today.
2. **Derivation & Exact-Rational Discovery:**
   - Discovered the universal $w = b_0 u^2$ reduction of `#6837`'s stress-packet functional $H(r)$, proving both one-loop T4-blindness of $R_2 = 3/2$ and exact cancellation of $\kappa, \kappa_2, \sigma$ in the 3-scale Richardson invariant $\mathcal{I}_{\mathrm{2L}} \to \rho = b_1/b_0^2 = 102/121$ and the 4-scale rational estimator $\mathcal{R}_{\mathrm{2L}}$.
   - Proved exact algebraic T4 separation $6N(121\beta_1 - 102\beta_0^2) = n_w(-77 N^2 + 363 - 68 N n_w) < 0$ for all $SU(N)$ fundamental Weyl/Dirac theories ($N \ge 2, 1 \le n_w < 11N$) and $9(121\beta_1 - 102\beta_0^2)/C_A^2 = -24 n_w(55 + 17 n_w) < 0$ for all adjoint Weyl theories ($1 \le n_w \le 5$).
   - Derived exact Proca T3 trace short-distance expansion $\frac{6\dim\mathfrak{g}}{\pi^4 r^8}(1 - \frac{1}{4} m^2 r^2 + \dots)$, refining `#4207`'s power remark and proving $H_{\mathrm{T3}}(0^+) = 96\dim\mathfrak{g}/\pi^4 > 0$ and $H_{\mathrm{T3}}(\lambda r) - H_{\mathrm{T3}}(r) < 0$.
   - Proved double minimality for `Sym(6)` free-OPE generation: stage depths $(1, 10, 20, 21)$ with universal Stage-2 Hodge-star obstruction $\operatorname{tr}(\star_6 M) \equiv 0$, and minimum vector count $= 4$ (any $\le 3$ vectors confined to $v^\perp$ cap all stages at $\le 12 < 21$).
   - Extended `#6714` Theorem 2 from $d=4$ trace-stress constancy to all-dimension $d \ge 3$ complete connected stress-stress annihilation $\mathcal{S}_{\mathrm{conn}}(T_{ab}, T_{cd}) \equiv 0$ plus exact $O(4)$ two-stress contact cohomology at orders $0, 2, 4$.
   - Proved model-independent fourth-cumulant bound $\mathcal{W}_4(Q(f)) = 12\operatorname{Tr}(K_f^4)/(\operatorname{Tr}(K_f^2))^2 \in [12/r, 12]$ vs. $\mathcal{W}_4 \equiv 0$ for all Gaussian T1/T1' without polynomial Gram-matrix assumptions.
3. **Hostile Audit & Bugs Caught:**
   - **Caught algebraic typo in adjoint Weyl identity:** Initial hand calculation had `-4 nw (924 + 102 nw)`; verifier caught the mismatch immediately, corrected to the exact identity `-24 nw (55 + 17 nw)`, verified across all $1 \le n_w \le 5$.
   - **Caught float timing call:** Replaced `time.monotonic()` with pure-integer `time.perf_counter_ns()` so zero `float` values exist anywhere in `verify_certificate.py`.
   - **Verified `-O` guard:** `python3 -O verify_certificate.py` exits with code `2`.
   - **Verified honest scope:** No overclaiming of full nonperturbative continuum construction, OS/Wightman axioms, or cyclicity on a Wilson witness.
