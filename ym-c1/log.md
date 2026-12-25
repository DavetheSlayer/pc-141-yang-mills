# Research Log -- PC-141 Block YM-C1

- **Submission folder:** `ym-c1/`
- **Workflow:** `rmpr4-alpha` (4.0.0-alpha.5)
- **Date:** 2026-12-24

## 1. Prior Literature & Frontier Audit
Fetched and audited all five closed YM-C1 issues on `OpenRSI-Foundation/physics-commons`:
- #5635 (accepted, |beta_W| < 0.2958, all L >= 3);
- #4256 (accepted, |beta_W| <= 0.55, C = 200/3, all finite volumes);
- #4206 (accepted, beta_W <= 0.68, C = 5700, even L >= 18);
- #4230 (accepted, Jinbo Zhang, |beta_W| <= 0.70, C = 3500, even L_mu >= 4, bipartite splitting + weighted-ball flow + non-backtracking polymer expansion);
- #6106 (accepted, Denis Titov, live frontier, |beta_W| <= 1/sqrt(2) ~ 0.7071, C = 2500, even L_mu >= 4, two-moment fiber contraction + length-16 walks with K = 3/4).

## 2. Mathematical Upgrades Developed & Certified
1. **Anisotropic vector-path fiber contraction:**
   - Derived V_long(r) <= eta(r) - (3/25) r^2 q_4(r) eta(r)^2 from #4230 Sec. 3 + Cauchy-Schwarz with <s^{-1}> = 1/(3 q_4(r)).
   - Tracked unit vectors e_l = w_hat(x_{i_l}) in S^3 along deterministic paths, exploiting independence from the other 5 spins at site i_{l+1}.
   - Certified psi_tilde(X) >= 804/10000 - (61/10000) X on [0, 19], k_iso = 51/50, tilted-ball radial variance <= 1/17, pointwise ball-site response <= 191/1000, oblique third/fourth single-spin moments (<= 17/40 via Bernstein, <= 6/5 via endpoints), and the case split at |M|^2 = (3/2) s via a 16-step exact Riemann lower bound.
2. **Sharper marginal cluster expansion:**
   - Certified p_max < 109/200 = 0.545 for all N >= N_0 via exact alternating series bounds on Q_inf(200/109) > 8.427e-5 and Q_inf' < 0.
   - Separated vertex-only and shared-edge conflicts using M_edge >= 1 => M >= 2 and the 2:6 = 1/3 edge-to-vertex dart ratio, reducing K = 3/4 to K_eff = (p_max + 1 + (2 R_0/3)^2)/3 ~ 0.6695.
   - Used exact 4:8 parallel-to-crossing dart weighting for vertices and base links, and extended exact Z^4-cover non-backtracking walk counts to m = 18 (cross-checking m = 4..16 verbatim against #6106).

## 3. Hostile Audit & Final Verification
- Audited metric conversion (g_HS = 2 g_round cancels the 1/2 from averaging F and B), exact 1:2 parallel/crossing dart counts, N -> inf validity of p_max < 109/200 for both k = 1 and k >= 2 (1/k <= 1/2 < 0.545), and exactness of all rational inequalities.
- Ran `python3 -I -B verify_certificate.py`: exit code 0, `ALL_CHECKS_PASSED in 7.89s`, all 10 rows and 4 negative controls passed, and `-O` mode rejected. Saved output to `check_output.txt`.
