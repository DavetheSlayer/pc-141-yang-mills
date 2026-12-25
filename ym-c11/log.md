# YM-C11 Research Log

- 2026-12-24T22:08:27.564Z: Initialized RMPR 4.0.0-alpha.5 project.
- Audited all 6 existing YM-C11 submissions (#4309, #4325, #4871, #5255, #5256, #6371).
  - Accepted: #4309 [0.431, 0.691], #4325 [0.4468, 0.685], #4871 [0.4500, 0.6797] (v1) / [0.4519, 0.6770] (v2).
  - In-review: #5255 [0.4519, 0.6770], #5256 [0.4541, 0.6765], #6371 lower bound 91/200 = 0.4550.
  - All 6 prior submissions used local transfer-column / conditional-derivative / character-expansion bounds, NOT multi-loop Schwinger-Dyson + Gram/RP SDP bootstrap.
- Environment: 8 CPUs, 15 GiB RAM, Python 3.13.5, numpy, scipy, cvxpy 1.9.3, clarabel 0.11.1, scs 3.3.1, mpmath, sympy, flint.

## Phase 2 — Certified Frontier Improvement (2026-12-24)

- Reproduced both frontier benchmarks locally: `#6371` lower bound `0.4550` (`PASS`) and `#5256` upper bound `0.6765` for `L >= 5` (`PASS`).
- **Track B (Upper Bound) upgrades:**
  - Upgraded the 8-row degree-3 score table to a 12-row exact Bernstein-certified table with degree-5 polynomials $t(x)$, tightening $M = (1, 0.90160, 0.8417, 0.79988, 0.76870)$ and $A = 0.80205$.
  - Implemented Hybrid Level-2 auxiliary contraction (`aux2` on $P$'s outer faces and $q$'s direct-detour faces; `aux1` on $q$'s outer faces) and replaced the crude $M_{|h \setminus D_1|}$ in opposite-connector separation by $R_{\mathrm{aux}}(h, D_1)$.
  - Verified modulo every $L = 5, \dots, 15$ and lifted $L \ge 16$ ($|v_i| \le 7$): $m_D \le 0.74686$, $m_T \le 0.74786$, $\eta \le 0.77552$, certifying $u_L < 0.6762 = 3381/5000$ via exact $10^{24}$-scale product quadrature (control at `0.6761` strictly positive).
- **Track A (Lower Bound) upgrades:**
  - Resolved $6/\bar{6}$ ($(2,0)/(0,2)$) and $8$ ($(1,1)$) separately in the transfer-cut cost $D$ ($r_6 = 0.57217$, $r_8 = 0.52153$), exploiting the large slack on $(2,0)$ to relax the Schur outer penalties.
  - Upgraded the adjacent-slice trial function $g(x, y^2)$ from degree 2 to degree 3.
  - Coupled Track B's certified $L \ge 5$ conditional neighbor/connector norms ($m_D \le 0.74686$, $m_T \le 0.74786$, $m_1 \le 0.90160$) into Track A, reducing the $G_g$ coefficient from `2.48` to `46399/20000 = 2.31995 <= 2.320`.
  - Certified $u_L > 0.45528 = 5691/12500$ for all $L \ge 5$ (exact `pos_mass == 0`, `tail = 1.036e-13`, all 146 Schur pivots `>= 0.000059`; control at `0.45530` fails), plus bonus $L \ge 3$ bound $u_L > 0.45515 = 9103/20000$ (`pos_mass == 0`, `min pivot = 0.000370`).
- **Final standalone verification:** `python3 -I -B verify_certificate.py` exited `0` (`ALL CHECKS PASSED`, `581.17s`); full output saved to `check_output.txt`. Deliverables written: `verify_certificate.py`, `check_output.txt`, `proof.md`, `RESULTS.md`.
