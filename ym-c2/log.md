# RMPR4-alpha Research & Hostile Audit Log — YM-C2

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-c2/`
- **Target:** Physics Commons PC-141 Block `YM-C2` (*3D SU(2) fundamental area law at weak coupling*)

## Stage 1 — Recon & Baseline Audit
- Read `YM-C2` node in `feeds/yangmills.json` and inspected accepted issues `#4731` (Huai-Ming Yu, cutoff $b^{1/4}$) and `#6645` (Denis Titov, cutoff $\beta_W^{2/7}$, TV prefactor $27$, conditional area law for $\rho \le 1/25$ with $q = 24\rho$).
- Fetched and audited all pinned proof files of `#6645` (`proof.md`, `1-cell.md`, `2-tails.md`, `3-loops.md`, `4-flux.md`).
- Diagnosed the two exact bottlenecks capping `#6645` at $\beta^{2/7}$:
  1. **Wall 1 (`1-cell.md`):** The vertical forest gauge has top-layer $\|v\|_\infty \le C d H$ and $\|B(Y,Y)\|_2 \le C d^{3/2} H^2$, forcing $\beta \ge A d^7$ ($d \le c\beta^{1/7} \implies K = (\beta d)^{1/4} \le c\beta^{2/7}$).
  2. **Wall 2 (`3-loops.md` Eq. (14)):** Bounding $\sum w_e |U^g_e - \widehat U_e|^2 \le C d^2 \log^4 K \cdot E_A$ forced $d^3 \log^4 K \le C K^2$, which would introduce a $(\log\beta)^{-1/3}$ loss once $d$ is raised to $\beta^{1/5}$.

## Stage 2 — Mechanism Discovery & Hostile Self-Audits
- **Discovery 1 (Exact 3D Discrete Gaffney Identity):** Checked boundary terms on $[0, d]^3$ for 1-forms vanishing on $\partial c$; proved and verified to exact `Fraction(0)` that $\|DY\|_2^2 + \|\operatorname{div}Y\|_{V_{\mathrm{int}}}^2 = \|\nabla_{\mathrm{mixed}}Y\|_2^2$ with zero boundary error.
- **Discovery 2 (Explicit 3D Mixed-BC Sobolev & 1-Line Green's Function Bound):** Proved $\|Y\|_\infty \le \|Y\|_6 \le C_{\mathrm{Sob}}\|DY\|_2$ with $C_{\mathrm{Sob}} = 8/5$ via Loomis–Whitney + exact rational AM–GM ($C_{\mathrm{Sob}}^6 \le 256/21 < (8/5)^6$). Rejected an initial naive heat-kernel bound for the Neumann direction at $t \gg d^2$, replacing it with the 1-line variational proof $(Q^{-1})_{ee} \le C_{\mathrm{Sob}}^2 = 64/25$.
- **Hostile Audit Fix 1 (Existence/Uniqueness of 3D Coulomb Gauge):** Caught that a naive Banach contraction starting from $Y_{\mathrm{for}}$ had $\|\theta\|_\infty \sim d^3\beta^{-1/2} \not\ll 1$ at $\beta \ge A d^5$. Replaced it with global minimization of $\mathcal{F}(g; U)$ in sine-coordinates $Y = \operatorname{Im}(W)$, proving existence via continuity + bootstrap along $U(t) = e^{t Y_{\mathrm{for}}} U^0$ and global uniqueness on $E_c \le \tau$ via strict convexity ($\operatorname{Hess}\mathcal{F} \ge \frac{1}{4}(-\Delta_D)$).
- **Hostile Audit Fix 2 (Exact Quaternion Signs):** Exact rational verification in `verify_certificate.py` caught sign flips in the Hessian triple product ($-\det(\alpha-\beta, y, \beta)$) and pushforward cross product ($+y \times \delta Y$); both fixed and verified identically on rational Pythagorean unit quaternions.
- **Hostile Audit Fix 3 (Joint Conditioning for Wall 2):** Caught that dividing $Z_c^{(\lambda')}/Z_c(\beta)$ per cell would leak $e^{2 C d^2}$ per cell. Fixed by integrating $\exp(\delta\beta X_D + \lambda' Y_A)$ jointly inside `2-tails.md`'s numerator/denominator comparison with $\lambda' = \delta\beta / K^2$ and $d = \lfloor\min(\eta\beta^{1/5}, K/(M_0\log^2 K))\rfloor$, closing both regimes cleanly at pure $L(\beta) = \beta^{3/10}$.
- **Hostile Audit Fix 4 (Twisted-Trace Induction Phase Transition):** In Theorem 2, exact verification caught that bounding $e^{13/16}$ crudely by $5/2$ causes the $z_{2u}$ recurrence to diverge at $u = 64$ when $C = 16$, whereas the sharp rational bound $e^{13/16} < 23/10$ makes $z_u / q^{u^2}$ decay super-exponentially and closes the induction $z_u \le q^{u^2}/(16 \cdot 2^u)$ for all $u \ge 16$.

## Stage 3 — Final Verification
- `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c2/verify_certificate.py` -> **exit 0**, `ALL_CHECKS_PASSED` (7 checks, 6/6 negative controls).
- `python3 -I -B -O /workspace/yang-mills/rmpr4/pc141/ym-c2/verify_certificate.py` -> **exit 2** (`-O` properly rejected).
- Deliverables complete: `proof.md`, `verify_certificate.py`, `check_output.txt`, `RESULTS.md`, `log.md`.
