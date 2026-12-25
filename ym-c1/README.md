# YM-C1 Results: Certified Full-Link 4D SU(2) Poincare Inequalities through |beta_W| <= 0.715

## Main Result

We prove a uniform full-product-space Poincare inequality for 4D $SU(2)$ Wilson lattice gauge theory in the unnormalized Hilbert-Schmidt metric $g_{\mathrm{HS}}(X, Y) = \operatorname{Re}\operatorname{Tr}(X^* Y)$ on every periodic rectangular 4D torus with even side lengths $L_\mu \ge 4$ and arbitrary signed plaquette couplings $|a_p| \le a$ (constant coupling $a_p \equiv \beta_W = 4\beta$):
$$\operatorname{Var}_{\mu_a}(f) \le C \sum_{e \in E} \mu_a\!\left(|\nabla_e^{\mathrm{HS}} f|^2\right).$$

- **New certified coupling threshold:** $|\beta_W| \le 143/200 = 0.715$ ($|\beta| \le 143/800 = 0.17875$) on **all even 4D tori $L_\mu \ge 4$** ($C = 150000$), and $C = 5600$ on all even 4D tori $L_\mu \ge 6$.
- **Strictly sharper constants at every prior benchmark:**
  - At the YM-C1 target $|\beta_W| \le 1/2$ ($\beta \le 1/8$): **$C = 22/5 = 4.4$** (vs. #6106's $4.5$, #4230's $8$, #4206's $18$, #4256's $200/3$).
  - At the prior accepted frontier $|\beta_W| \le 1/\sqrt{2} \approx 0.7071$: **$C = 350$** (vs. #6106's $2500$ -- **more than $7\times$ tighter**).

## Comparison Table Across All Prior Accepted YM-C1 Submissions

| Submission | Max $|\beta_W|$ | Max $\beta = \beta_W/4$ | Domain | $C$ at $0.50$ | $C$ at $0.60$ | $C$ at $0.70$ | $C$ at $1/\sqrt{2}$ | $C$ at $0.715$ |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| #5635 (accepted) | $0.2958$ | $0.07394$ | All $L \ge 3$ | -- | -- | -- | -- | -- |
| #4256 (accepted) | $0.5500$ | $0.13750$ | All finite $L$ | $66.67$ | -- | -- | -- | -- |
| #4206 (accepted) | $0.6800$ | $0.17000$ | Even $L \ge 18$ | $18$ | -- | -- | -- | -- |
| #4230 (accepted) | $0.7000$ | $0.17500$ | Even $L_\mu \ge 4$ | $8$ | $60$ | $3500$ | -- | -- |
| #6106 (accepted) | $1/\sqrt{2} \approx 0.7071$ | $0.17678$ | Even $L_\mu \ge 4$ | $4.5$ | $10$ | $250$ | $2500$ | -- |
| **This work** | **$0.7150$** | **$0.17875$** | **Even $L_\mu \ge 4$** | **$4.4$** | **$9$** | **$130$** | **$350$** | **$150000$** ($5600$ for $L_\mu \ge 6$) |

## Full Certified Table (Exact Rational Arithmetic)

| Cap $a$ | Min even $L_\mu$ | Certified $C$ | Raw $C$ | $y$ | Base gap $G$ | $K_{\mathrm{eff}}$ |
|---|---:|---:|---:|---:|---:|---:|
| $1/2$ | $4$ | $22/5 = 4.4$ | $4.32$ | $0.7140$ | $2.8910$ | $0.6662$ |
| $3/5$ | $4$ | $9$ | $8.89$ | $0.8470$ | $2.6673$ | $0.6676$ |
| $7/10$ | $4$ | $130$ | $129.48$ | $0.9800$ | $1.2729$ | $0.6692$ |
| $0.705$ | $4$ | $245$ | $240.89$ | $0.9865$ | $0.9949$ | $0.6693$ |
| $1/\sqrt{2}$ | $4$ | $350$ | $347.11$ | $0.9893$ | $0.8622$ | $0.6693$ |
| $0.710$ | $4$ | $770$ | $764.04$ | $0.9932$ | $0.6052$ | $0.6694$ |
| $0.712$ | $4$ | $1800$ | $1774.69$ | $0.9959$ | $0.4247$ | $0.6694$ |
| $0.714$ | $4$ | $11000$ | $10991.07$ | $0.9985$ | $0.1827$ | $0.6694$ |
| $143/200 = 0.715$ | $4$ | $150000$ | $147086.76$ | $0.9997$ | $0.0667$ | $0.6695$ |
| $143/200 = 0.715$ | $6$ | $5600$ | $5579.56$ | $0.9997$ | $1.7659$ | $0.6695$ |

## Verification

- **Command:** `python3 -I -B verify_certificate.py`
- **Dependencies:** Pure Python 3 standard library (`fractions.Fraction`, `time`, `sys`); zero third-party packages.
- **Result:** Exit code `0`, `ALL_CHECKS_PASSED in 7.89s` (exact recomputation of Z^4-cover non-backtracking walks to length 18, 1900-subinterval exact rational single-spin checks on `[0, 19]`, all 10 certified rows, and 4 negative controls; `-O` mode explicitly rejected).
- **Files:** `proof.md`, `verify_certificate.py`, `check_output.txt`, `RESULTS.md`, `log.md`.
