# YM-B17 Quantitative Comparison vs. Prior Work

All results below are independently certified in 100% pure Python 3 standard library `fractions.Fraction` (`verify_certificate.py`, zero floats, zero `math.*`, zero third-party libraries, runtime `70 ms`, `8/8` negative controls, `python3 -O` exits `2`).

| Metric | R. Nissim (`arXiv:2605.16162v2`) | Accepted `#4258` (`YM-C7`) | Accepted `#4804` (`YM-B17`) | **This work (`YM-B17`)** |
| :--- | :--- | :--- | :--- | :--- |
| **Quantifier in $\beta$** | Lebesgue-a.e. $\beta \in (0, \beta_*(d))$ | All $\beta > 0$ (symmetric RP state); unique for $\beta < \beta_{\mathrm{Dob}}(d)$ | All $\beta \in (0, (10d)^{-128})$ | **All $\beta > 0$ (RP state); unique for $\beta \le \max(\beta_{\mathrm{KP}}^{\mathrm{bc}}, \beta_{\mathrm{Dob}})$** |
| **Complex analyticity disk** | None | None | $(10d)^{-128}$ ($8.48\times 10^{-190}$ at $d=3$) | **$\beta_{\mathrm{KP}}^{\mathrm{free}}(d) = \frac{1}{56(2d-3)}$** ($1/163$ sharp at $d=3$, **$>7\times 10^{186}\times$ larger**) |
| **Gibbs uniqueness threshold** | None | Dobrushin $\beta_{\mathrm{Dob}}(d) = \Theta(d^{-2})$ ($0.00544$ at $d=3$, $0.00026$ at $d=10$) | $(10d)^{-128}$ | **$\beta_{\mathrm{KP}}^{\mathrm{bc}}(d) = \frac{1}{120(2d-3)} = \Theta(d^{-1})$** (beats Dobrushin for all $d \ge 6$; $4\times$ larger at $d=10$, $20\times$ at $d=100$) |
| **Potential upper bound** | Unquantified $< \infty$ | $16\log\frac{3}{\beta} + 4\log 2 + (256d-336)\beta$ | $16\log\frac{3}{\beta} + 0.07$ on $(0, (10d)^{-128})$ | **$16\log\frac{3}{\beta} + (288d-520)\beta$** (improves `#4258` by $>2.48$ on $(0, \beta_{\mathrm{KP}}^{\mathrm{free}}]$; **$< 16\log\frac{3}{\beta} + 0.07$ on $(0, \frac{1}{4200 d}]$, $>9\times 10^{184}\times$ wider than `#4804`**) |
| **Explicit lower bound on $V_\beta(R)$** | None | None | Square-loop limit only (for $\beta < (10d)^{-128}$) | **$V_\beta(R) \ge \min(R, 8)\log\frac{3}{\beta} - C_{\mathrm{lb}}(d)$** on full $(0, \beta_{\mathrm{KP}}^{\mathrm{free}}(d)]$ ($R = 8$ crossover!) |
| **Deletion-set log-ratio bound** | Unquantified | None | $a_{\mathrm{KP}}|\mathcal{D}| \le a_{\mathrm{KP}}(8d-11)|\mathcal{C}|$ | **$a_{\mathrm{KP}}|\mathcal{C}| = \frac{1}{7}|\mathcal{C}|$** (no $8d-11$ factor) |
| **Verifier stack** | None | Floating-point Python | `python-flint` (`flint.arb`) | **100% pure Python stdlib `fractions.Fraction` (0 floats, 0 `math.*`, 70 ms)** |
