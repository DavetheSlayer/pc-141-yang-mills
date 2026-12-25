# RMPR Research & Hostile-Audit Log — PC-141 Block YM-B17

- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-b17/`
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)

## Chronological Trajectory & Hostile Self-Audit Catches

1. **Literature & Prior-Submission Audit:**
   - Inspected `feeds/yangmills.json` for `YM-B17` (`arXiv:2605.16162v2`, Ron Nissim, MIT).
   - Audited accepted Physics Commons issues `#4258` (`YM-C7`) and `#4804` (`YM-B17`).
   - Identified the main quantitative bottlenecks in prior work:
     - `#4804`'s analyticity and potential bound only hold for $\beta < (10d)^{-128}$ ($\sim 8.48\times 10^{-190}$ at $d=3$) and use `python-flint`.
     - `#4258`'s Dobrushin uniqueness threshold scales as $\Theta(d^{-2})$, and its RP bound loses $+4\log 2$ and $(256d-336)\beta$ from using $g_0 \le 1$, degree-1 truncation, and overcounting $J$ in the cut slice.
     - Neither `#4258` nor `#4804` gives an explicit strong-coupling lower bound on $V_\beta(R)$ showing the sharp $\min(R, 8)\log(3/\beta)$ string-breaking crossover on a wide coupling disk.

2. **Hostile Self-Audit Catch #1 (Bond vs. Site Reflection Half-Weight):**
   - Initial scratch draft treated spatial plaquettes in $x_1 = 0$ as having half-weight $\frac{1}{2}\beta$ in $g_1$.
   - **Catch:** $g_1$ uses *bond* reflection across $x_1 = 1/2$, so spatial plaquettes in $x_1 = 0$ carry their *full* weight $\beta$. Corrected the exact cut-slice plaquette count to $4(2d-5) + 4 = 8d - 16$ (still strictly improving `#4258`'s $8d - 12$ by factoring out $J$ itself).

3. **Hostile Self-Audit Catch #2 (Sign of $\frac{d}{d\beta}\mathbb{E}_\beta[\sin^2\theta]$ at $\beta = 0$):**
   - Initial intuition guessed $\mathbb{E}_\beta[\sin^2\theta] \le \frac{1}{2}$ for all $\beta \ge 0$.
   - **Catch:** Exact moment computation showed $\mathbb{E}[\operatorname{Tr}(Q)\sin^2\theta] = \frac{1}{4}$, so $\mathbb{E}_\beta[\sin^2\theta] = \frac{1}{2} + \frac{\beta}{4} + O(\beta^2) > \frac{1}{2}$ for small $\beta > 0$ (because Haar weight $(1-\cos\theta)/\pi$ peaks at $\theta = \pi$). Turned this into an advantage: in $g_1/g_0$, one factor of $\mathbb{E}_\beta[\sin^2\theta]$ cancels and the remaining $2\,\mathbb{E}_\beta[\sin^2\theta] > 1$ for small $\beta$!

4. **Hostile Self-Audit Catch #3 (Fixed-b.c. Boundary Polymers $|P| \ge 2$ vs. Interior $|P| \ge 6$):**
   - Caught that under arbitrary fixed boundary conditions $Q_{\mathrm{bc}}$, polymers touching $\partial\Lambda_L$ can have size $|P| \ge 2$ (not $|P| \ge 6$).
   - **Fix:** Split Theorem 1 cleanly into $\beta_{\mathrm{KP}}^{\mathrm{free}}(d) = \frac{1}{56(2d-3)}$ (interior/free b.c., $|P| \ge 6$, complex holomorphicity & Theorem 3 lower bound) and $\beta_{\mathrm{KP}}^{\mathrm{bc}}(d) = \frac{1}{120(2d-3)}$ (arbitrary fixed b.c., $|P| \ge 2$, Gibbs uniqueness), adding negative control `NC3` to verify the distinction.

5. **Hostile Self-Audit Catch #4 (Pure-RP Geometric Obstruction at $16\log(3/\beta)$):**
   - Tested whether pure reflection positivity alone can break $16\log(3/\beta)$ down to $8\log(3/\beta)$; identified the exact diagonal-reflection geometric obstruction (Remark 4.4) and documented it honestly rather than overclaiming.

6. **Exact-Rational Verification:**
   - Built `verify_certificate.py` in 100% pure Python stdlib `fractions.Fraction` with AST self-audit (0 floats, 0 `math.*`, 0 third-party deps) and 8 hypothesis-perturbation negative controls (`NC1`–`NC8`).
   - `python3 -I -B verify_certificate.py` exits `0` with `ALL_CHECKS_PASSED` in `70 ms`.
   - `python3 -O -I -B verify_certificate.py` exits `2`.
