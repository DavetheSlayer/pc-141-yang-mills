# PC-141 · YM-C9 Results Summary

## Exact Theorems Proved (Unconditional, Pure 4D Defining $SU(3)$ Wilson Action, $b \ge 1$)

1. **Sharpened Free-Cube Central Plaquette Enclosures (Theorem 1):**
   - **Universal lower bound (both $[-L, L]^4$ and $[-L, L+1]^4$, all $L \ge 1$):**
     $$v \ge \frac{7442}{15275} - O(b^{-1/2}) \approx 0.487201, \qquad b(1 - f_L),\; b(1 - f_L^+) \ge \frac{29768}{45825} - O(b^{-1/2}) \approx 0.649602$$
     *(4.34× closer to $2/3$ than #6570's $16/27 \approx 0.592593$.)*
   - **Sharp upper bound on origin-centered free cubes $[-L, L]^4$ (all $L \ge 1$):**
     $$v \le U_3 + O(b^{-1/2}) < \frac{52885}{100000} + O(b^{-1/2}) \approx 0.528840, \qquad b(1 - f_L) \le \frac{4}{3} U_3 + O(b^{-1/2}) < \frac{1763}{2500} + O(b^{-1/2}) \approx 0.705121$$
     *(8.24× closer to $2/3$ than #6570's $60/61 \approx 0.983607$.)*
   - **Universal upper bound (both $[-L, L]^4$ and $[-L, L+1]^4$, all $L \ge 1$):**
     $$v \le \frac{17}{24} + O(b^{-1/2}) \approx 0.708333, \qquad b(1 - f_L),\; b(1 - f_L^+) \le \frac{17}{18} + O(b^{-1/2}) \approx 0.944444.$$

2. **Sharpened Periodic Asymptotics, Both Parities (Theorem 2):**
   $$\left|b(1 - p_M) - \frac{2}{3}\right| \le C\!\left(M^{-1/2} + b^{-1/10}\right) \qquad (M \ge 5,\; b \ge 1),$$
   strictly improving both exponents of #6570's $O(M^{-1/3} + b^{-1/14})$.

3. **Sharpened Free-vs-Periodic Comparison (Theorem 3):**
   With $E_{M,b} = C'(M^{-1/2} + b^{-1/10})$, for all $L \ge 1$, $M \ge 5$, $b \ge 1$:
   - On $[-L, L]^4$: $b(f_L - p_M) \in [-0.038454,\; +0.017065] \pm E_{M,b}$ (**width $0.055519$ — 7.04× tighter** than #6570's $[-58/183, +2/27]$ of width $0.391014$).
   - On $[-L, L+1]^4$: $b(f_L^+ - p_M) \in [-5/18,\; +782/45825] \pm E_{M,b} = [-0.277778,\; +0.017065] \pm E_{M,b}$.

4. **Sharpened Explicit Finite-$b$ Common Enclosure (Theorem 4):**
   $$\mathbb{E}[D^4] \le \frac{1140}{b^2}, \qquad \frac{4v}{3b} \le 1 - \mu \le \frac{4v}{3b} + \frac{190}{3b^2}$$
   *(40.6% tighter than #6570's explicit remainder $320/(3b^2)$ for all $b \ge 1$.)*

## Verification

- Command: `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c9/verify_certificate.py`
- Exit code: `0` (`-O` exits with code `2`)
- Runtime: `< 1s` (pure Python 3 stdlib `fractions.Fraction`, zero external dependencies)
- Negative controls: 5/5 failed as expected (`NC1..NC5`).
- Captured stdout: `/workspace/yang-mills/rmpr4/pc141/ym-c9/check_output.txt`.