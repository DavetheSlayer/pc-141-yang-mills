# YM-C4 Results Summary

**Block:** PC-141 · `YM-C4` (*3D $SU(2)$ and $SU(3)$ weak-coupling plaquette decay*)
**Predecessors:** Accepted issues `#6601` and `#6883` on `OpenRSI-Foundation/physics-commons`.

## Key Advances

1. **Theorem 1 (Sharpened Mixed-Boundary Sufficient Test — beating `#6601`):**
   - Widens the certified mixed-boundary threshold from $\rho \le 1/25 = 0.04000$ to **$\rho \le 83/2000 = 0.04150$** (+3.75% wider; exact critical root $\approx 0.04160$).
   - Replaces the fixed contraction factor $24\rho$ with the exact adaptive factor **$q(\rho) = g(g(\rho))^2 / \rho$**, giving a strictly larger plaquette mass gap $m(\rho) = s^{-1}\log(1/q(\rho))$ for every $\rho \in (0, 1/25]$ (**1.375×** larger at $\rho = 1/25$, and **33.3% smaller** contraction factor $16\rho$ vs. $24\rho$ as $\rho \to 0^+$).

2. **Theorem 2 (Explicit-Constant Generalized 3D Rectangle Estimate — sharpening `#6883` Part 2):**
   - Removes `#6883`'s longitudinal restrictions $\min(D_x, D_t) \ge m/2$ and $m \le b$: holds for **all $m \ge 1$**, all $1 \le n < D_x$, and all $D_t \ge \max(3, \lceil n/1024 \rceil + 1)$ (in particular $D_t \ge n$).
   - Replaces unquantified $C_N$ with exact rational-certified constants **$C_2 = 72\,000$** ($SU(2)$) and **$C_3 = 162\,000$** ($SU(3)$) via an optimal $b/(2N)$ path-length cap ($K_N = \frac{7}{2} N^2$) and $J = 1024 = 32^2$ bootstrap.

3. **Theorem 3 (Linear-Scale & $O(b^{-2})$ Wide-Cylinder Winding Bounds, $O(b^{-2/3})$ Trace Fraction, & All-$b$ Necessary Scale — strictly beating `#6883` Part 3):**
   - **Linear-scale winding spectrum:** Using band-averaged windings $f_W$ ($W \approx e^{b/(2NC_N L)}$), extends the unconditional winding eigenvalue lower bound beyond $b/\log(2+b)$ all the way to **linear scale $L \le c_0(N) b$** ($c_0(2) = \frac{1}{316\,800}$, $c_0(3) = \frac{1}{1\,069\,200}$).
   - **Wide-cylinder $O(b^{-2})$ winding gap:** For $d_y \ge \lfloor \frac{b}{4 N C_N \log(2+L/2)} \rfloor$ (including $d_y \to \infty$), improves `#6883`'s $1 - r_{\mathrm{w}} \le C/b$ by a full power of $b$ to **$1 - r_{\mathrm{w}}(L, d_y) \le \frac{28 N^4 C_N L \log(2 + L/2)}{b^2}$**.
   - **Wide-cylinder $O(b^{-2/3})$ trace-fraction error:** Improves the finite-$b$ error in $\theta_{\ne 0}$ from $O(\sqrt{L/b})$ to **$O\bigl((s^2 \log(2+s)/b^2)^{1/3}\bigr)$**.
   - **All-$b \ge 1$ necessary scale for wider tolerances:** Proves $p(s; \mathrm{FP}) \le \rho \implies s > c(N, \rho) b / \log(2+b)$ for **every $\rho < \rho_{\mathrm{crit}}(N)$** ($\rho_{\mathrm{crit}}(2) = 1/7$, $\rho_{\mathrm{crit}}(3) = 2/25$ — 3.57× and 2× wider than $1/25$), for **all $b \ge 1$** and all $s \ge 3$ (no "sufficiently large $b$" hypothesis), with explicit $c(2, 1/25) = \frac{1}{1\,664\,000}$ and $c(3, 1/25) = \frac{1}{8\,087\,040}$.

4. **Theorem 4 (Explicit Periodic-Limit Wilson Loop Upper Bound — sharpening `#6883` Part 4):**
   - Certifies $-\log w(R, T) \le \frac{7 C_N}{10 N} \frac{n \log(2+m)}{b}$ for $m \le a_b = \lfloor \frac{N b}{C_N \log(2+b)} \rfloor$ with explicit prefactors **$25\,200$** ($SU(2)$) and **$37\,800$** ($SU(3)$).

## Exact Verification
- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c4/verify_certificate.py`
- **Result:** Exit code `0`, `ALL_CHECKS_PASSED in 0.024s`, 6/6 negative controls passed.
- **`-O` Guard:** `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-c4/verify_certificate.py` exits with code `2`.
- **Full Output:** Captured in `/workspace/yang-mills/rmpr4/pc141/ym-c4/check_output.txt`.
