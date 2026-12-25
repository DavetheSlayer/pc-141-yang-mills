# RMPR4-alpha Research & Audit Log — PC-141 · YM-C9

## Startup Receipt
- **Runtime:** `rmpr4-alpha` version `4.0.0-alpha.5` (manifest SHA-256: `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-c9` (`pc141-ym-c9`)
- **Source policy:** `literature_enabled`, TheoremSearch permitted (not invoked; local recon + first-principles derivation sufficed)

## Recon & Baseline Audit
1. **YM-C9 target:** 4D pure defining $SU(3)$ Wilson action $\exp(b\sum_p \operatorname{Re}\operatorname{Tr} U_p)$, central spatial plaquette $P = \operatorname{Re}\operatorname{Tr} U_{p_0}/3$ in free cubes centered at origin and periodic hypercubes.
2. **Issue #4434 (`needs-changes`, gabrieldlm):** Transfer-matrix operator inequality + convexity slope-deficit bound; proves agreement on hierarchical free boxes ($W_4 \gg W_1 W_2 W_3$) at differentiability points of $p(b)$. Flagged `needs-changes` for: (1) nonsymmetric single-face insertion in Thm 2, (2) mixed free-periodic cross-section deficit condition in Thm 3, (3) bootstrap obstruction scope in Prop 4.
3. **Issue #6570 (`needs-review`, DTitovAI):** Unconditional weak-coupling enclosure on free cubes $[-L,L]^4$ and $[-L,L+1]^4$ ($L \ge 2$) and periodic tori $(\mathbb{Z}/M\mathbb{Z})^4$ ($M \ge 5$):
   - Free: $16/27 - C/b \le b(1-f_L) \le 60/61 + C/\sqrt{b}$ (via 4-link variation $v \ge 4/9$ and 4×4 diagonal-reflection Gram matrix + $1-v-2a \ge 0$ giving $v \le 45/61$).
   - Periodic: $|b(1-p_M) - 2/3| \le C(M^{-1/3} + b^{-1/14})$.
   - Combined: $b(f_L - p_M) \in [-58/183, +2/27] \pm C'(M^{-1/3} + b^{-1/14})$ (width $0.391014$).
   - Explicit finite-$b$ remainder: $320/(3b^2)$.

## Derivation & Hostile Self-Audit
1. **Catch 1 (Reflection coverage of $[-1,1]^4$):** Verified all 216 plaquettes of $[-1,1]^4$ are crossed by $x_i = x_j$ or $x_i = -x_j$ in $[-L,L]^4$ AND by $x_i = x_j$, $x_i = 1/2$, or $x_j = 1/2$ in $[-L,L+1]^4$. Verified all 432 exterior plaquettes touching $E([-1,1]^4)$ share **exactly one** edge with $[-1,1]^4$.
2. **Catch 2 (Tree gauge vs. full 216-edge variation for Cert 1):** Setting $c_e = 0$ on a spanning tree $T$ changed boundary values on exterior plaquettes and degraded the lower bound from $0.4873$ to $0.1949$. Resolved cleanly by defining $V_c U_e = i c_e (g_x^\dagger B g_x) U_e$ on all 216 edges of $[-1,1]^4$ with $T$ oriented away from $0$, proving $\operatorname{div} V_c \equiv 0$ and $V_c(g_x^\dagger B g_x) \equiv 0$ identically by tree-depth induction. Extracted 216-entry integer 1-cochain `CERT1_C_INT` giving $v \ge 7442/15275 \approx 0.487201$.
3. **Catch 3 (Crossing-face transport on $[-1,1]^4$ for Cert 3):** The 9 crossing $01$-faces with $x_0 = x_1 = -1$ cannot reach $0$ along edges strictly inside $x_0 = x_1$ from their bottom-left corner $(-1,-1,x_2,x_3)$, **but** their top-right corner $(0,0,x_2,x_3)$ lies on $x_0 = x_1 = 0$ and connects to $0$ strictly inside the fixed plane $x_0 = x_1 = 0$. Rooting $X^\dagger Y$ at $(0,0,x_2,x_3)$ makes all 18 crossing vectors valid in the same reflection space.
4. **Sanity check against 4D Free Maxwell theory:** Evaluated all 54 curl + origin-edge SD equations, the $123 \times 123$ diagonal reflection matrix $M_{\text{diag}}$, and the $126 \times 126$ site reflection matrix $M_{\text{site}}$ on exact 4D free Maxwell covariances ($L = 16$ torus): max equation residual $2.22 \times 10^{-16}$, $\lambda_{\min}(M_{\text{diag}}) = -2.63 \times 10^{-16}$, $\lambda_{\min}(M_{\text{site}}) = -3.39 \times 10^{-16}$.
5. **Exact rational certificate extraction:** Using dual SDP eigenvectors rounded to small integers + exact rational LP basis solve over $\mathbb{Q}$:
   - `Cert 2` ($[0,1]^4$): 10 integer vectors, exact $v \le 17/24$.
   - `Cert 3` ($[-1,1]^4$): 31 diagonal + 8 site integer vectors, 54 rational multipliers, exact $v \le U_3 \approx 0.5288404833 < 52885/100000$.
6. **Periodic exponent & finite-$b$ remainder:** Proved $C(+ne_1) = C(-ne_1) \le 0$ by translation invariance, second-difference bound $\Delta_2(T, n) \le C_2 n^2 / T$ via exact binomial second difference + triangular-kernel telescoping, upgrading $O(M^{-1/3} + b^{-1/14})$ to $O(M^{-1/2} + b^{-1/10})$. Improved sub-Gaussian 4th moment via $\cosh(tZ) - 1$ at $s = 3/2$ from $16/b^2$ to $< 19/(2b^2)$, cutting finite-$b$ remainder from $320/(3b^2)$ to $190/(3b^2)$.
7. **Final verification:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c9/verify_certificate.py` passed `ALL_CHECKS_PASSED` in `< 1s` with exit code `0`, `-O` rejected with exit code `2`, and all 5 negative controls failed as expected.