# YM-B13 Results Summary

**Block:** Physics Commons PC-141 **YM-B13** (*Rank-independent $U(N)$ coupling window with rank-dependent perimeter factor*)  
**Status:** Four exact-rational-verified theorems strictly sharpening `#4783`, Sonny v1.0.0 (Zenodo `24820663`), and `arXiv:2505.16585v3` (`ALL_CHECKS_PASSED` in `1.714s`, pure `fractions.Fraction`, zero floats, zero `math.*`, zero `flint`, `-O` exits `2`, `8/8` negative controls). Weak-coupling extension in $d \ge 3$ and removing $C_N = N^{1/4}$ in $d \ge 3$ remain **open**.

---

## Quantitative Comparison Table

| Axis | `arXiv:2505.16585v3` | Sonny v1.0.0 (Zenodo `24820663`) | `#4783` (Accepted) | **Our Advance (YM-B13)** | Strict Improvement |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Universal all-$N$ window ($d \ge 2, N \ge 1$)** | $10^{-10d} d^{-1}$ (OS small-$N$ black box) | Conditional ($1 \le N < N_0$ open), $d = 2$–$5$ only | $\beta_0(d) = \frac{1}{8000 d^3}$, $N_0 = 35 d^2$, $C_1 = 13$ | **Thm 1(a):** $\beta_0(d) = \frac{1}{5000 d^3}$, $N_0 = 28 d^2$, $C_1 = 12$, $C_2 = 1/2$ | **$1.60\times$ wider $\beta_0$**, **$1.25\times$ lower $N_0$**, tighter $C_1$ ($12 < 13$) |
| **Universal large-$N$ $O(d^{-2})$ window ($d \ge 2$)** | — | `all_rect` ($d=2$–$5$): $1/10000, 1/25000, 1/50000, 1/90000$ | $\beta_1(d) = \frac{1}{1000 d^2}$, $C_1 = 19$ | **Thm 2:** $\beta_1(d) = \frac{1}{420 d^2}$, $C_1 = 16$, $C_2 = 1/2$ | **$2.38\times$ wider** than `#4783`, **$5.95\times$–$8.57\times$ wider** than Sonny `all_rect`, tighter $C_1$ ($16 < 19$) |
| **Sharp all-$N$ ($d = 2$)** | $10^{-20}/2$ | $1/10000$ ($N \ge 160$) | $3.1 \times 10^{-4}$ ($N_0 = 32$, $C_1 = 13$, $C_N = N^{1/4}$) | **Thm 3:** $\beta_0(2) = 3/5 = 0.6$, **$C_1 = 1$, $C_N = 1$**, all $N \ge 1$ | **$1{,}935\times$ wider**, eliminates $C_N$ and $C_1$ |
| **Sharp all-$N$ ($d = 3, 4, 5, 6, 8, 10$)** | $10^{-10d} d^{-1}$ | Conditional ($d \le 5$) | $2.6\text{e-}5, 6.8\text{e-}6, 2.7\text{e-}6, 1.3\text{e-}6, 4.7\text{e-}7, 2.2\text{e-}7$ ($N_0 = 132..2700$) | **Thm 1(b):** $3.6\text{e-}5, 9.7\text{e-}6, 3.7\text{e-}6, 1.8\text{e-}6, 6.2\text{e-}7, 2.9\text{e-}7$ ($N_0 = 98..2240$, $C_1 \le 12$) | **$1.32\times$–$1.43\times$ wider $\beta_0$**, **$1.21\times$–$1.35\times$ lower $N_0$**, tighter $C_1$ at every $d$ |
| **Cluster-sum multiplier (Prop. 11)** | $O(e^{O(d)})$ | $4 a_d$ scale | $4 a_d e^{u_d}$ | **Lemmas 1–2:** $(1+\delta)(1+\varepsilon) a_d e^{u_d/\delta}$ | **$1.95\times$–$2.19\times$ smaller** ($d=2..10$), zero $(1-q_S)^{-1}$ in Prop. 5 |
| **Verifier dependencies** | None | Lean 4.34.1 (arithmetic only) | Python 3 + `python-flint` (`flint.arb`) | **Pure Python 3 stdlib `fractions.Fraction`** | Zero third-party deps, zero floats, zero `math.*` |

---

## Verification Command and Negative Controls

- **Command:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-b13/verify_certificate.py`
- **Runtime:** `1.714s` (exit `0`, `ALL_CHECKS_PASSED`)
- **`-O` check:** `python3 -O /workspace/yang-mills/rmpr4/pc141/ym-b13/verify_certificate.py` exits with code `2`
- **8/8 Negative Controls Passed:**
  - `NC1`: Even $B = 4$ breaks Lemma 4(1) positivity ($\tau_4(-1/2) < 0$).
  - `NC2`: Violating asymptotic rank-split threshold $c_B K_0 > 8$ ($K_0 = 20, c_B = 0.35 \implies 7 < 8$) fails Large-$N$ certificate at $d = 15$.
  - `NC3`: Setting $z = 1/a_d$ hits exact generating-function pole $1 - a_d z = 0$.
  - `NC4`: Perturbing MLE weight $\lambda = 2/N$ doubles splitting/merger contraction bound.
  - `NC5`: False inequality $|\ell| \le \operatorname{area}(\ell)$ fails on $3\times 5$ rectangle ($16 > 15$).
  - `NC6`: Wrong deformation orientation $\delta_{p_0^{-1}}$ gives unbalanced current $(2,2,2,2)$.
  - `NC7`: Pushing 2D coupling $\beta = 61/100 > e^{-1/2}$ fails $C_{2,2} = 1/2$ at $N = 1$.
  - `NC8`: Pushing Theorem 2 coupling to $\beta = 1/(200 d^2)$ at $d = 10$ gives $\mathrm{base} = 0.9588 > e^{-1/2}$.
