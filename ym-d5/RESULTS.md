# YM-D5 Results Summary & Quantitative Comparison vs #4794 and #6872

**Block:** PC-141 · Track D · `YM-D5` (*3D $SU(2)$ mixed scalar and tensor moments*)  
**Baselines:** Accepted Physics Commons submissions [#4794](https://github.com/OpenRSI-Foundation/physics-commons/issues/4794) (H.-M. Yu, Dec 21, 2026) and [#6872](https://github.com/OpenRSI-Foundation/physics-commons/issues/6872) (D. Titov, Dec 24, 2026)  
**Status:** Partial result (unconditional on the finite 3D $SU(2)$ Wilson lattice for Theorem 1; conditional on the stated continuum covariance/spectral/UV hypotheses of `#6872` for Theorems 2–4; does **not** claim an unconditional continuum mass gap or full YM-D5 closure)  
**Verifier:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-d5/verify_certificate.py` — `ALL_CHECKS_PASSED` in `1.29s` (`elapsed_ms=1290`), pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*` calls, `-O` rejected with exit code `2`, `8/8` negative controls passed.

---

## Quantitative Comparison Table vs #4794 and #6872

| Result / Quantity | Baseline (`#4794` / `#6872`) | This Work (`ym-d5`) | Strict Improvement |
|---|---|---|---|
| **Octahedral inverse singular-value moment exponent $p$** | `#4794` Lemma 2: $p < \frac{58}{27} \approx 2.1481$ | **Theorem 1(1):** $p < \frac{11}{4} = 2.75$ | **+$65/108$ (+28.0%)** via restricted two-tree cut bound + minimax $\theta = 1/2$ |
| **Uniform mixed-moment integrability of $P \prod J_{p_\ell, j_\ell}$** | `#4794` Theorem 1: $L^{21/20} = L^{1.05}$ | **Theorem 1(2):** Every $L^r$ with $1 \le r < \frac{11}{8} = 1.375$ (e.g. $L^{4/3}$) | Full open range up to $1.375$ (**+$17/60$** for $L^{4/3}$ vs $L^{21/20}$) |
| **Regularized cutoff contact error** | `#4794` Eq. (16): $O(\delta^2)$ | **Theorem 1(3):** $O(\delta^p)$ for every $p < \frac{11}{4}$ | Strictly sharper decay exponent ($2 \to 11/4^-$) |
| **Diagonal spin-two readout variance $\sum c_k^2$ & max weight** | `#6872` §2 $(0,1,2)/\sqrt{5}$: $\frac{13841}{36} \approx 384.47$ ($A$-var $\frac{3350}{9} \approx 372.22$), max $\frac{50}{3} \approx 16.67$ | **Theorem 2(1),(3):** Continuum $\mathcal{C}_{3/5}$ global min $\frac{1249}{4} = 312.25$ ($A$-var $300$), max $10$; lattice $(0,3,5)/\sqrt{34}$: $\frac{126923491}{405000} \approx 313.39$ ($A$-var $301.14$), max $\frac{391}{36} \approx 10.86$ | **$-18.8\%$** total variance, **$-40.0\%$** max weight; exact $2/5$-adic obstruction proving no rational/lattice point lies on $\mathcal{C}_{3/5}$ |
| **Finite-mesh rotational-artifact cubature** | `#6872` §2: 7-dir rule, degree 4 only ($v_1^6$: $7/45 \ne 1/7$) | **Theorem 2(4):** 13-dir octahedral rule $(2/7, 16/35, 9/35)$ | Exact on **all 20 even monomials up to degree 6** (degree-7 cubature) |
| **Local fourth-derivative probe transfer constant** | `#6872` §4: $54$ for $L(D)H$, $486$ for $\mathsf{M}(H)$ | **Theorem 3:** **$14$** for $L(D)H$, **$28$** for $\mathsf{M}(H) = -2L(D)H$ (attained/sharp) | **$17.36\times$ reduction** per $X_K$ insertion ($486 \to 28$; $(243/14)^m$ on $m$ insertions) |
| **Chebyshev monomial norm $\|T_k(2t-1)\|_{\ell^1}$** | `#6872` §3: $7^k$ | **Theorem 4(1):** Exact Pell–Lucas $T_k(3) < 6^k$ ($\sim \frac{1}{2}(3+2\sqrt{2})^k$) | Exponentially tighter base ($5.828\dots < 6 < 7$) |
| **One-sided smeared-to-pointwise lower bound** | `#6872` §2: $O(\epsilon^{1/7})$ | **Theorem 4(2):** $O(\epsilon^{1/4})$ via Jensen convexity of $Q_j$ | Strictly better exponent ($1/7 \to 1/4$) for spin-two detection |
| **Mass-window Tauberian rate & finite-$M$ certification** | `#6872` §3: Asymptotic $O(1/\log\log M)$ only, no finite-$M$ certificate | **Theorem 4(3)–(4):** $O(1/\log M)$ under $e(d)=O(d^\beta)$ + explicit **3-scale Bernstein-certified** exact-rational lower bounds ($\varepsilon_{\max} \approx 3.67\%$ on $[1/4, 3/4]$, $5.41\%$ on $[1/10, 1/2]$) | Exponentially sharper power-law rate + non-asymptotic finite-$M$ exact certificates |

---

## Negative Controls Verified (`8/8`)

1. **NC1 (Drop restricted-$e_1$ cut bound):** Unrestricted 2-tree bound caps at $31/14 < 11/4$; fails to reach $11/4$ for all $\theta \in [0, 1]$.
2. **NC2 (Perturb $p_0 \ge 2$):** Violating Haar $L^{p_0}$ integrability forces Young exponent $1/q = 2/p_0 - 1 \le 0$.
3. **NC3 (Delete one edge from $K_{2,2,2}$):** 11-edge graph leaves $9 < 10$ edges after omitting 2 edges, breaking 2-tree decomposition.
4. **NC4 (Degenerate axis direction $n=(0,0,1)$):** Nodes $(0,0,1)$ annihilate $s(1-s)$ despite spherical mean $2/15 \ne 0$.
5. **NC5 (Outside positive-weight cone $n=(0,1,5)/\sqrt{26}$):** Produces negative weight and $\sum |30 w_i| > 30$.
6. **NC6 (Perturb 13-dir cubature to `#6872` 7-dir rule):** Fails degree-6 moment $v_1^6$ by exact discrepancy $4/315$.
7. **NC7 (Perturb sharp probe constant $28 \to 27$):** Explicit witness $H^*$ with $M_4(H^*) = 1$ attains $28 > 27$.
8. **NC8 (Perturb 3-scale window noise above $\varepsilon_{\max}$):** At $\varepsilon = 1/20 > 3717269/101326481$ on $[1/4, 3/4]$, worst-case lower bound turns strictly negative.
