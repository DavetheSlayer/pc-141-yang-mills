# YM-E6 Results Summary & Quantitative Comparison

**Block:** PC-141 · Track E · `YM-E6` (*Clay existence and mass gap for every compact simple group*)  
**Prior Physics Commons issues:** No prior `YM-E6` solution/partial-result issue; complements roadmap/trial-suite challenges `#4207`, `#4217`, `YM-E5`/`YM-E11` issue `#5218`, and our published blocks `ym-d15`, `ym-e5`, `ym-e7`, `ym-e11`.  
**Status:** Four exact-rational verified structural theorems advancing the all-group `YM-E6` architecture. **Unconditional 4D continuum existence, Jaffe–Witten §4 field identification, and uniform continuum mass gap remain open (Millennium-level).**  
**Verifier:** `python3 -I -B verify_certificate.py` — `ALL_CHECKS_PASSED` in `0.0223s` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*` calls, `-O` refused with exit code `2`, `8/8` negative controls).

---

## Quantitative Comparison Table

| Axis | Prior Baseline (`#4207` / `#4217` / `#5218` / Naive) | This Work (`ym-e6`) | Strict Improvement |
|---|---|---|---|
| **Lie-algebra identification from UV stress data** | `#4207`/`#4217`: informal prose; `dim g` alone collides on $B_n/C_n$, $E_6/B_6/C_6$ ($78$), $A_{10}/D_8$ ($120$) | **Theorem 1(1)–(2):** Proves strict injectivity of $(h^\vee(\mathfrak{g}), \dim\mathfrak{g})$ across all 9 simple families with exact quadratic gaps $\frac{(h-4)(h+1)}{2}$ and $(h-1)(h-2)$ | Complete algebraic identifiability of $\mathfrak{g}$ from $(c_T, \beta_0)$ |
| **Global forms $G = \widetilde{G}/K$ & line-operator lattices** | Local correlators only (blind to $K \le Z(\widetilde{G})$) | **Theorem 1(3):** Exact global-form count across all 9 families (incl. $D_{2k}$: $5\to 4$, $D_4$ triality: $5\to 3$) + $\sigma_1(N)$ Dirac-paired Lagrangian lattices for $Z_N$ | Exact separation of global forms beyond local Wightman/OS correlators |
| **Vacuum-degeneracy upper bound $w_0$** | Naive finite-time ceiling $w_0 \le C_2$ | **Theorem 2(1):** Sharp $k$-th order Stieltjes bound $W_k = C_0 - \mathbf{d}_k^T M_k^{-1}\mathbf{d}_k$; $C_2 - W_1 = \frac{(C_1-C_2)^2}{C_0-2C_1+C_2} > 0$, exact on $(k+1)$-atom measures; on $C_n = (n+1)^{-2}$: $C_2 = 1/9 \to W_5 < 1/400$ (**$>44\times$ tighter**) | Strictly sharper at every $k \ge 1$, exact on finite-atom spectra |
| **Vacuum uniqueness vs mass gap & finite-gap UB** | Often conflated in heuristic arguments | **Theorem 2(2)–(3):** Constructive finite-gap UB $m_G \le m_{\mathrm{eff}}(A;t,h) < \infty$ + exact-rational gapless unique-vacuum witness $C_n = (n+1)^{-2}$ ($w_0=0$, $m_G=0$) | Crisp quantitative separation of $w_0 = 0$ from $m_G > 0$ |
| **2-loop dimensional transmutation & perturbative blindness** | Group-by-group perturbative RG formulas | **Theorem 3:** Universal $\mathfrak{g}$-independent flow in $\lambda = h^\vee g^2/(16\pi^2)$, exact $b_2' = b_2 - c_1 b_1 + (c_2-c_1^2)b_0$, $\Lambda'/\Lambda = e^{3c_1/22}$, exact-rational 2-loop scale brackets ($<$ 1-loop), and exact all-order blindness envelope $f(\lambda)/\lambda^k \to 0$ | Universal all-group RG invariants + explicit rational proof of perturbative blindness |
| **All-group 4D lattice Dobrushin mass gap** | `ym-d9` ($SU(2)$ fund only, $\beta \le 1/19$); naive universal $\mu_{\min} = -1$ | **Theorem 4:** Exact closed-form $\mu_{\min}(\mathrm{adj})$ for all $A_{N-1}, B_n, C_n, D_n$ via multilinearity; unconditional 4D mass gap on $\mathbb{T}_L^4$ ($L \ge 3$) for **every** compact simple $G$, with threshold $\beta_* = \frac{1}{9(1-\mu_{\min})}$ up to **$2\times$ wider** for adjoint actions ($SO(3)$: $1/12$, $PSU(3)$: $8/81$, $PSU(4)$: $5/48$) | Extends 4D Dobrushin gap to all compact simple $G$ and sharpens threshold up to $2\times$ |

---

## Deliverable Files
- `/workspace/yang-mills/rmpr4/pc141/ym-e6/proof.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-e6/verify_certificate.py`
- `/workspace/yang-mills/rmpr4/pc141/ym-e6/check_output.txt`
- `/workspace/yang-mills/rmpr4/pc141/ym-e6/RESULTS.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-e6/log.md`
