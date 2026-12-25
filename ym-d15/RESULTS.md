# YM-D15 Results Summary

**Block:** Physics Commons PC-141 **YM-D15** (*Identify conventional local Yang–Mills fields on one selected witness*)  
**Status:** Four strictly sharper partial-result theorems proved and verified over exact rationals (`ALL_CHECKS_PASSED`). Full nonperturbative continuum construction and unconditional OS/Wightman + cyclicity verification on a selected Wilson witness remain **open** (Millennium-level).

---

## Quantitative Comparison Against `#6837` and `#6714` (and `#4204` / `#4207`)

| Axis | Prior Baseline (`#6837` / `#6714` / `#4207`) | Our Upgrade (YM-D15) | Strict Improvement |
| :--- | :--- | :--- | :--- |
| **Stress-packet ratio & T4 separation** | `#6837`: $R_2(r;2) = \frac{3}{2} + O(u)$ — **identically blind** to $b_0$ and all T4 matter theories | **Theorem 1(1)–(3):** Exact $R_2(r;\lambda) = \frac{3}{2} + (\frac{1}{2}\rho + 3\ln\lambda)w + O(w^2)$; coupling-free, $\kappa$-free, $\kappa_2$-free 3-scale $\mathcal{I}_{\mathrm{2L}} \to \rho_{\mathrm{YM}} = \frac{102}{121}$ (and $\dim\mathfrak{g}$-free, $\pi$-free 4-scale $\mathcal{R}_{\mathrm{2L}}$); strict algebraic proof $\rho_{\mathrm{T4}} < \frac{102}{121}$ for all $SU(N)$ fund. ($N \ge 2, 1 \le n_w < 11N$) & all simple-group adj. ($1 \le n_w \le 5$) | Eliminates T4 blindness of `#6837` without needing $u(r)$, $b_0$, or NLO Wilson coeff $\kappa$ |
| **Proca Trial T3 trace separation** | `#4207`: informal remark that massive free fields have wrong short-distance power ($r^{-4}$ for scalars) | **Theorem 1(4):** Proves Proca T3 has exact **$r^{-8}$** leading power $\frac{6\dim\mathfrak{g}}{\pi^4 r^8}(1 - \frac{1}{4}m^2 r^2 + \dots)$, separated instead by nonzero UV limit $H_{\mathrm{T3}}(0^+) = \frac{96\dim\mathfrak{g}}{\pi^4} > 0$ and opposite slope $H_{\mathrm{T3}}(\lambda r) - H_{\mathrm{T3}}(r) < 0$ | Corrects `#4207` power misconception for Proca vectors and gives exact rational UV limit & NLO ratio $-1/4$ |
| **`Sym(6)` free-OPE generation** | `#6714` Thm 1: showed 3 stages are sufficient (no lower bound on depth or vector count) | **Theorem 2(1)–(2):** Exact stage ranks $(1, 10, 20, 21)$; proves universal Stage-2 Hodge-star obstruction $\operatorname{tr}(\star_6 M) \equiv 0$ (depth 3 **provably minimal**); proves $\le 3$ vectors cap rank at $\le 12 < 21$ while 4 explicit rational vectors hit $21/21$ (vector count 4 **provably minimal**) | Upgrades sufficiency to **double minimality** (both stage depth $= 3$ and vector count $= 4$) |
| **Chiral cubic OPE & group scope** | `#6714` Thm 1: 27 `(-,-,-)` contractions for $U^- \times U^-$ | **Theorem 2(3):** All $27+27=54$ contractions for both $U^- \times U^-$ ($-2\epsilon_{pjk}$) and $U^+ \times U^+$ ($+2\epsilon_{pjk}$), plus exact color positivity $m_{\mathfrak{g}} C_A = 2 h^\vee\dim\mathfrak{g} > 0$ across all 9 Cartan–Killing families | Doubles chirality coverage and certifies all compact simple groups vs. $U(1)^m$ (T2) |
| **Unmodified-Ward obstruction** | `#6714` Thm 2: $d=4$ only, forces $\mathcal{S}(T_{ab}, \operatorname{tr} T) = \delta_{ab} c_0$ (leaves conformal Maxwell untouched) | **Theorem 3(1)–(2):** All dimensions $d \ge 3$, forces $\mathcal{S}_{\mathrm{conn}}(T_{ab}(x), T_{cd}(x')) \equiv 0$ (kills even free Maxwell & every clustered QFT), plus exact $O(4)$ two-stress contact cohomology at orders $0, 2, 4$ (kernels $0, 1, 2$) | Strictly stronger annihilation (all $d \ge 3$, kills Maxwell) + explicit two-stress contact projectors |
| **Gaussian / GFF exclusion (T1, T1')** | `#6714` Thm 3: excludes finite Wick polynomials with polynomial mass-shell Gram matrices | **Theorem 4(1)–(2):** Model-independent $\mathcal{W}_4(Q(f)) = \frac{12\operatorname{Tr}(K_f^4)}{(\operatorname{Tr}(K_f^2))^2} \in [12/\operatorname{rank}(K_f), 12]$ vs. $\mathcal{W}_4(\Theta) \equiv 0$ for *all* Gaussian T1/T1' (no polynomial Gram assumption), plus Källén–Lehmann Hankel/Stieltjes & T5 cyclicity witness | Removes polynomial Gram-matrix assumption and closes T1/T1'/T5 in the certified T1–T9 matrix |

---

## Exact-Rational Verifier Summary

- **Command:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-d15/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED (elapsed=3.219s)`
- **Arithmetic discipline:** Pure Python 3 stdlib (`fractions.Fraction`, `sys`, `time`); zero `float`s (including integer-ns timing); zero `math.*` calls.
- **`-O` guard:** `python3 -O verify_certificate.py` exits immediately with **exit code 2**.
- **Negative controls (8/8 passed):**
  1. `NC-1`: T4 $SU(3)$ $n_f=1$ ($n_w=2$) perturbs $\rho$ to $804/961 \neq 102/121$ (strictly less).
  2. `NC-2`: Proca T3 gives $H_{\mathrm{T3}}(0^+) = 96 > 0$ and $H_{\mathrm{T3}}(2r) - H_{\mathrm{T3}}(r) < 0$ (opposite to YM).
  3. `NC-3`: Stage-2 truncation in `Sym(6)` stalls at rank $20 < 21$, missing $\star_6$.
  4. `NC-4`: 3-vector hyperplane perturbation caps Stage-3 `Sym(6)` rank at $12 \le 12 < 21$.
  5. `NC-5`: Abelian T2 ($C_A = 0$) kills chiral cubic normalization $M_0[C^+, C^-] = 0$.
  6. `NC-6`: Perturbing the order-4 traceless spin-2 contact projector breaks transversality ($\operatorname{div} = [0, 0, -1] \neq 0$).
  7. `NC-7`: Gaussian T1/T1' has $\mathcal{W}_4 = 0$, violating composite lower bound $12/r > 0$.
  8. `NC-8`: Sub-gap spectral atom $s = 2 < m^2 = 4$ yields negative shifted Stieltjes determinant $-245/2 < 0$.

---

## Deliverable Files

- `/workspace/yang-mills/rmpr4/pc141/ym-d15/proof.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-d15/RESULTS.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-d15/verify_certificate.py`
- `/workspace/yang-mills/rmpr4/pc141/ym-d15/check_output.txt`
- `/workspace/yang-mills/rmpr4/pc141/ym-d15/log.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-d15/CLAIMS.md`
