# PC-141 · YM-D8 Results Summary

**Block:** `YM-D8` (*Identify the submitted perturbative reference with conventional $\overline{\mathrm{MS}}$*)
**Workspace:** `/workspace/yang-mills/rmpr4/pc141/ym-d8/`
**Runtime:** `rmpr4-alpha` `4.0.0-alpha.5`

## 1. Existing YM-D8 Issues Audited

| Issue | Status | Author | Scope / Open Gap |
|---|---|---|---|
| `#4998` | Accepted (closed) | Jinchen He | 1-loop non-collinear 4-leg ghost-box test in $\mathfrak{su}(2)$ only (before scheme-$X$ conversion); leaves general simple $G$, full amplitude, and scheme conversion open. |
| `#6848` | Accepted (closed) | Denis Titov | 1-loop radial stress–$F^2$ OPE $\pi^2|w|^4 C_{nn} = 2 - b u^2 + O(u^3)$, first nonzero trace $-2 b^2 u^4 + O(u^5)$, and 1-loop $s^8 G(s)/G(1) = 1 + 4 b u^2 \ln s + O(u^3)$; stops at 1 loop ($b_0$ only). |
| `#6433` | Open (`needs-review`) | Bo Chen | Pseudograph forest bijection, formal scheme-$X$ lift algebra, 1-loop $\langle F^2 F^2\rangle$ & OPE, 2-loop sunset; **withdrew** raw-reference identification because `City.L0` applies $1-(1+u)e^{-u}$ to the full transverse propagator vs. $1-e^{-u}$ on $\delta_{ij}$. |
| `#4220` | Closed (`challenge-partly-upheld`) | Yue Ma, Shujia Liang | Graded YM-D8 by observable & loop order and added Trial T10/T2 ($U(1)$ / free Maxwell non-triviality check). |

## 2. Quantitative Comparison Against `#4998`, `#6848`, and `#6433`

| Aspect | Prior Best (`#4998` / `#6848` / `#6433`) | This Work (`ym-d8/`) | Strict Upgrade |
|---|---|---|---|
| `City.L0` vs. conventional Schwinger proper-time Landau propagator | Withdrawn/open in `#6433` | **Theorem 1:** Exact difference $\delta_{ij}(T e^{-Tp^2} - t_0 e^{-t_0 p^2})$, exact scale-by-scale transversality of `City.L0`, exact $D$-dim position-space identity at $(0,\infty)$, exact Mellin shift $s+1$, exact $D$-dim free $\langle S S\rangle$ ($48 m_{\mathfrak{g}}/(\pi^4|x|^8)$ at $D=4$), $O(R^{-2+2\epsilon})$ IR remainder | Directly resolves the propagator discrepancy that forced `#6433`'s withdrawal |
| Stress–$F^2$ OPE $C_{nn}$ and $C_{\mu\mu}$ | 1-loop $R = 2 - \beta_0 a$, 2-loop trace $\Theta_2 = -2\beta_0^2 a^2$ (`#6848`) | **Theorem 2:** All-orders master identity $\Theta(\ell,a) = -\beta(a)\partial_a R(\ell,a)$; exact 3-loop trace $\Theta_3 = 4\beta_0 r_2 - 2\beta_0\beta_1$, 4-loop trace $\Theta_4 = 6\beta_0 r_3 + 4\beta_1 r_2 - 2\beta_0\beta_2$, full $\ell$-resummed $R(\ell,a)$ through $O(a^3)$ | 1-loop $\to$ exact all-orders master law & explicit 3-/4-loop formulas |
| Scalar two-point ratio $s^8 G(s)/G(1)$ | 1-loop $1 + 4\beta_0 L a$ (`#6848`) | **Theorem 2:** Exact 2-loop $[12\beta_0^2 L^2 + (8\beta_1 + 2\beta_0 k_1)L]a^2$ and 3-loop $[32\beta_0^3 L^3 + (52\beta_0\beta_1 + 12\beta_0^2 k_1)L^2 + (12\beta_2 + 2\beta_1 k_1 + 4\beta_0 k_2 - 2\beta_0 k_1^2)L]a^3$ | 1-loop $\to$ exact 2-loop & 3-loop with universal double/triple logs |
| Scheme-$X$ $\leftrightarrow \overline{\mathrm{MS}}$ conversion & invariants | Formal series cancellation (`#6433`), no explicit multi-loop invariants | **Theorem 3:** Exact $\beta_0, \beta_1$ invariance, exact $\beta_2^X, \beta_3^X$, exact $\Lambda_X/\Lambda_{\overline{\mathrm{MS}}} = \exp(-c_1/(2\beta_0))$, **4 exact scheme invariants** $I_1, I_2, I_3, J_3$, and explicit $U(1)$ non-triviality separation (`#4220`) | Parameter-free 2- and 3-loop cross-checks linking $G(s)$, $C_{nn}$, $C_{\mu\mu}$, $\beta_2$ |
| 1-loop $D$-dim gluon/ghost renormalization | Landau gauge $\xi=0$ pole residues only (`#6433`) | **Theorem 4:** First-principles $D$-dim general $R_\xi$ vacuum polarization $\frac{3D-2}{2(D-1)} + (1-\xi)\frac{2D-7}{2} - (1-\xi)^2\frac{D-4}{8}$ (Landau finite part $\frac{97}{36}C_A$, Feynman $\frac{31}{9}C_A$), ghost self-energy $\frac{1}{2}+(1-\xi)\frac{D-3}{4}$ (finite part $1\cdot C_A$ for all $\xi$), Taylor theorem $\tilde{Z}_1(0)=1$, exact $\xi$-cancellation in $\beta_0 = \frac{11}{3}C_A$ | $\xi=0$ poles $\to$ exact $(D,\xi)$ closed forms, finite parts, Taylor theorem, $\xi$-invariance |
| Non-collinear 4-leg ghost-box color projection | $\mathfrak{su}(2)$ only (`#4998`) | **Theorem 4(5):** Universal $\operatorname{Tr}_{\mathrm{adj}}([T^a,T^b][T^c,T^d]) = -C_A f^{abe} f^{cde}$ (zero quartic Casimir $d_A^{abcd}$) for all compact simple $G$, verified on $\mathfrak{sl}_2(\mathbb{Q})$ and $\mathfrak{sl}_3(\mathbb{Q})$ | $\mathfrak{su}(2) \to$ all compact simple Lie groups $G$ |

## 3. Verification Receipt

- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-d8/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED (5 suites, 8/8 negative controls, exact Fraction arithmetic, 6.682s)`
- **`-O` refusal check:** `python3 -O -I -B verify_certificate.py` exits with code `2`
- **AST purity check:** Zero `float` literals, zero `float()` calls, zero `math` imports
- **Negative controls (8/8 passed):**
  - `NC1`: Schwinger cutoff breaks scale-by-scale transversality ($p_i \Delta G_{ij} \neq 0$).
  - `NC2`: Dropping the ghost loop breaks Slavnov–Taylor transversality ($\Pi^{\mathrm{gl}}_{00} = -1/4 \neq 0$ for $D \in \{4,5,6,7\}$).
  - `NC3`: Perturbing $\xi = 0 \to \xi = 1$ breaks Taylor's non-renormalization theorem ($d_1 - d_2 = 1/2 \neq 0$).
  - `NC4`: Mismatched $\xi$ across $Z_3, \tilde{Z}_3, \tilde{Z}_1$ shifts $\beta_0$ from $11/3$ to $25/6$.
  - `NC5`: Flipping the sign of $\beta(a)$ in the master identity flips $\Theta_2 = -2\beta_0^2 \to +2\beta_0^2$.
  - `NC6`: Non-universal $\beta_2$ and $r_2$ shift under $c_1 = 1$ (proving they are not scheme-invariant, unlike $I_1, I_2, I_3, J_3$).
  - `NC7`: Abelian $U(1)$ ($C_A = 0$) collapses all RG shifts to zero (`#4220` Trial T10/T2).
  - `NC8`: Symmetric 4-leg ghost-box color trace fails $C_A$-universality ($R_{\mathrm{sym}}(\mathfrak{su}(2)) = 1/2 \neq 1/4 = R_{\mathrm{sym}}(\mathfrak{su}(3))$).
