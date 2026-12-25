# YM-D4 Results Summary
**Block:** `YM-D4` (*3D $SU(2)$ scalar continuum construction and validation*)
**Baseline audited:** Alpöge–Sussman `YM3_I.tex` (commit `3932084a9b82fc79466b4a2faad9ec032b637445`; zero prior direct `YM-D4` Physics Commons submissions).

## Quantitative Comparison Table

| Quantity / Result | `YM3_I` Baseline | Our Certified Upgrade (`YM-D4`) | Improvement / Status |
|---|---|---|---|
| Finite-$K$ inner label window (Prop. `III-5-11`, Cor. `III-5-19`) | $I(g) = (g^{-2}+\bar B,\; X_g - \bar B]$ | $I_K^{\mathrm{in}}(g) = (g^{-2}+\bar B(1-L^{-K}),\; X_g - \bar B(1-L^{-K})]$ | Confirms Cor. `III-5-19` valid; strictly wider by $2\bar B L^{-K}$; exact attained endpoints |
| Finite-$K$ outer left endpoint (Eq. `III-5-14`) | $g^{-2} + B_\sharp\frac{L-2}{L-1}$ | $g^{-2} + B_\sharp\frac{L-2}{L-1} + \frac{B_\sharp}{L-1}L^{-(K-1)}$ | Strictly tighter by $+\frac{B_\sharp}{L-1}L^{-(K-1)}$; attained at $b_r \equiv -B_\sharp$ |
| Scale factor & dilation cover | $L \ge 13$ odd; single-$g$ ratio unquantified | Sharp threshold $L \ge 3$ ($L=2$ fails at $g^{-2} \le 2B_\sharp$); single-$g$ gap $2\bar B$; **2** couplings cover $(0,\infty)$ | Exact obstruction + explicit 2-coupling cover ($g_1^{-2} = \frac{L+1}{2}g_2^{-2}$) |
| Analytic cumulant bound (Lemma `IV-5-7`, Eq. `IV-5-10`) | $(\log 2)[2(Q+1)n]^n \prod c_i$ (nonzero at $Q=1$) | $\min(H_n, n(1-Q^{-2}))(1+\frac{1}{n})^n(Qn)^n \prod c_i$ (exact $0$ at $Q=1$) | Exponentially tighter $>2^n$; **$>3{,}900\times$** ($Q=2,n=10$), **$>100{,}000\times$** ($Q=1.1,n=10$) |
| Tent-partition prefactor $c_R$ (Prop. `IV-8-27`) | $11{,}259 (4R+1)^3 M$ | $5{,}437.5 (4R+1)^3 M$ | **$2.07\times$** tighter per insertion ($> 2^n$ at order $n$) |
| Local distribution order (Prop. `IV-25-55`) | $4n + 1$ (Gevrey-2 cutoffs) | **$4n$** ($C^4$ degree-9 polynomial spline, no Gevrey cutoffs) | Strictly lower order, polynomial cutoffs |
| Schwartz extension growth (Prop. `IV-26-24`, Eq. `IV-26-26`) | $(10^{53})^{n+a} M^n (n!)^8 c_T |\varphi|_{8n+a-1}$ | **$(10^{24})^n \cdot 12^a M^n c_T |\varphi|_{8n+a-2}$** | **$(n!)^8 \to 1$** (8-power factorial elimination); **$10^{29}\times$** base cut per $n$, **$>10^{51}\times$** per $a$ |
| Moment-to-Schwartz growth (Prop. `IV-26-37`, Eq. `IV-78-10`) | $(n!)^{\varkappa + 9} |\varphi|_{(8+\lceil a/2\rceil)n}$ ($(n!)^{14+p}|\varphi|_{10n}$) | **$(n!)^\varkappa |\varphi|_{(8+\lceil a/2\rceil)n - 2}$** (**$(n!)^{5+p}|\varphi|_{10n-2}$**) | **9-power factorial reduction** via Parseval + exact EGF $\exp(x^2/(1-x))$ |
| Short-distance free law (Thm C `thm:short-distance-law`) | $n = 2$, $SU(2)$ only ($\frac{9}{16\pi^2}b^{-2}\mathcal K_{\mathrm{free}}$) | All $n \ge 2$, all compact simple $G$ ($\frac{3d_G}{16\pi^2}$ at $n=2$); 3-pt sign flip $+6$ vs $-33/8$ | All-order extension + exact non-Gaussian geometric signature |
| Lattice dipole error (Lemma `IV-45-22`) | Unquantified $O(|u|^{-5})$ | Exact trace-free tensor $\mathcal A_{\lambda\lambda'}(u)$ ($5, -5/2, -45/32, -5/3$) | Proves $O(|u|^{-5})$ strictly sharp along all principal directions |
| Coincidence diagonal | Left unspecified without proof | Exact $\Omega(\delta^{m-3})$ divergence for $m \le 2$ | Certifies necessity of $\mathcal S_{\ne}(\mathbb R^{3n})$ without contact subtraction |

## Verification Summary
- **Command:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-d4/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED (4 theorems, 8/8 negative controls, exact rationals, 58ms)`
- **AST audit:** `0` float constants; imports strictly `['sys', 'time', 'fractions']` (zero `math.*`).
- **`-O` guard:** `python3 -O verify_certificate.py` exits with code `2`.
- **Negative controls (8/8 passed):**
  1. `NC1`: $L = 2$ collapses $I(g)$ to empty when $g^{-2} \le 2B_\sharp$.
  2. `NC2`: Label strictly below $\inf I_K^{\mathrm{in}}(g)$ triggers premature first passage at $K-1$ under $b_r \equiv +B_\sharp$.
  3. `NC3`: Single fixed coupling $g$ leaves explicit dilation gap of width $2\bar B$.
  4. `NC4`: Radius $s = 1/Q$ hits the exact zero of Möbius extremal $h_*$, breaking $\log h$.
  5. `NC5`: $Q < 1$ violates maximum modulus (negative Möbius bound $\rho$).
  6. `NC6`: Order-$2n$ Parseval sum $(1+|\xi|^2)^{-2}$ diverges linearly ($>30$ by $R=20$, $\ge 3/2$ per shell).
  7. `NC7`: Violating $\varkappa \ge 1$ ($\varkappa = 0$) fails $2\cdot 2^n (n!)^\varkappa$ since $B_{\ge 2}(10) = 17{,}722 > 2{,}048$.
  8. `NC8`: Order-2 diagonal vanishing still diverges as $\delta^{-1} - 1 = 999{,}999$ at $\delta = 10^{-6}$.
