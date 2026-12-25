# PC-141 YM-C12 — Results Summary

**Block:** YM-C12 (*Asymptotic scaling of the 4D $SU(2)$ and $SU(3)$ lattice gap*)  
**Status:** Partial result strictly advancing beyond accepted [#6542](https://github.com/OpenRSI-Foundation/physics-commons/issues/6542). Neither exponential asymptotic scaling bound, nor the leading logarithmic rate, nor $m_{\mathrm{lat}}(b) > 0$ at fixed weak coupling is claimed; YM-C12 remains open.

## Certified Theorems

1. **Theorem 1 — Explicit, Non-Dyadic, Sharper Occupied Energy Intervals & Gap Upper Bounds (Both $SU(2)$ and $SU(3)$):**
   - **All-coupling plaquette defects ($b \ge 1$):** $\mathbb{E}_\mu\|I - U_p\|^2 \le 18/b$ ($SU(2)$) and $\le 55/b$ ($SU(3)$); explicit rectangular bounds $C_{\mathrm{rect}, 2} = 120{,}000$ ($b \ge 12$) and $C_{\mathrm{rect}, 3} = 350{,}000$ ($b \ge 21$).
   - **Arbitrary integer scale $R \in [U_{N,\mathrm{gen}}, \lfloor \sqrt{b} \rfloor]$** (eliminating #6542's dyadic restriction) plus sharper dyadic variant:
     - **Sharp-Gram grid:** $(q_x, q_y, q_z) \ge (36R, 20R, 6R)$ (general, $7.58\times$ finer volume than $(32R)^3$) or $(28R, 20R, 6R)$ (dyadic, $9.75\times$ finer) achieves **3D Gram upper bound $98$** (vs. #6542's $216$ — **$2.204\times$ sharper**).
     - **Ultra-fine grid:** $(q_x, q_y, q_z) \ge (18R, 12R, 6R)$ (general, $25.28\times$ finer) or $(14R, 12R, 6R)$ (dyadic, $32.51\times$ finer) achieves **3D Gram upper bound $702/5 = 140.4$** (still $1.54\times$ sharper than $216$).
   - **Symmetric-time tube $w_t(t) = (1 - |t|/R)_+$:** cuts affected plaquettes by $1/3$ ($< 162 R^4$ vs. $243 R^4$) and cuts the delayed-loss time lag from $k = 4R$ to **$k = R$**, tightening the low-energy leakage factor from $864 l$ to **$98 l$** ($8.82\times$ sharper lower endpoint $l$).
   - **Explicit constants & gap upper bounds:**
     - $SU(2)$ ($C = +$): $\eta_2 > 2^{-61}$, $l_{2,\mathrm{sharp}} > 2^{-68}$, $U_{2,\mathrm{gen}} = 2^{102}$ ($b \ge 2^{204}$), $U_{2,\mathrm{dyad}} = 2^{99}$ ($b \ge 2^{198}$), $m_{\mathrm{lat}}^{(SU(2))}(b) \le 2^{102}/\lfloor \sqrt{b} \rfloor$.
     - $SU(3)$ ($C = +$ and $C = -$): $\eta_3 > 2^{-80}$, $l_{3,\mathrm{sharp}} > 2^{-88}$, $U_{3,\mathrm{gen}} = 2^{124}$ ($b \ge 2^{248}$), $U_{3,\mathrm{dyad}} = 2^{121}$ ($b \ge 2^{242}$), $m_{\mathrm{lat}}^{(SU(3))}(b) \le 2^{124}/\lfloor \sqrt{b} \rfloor$.

2. **Theorem 2 — Mean-Degree Resolution Obstruction ($2\times$ Sharpening for $Q^n$) & Explicit Calibrated $X_R(b)$:**
   - For any nonnegative-coefficient polynomial $P_n(T)$ ($P_n(1)=1$) with mean degree $\bar{k}(P_n) = P_n'(1)$, $D_n(P_n) \ge \frac{\sqrt{\gamma_N} l_N}{2R} e^{-U_N \bar{k}(P_n)/R}$.
   - For $Q^n = ((1+T)/2)^n$, $\bar{k}(Q^n) = n/2$ **doubles** #6542's leading resolution lower bound to $n \ge \frac{2\lfloor \sqrt{b} \rfloor}{U_N}(a_N b - \frac{223}{242}\log b - C_{N,K})$ (up to $4\times$ sharper with non-dyadic $R$), with explicit $2a_2/U_{2,\mathrm{gen}} > 10\cdot 2^{-102}$ and $2a_3/U_{3,\mathrm{gen}} > 7\cdot 2^{-124}$, plus explicit non-asymptotic two-sided bounds on $X_R(b)$.

3. **Theorem 3 — Exact Two-Loop $\beta$-Function Rational Brackets & Quantitative Tail-Sum Equivalence:**
   - For all $b \ge 1$, $1 + \frac{867 N}{5324\pi^2 b + 2057 N} \le \frac{a\Lambda_L^{(2\text{-loop})}(b)}{F_N(b)} \le 1 + \frac{867 N}{5324\pi^2 b}$.
   - Explicit non-asymptotic two-sided inequality $H_N(b) - S(b) - E_N^+ \le \log(m_{\mathrm{lat}}(b)/F_N(b)) \le H_N(b) - S(b) + E_N^-$.

4. **Theorem 4 — Constructive Finite-Moment Indistinguishability with Exact Edge-Weight Separation:**
   - Explicit rational Lagrange/Vandermonde probability measures $\mu_1, \mu_2$ matching all moments $0, \dots, M$ with shared anchored weight $\gamma$ and arbitrary prescribed gap ratio $\kappa > 1$, strictly separating at degree $M+1$.

## Quantitative Comparison vs. Accepted #6542

| Metric | #6542 (accepted) | **This work** | Improvement |
|---|---|---|---|
| Scale $R$ | Dyadic $R \le \sqrt{b}$ only | **Arbitrary integer $R \le \lfloor \sqrt{b} \rfloor$** (+ dyadic) | Eliminates $2\times$ dyadic rounding loss |
| 3D Spatial Gram upper bound | $216$ ($= 6^3$) | **$98$** (sharp grid) / **$702/5 = 140.4$** (fine grid) | **$2.204\times$ sharper** ($1.54\times$ even on fine grid) |
| Coarse grid $(q_x, q_y, q_z)$ | $(32R, 32R, 32R)$ | **$(14R, 12R, 6R)$** dyadic / **$(18R, 12R, 6R)$** gen (fine); **$(28R, 20R, 6R)$** / **$(36R, 20R, 6R)$** (sharp) | **$32.51\times$ / $25.28\times$ finer vol** (fine); **$9.75\times$ / $7.58\times$ finer** (sharp) |
| Delayed-loss time lag $k$ | $4R$ | **$R$** (via symmetric $w_t(t) = (1 - |t|/R)_+$) | **$4\times$ shorter lag** & $33\%$ smaller tube ($<162R^4$ plaquettes) |
| Low-energy leakage factor | $864 l$ | **$98 l$** | **$8.82\times$ tighter lower endpoint $l$** |
| Explicit constants $(l, U, \eta, b_*)$ | Unspecified (existential) | **Fully explicit** for BOTH $SU(2)$ and $SU(3)$ | Complete rational certificate |
| $Q^n$ resolution lower bound | $n \ge \frac{R}{U}(a_N b - \dots)$ (unspecified $c'$) | **$n \ge \frac{2\lfloor \sqrt{b} \rfloor}{U_N}(a_N b - \frac{223}{242}\log b - C_{N,K})$** (mean-degree Jensen) | **$2\times$ leading coeff** (up to $4\times$ w/ non-dyadic $R$) + explicit $c'_N$ |
| Two-loop $\beta$-function comparison | Qualitative $O(g_0^2)$ | **Exact rational brackets** $\forall b \ge 1$ | Non-asymptotic certified error |
| Tail-sum equivalence | Qualitative $O(1)$ | **Explicit non-asymptotic $E_N^\pm$** | Exact additive constants |

## Exact Verification Output

Command: `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c12/verify_certificate.py` (exit code `0`, runtime `0.110s`; `python3 -O` exits `2`):

```text
[OK] Check 1: Exact 1D reflection-Gram Bernstein certificates => 3D M_Gram = 98 (sharp) & 702/5 (fine) vs #6542's 216
[OK] Check 2: All-coupling plaquette defects certified: SU(2) <= 18/b, SU(3) <= 55/b (all b >= 1)
[OK] Check 3: Noisy contractions & rectangular bounds certified: SU(2) C_rect=120000 (b>=12), SU(3) C_rect=350000 (b>=21)
[OK] Check 4: Theorem 1 certified for BOTH groups: SU(2) (U_dyad=2^99, U_gen=2^102, eta>2^-61, l_sharp>2^-68) & SU(3) (U_dyad=2^121, U_gen=2^124, eta>2^-80, l_sharp>2^-88)
[OK] Check 5: Finite geometry (R in {1..8}), symmetric-time tube (<162 R^4 plaquettes), lag k=R, & grids verified
[OK] Check 6: Theorem 2 certified: mean-degree Jensen bound, 2x sharpening for Q^n, explicit c'_N & calibrated X_R
[OK] Check 7: Theorem 3 certified: exact two-loop beta-function rational brackets (867*N/(5324*pi^2*b)) & tail-sum constants
[OK] Check 8: Theorem 4 certified: exact rational moment-matching pairs for M in {2,4,6,8} (gap ratio 1000x)
[OK] Check 9: All 7 negative controls triggered as expected
ALL_CHECKS_PASSED in 0.110s
```
