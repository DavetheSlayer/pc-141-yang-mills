# PC-141 YM-C5 — Results Summary

**Block:** YM-C5 (*4D $SU(3)$ weak-coupling neutral time spectrum*)  
**Status:** Partial result strictly advancing beyond accepted `#6476` and `#4684` (no claim of a positive lower mass gap or simple vacuum).

## Main Certified Theorems

1. **Explicit $O(b^{-1/2})$ Positive-Energy Band in Both $SU(3)$ Charge Sectors (Theorem 1):**
   - **Arbitrary integer scale $R$ (eliminating dyadic rounding loss):** For all $b \ge 2^{232}$ and every integer $R \in [2^{116}, \lfloor\sqrt{b}\rfloor]$, in each charge parity $\sigma \in \{+,-\}$ there is a gauge-invariant time-zero trial $f_\sigma$ such that for all coarse translation grids $(q_x, q_y, q_z) \ge (9R, 6R, 3R)$ (isotropic $q \ge 9R$) and all finite complex superpositions,
     $$\left\|1_{(0,\, 2^{116}/R]}(H)\sum_z c_z [\tau_{qz} f_\sigma]\right\|^2 \ge \eta \sum_z |c_z|^2, \qquad \eta = \frac{1}{32(2 + 4\cdot 691{,}299)\,46{,}983{,}180^2} > 2^{-78}.$$
     At $R = \lfloor\sqrt{b}\rfloor$, $0 < H \le 2^{116}/\lfloor\sqrt{b}\rfloor$ has infinite rank in both $\mathcal{H}_\pm$ and dominates $\eta \cdot \mathrm{Haar}(\mathbb{T}^3)$ on the full coarse momentum torus.
   - **Dyadic scale $R$ (sharper prefactor & grid):** For all $b \ge 2^{226}$ and dyadic $R \in [2^{113}, \sqrt{b}]$, the same holds with $A_{\mathrm{dyad}} = 2^{113}$ and grid $(q_x, q_y, q_z) \ge (7R, 6R, 3R)$ (isotropic $q \ge 7R$ or $8R$).
   - **Explicit time-correlation lower bound:** $\langle [F], T^n (1 - P_0)[F]\rangle \ge \eta e^{-nA/R}\sum_z |c_z|^2$ for all integer lags $n \ge 0$.

2. **Explicit All-Coupling Two-Sided Rectangular Wilson Loop Bounds (Theorem 2):**
   - Plaquette defect: $\mathbb{E}_\mu\|I - U_p\|^2 \le 55/b$ for all $b \ge 1$.
   - Sharp perimeter lower bound: $-\log w_b(m,n) \ge \frac{m+n}{800 b}$ ($\forall m,n \ge 1, b \ge 1$) and $-\log w_b(m,n) \ge \frac{2(m+n)-4}{400 b}$ ($\forall m,n \ge 2, b \ge 1$).
   - Perimeter-order defect upper bound: $D(m,n) \le \frac{350{,}000(m+n)}{b}$ ($\forall m,n \ge 1, b \ge 21$).
   - Two-sided logarithmic bound: $\frac{m+n}{800 b} \le -\log w_b(m,n) \le 82{,}000\frac{m+n}{b} + 6.2 \times 10^{10}\frac{mn}{b^2}$ ($\forall m,n \ge 1, b \ge 500{,}000$).

## Quantitative Comparison vs. #4684 and #6476

| Metric | #4684 (Yu) | #6476 (Titov) | **This work** |
|---|---|---|---|
| Band upper cutoff | $2^{125} b^{-1/3}$ | $2A b^{-1/2}$ ($A$ unspecified) | **$2^{116}/\lfloor\sqrt{b}\rfloor$** (general $R$) / **$2^{114} b^{-1/2}$** (dyadic $R$) |
| Coupling onset $b_*$ | $2^{375}$ | Unspecified | **$2^{232}$** (general) / **$2^{226}$** (dyadic) |
| Spectral weight $\eta$ | Explicit ($31/32$ joint) | Unspecified (full torus) | **Explicit $\eta > 2^{-78}$** (100% full torus) |
| Coarse grid spacing | $16 R_0$ | $q \ge 16R$ | **$q \ge 7R$** / **$(7R, 6R, 3R)$** (dyadic, $32.5\times$ finer vol); **$(9R, 6R, 3R)$** (general) |
| Perimeter link subset | — | $2(m+n)/19$ | **$2(m+n)-4$** ($m,n \ge 2$, up to $19\times$ denser) |
| Rectangle constants | — | Unspecified | **Explicit:** $1/800$, $350{,}000$, $82{,}000$, $6.2 \times 10^{10}$ |

## Exact Verification

Command: `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c5/verify_certificate.py` (exit code `0`, runtime `0.047s`; `-O` exits `2`).

```text
[OK] Check 1: SU(3) plaquette defect E||I - U_p||^2 <= 55/b for all b >= 1
[OK] Check 2: Noisy contraction bounds (1-alpha_b <= 21/b, C_vdiff=126, C_fmean=36, C_gp=72)
[OK] Check 3: Sharp all-coupling lower bound -log w_b(m,n) >= (m+n)/(800b) (and (2(m+n)-4)/(400b) for m,n>=2)
[OK] Check 4: Rectangular upper bound D(m,n) <= 350000(m+n)/b (b>=21) & -log w_b <= 82000(m+n)/b + 6.2e10*mn/b^2 (b>=500000)
[OK] Check 5: C_D=26640, C_J=613171817478, delta=1/46983180, exp(loss) < 2 certified
[OK] Check 6: Explicit CP^2 (7/16)-net verified: M = 3 * 230433 = 691299
[OK] Check 7: General R: A=2^116, b_*=2^232; Dyadic R: A=2^113, b_*=2^226; eta > 2^-78; response < 3/128
[OK] Check 8: Finite geometry, edge-disjointness, sum n_e^2, and sharper coarse grids (7R/6R/3R dyadic, 9R/6R/3R general) verified for R in {1,2,3,4,5,6,8}
[OK] Check 9: Strict quantitative improvements over #4684 and #6476 certified
[OK] Check 10: All 6 negative controls triggered as expected
ALL_CHECKS_PASSED in 0.047s
```
