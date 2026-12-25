# PC-141 YM-E1 — Results Summary

**Block:** Track E · `YM-E1` (*Physical-scale $SU(2)$ spatial-transfer bound on the selected Wilson family*)  
**Predecessors:** Accepted issues [`#4770`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770) (H.-M. Yu) and [`#6454`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6454) (D. Titov) on `OpenRSI-Foundation/physics-commons`.  
**Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest sha256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).  
**Status:** Partial result strictly advancing beyond both `#4770` and `#6454`. No unconditional uniform physical-scale spatial-transfer bound or Millennium mass gap is claimed; `YM-E1` remains open.

---

## Certified Theorems

1. **Theorem 1 — Sharp One-Step Trace Bounds & Weak-Coupling Purity Obstruction:**
   - All-coupling one-link integral: $\frac{3}{4}(1+b)^{-3/2} \le \alpha(b) \le \frac{6}{5}(1+b)^{-3/2}$ for all $b > 0$ ($24\times$ tighter lower factor, $2.5\times$ tighter upper factor vs `#6454`).
   - Four-holonomy commutator integral: $2^{-29}\frac{\log(e+u)}{(1+u)^3} \le J(u) \le 652\frac{\log(e+u)}{(1+u)^3}$ for all $u \ge 0$ ($32\times$ tighter lower, $50.3\times$ tighter upper vs `#6454`).
   - One-step normalized trace (all $L_1, L_2, L_3 \ge 2$, $V \ge 8$, $b > 0$):
     $$e^{-26 V}(1+b)^{3/2}\log(e+b) \le \operatorname{Tr} T \le e^{18 V}(1+b)^{3/2}\log(e+b).$$
   - Weak-coupling purity obstruction (all $n \ge 1$, $V \ge 8$, $b > 0$):
     $$P_n = \frac{Z_b(2n)}{Z_b(n)^2} \le e^{55 n V}(1+b)^{-3/2}/\log(e+b).$$

2. **Theorem 2 — Sharp Volume-Independent Local-Excitation Gap Upper Bound:**
   - For all periodic spatial tori with $L_1, L_2, L_3 \ge 2$ and all $b > 0$:
     $$0 < m_{\mathrm{lat}}(b) \le M_0(b) := 790 + 4\max(0, \log(1/b)).$$
   - Uses a local chord-to-geodesic split ($\sum d_i^2 < 1$ vs $\ge 1$), symmetric alternating band placement ($M \ge 2$ for $b \ge 49$), exact $S^3$ geodesic ball volume bounds, and Lemma 1.1, slashing `#6454`'s `13000` by **$16.46\times$**.

3. **Theorem 3 — Sharper Spectral Readout & Prescribed Physical-Resolution Schedule:**
   - Exact deficit lower bound $E_n \ge \frac{2e^{-nm}}{(1+e^{-nm})^2}$ ($4\times$ asymptotically sharper than `#6454`'s $\frac{1}{2}e^{-nm}$) and $H(P_n) = -\log(P_n^{-1/2} - 1)$ upper readout eliminating the $\log(1+\sqrt{2})$ penalty as $P_n \to 1$.
   - Prescribed physical-resolution schedule for any even $n \ge 2$:
     $$n a \epsilon \ge 18 V + \frac{3}{2}\log(1+b) + \log\log(e+b) + 791 + 4\max(0, \log(1/b))$$
     guarantees $m/a \in [G(P_n)/(na), G(P_n)/(na) + \epsilon]$ and $|-\log E_n/(na) - m/a| \le \epsilon$, preserving the exact ordered-limit identity without any assumed thermal-weight bound.

4. **Theorem 4 — Dimension-Adaptive & Exact-Dyadic Rectangular Block Enlargement:**
   - **Exact-dyadic ($\rho = 2$, ALL $L \ge 4$, $2 \le n \le h \le \lfloor L/2 \rfloor$):** eliminates `#4770`'s $L \ge 50$ restriction completely, with enlargement constants $(M_1^{(2)}, M_2^{(2)}, M_3^{(2)}) = (10, 27, 87)$ for $k \in \{1, 2, 3\}$ growing axes (vs `#4770`'s $125$).
   - **Refined $3/2$-step ($L \ge 50$, $2 \le n \le h = \lfloor 2L/3 \rfloor$):** $(M_1^{(3/2)}, M_2^{(3/2)}, M_3^{(3/2)}) = (14, 42, 121)$ for $k \in \{1, 2, 3\}$ growing axes. At $k = 3$, $L = 2n$, $n \ge 300$, purity $P_n \ge 19/20$ certifies $m_{\mathrm{lat}} \ge 1/(30 n)$ (**$4.27\times$ larger** than `#4770`'s $1/(128n)$), and $m_{\mathrm{lat}} \ge 1/(25 n)$ for $3 \mid n$ (**$2.56\times$ larger** than $1/(64n)$).

---

## Quantitative Comparison vs. Accepted `#4770` and `#6454`

| Metric | Accepted `#4770` / `#6454` | **This Work** | Improvement |
|---|---|---|---|
| One-link integral $(1+b)^{3/2}\alpha(b)$ | $[1/32,\, 3]$ (`#6454`) | **$[3/4,\, 6/5]$** | **$24\times$ lower / $2.5\times$ upper** |
| 4-holonomy integral $J(u)$ constants | $[2^{-34},\, 2^{15}]$ (`#6454`) | **$[2^{-29},\, 652]$** | **$32\times$ lower / $50.3\times$ upper** |
| One-step trace $\operatorname{Tr} T$ upper exp. | $e^{64 V}$ (`#6454` Eq. 4) | **$e^{18 V}$** | **$3.56\times$ sharper in $V$** |
| One-step trace $\operatorname{Tr} T$ lower exp. | $e^{-150 V}$ (`#6454` Eq. 4) | **$e^{-26 V}$** | **$5.77\times$ sharper in $V$** |
| Weak-coupling obstruction $P_n$ exp. | $e^{428 n V}$ (`#6454` §4) | **$e^{55 n V}$** | **$7.78\times$ sharper in $nV$** |
| Local-excitation gap upper bound $M_0(b)$ | $13000 + 4\log^+(1/b)$ (`#6454` Eq. 8) | **$790 + 4\log^+(1/b)$** | **$16.46\times$ sharper constant** |
| Prescribed resolution schedule $n a \epsilon \ge \dots$ | $64 V + 13001 + \dots$ (`#6454` Eq. 9) | **$18 V + 791 + \dots$** | **$3.56\times$ in $V$, $16.44\times$ const.** |
| Deficit lower bound $E_n$ | $\frac{1}{2} e^{-nm}$ (`#6454` §1) | **$\frac{2 e^{-nm}}{(1+e^{-nm})^2}$** | **$4\times$ asymptotically sharper** |
| Enlargement min side $L$ | $L \ge 50$ (`#4770`) | **ALL $L \ge 4$** ($\rho = 2$ dyadic) | **Eliminates $L \ge 50$ cutoff** |
| Enlargement loss $\log(M_k)/h$ ($k = 1, 2, 3$) | $\log(125)/h = 4.828/h$ for all $k$ (`#4770`) | **$\log(10, 27, 87)/h$** ($\rho=2$) / **$\log(14, 42, 121)/h$** ($\rho=3/2$) | **Up to $2.32\times$ smaller ($k=1$); strictly sharper for all $k$** |
| Certified gap at $L = 2n, n \ge 300, P = 19/20$ | $1/(128n)$ [$1/(64n)$ for $3\mid n$] (`#4770`) | **$1/(30n)$ [$1/(25n)$ for $3\mid n$]** | **$4.27\times$ [$2.56\times$] larger gap** |

---

## Exact Verification Record

- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e1/verify_certificate.py`
- **Result:** Exit code `0`, `ALL_CHECKS_PASSED in 8ms`, pure Python 3 stdlib `fractions.Fraction` (zero floats), 7/7 negative controls triggered.
- **`-O` rejection:** `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-e1/verify_certificate.py` exits with code `2` (`ERROR: verify_certificate.py refuses to run with -O (assertions disabled).`).
