# PC-141 / YM-B16 — Results & Comparison Summary

**Block:** `YM-B16` (*Anisotropic Wilson covariance decay*, status: `preprint`)  
**Verifier:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-b16/verify_certificate.py`  
**Status:** `ALL_CHECKS_PASSED` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*` calls, zero external packages, `-O` exit code `2`, `8/8` negative controls, runtime `12.066s`).

---

## Quantitative Comparison Table

| Quantity / Regime | Shen (`arXiv:2611.39042v1`) | Sonny (Zenodo `24990283`, paired only) | `#4786` (X. Huang, accepted) | **This Work (BFS-Exclusion, Pure $\mathbb{Q}$)** | Improvement vs. Prior Best |
|---|---|---|---|---|---|
| 3D branching degree $d$ | — | — | $19$ ($\Delta - 1$) | **$13$** ($\Delta - u_{\mathrm{at},v} + 1$) | $-6$ child slots per non-root node |
| 3D critical $b_*^{\mathrm{crit}}(3)$ | $4.135 \times 10^{-9}$ | $0.002408$ ($25/10382$, paired only) | $0.002221$ ($1/450.2$) | **$> 0.003072$** ($\approx 1/325.1$, all orientations) | **$+38.3\%$ vs. `#4786`**, **$+27.5\%$ vs. Sonny**, **$>743{,}000\times$ vs. Shen** |
| 3D prefactor at $b_* = 1/500$ | $1.462 \times 10^{16}$ | — | $C = 361$ | **$C \le 102$** ($f = 1/47$) | **$3.54\times$ smaller** than `#4786` |
| 3D Sonny-beating $b_* = 1/400$ | — | $C \sim 7.85\times 10^7$–$1.06\times 10^8$ (at $1/416$) | *exceeds $b_*^{\mathrm{crit}}$* | **$C \le 255$** ($f = 1/34$, all orientations) | **$>3 \times 10^5\times$ smaller $C$** + higher $b_*$ + all orientations |
| 3D clean headline $b_*$ | $4.135 \times 10^{-9}$ | $1/416$ (paired only) | $1/500$ ($C = 361$) | **$1/350$** ($C \le 1046$, $f = 1/27$) | **$+42.9\%$ vs. `#4786`**, **$+18.9\%$ vs. Sonny** |
| 3D $\mathrm{SU}(3)$ boost $b_*(3)$ | — | — | $1/375$ ($C = 361$) | **$1/300$** ($C \le 255$) / **$1/260$** ($C \le 1046$) | **$+44.2\%$ vs. `#4786`** |
| 3D odd-$N$ $\mathrm{SU}(5), \mathrm{SU}(7)$ | — | — | *not proved ($\sigma_N = 2$)* | **$b_*(5) = 1/315$, $b_*(7) = 1/330$** ($\sigma_N = 1 + \cos(\pi/N)$) | **New exact all-$N$ theorem** |
| 3D adjoint $\mathrm{SU}(N)$ boost | — | — | *not proved* | **$b_*^{\mathrm{adj}} = 1/230, 1/200, 1/185$** ($N = 2, 3, 4$; up to $2\times$) | **New exact adjoint theorem** |
| 4D $b_*^{\mathrm{crit}}(4)$ / $C_4$ | $2.871 \times 10^{-11}$ / $3.03\times 10^{20}$ | — | $8.626\times 10^{-4}$ / $C_4 = 382$ (at $0.000751$) | **$> 0.001155$** / **$C_4 \le 172$** (at $0.000790$), **$b_* = 1/1000$** ($C_4 \le 661$) | **$+33.9\%$ higher $b_*^{\mathrm{crit}}$**, **$2.22\times$ smaller $C_4$** |
| 5D $b_*^{\mathrm{crit}}(5)$ / $C_5$ | $4.135 \times 10^{-13}$ / $1.46\times 10^{24}$ | — | $4.000\times 10^{-4}$ / $C_5 = 579$ (at $0.000350$) | **$> 0.000529$** / **$C_5 \le 283$** (at $0.000370$), **$b_* = 1/2100$** ($C_5 \le 1337$) | **$+32.3\%$ higher $b_*^{\mathrm{crit}}$**, **$2.05\times$ smaller $C_5$** |
| 6D $b_*^{\mathrm{crit}}(6)$ / $C_6$ | $9.074 \times 10^{-15}$ / $3.04\times 10^{27}$ | — | $2.569\times 10^{-4}$ / $C_6 = 849$ (at $0.000225$) | **$> 0.000339$** / **$C_6 \le 417$** (at $0.000240$), **$b_* = 1/3200$** ($C_6 \le 2057$) | **$+32.0\%$ higher $b_*^{\mathrm{crit}}$**, **$2.04\times$ smaller $C_6$** |
| $\mathrm{SU}(2)$ unit-tube / Remark-4 | — | — | `python-flint` 260-bit `arb` + `numpy` ($77\times 77$ matrix) | **Exact closed-form $(I_2(4B_1)/I_1(4B_1))^{2L}(I_2(4B_2)/I_1(4B_2))^{2L}$ in pure $\mathbb{Q}$** | **Zero external deps, zero truncation error** |
| Small-$z_0$ leading coeffs ($n=3..6$) | — | — | `[2792, 13632, 49552, 114640]` | **`[2392, 11568, 41576, 96160]`** (floor $\max(1, \cdot)$ certified) | **$14.3\%$–$16.1\%$ tighter** |

---

## Negative Controls Verified (8/8)

- `NC1`: Supercritical $f = 1/24 > f_*(3)$ gives $\det(I - M) = -0.044290 < 0$ (contraction fails).
- `NC2`: Over-tightened $d = 12 < 13$ falsified by explicit $\mathbb{Z}^3$ pair $(u, v)$ with $|N_T(v) \setminus (N_T(u) \cup \{u\})| = 13 > 12$.
- `NC3`: Invalid even-$N$ boost ($\sigma_N < 2$) falsified by $U = -I_N \in \mathrm{SU}(N)$ ($\det = +1$, $x = -1$, $\sigma_N = 2$).
- `NC4`: Over-optimistic odd-$N$ $x_{\min}$ claims falsified by exact center elements ($\mathrm{SU}(3)$: $-1/2 < -1/3$; $\mathrm{SU}(5)$: $-(1+\sqrt{5})/4 < -4/5$ via $5 > 121/25$).
- `NC5`: Non-matching forbidden Remark-4 regime ($B = 50, b = 0, L = 26$) violates exponential decay: $\operatorname{Cov} > 0.457511 > 255 \cdot 4 \cdot 2^{-13}$.
- `NC6`: Un-floored $C^{\mathrm{raw}}(f = 10^{-5}) = 0.023925 < 1/4 < 1$, confirming the necessity of $\max(1, C^{\mathrm{raw}})$.
- `NC7`: Over-tightened isoperimetric constant $\alpha_3 = 1/9 < 1/8$ falsified on $4 \times 4$ cylinder ($18 > 16$).
- `NC8`: Over-tightened prefactor ceiling $C = 254$ at $f = 1/34$ ($b_* = 1/400$) rejected ($C = 254.2630 > 254$).

---

## Deliverable Files

- `/workspace/yang-mills/rmpr4/pc141/ym-b16/proof.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-b16/verify_certificate.py`
- `/workspace/yang-mills/rmpr4/pc141/ym-b16/check_output.txt`
- `/workspace/yang-mills/rmpr4/pc141/ym-b16/RESULTS.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-b16/log.md`
