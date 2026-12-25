# PC-141 YM-E7 — Results Summary

**Block:** Track E · `YM-E7` (*Physical-scale transfer bound for the remaining compact simple groups*)  
**Predecessor:** Accepted Physics Commons issue [`#6471`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6471) (D. Titov).  
**Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest sha256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).  
**Status:** Partial result strictly advancing beyond `#6471` across all four pillars of its framework (charge reduction, equivariant partition & return-slab tests, low-band classification, and quotient local-decay / adjacent-ratio readouts). **No unconditional uniform physical-scale transfer bound or Millennium mass gap is claimed; `YM-E7` remains open.**

---

## Certified Theorems

1. **Theorem 1 — Sharp Threshold-Free Charge-Reduction Inequality & Reduced Multipliers:**
   - Exact reduced multiplier $s_*(B) = \max_{l \mid r,\, l \ge 2} \min_{p \mid l} \frac{l}{p}\max(1, \frac{p-1}{2}) \le \lfloor r/2 \rfloor$ across all compact connected simple Lie groups $G$ ($s_*^2$ is **$4\times$** smaller than `#6471`'s $r^2$ for $Spin(2N+1), Sp(N), Spin(4k), E_7, SU(4), Spin(4k+2)$, **$6.25\times$** smaller for $SU(5)$, and **$9\times$** smaller for $SU(6), SU(9), SU(12)$).
   - Sharp threshold-free quadratic lower bound $D_* \ge \min(g, g\Phi^{-1}(u)) > g(\sqrt{u^2+u}-u)^2$ ($u = \frac{d_{\mathcal{F}}}{4 s_*(B)^2 g}$, $\Phi(t) = \frac{t}{1 - 2\sqrt{t(1-t)}}$), strictly dominating `#6471` Eqs. (1)–(2) at every $(g, d_{\mathcal{F}}) \in (0, 1]^2$ (**$2\times$** sharper as $d_{\mathcal{F}}/g \to 0$ on $SU(3)$, **$8\times$–$18\times$** on higher groups, and **$4\times$–$8\times$** sharper as $d_{\mathcal{F}}/g \to \infty$).
   - Subtraction-free rectangular bound $D_* \ge \min(g, d_{\mathcal{F}_{\mathrm{rect}}}/s_*(B)^2)$ (**$32\times$–$72\times$** sharper than `#6471` Eq. (1)).

2. **Theorem 2 — Sharp Angular–Radial Equivariant Partition Inequality & Representation-Aware Return-Slab Criterion:**
   - Angular–radial contraction proves $c_p^{\mathrm{sharp}} g \eta_\chi \le d_\chi \le U_p \eta_\chi$ with $K_p = 2\cos^2(\frac{\pi}{2p}) + 2 p^2 \sin^2(\frac{\pi}{2p}) < 2 + \frac{\pi^2}{2} < 7$ ($K_2 = 5$, $K_3 = 6$), improving `#6471` Eq. (3)'s $\Theta(p^{-4})$ scaling to $\Theta(p^{-2})$ (**$1.40\times$** at $p=2$, **$2.31\times$** at $p=3$, **$5.12\times$** at $p=5$, **$20.9\times$** at $p=11$, **$85.3\times$** at $p=23$; asymptotically $\sim \frac{2}{(1 + \sqrt{2 + \pi^2/2})^2} p^2 \approx 0.1515\,p^2$).
   - Representation-aware kernel oscillation $A_*(G, \rho) = 6 b M_\rho V$ ($M_\rho = \frac{9}{2}$ for $SU(3)$ defining [$4/3\times$ smaller], $M_{\mathrm{ad}} = N^2$ for $PSU(N)$ adjoint [up to $2\times$ smaller], $M_\rho = 4k$ for $SO(2k+1)$ defining) and exact neutral purity deficit $1 - P_0(\ell) \ge \frac{2 e^{-\gamma J}}{(1 + e^{-\gamma J})^2}$ (**$4\times$** asymptotically wider than `#6471` Eq. (5)).

3. **Theorem 3 — Sharpened 27-Level $SU(3)/E_6$ Bounds & Sub-$\varepsilon g$ 2/4/8-Level Trichotomy for $Z(G) = \mathbb{Z}_2$:**
   - For $Z(G) = \mathbb{Z}_3$ ($SU(3), E_6$): relaxes $r_* \le 1/1024$ to $r_* \le 1/324$ (**$3.16\times$**), cuts $\|f_i - U_i\|_2^2$ from $18 r_*$ to $6 r_*$ (**$3\times$**), cuts the Eq. (9) spectral error from $484 r_*$ to $268 r_*$ (**$1.81\times$**), and tightens the Eq. (10) finite-$r_*$ Krawtchouk defect ($72 l d_1^2$ vs $\frac{169}{2} l d_1^2$).
   - **New classification for $Z(G) = \mathbb{Z}_2$ ($Spin(2N+1), Sp(N), E_7$, and $SU(2)$):** $2/4/8$-level trichotomy of the collapsing subgroup $H = \{\chi \in \mathbb{F}_2^3 : d_\chi/g \to 0\}$ (the $3$ nontrivial $S_3$-invariant subgroups of $\mathbb{F}_2^3$) with exact $|H|$-level count strictly below $\varepsilon g$ for every fixed $\varepsilon \in (0, \min(\frac{1}{9}, c_{\mathrm{sep}}))$ (and strictly below $g/9$ unconditionally in the $8$-level regime, and in the $2$- and $4$-level regimes whenever non-collapsing sectors satisfy $d_\chi \ge g/9$), exact $247 r_*$ spectral control in the $8$-level regime ($r_* \le 1/324$), and sharp $\mathbb{F}_2^3$ Krawtchouk triangle $\{x + y \ge 1,\; y \le 1 + x,\; 3x \le 3 + y\}$.

4. **Theorem 4 — Sharp Quotient Local-Decay Tail Constant & Refined Adjacent-Ratio Readout:**
   - Cuts the $h\rho$ coefficient in `#6471` Eq. (19) from $2$ to $\frac{1}{e-1} < \frac{59}{100}$ (**$3.44\times$**) on the exact same even-index test $L_J$ for all $0 < \rho < s < 1$ and $\ell \ge 2$, and additionally cuts $s^{-2}$ to $s^{-1}$ via the consecutive-step test $D_K$ (since $T \ge 0$), yielding **$1.98\times$–$4.29\times$** overall sharper bounds.
   - Exact adjacent-ratio separation periods $J_B = 2 + \lceil 4 A_*(G, \rho)/s \rceil$ and $J_C = 2 + \lceil 2 A_*(G, \rho)/s \rceil$ (removing `#6471`'s $+4/s$ slack, halving $J_C$, scaling by $M_\rho/(2D)$, and saving $\frac{\log 2}{J}$ in $B_j$).

---

## Quantitative Comparison vs. Accepted `#6471`

| Metric | Accepted `#6471` | **This Work** | Improvement |
|---|---|---|---|
| General-center multiplier $s^2$ ($r \ge 2$) | $r^2$ (Eq. 1) | **$s_*(B)^2 \le \lfloor r/2 \rfloor^2$** | **$4\times$–$9\times$** ($4\times$ for $Spin/Sp/E_7$, $9\times$ for $SU(6,9,12)$) |
| Cube reduction slow-flux limit ($d_{\mathcal{F}} \ll g$) | $d_{\mathcal{F}}/(8 r^2)$ [or $d_1/8$ for $SU(3)$] | **$d_{\mathcal{F}}/(4 s_*(B)^2)$** | **$2\times$** ($SU(3)$), **$8\times$–$18\times$** (general $G$) |
| Cube reduction neutral limit ($d_{\mathcal{F}} \gg g$) | $g/16$ (Eqs. 1–2) | **$g/2$** via $\Phi^{-1}$ (**$g/4$** algebraic) | **$4\times$–$8\times$** |
| Full rectangular prime-line reduction | $\min(g/16, d_{\mathcal{F}}/(8 r^2))$ (Eq. 1) | **$\min(g, d_{\mathcal{F}}/s_*(B)^2)$** | **$32\times$–$72\times$** |
| Equivariant partition $c_p$ ($p = 2, 3, 5, 11, 23$) | $\frac{1-\cos(2\pi/p)}{(1+\sqrt{2}p)^2} = \Theta(p^{-4})$ (Eq. 3) | **$\frac{1-\cos(2\pi/p)}{(1+\sqrt{K_p})^2} = \Theta(p^{-2})$** ($K_p < 7$) | **$1.40\times, 2.31\times, 5.12\times, 20.9\times, 85.3\times$** ($\sim 0.1515\,p^2$) |
| One-step kernel bound $A_*$ | $12 b D V$ (Eq. 4) | **$6 b M_\rho V$** ($27bV$ for $SU(3)$, $6bN^2V$ for $PSU(N)$) | **$4/3\times$** ($SU(3)$), up to **$2\times$** ($PSU(N)$) |
| Neutral purity deficit lower bound | $\frac{1}{2} e^{-\gamma J}$ (Eq. 5) | **$\frac{2 e^{-\gamma J}}{(1 + e^{-\gamma J})^2}$** | **$4\times$** asymptotically wider |
| $SU(3)/E_6$ low-band threshold $r_*$ | $r_* \le 1/1024$ (§3) | **$r_* \le 1/324$** | **$3.16\times$** wider range |
| $SU(3)/E_6$ Eq. (9) spectral error | $484 r_*$ ($22\sqrt{r_*}$) | **$268 r_*$** ($\frac{33}{2}\sqrt{r_*}$) | **$1.81\times$** sharper |
| $Z(G) = \mathbb{Z}_2$ low-band classification | Not treated in `#6471` | **Sub-$\varepsilon g$ 2/4/8-level trichotomy ($g/9$ in 8-level or if $d_\chi \ge g/9$ off $H$) + $\mathbb{F}_2^3$ Krawtchouk triangle** | **New theorem** ($Spin(2N+1), Sp(N), E_7$) |
| Quotient local-decay $h\rho$ coeff. (Eq. 19) | $2 h\rho / s^2$ | **$\frac{1}{e-1} h\rho / s^2$** (same $L_J$); **$/ s$** (on $D_K$) | **$3.44\times$** in $h\rho$; **$1.98\times$–$4.29\times$** overall on $D_K$ |
| Adjacent-ratio separation $J$ (§7) | $2 + \lceil (4 A_* + 4)/s \rceil$ for both $B, C$ | **$J_B = 2 + \lceil 4 A_*(G,\rho)/s \rceil$, $J_C = 2 + \lceil 2 A_*(G,\rho)/s \rceil$** | Removes $+4/s$, **$2\times$** shorter $J_C$, $M_\rho/(2D)$ factor |

---

## Exact Verification Record

- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e7/verify_certificate.py`
- **Dependencies:** Pure Python 3 standard library only (`fractions.Fraction`; zero floats, zero external packages).
- **Result:** Exit code `0`, `ALL_CHECKS_PASSED in 1.9221s (exact rational fractions.Fraction, zero floats)`, **11/11 negative controls triggered**.
- **`-O` rejection:** `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-e7/verify_certificate.py` exits with code `2` (`ERROR: verify_certificate.py refuses to run with -O (assertions disabled).`).
- **Saved stdout:** `/workspace/yang-mills/rmpr4/pc141/ym-e7/check_output.txt`.

---

## File Manifest (`/workspace/yang-mills/rmpr4/pc141/ym-e7/`)

- `proof.md` — Complete, self-contained mathematical proof of Theorems 1–4.
- `verify_certificate.py` — Standalone zero-trust exact-rational verifier (11/11 negative controls, `-O` rejected).
- `check_output.txt` — Recorded verification output from `python3 -I -B verify_certificate.py`.
- `RESULTS.md` — Executive summary and comparison table against `#6471`.
- `log.md` — RMPR 4.0.0-alpha.5 research, derivation, and hostile self-audit log.
