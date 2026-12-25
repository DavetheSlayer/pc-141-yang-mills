# YM-E11 Results Summary & Quantitative Comparison vs #6411 and #5218

**Block:** PC-141 · Track E · `YM-E11` (*Full physical gap for all remaining compact simple groups*)  
**Baselines:** Accepted submissions [#6411](https://github.com/OpenRSI-Foundation/physics-commons/issues/6411) (D. Titov, Dec 24, 2026) and [#5218](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218) (G. I. Rubtsov, Dec 22, 2026)  
**Status:** Partial result on the optional cover-to-quotient comparison route across all compact simple Lie groups (does **not** prove an unconditional 4D continuum mass gap; cover gap, `YM-D15` identifications, and continuum verification of the endpoint rate budget remain open)  
**Verifier:** `python3 -I -B verify_certificate.py` — `ALL_CHECKS_PASSED` in `0.3386s` (pure Python 3 stdlib `fractions.Fraction`, zero floats, `-O` rejected with exit code `2`, `8/8` negative controls)

---

## Quantitative Comparison Table vs #6411 (and #5218)

| Result / Quantity | Baseline (`#6411` / `#5218`) | This Work (`ym-e11`) | Strict Improvement |
|---|---|---|---|
| **Flux-subgroup reflection exponent & copies** | `#6411` Thm 1: all 6 fluxes only, exponent $8$, $8$ copies, $c \le q^6$ | **Theorem 1(1):** Exact vertex-cover classification of all $64$ subsets $E \subseteq E(K_4)$ ($\tau \in \{0,1,2,3\}$); **every proper subset has $\tau \le 2$**: electric $E_{\mathrm{el}}$ ($\tau=1$, exp **$2$**, $2$ copies, $c \le q^3$); magnetic $E_{\mathrm{mag}}$ ($\tau=2$, exp **$4$**, $4$ copies, $c \le q^3$); 5-flux ($\tau=2$, exp $4$, $c \le q^5$) | Up to **$4\times$ lower exponent**, **$4\times$ fewer copies**, **$q^3\times$ tighter prefactor** |
| **Discrete $\theta$-angles (complex topological weights)** | `#6411` Notes: *"uses no discrete theta phase... would require a separate proof"* | **Theorem 1(2):** Exact orthogonal-projection reflection positivity for all electric $\theta$-sectors $\chi_{\mathrm{el}} \in \widehat{K^3}$ (exponent $2$ for $a_{\mathrm{mag}}=0$, exponent $8$ for spatial-averaged), exact Parseval sum rule $\sum_{\chi_{\mathrm{el}}} N_{(0,\chi_{\mathrm{el}})}(R_0 F) = Z_0(R_0 F)$, and global $\ell^2$-Parseval bound over all $q^6$ sectors | Resolves `#6411`'s explicit open note on discrete $\theta$-angles |
| **Mixed-limit phase-law moment requirement** | `#6411` Thm 3: $L^{64}(\nu)$ density & $L^8(\nu)$ clustering | **Theorem 1(3):** $L^{4^\tau}(\nu)$ density & $L^{2^\tau}(\nu)$ clustering: **$L^4(\nu)$** for electric ($\tau=1$), **$L^{16}(\nu)$** for magnetic ($\tau=2$) | **$16\times$** (electric) and **$4\times$** (magnetic) lower moment order |
| **Compact simple Lie groups with all-coupling single-face extremum** | `#6411` Thm 5: **$SU(3)$ only** (requiring $u_p \in \Delta_3$) | **Theorem 2:** Universal all-coupling extremum for **all $B_n, C_n, D_n, E_6, E_7$** ($Sp(n)$, $\mathrm{Spin}(N)$, $SO(N)$, $\mathrm{Ss}(4k)$, $PSO(N)$, $E_6$, $E_7$) and **all $SU(2k)/\mathbb Z_2, SU(3k)/\mathbb Z_3, SU(4k)/\mathbb Z_4$** on the **entire unit disk $\mathbb D$**, plus exact weak-coupling threshold $\frac{\log V}{2\sin^2(\pi/m)}$ for all $SU(N)/\mathbb Z_m$ | Extends from **$1$ group ($SU(3)$)** to **every Cartan family $B, C, D, E_6, E_7$** + $SU(2k), SU(3k), SU(4k)$ and removes $u_p \in \Delta_3$ |
| **Next closed 2-chain size beyond elementary 3-cube ($n=6$)** | `#6411` Thm 5 §2–3: remainder starts at $n = 7$ ($O(\eta^7)$ and $O(x^7)$) | **Theorem 3(1):** **10-face closed 2-chain gap** — NO closed 2-chain of size $7, 8,$ or $9$ exists on $\mathbb T^4$ ($L_\mu \ge 4$) over **any** finite abelian $K$ (size $10$ attained) | **3 full orders sharper** ($O(\eta^{10})$ and $O(x^{10})$ vs $O(\eta^7)$ and $O(x^7)$) |
| **Cube edge-exclusion degree $D$** | `#6411` Eq. (12): $D = 132$ | **Theorem 3(2):** Exact $D = 78$ (and $D_{\mathrm{face}} = 18$) | **$1.69\times$ tighter** lower-bound exponent |
| **Cluster expansion convergence domain ($SU(3)/E_6$)** | `#6411` Eq. (13): $800\eta < 1$ ($\eta < 0.00125$) | **Theorem 3(2–3):** Fuss–Catalan tree bound $\rho = 19^{19}/18^{18} < 503/10$, domain **$\eta < 5/503 \approx 0.00994$** | **$7.95\times$ wider** convergence domain |
| **Remainder constant at $\eta = 1/1000$ ($SU(3)/E_6$)** | `#6411` Eq. (13): $1.573 \times 10^{-2}$ per site | **Theorem 3(3):** $4.300 \times 10^{-13}$ per site | **$> 3.65 \times 10^{10}\times$ (36.5 billion times) sharper** |
| **Weak-coupling flatness crossover $V x_K \to b$** | `#6411` Eq. (18): $e^{-12b}$ for $SU(3)$ only, $O(x^7)$ | **Theorem 3(3):** $e^{-6b}$ ($K=\mathbb Z_2$: $Sp(n), \mathrm{Spin}(N)/\mathbb Z_2, E_7, SU(2k)/\mathbb Z_2$) and $e^{-12b}$ ($K=\mathbb Z_3, \mathbb Z_4, \mathbb Z_2^2$: $E_6, \mathrm{Spin}(2n)/Z, SU(3k), SU(4k)$), all with $O(x_K^{10})$ | Extends to all $B, C, D, E_6, E_7$ + $SU(2k,3k,4k)$ with $3$ orders sharper error |
| **Wilson-endpoint transfer & spectral-weight control** | `#6411` Thm 6: $[J_s]_+$ only (forces $\gamma \ge 0$, gap $\le \min(\lambda, m)$), asymptotic only, one-way | **Theorem 4:** Signed-integral $I_B(t)$ (allows $\gamma < 0$ with gap **$\min(\lambda - \gamma_+, m - \gamma) = m + |\gamma| > m$**), explicit finite-$t$ spectral-weight enclosure, and reverse quotient $\to$ cover ($K$-invariant) transfer | Strictly sharper whenever $J_s < 0$; uncapped by $\lambda$ when $\gamma < 0$; adds finite-$t$ & two-way control |

*(Note: For the spin-two stress-tensor route of `#5218`, which also applies to `YM-E11`, our certified `ym-e5` submission already provides the sharp Bessel-shell and Chebyshev/elliptic upgrades; this `ym-e11` submission focuses on the group-parametric cover-to-quotient central-flux route of `#6411` across all compact simple Lie groups.)*

---

## Verification Command & Outcome

- **Command:**
  ```bash
  python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e11/verify_certificate.py
  ```
- **Exit code:** `0` (`ALL_CHECKS_PASSED`)
- **Runtime:** `0.3386s`
- **Arithmetic:** Pure Python 3 stdlib `fractions.Fraction` & exact integer arithmetic; **0 floats**; zero external packages.
- **`-O` rejection check:** `python3 -O -I -B verify_certificate.py` exits with code `2` (`ERROR: verify_certificate.py must not be run with -O (assertions disabled).`).
- **Negative controls:** `8/8` passed (NC1: $L=2$ winding 2-torus of size 4 breaks 6-face minimum; NC2: size-10 closed 2-chain exists, proving $n \ge 10$ is sharp; NC3: $\mathbb Z_3$ extremum fails for $|u| = 11/10 > 1$; NC4: $\mathbb Z_4$ extremum fails for $a^2 + b^2 > \beta^2$; NC5: omitting a vertex from vertex cover leaves uncovered magnetic flux; NC6: $\rho = 19^{19}/18^{18} > 201/4$; NC7: `#6411` Eq. (13) diverges at $\eta = 1/200$ where Theorem 3 converges; NC8: spectral atom below certified gap triggers contradiction).

---

## Deliverable Files

- `/workspace/yang-mills/rmpr4/pc141/ym-e11/proof.md` — Complete self-contained proofs of Theorems 1–4 and honest open-scope statement.
- `/workspace/yang-mills/rmpr4/pc141/ym-e11/verify_certificate.py` — Zero-trust exact-rational verifier with `-O` rejection and 8 negative controls.
- `/workspace/yang-mills/rmpr4/pc141/ym-e11/check_output.txt` — Exact recorded stdout of `python3 -I -B verify_certificate.py`.
- `/workspace/yang-mills/rmpr4/pc141/ym-e11/RESULTS.md` — Summary & quantitative comparison table vs `#6411` and `#5218`.
- `/workspace/yang-mills/rmpr4/pc141/ym-e11/log.md` — Technical work record and hostile self-audit log.
