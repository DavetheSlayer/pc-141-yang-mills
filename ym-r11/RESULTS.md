# PC-141 · YM-R11 — Certified Results Summary

**Block:** YM-R11 (*Hamiltonian spectral comparison with omitted representations* — 4D symmetric pure defining $SU(2)$ Wilson discrete-time transfer matrix at $b = 10$, $\beta_W = 20$).

## 1. Sharpened Uniform Hard-Cutoff Asymptotics & Transition Window (Theorem 1 — beating #6372 & #5945)

For $E = 3L^3$, $m = n+1$, and $c = 10 e \cdot 4^{5/6}$, uniformly in all periods $L_\mu \ge L_{\min}$:
$$\log\left(\frac{1}{E}\log\frac{\lambda_0}{\mu_0}\right) = -6m\log(m/c) + O(m^{\gamma})$$

| Submission | Uniform exponent $\gamma$ ($L \ge 4$) | Uniform exponent $\gamma$ ($L \ge 5$) | Unresolved window around $6x\log(x/c)=\log E$ | Cylinder power |
|---|---:|---:|---|---|
| `#5945` (accepted) | $O(m)$ (constant open) | $O(m)$ | $O(x/\log x)$ | 2-layer |
| `#6372` (in review) | $5/6 \approx 0.8333$ | $5/6 \approx 0.8333$ | $O(x^{5/6}/\log x)$ | 5-step / 4-step (`power 5`) |
| **This work** | **$5/14 \approx 0.3571$** (**2.33x tighter**) | **$5/16 = 0.3125$** (**2.67x tighter**) | **$O(x^{5/14}/\log x)$** ($L\ge 4$), **$O(x^{5/16}/\log x)$** ($L\ge 5$) | **5-step / 4-step (`power 5`, preserved)** |

## 2. Sharpened Finite-Degree Rational Two-Cube Sufficient Gap Tests at $b = 10, N = 8$ (Theorem 2 — beating #5945 & #4310)

| Submission | $(d_T, d_S)$ | One-link kinetic basis | Basis vs. #5945 | Certified $(1-2X_{16})(1-Y_{16})$ | Sufficient rational inequality |
|---|---|---:|---:|---:|---|
| `#4310` (accepted) | `(85, 85)` | `215,731` | `+3805%` | — | — |
| `#5945` (accepted) | `(24, 37)` | `5,525` | baseline | $\ge 0.9999$ | $9999\,I_{16} \ge 9700\,I_8^{16}$ |
| **This work** | **`(24, 34)`** | `5,525` | `0.0%` ($d_S$: **-3**) | **$\ge 0.9999$** (`0.999928`) | $9999\,I_{16} \ge 9700\,I_8^{16}$ |
| **This work** | **`(23, 34)`** | **`4,900`** | **`-11.3%`** ($d_S$: **-3**) | **$\ge 0.9995$** (`0.999525`) | $1999\,I_{16} \ge 1940\,I_8^{16}$ |
| **This work** | **`(22, 34)`** | **`4,324`** | **`-21.7%`** ($d_S$: **-3**) | **$\ge 0.9969$** (`0.996953`) | $9969\,I_{16} \ge 9700\,I_8^{16}$ |
| **This work** | **`(22, 33)`** | **`4,324`** | **`-21.7%`** ($d_S$: **-4**) | **$\ge 0.9938$** (`0.993865`) | $4969\,I_{16} \ge 4850\,I_8^{16}$ |
| **This work** | **`(21, 34)`** | **`3,795`** | **`-31.3%`** ($d_S$: **-3**) | **$\ge 0.9814$** (`0.981440`) | $4907\,I_{16} \ge 4850\,I_8^{16}$ |
| **This work** | **`(23, 32)`** | **`4,900`** | **`-11.3%`** ($d_S$: **-5**) | **$\ge 0.9920$** (`0.992140`) | $496\,I_{16} \ge 485\,I_8^{16}$ |
| **This work** | **`(22, 32)`** | **`4,324`** | **`-21.7%`** ($d_S$: **-5**) | **$\ge 0.9745$** (`0.974587`) | $1949\,I_{16} \ge 1940\,I_8^{16}$ |

## Verification
- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-r11/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED` (exit code `0`, pure Python 3 stdlib `fractions.Fraction`, zero external dependencies, 5 negative controls passed, `-O` rejected with exit code `2`).
- **Artifacts:** `proof.md`, `verify_certificate.py`, `check_output.txt`, `RESULTS.md`, `log.md`.
