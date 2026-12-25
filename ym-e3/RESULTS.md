# YM-E3 Results Summary

**Block:** PC-141 · `YM-E3` (*3D continuum mass gap for pure $SU(2)$*)
**Baseline:** Accepted Physics Commons issue [`#6890`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6890) (DTitovAI, Dec 2026) and [Francescato 2612.03348v1](https://hexagonmath.org/pdf/2612.03348v1).

**Honest scope:** Partial result. Proves strictly sharper conditional finite-volume and continuum mass-gap criteria plus an unconditional weak-coupling necessary-scale obstruction. Does **not** prove the interacting defect inequality at weak coupling, construct the continuum OS hierarchy, or settle `YM-E3`.

---

## Key Mathematical Advances over `#6890`

1. **Theorem 1 (Sharpened 3D Full-Rectangle Directional Defect Criterion):**
   Four clean analytical upgrades over `#6890`'s `2-growth.md` / `3-certificates.md`:
   - **Zero-shift Move 1 / half-shift Move 2** via exact monotonicity $\partial A/\partial G < 0$ (verified rationally on every band), cutting the per-step shift penalty by more than half.
   - **Monotonically increasing adaptive endpoint schedule** $\alpha_k \in [68/125, 3/4]$ (zero cost at band transitions by Lemma 1).
   - **Running lower bound** $L_k \ge h_k = \lfloor 2 s_0 u_k / u_0 \rfloor$ from strict decrease of the numerical sequence $\tilde{g}_L$.
   - **Exact telescoping band lemma** replacing `#6890`'s $O(K/h)$ per-band ceiling loss with an $O((C_0 - C_K)/h)$ telescoping error, enabling fine bands up to $u_{\max} = 50$ (vs. `#6890`'s $u_{\max} = 10$).

   **Quantitative impact:**
   - Pushes the certified 3D defect threshold from $0.13285$ to **$0.132878$** (within $3.5\times 10^{-6}$ of the exact infinitesimal wall $D^* \approx 0.13288151$).
   - Strictly beats **every single row** of `#6890` by **$1.19\times$ to $1.56\times$** (and beats Francescato's $0.000084$ at $D_s \le 0.1301$ by **$1975\times$**).
   - Extends small-$s_0$ reach down to **$s_0 = 100$** at $D_s \le 0.1301$ ($2\times$ smaller than `#6890`) and **$s_0 = 20$** at $D_s \le 0.069$ ($10\times$ smaller than `#6890`).

2. **Theorem 2 (Strip & Aspect-Aware 3D Directional Defect Criterion):**
   - For periodic strips $(2s, B)$ ($B \ge 2s$ arbitrary), certifies a uniform transfer gap all the way up to **$D_s \le 0.287$** (**$2.16\times$ wider** than `#6890`'s $0.13285$, approaching $D_{\mathrm{strip}}^* \approx 0.287155$), with $s m_{\mathrm{lat}} > 1.62$ at $D_s \le 0.13285, s \ge 200$.
   - For general rectangles $(A, B)$ with $2s \le A \le B$, the growth cost drops in half once $L \ge A$.

3. **Theorem 3 (Singularity-Free Two-Period Bound & Noisy Spectral-Gap Stability):**
   - Proves $G_M(l_2) \le (1 - \theta) z^{l_2 - l_1} G_M(l_1) + \theta \frac{Q_N}{Q_M} G_N(l_2)$ with **zero $1/(1-\theta)$ singularity** and **zero dependence on $G_N(l_1)$**, strictly weakening `#6890` Theorem B's continuum hypotheses (only $e^{-\gamma a(M-N)} G_N(l_2) \to 0$ at the single separation $l_2$ is needed).
   - Adds **quantitative noisy spectral-gap stability**: a uniform quadratic-form perturbation $\varepsilon < 1 - e^{-\gamma(t_2-t_1)}$ still guarantees $\ker H = \mathbb{C}\Omega$ and $\inf\sigma(H|_{\Omega^\perp}) \ge \gamma_\varepsilon \ge \gamma - \frac{e^{\gamma t_2}}{t_2 - t_1}\varepsilon$.

4. **Theorem 4 (Unconditional Weak-Coupling Necessary-Scale Obstruction for $D_s$ in 3D $SU(2)$):**
   - Bridges `YM-C4` (`#7229`, $C_2 = 72\,000$) directly to `YM-E3`: proves unconditionally that for all $b \ge 1$, $s \ge 3$, and $u_0 \ge 10^{-3}$, $D_s \le d(u_0) \implies s > \frac{b}{576\,000 \log(2 + b)}$, ruling out all fixed-$s$ and $o(b/\log b)$ lattice scales along $ab \to 2/g^2$.

---

## Comparison Table vs. `#6890`

| Metric / Row | `#6890` (accepted) | **This work** | Improvement |
|---|---:|---:|---|
| Max certified 3D defect $D_{\max}$ | $0.13285$ | **$0.132878$** | $+2.8\times 10^{-5}$ (within $3.5\times 10^{-6}$ of $D^*$) |
| $D_s \le 0.13285,\, s \ge 20\,000$ | $s m_{\mathrm{lat}} > 0.0058$ | **$s m_{\mathrm{lat}} > 0.0073$** ($0.007398$) | **$1.28\times$** |
| $D_s \le 0.1328,\, s \ge 20\,000$ | $s m_{\mathrm{lat}} > 0.013$ | **$s m_{\mathrm{lat}} > 0.0168$** ($0.016887$) | **$1.30\times$** |
| $D_s \le 0.1328,\, s \ge 5\,000$ | $s m_{\mathrm{lat}} > 0.006$ | **$s m_{\mathrm{lat}} > 0.0093$** ($0.009384$) | **$1.56\times$** |
| $D_s \le 0.132,\, s \ge 500$ | $s m_{\mathrm{lat}} > 0.03$ | **$s m_{\mathrm{lat}} > 0.0445$** ($0.044624$) | **$1.49\times$** |
| $D_s \le 0.1301,\, s \ge 20\,000$ | $s m_{\mathrm{lat}} > 0.14$ | **$s m_{\mathrm{lat}} > 0.165$** ($0.165907$) | **$1.19\times$** ($1975\times$ Francescato) |
| $D_s \le 0.1301,\, s \ge 200$ | $s m_{\mathrm{lat}} > 0.075$ | **$s m_{\mathrm{lat}} > 0.110$** ($0.110049$) | **$1.47\times$** |
| $D_s \le 0.1301,\, s \ge 100$ | not certified | **$s m_{\mathrm{lat}} > 0.0061$** ($0.006169$) | **New** ($2\times$ smaller $s_0$) |
| $D_s \le 0.069,\, s \ge 200$ | $s m_{\mathrm{lat}} > 1.18$ | **$s m_{\mathrm{lat}} > 1.42$** ($1.422868$) | **$1.21\times$** |
| $D_s \le 0.069,\, s \ge 20$ | not certified | **$s m_{\mathrm{lat}} > 1.30$** ($1.309577$) | **New** ($10\times$ smaller $s_0$) |
| Strip $(2s, B)$ defect ceiling | not separated ($0.13285$) | **$D_s \le 0.287$** ($s m_{\mathrm{lat}} > 0.023$) | **$2.16\times$ wider threshold** |
| Shorter-period readings in Thm B | Both $G_N(l_1)$ and $G_N(l_2)$ | **Only $G_N(l_2)$**; no $1/(1-\theta)$ | Strictly weaker & singularity-free |
| Noisy form stability | exact $\varepsilon = 0$ only | **$\gamma_\varepsilon \ge \gamma - \frac{e^{\gamma t_2}}{t_2-t_1}\varepsilon$** | New quantitative stability |
| Weak-coupling $D_s$ obstruction | none stated | **$s > \frac{b}{576\,000 \log(2+b)}$** ($\forall b \ge 1$) | New unconditional obstruction |

---

## Verification

- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e3/verify_certificate.py`
- **Result:** Exit `0`, `ALL_CHECKS_PASSED in 35.114s`, pure Python 3 stdlib exact `fractions.Fraction`, 7/7 negative controls passed.
- **`-O` Guard:** `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-e3/verify_certificate.py` exits with code `2`.
- **Output:** Saved in `/workspace/yang-mills/rmpr4/pc141/ym-e3/check_output.txt`.
