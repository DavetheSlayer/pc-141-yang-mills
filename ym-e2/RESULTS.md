# YM-E2 Results Summary & Quantitative Comparison vs #6421

**Block:** PC-141 · `YM-E2` (*4D $SU(2)$ positive spectral threshold for the stress trace*)  
**Baseline:** Accepted submission [#6421](https://github.com/OpenRSI-Foundation/physics-commons/issues/6421) (D. Titov, Dec 24, 2026)  
**Status:** Partial result (conditional on single-phase positive-metric conserved-stress hypotheses (H1)–(H4); does **not** prove (H1)–(H4) or $M > 0$ unconditionally for continuum 4D $SU(2)$ Yang–Mills)  
**Verifier:** `python3 -I -B verify_certificate.py` — `ALL_CHECKS_PASSED` in `7ms` (pure Python 3 stdlib `fractions.Fraction`, zero floats, `-O` rejected with exit code 2, 6/6 negative controls)

---

## Quantitative Comparison Table vs #6421

| Result / Quantity | #6421 (Titov) | This Work (`ym-e2`) | Strict Improvement |
|---|---|---|---|
| **Three-correlator inequality** | Not proved (naive Cauchy–Schwarz gives $B^2 \le G P$) | **Theorem 1(1):** $B(a)^2 < \frac{3}{5} G(a) P_{\mathrm{sc}}(a) \le \frac{3}{5} G(a) P(a)$ | **40% sharper** than naive Cauchy–Schwarz; constant $3/5$ is **strictly sharp** |
| **Finite-$a$ upper bound on threshold $M$** | Asymptotic limit only: $M = \lim_{a\to\infty} G(a)/(a B(a))$ (Eq. (8)) | **Theorem 1(2):** $M < \frac{R}{2a} + \sqrt{\frac{R^2}{4a^2} + \frac{2R}{a^2}} < \frac{G(a)}{a B(a)} + \frac{2}{a}$ for **every** $a > 0$ | Turns purely asymptotic Eq. (8) into an **explicit finite-separation upper certificate** |
| **Local threshold criterion without mixed $B(a)$** | Requires mixed correlator $B(a) = -\langle T_{00}, \Theta \rangle_a$ | **Theorem 1(3):** $M \ge \limsup_{a\to\infty} \frac{1}{a}\sqrt{\frac{5 G(a)}{3 P(a)}}$ (exact when $P - P_{\mathrm{sc}} = o(P_{\mathrm{sc}})$) | **Eliminates mixed correlator $B$**; uses only diagonal positive $(G, P)$ |
| **Closed-form pointwise tail $G(u)/P(a)$** | Eq. (6): $\frac{72}{5(\lambda^2 - 1)^2(2\lambda^2 + 1)}$ ($\sim 7.2\,\lambda^{-6}$) | **Theorem 2(1):** $C_{\mathrm{CF}}(\lambda) = \frac{6/5}{\sum_{j=0}^4 c_j (e(\lambda-1)/(6-j))^{6-j}}$ ($\sim 1.1565\,\lambda^{-6}$) | **$3.695\times$** (as $\lambda \to 1^+$) to **$6.226\times$** (as $\lambda \to \infty$) sharper at **every** $\lambda > 1$ |
| **Unimprovable mass-shell tail $G(u)/P(a)$** | Not derived | **Theorem 2(2):** $C_{\mathrm{MS}}(\lambda) = \frac{3}{5\lambda}\sup_{x>0}\frac{x^2 K_1(\lambda x)}{K_3(x)}$, $\lim \lambda^6 C_{\mathrm{MS}}(\lambda) < \frac{985}{1000} < 1$ | **$7.346\times$** sharper asymptotically (exact $\approx 0.9801$ vs $7.2$; certified $> 7.309\times$) |
| **$B(a)$-based $O(u^{-4})$ tail bound** | Not derived | **Theorem 2(3):** explicit closed-form $O((u-a)^{-4}) B(a)$ bound, asymp. const $\frac{128}{3e^4} \approx 0.7815$ | New quantitative tail bound using $B(a)$ alone |
| **Normalized smeared bound $G_f(t)/G_f(0)$** | Eq. (7) using Eq. (6) | **Theorem 2(4):** replaces Eq. (6) by $C_{\mathrm{MS}}(u/a)$ and $C_{\mathrm{CF}}(u/a)$ | **$3.695\times$–$7.346\times$** sharper uniformly for all $u = t + 2\tau_* > a$ |
| **Test-only lower certificate for invisible shells** | Part I §4: $z - |k_0| \ge |A_f(|k_0|, k_0)| / \int \tau |f|$ (vanishes as $O(1/T)$ under time shift!) | **Theorem 3(1):** $z - |k_0| \ge \frac{1}{\bar\tau_+ - \tau_-^*}\log\frac{J_+}{J_-}$ (zero blind shells if $\bar\tau_+ \le \tau_-^*$) | **100% time-translation invariant**; dominates #6421 by $\ge 2(\tau_*/\Delta\tau) e^{|k_0|\tau_*}$ ($31\times$ to $>20{,}000\times$ in $s$) |
| **Reciprocal-mass sum for invisible shells** | Part I §6: qualitative $\sum 1/m < \infty$ | **Theorem 3(2):** explicit Blaschke upper bound on $\sum \frac{2b}{\sqrt{|k_0|^2+m^2}}$ and $\#(D \cap [0, d])$ | Quantitative, time-translation-invariant counting & sum certificate |
| **Low-mass spectral-weight & gap-enhanced tail** | Qualitative $\alpha((0,b]) < \infty$ only | **Theorem 4(1)–(2):** $\rho((0,\delta^2)) < \frac{9}{500}\delta^{-2} P(1/\delta)$ and exact exponential bound for $u \ge a + 6/\delta$ | Explicit finite-$a$ weight certificates & constant-free exponential tail when $M \ge \delta$ |

---

## Files in `/workspace/yang-mills/rmpr4/pc141/ym-e2/`

- `proof.md` — Complete, self-contained proof of Lemmas 2.1–2.3 and Theorems 1–4 with exact hypotheses and honest scope.
- `verify_certificate.py` — Pure Python 3 stdlib exact-rational (`fractions.Fraction`, zero floats) verifier with `-O` rejection and 6 adversarial negative controls.
- `check_output.txt` — Exact stdout of `python3 -I -B verify_certificate.py`.
- `RESULTS.md` — This summary and quantitative comparison table.
- `log.md` — Dated technical work log and hostile self-audit record.
