# YM-E5 Results Summary & Quantitative Comparison vs #5218 and #6396

**Block:** PC-141 · Track E · `YM-E5` (*Full physical continuum gap for $SU(2)$ in 4D*)  
**Baselines:** Accepted submissions [#5218](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218) (G. I. Rubtsov, Dec 22, 2026) and [#6396](https://github.com/OpenRSI-Foundation/physics-commons/issues/6396) (D. Titov, Dec 24, 2026)  
**Status:** Partial result (conditional on the stress/Ward hypotheses of `#5218`, positive Laplace representation of `#6396`, or transfer-route scaling inputs of `YM-E1`/`E8`/`E9`/`E10`; does **not** prove an unconditional 4D $SU(2)$ continuum mass gap)  
**Verifier:** `python3 -I -B verify_certificate.py` — `ALL_CHECKS_PASSED` in `0.1667s` (pure Python 3 stdlib `fractions.Fraction`, zero floats, `-O` rejected with exit code `2`, `7/7` negative controls)

---

## Quantitative Comparison Table vs #5218 and #6396

| Result / Quantity | Baseline (`#5218` / `#6396`) | This Work (`ym-e5`) | Strict Improvement |
|---|---|---|---|
| **Two-component stress observable $Y(u) = 15 G_{12,12}(u) - G_{00,00}(u)$** | `#5218` Eq. (34): 3D momentum integral only | **Theorem 1(1):** Exact Bessel-shell identity $Y(u) = 15\pi\int M^6 g(Mu) e^M d\theta_2(M)$, $g(x) = \frac{K_1(x)}{x} + \frac{2K_2(x)}{x^2}$ | Exact closed-form radial integration |
| **Finite-time upper bound on $D_* \in [m, 2m]$** | `#5218` Eq. (35): $L_h(u) = -\frac{1}{h}\log\frac{Y(u+h)}{Y(u)} - \frac{3}{2h}\log\frac{u+h}{u}$ | **Theorem 1(3b–c):** Exact Bessel-shell UB $D_{\mathrm{Bes}}(u,h)$ + closed-form elementary UB $D_{\mathrm{elem}}(u,h)$ | Strictly sharper at **every** $u,h>0$; **exact (0% error)** on single-shell theories; **$87.2\times$** ($t=8$) to **$1.95\times 10^6\times$** ($t=16$) smaller error on `#5218`'s own `point_example.py` |
| **Finite-time spin-two positivity test** | `#5218`: $u^{3/2} Y(u)$ decreasing | **Theorem 1(3a):** $u^4 Y(u)$ strictly decreasing ($Y(u+h)/Y(u) < (u/(u+h))^4$) | Sharp power $4$ vs $3/2$ (rejects $u^{-3}$ decay) |
| **Chebyshev probe $Q_n(d)$ noise cost & denominator** | `#6396` Part 2 Eq. (3): exact data only, loose $4 e^{-4\sqrt{nh\eta}}$ | **Theorem 2(1):** Exact TV $A_n(d) = T_n(2e^{dh/n}+1)^2$ + finite-$n$ noisy bound with exact denom $T_n(2e^{h\eta/n}-1)^2$ | Exact non-asymptotic noisy certificate; strictly tighter denom ($1.068\times$ at $n=4, h\eta=1/2$) |
| **Efficiency of `#6396`'s Chebyshev probe vs optimal elliptic constant** | `#6396` Parts 2–3: unquantified gap between $Q_n(d)$ and $2\sqrt{bD/\mathcal{K}(a/b)}$ | **Theorem 2(2):** Exact ratio $\mathcal{R}_{\mathrm{Cheb}}(k) = \sqrt{\frac{(1-k)\mathcal{K}(k)}{2\log(1+\sqrt{2})}}$ ($0.9440$ at $k\to 0^+$, $<0.360$ at $k=0.9$) | Exact diagnosis of narrow-window degradation + certified AGM rational bounds on $\mathcal{K}(k)$ |
| **Explicit finite-$n$ probe on narrow windows $[a,b]$** | `#6396` Part 2: $Q_n(d)$ degrades as $\sqrt{1-a/b}$ | **Theorem 2(3):** Pure-rational $a$-aware orthogonal Blaschke probe $\tilde{f}_n$ with exact $L^2$ norm $\frac{1}{2v_n}$ | Strictly beats `#6396`'s $Q_n(d)$ on $[3,4], n=4$ ($\ge 2.5896$ vs $\le 2.4323$ with zero-grid Sobolev proof) |
| **Canonical free-scalar ambiguity class** | `#6396` `3-control.md`: existential IFT ambiguity on any finite set | **Theorem 3(1–2):** Universal confinement $6 \le G_{00,00}(t)/G_{12,12}(t) < 15/2$ for **all** canonical free-scalar mixtures | Exact 1-line exclusion of spin-$0$ ($B/S=15$) and large-$u$ spin-$2$ ($B/S\to 0$) spectra from `#6396`'s ambiguity class |
| **Transfer-route continuum-gap bridge (`E1+E8+E9+A7`)** | Neither `#5218` nor `#6396` addresses the transfer route | **Theorem 4:** Perturbed finite-time `YM-A7` with exact optimal time $t^*(\varepsilon)$ and `YM-E8`/`YM-E9` error budget | Quantitative bridge from lattice-to-continuum errors $(\eta_k, \varepsilon_k)$ to $\|E_{(0,m-\delta]}(H)\psi\|$ |

---

## Deliverable Files
- `/workspace/yang-mills/rmpr4/pc141/ym-e5/proof.md` — Complete self-contained proofs of Theorems 1–4.
- `/workspace/yang-mills/rmpr4/pc141/ym-e5/verify_certificate.py` — Pure Python 3 stdlib exact-rational verifier (`fractions.Fraction`, zero floats, `-O` rejected, 7/7 negative controls).
- `/workspace/yang-mills/rmpr4/pc141/ym-e5/check_output.txt` — Saved stdout of `python3 -I -B verify_certificate.py`.
- `/workspace/yang-mills/rmpr4/pc141/ym-e5/RESULTS.md` — This summary and quantitative comparison table.
- `/workspace/yang-mills/rmpr4/pc141/ym-e5/log.md` — Dated work log and RMPR 4.0.0-alpha.5 startup/audit receipt.
