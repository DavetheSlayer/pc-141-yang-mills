# YM-D10 Results Summary & Comparison vs Physics Commons #6358

**Target:** PC-141 block **YM-D10** (*4D scalar moment uniqueness on the chosen Wilson trajectory*)  
**Baseline:** Physics Commons [#6358](https://github.com/OpenRSI-Foundation/physics-commons/issues/6358) (Denis Titov, accepted 2026-12-25)  
**Verification:** `python3 -I -B verify_certificate.py` -> `ALL_CHECKS_PASSED` (pure Python 3 stdlib `fractions.Fraction`, zero floats, `-O` rejected with exit code 2, 8/8 negative controls)

## Quantitative Comparison Table vs #6358

| Quantity / Criterion | #6358 (Baseline) | This Work (YM-D10) | Improvement Factor / Advance |
|---|---|---|---|
| Purity-defect seed threshold $d_s$ | $d_s \le \frac{1}{676} \approx 0.00148$ | $d_s \le \frac{1}{50} = 0.02$ | **$13.52\times$ wider domain** |
| Doubling contraction $d_{2s}/d_s^2$ | $\le 338$ | $\le 42$ (wide) / $\le 33$ (on $\le 1/676$) | **$8.05\times$** (wide) / **$10.24\times$** ($\le 1/676$) |
| Infinite-volume pressure excess $G_s/d_s^2$ | $\le 687$ | $\le \frac{24}{5} = 4.8$ (wide) / $\le \frac{19}{5} = 3.8$ ($\le 1/676$) | **$143.1\times$** (wide) / **$180.8\times$** ($\le 1/676$) |
| General non-dyadic exponent $D/d_s^2$ ($a=2$) | $116{,}790$ | $\le 374$ (wide) / $\le 298$ ($\le 1/676$) | **$312.3\times$** (wide) / **$391.9\times$** ($\le 1/676$) |
| Dyadic volume exponent $D/d_s^2$ ($t=2^m s, a=2$) | $116{,}790$ | $\le \frac{48}{5} = 9.6$ (wide) / $\le \frac{38}{5} = 7.6$ ($\le 1/676$) | **$12{,}165\times$** (wide) / **$15{,}367\times$** ($\le 1/676$) |
| Linearization bound ($\Delta = |\mu_t W - \mu_s W|$) | $\frac{1}{8} e^D \sqrt{B(1-e^{-D})}$, $B \ge 1$ | $\frac{S}{2} e^{D/16} \sqrt{B_S(1-e^{-D/16})}$ (scale-homogeneous) | Strictly sharper $\forall D>0$; $e^{D/16}$ vs $e^D$; no floor of 1 |
| Leading $O(\sqrt{D})$ moment requirement | All 65,519 moments up to order 16 | Only 120 pair covariances $M_2^+$ (order 2) | **Pair-moment dominance**; $O(D^{2/3})$ when $M_2 \le 0$ |
| Action-response bound as $L_q \to \infty$ | $\mathcal{T}_{\mathrm{6358}} = \Omega(L_q^{(d-1)/2})$ (**diverges!**) | $\mathcal{T}_{\mathrm{loc}} = O(1)$ uniformly in $L_q$ | **Eliminates $\Omega(L_q^{3/2})$ area-law divergence in 4D** |
| Phase-spread zero test (9) characterization | Requires continuous phase readings & full support | Exact Pythagorean identity: $(a_\xi\text{ or }b_\xi\text{ const})$ & $c_\xi$ const | **Removes continuity & full-support hypotheses** |
| Zero-integral tests ($\int f = 0$ or $\int h = 0$) | $a=2$ replicas ($D = 2H$, $e^{M/8}$) | Single replica $a=1$ ($D = H$, $e^{M/16}$) | **Halves all exponents**; removes constant-bit obstruction |

## Honest Scope Statement

These results are sharp finite-regulator inequalities, localized action-response bounds, and phase-mixture characterizations. Just as in `#6358`, verifying the continuum-limit inputs along the chosen asymptotically free 4D $SU(2)$ Wilson trajectory of YM-D6 (vanishing $d_{N,p}$, uniform moment and localized-response control, or bounded $M$ with vanishing phase spread) and proving compatibility with the normalized stress trace in a selected component remain open.
