# PC-141 YM-E7 — RMPR 4.0.0-alpha.5 Research & Audit Log

**Project:** `/workspace/yang-mills/rmpr4/pc141/ym-e7/`  
**Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest sha256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)  
**Date:** 2026-12-25 (UTC-6)

---

## 1. Initialization & Literature Inspection

- Checked `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json` for `YM-E7` and queried `OpenRSI-Foundation/physics-commons` for `YM-E7` issues. Found accepted solution `#6471` (D. Titov, *Electric flux reduction, a 27-level alternative on SU(3) cubes and tests for local decay*) and no newer solution issues.
- Fetched and inspected all 8 pinned markdown sections of `#6471` (`proof.md`, `1-sectors.md` through `7-ratios.md`) as well as our certified `YM-E1` and `YM-C11` summaries.
- Initialized `rmpr4-alpha` `4.0.0-alpha.5` project in `/workspace/yang-mills/rmpr4/pc141/ym-e7/` (`source_policy: literature_enabled`, `theoremsearch: STANDING_POLICY_ACTIVE`, no writes to `/tmp` or `/workspace/rmpr/learned-bank`).

## 2. Derivation & Dead-End Pruning

- **Theorem 1 (Charge reduction):**
  - *Dead end pruned:* Tested truncated-phase product $\widetilde{\psi}_\alpha(z_1, z_2)$ and harmonic-mean product $H(z_1, z_2) = \frac{2 z_1 z_2}{|z_1|+|z_2|}$. Found $\widetilde{\psi}_\alpha$ gives $4/(1-\sqrt{K})^2$ which beats `#6471` for $t \ge 1/5$ but loses at $t = 1/16$ ($9.66$ vs $8.00$), while $H$ has Lipschitz constant $2$ (not $1$).
  - *Winning route:* Proved exact sharp norm bound $\|W(f_1, f_2)\|_2^2 \ge 1 - 2\sqrt{t(1-t)}$ (attained on 2-point uniform witness), exact threshold-free quadratic inversion $D_* \ge \min(g, g\Phi^{-1}(u)) > g(\sqrt{u^2+u}-u)^2$, exact prime-optimized reduced multiplier $s_*(B) \le \lfloor r/2 \rfloor$ (saving $4\times$–$9\times$ in $s^2$), and subtraction-free rectangular bound (saving $32\times$–$72\times$).
- **Theorem 2 (Equivariant partitions & return slabs):**
  - *Winning route:* Separated radial and angular errors via $\sin(\phi/2) \le \sin(\frac{\pi}{2p})\sin(\frac{p\phi}{2})$, replacing `#6471`'s $2p^2$ by $K_p = 2\cos^2(\frac{\pi}{2p}) + 2p^2\sin^2(\frac{\pi}{2p}) < 2 + \frac{\pi^2}{2} < 7$ ($K_2 = 5$, $K_3 = 6$). Upgraded $c_p$ from $\Theta(p^{-4})$ to $\Theta(p^{-2})$. Added representation-aware oscillation $A_*(G,\rho) = 6 b M_\rho V$ and exact $4\times$-sharper neutral purity deficit $\frac{2 e^{-\gamma J}}{(1 + e^{-\gamma J})^2}$.
- **Theorem 3 (Low-band classification):**
  - *Hostile check passed:* Verified that `#6471`'s $g/9$ spectral cutoff is sharp (attained on uniform $S^3 \subset \mathbb{C}^2$), so did not waste effort trying to beat $g/9$.
  - *Winning route:* Propagated $K_3 = 6$ and the factor-of-$2$ sharper $\int(1-|f_i|^2)_+ \le \sqrt{2r_*}$ bound to $SU(3)/E_6$ ($484 r_* \to 268 r_*$, $r_* \le 1/1024 \to 1/324$), and proved the complete 2/4/8-level trichotomy + sharp $\mathbb{F}_2^3$ Krawtchouk triangle for $Z(G) = \mathbb{Z}_2$ ($Spin(2N+1), Sp(N), E_7$).
- **Theorem 4 (Quotient local decay & adjacent ratios):**
  - *Bug caught by exact verifier and fixed:* Initial draft claimed $\ell - \log\ell \ge \frac{13}{20}\ell$ for $\ell \ge 2$ based on checking $\ell = 2$ ($1 - \frac{\log 2}{2} \approx 0.6534 > 0.65$). During exact rational verification, we checked the global minimum of $1 - \frac{\log\ell}{\ell}$ on $[2, \infty)$ and found it occurs at $\ell = e$, where $1 - 1/e \approx 0.6321 < 13/20$! Replaced with the exact global minimum $1 - 1/e$, which simplifies the coefficient cleanly to $\frac{1}{e-1} < \frac{59}{100}$ (exact rational check $100 < 59(e - 1)$) and added the failed $13/20$ claim as Negative Control NC7.

## 3. Hostile Self-Audit Checklist

- [x] Every hypothesis and normalization convention (`YM-A1`, `YM-D15`, `#6471`) explicitly stated; no hidden smallness assumptions.
- [x] All constants verified in exact rational `fractions.Fraction` arithmetic with zero floats (`grep "float(" verify_certificate.py` empty).
- [x] `python3 -I -B verify_certificate.py` exits `0` (`ALL_CHECKS_PASSED in 4.4051s`, 8/8 negative controls triggered).
- [x] `python3 -O -I -B verify_certificate.py` exits `2` (refuses `-O`).
- [x] Scope honesty: explicitly states partial result; no unconditional uniform physical-scale transfer bound or Millennium mass gap claimed.
