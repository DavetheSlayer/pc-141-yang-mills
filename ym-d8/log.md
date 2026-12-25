# RMPR4 Research Log — PC-141 YM-D8

- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-d8/`
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest SHA-256: `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Source policy:** `literature_enabled`; `rmpr.public-strategies` available (17 cards); `theoremsearch` permitted/enabled (not probed); `learned_bank` unavailable (not written).

## Stage 1 — Issue Audit & Pinned Source Inspection
- Read `YM-D8` entry in `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
- Audited Physics Commons issues `#4998` (accepted), `#6848` (accepted), `#6433` (open/pending), and `#4220` (challenge, partly upheld); confirmed no newer YM-D8 issues posted today.
- Inspected pinned `YM/MS/City/Lines.lean` and `YM/MS/Landau.lean` (`c1bb5a5566b2bad9d593980d470439f815895317`), isolating the exact `City.L0` kernel $r^3 e^{-r^2 p^2}(p^2\delta_{ij} - p_i p_j)$ whose discrepancy with standard Schwinger proper time caused `#6433` to withdraw its raw-reference identification claim.

## Stage 2 — First-Principles Exact-Rational Derivation
- Proved exact finite-cutoff difference $G^{\mathrm{Schw}}_{ij} - G^{\mathrm{City}}_{ij} = \delta_{ij}(T e^{-Tp^2} - t_0 e^{-t_0 p^2})$, exact scale-by-scale transversality of `City.L0`, exact $D$-dim position-space equivalence at $(0,\infty)$, exact Mellin shift $s+1$, and exact $D$-dim free $\langle S(x) S(0)\rangle_{\mathrm{conn}}$ (Theorem 1).
- Derived the all-orders conservation + Callan–Symanzik master identity $\Theta(\ell,a) = -\beta(a)\partial_a R(\ell,a)$, 3-/4-loop trace coefficients, and 2-/3-loop scalar two-point ratio $s^8 G(s)/G(1)$ (catching and fixing the $52\beta_0\beta_1 L^2$ coefficient via exact formal power-series ODE integration) (Theorem 2).
- Derived exact $\beta_2^X, \beta_3^X$ transformation laws, exact Celmaster–Gonsalves $\Lambda$-ratio, and four exact multi-loop scheme invariants $I_1, I_2, I_3, J_3$ (Theorem 3).
- Computed first-principles $D$-dimensional $R_\xi$-gauge 1-loop gluon+ghost vacuum polarization, ghost self-energy, and ghost-gluon vertex by index-by-index rational tensor summation, proving Slavnov–Taylor transversality, Taylor's non-renormalization theorem, exact $\xi$-cancellation in $\beta_0 = \frac{11}{3} C_A$, and universal simple-group antisymmetric ghost-box color factorization (Theorem 4).

## Stage 3 — Exact-Rational Verification & Hostile Audit
- Built `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero `float`, zero `math.*`, refuses `-O` with exit code `2`).
- Ran `python3 -I -B verify_certificate.py`: `ALL_CHECKS_PASSED` (5 suites, 8/8 negative controls, `6.682s`), captured in `check_output.txt`.
- Verified `python3 -O -I -B verify_certificate.py` exits with code `2` and AST check confirms zero `float` / `math`.
- Audited all signs (including $\ln(\Lambda_X/\Lambda_{\overline{\mathrm{MS}}}) = -c_1/(2\beta_0)$ and `#6848` conventions) and stated open scope boundaries honestly in `proof.md` and `RESULTS.md`.
