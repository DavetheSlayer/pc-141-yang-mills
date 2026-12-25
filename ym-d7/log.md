# RMPR4 Work Log — PC-141 `YM-D7`

- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project directory:** `/workspace/yang-mills/rmpr4/pc141/ym-d7/`

## Chronology
1. **10:49 AM CT — Initialization & source check:** Checked existing Physics Commons issues for `YM-D7` via `gh issue list`; identified challenge `#4204` (partly upheld, updating `YM-D6`, `YM-D7`, `YM-D15`). Initialized `rmpr4-alpha` project in `/workspace/yang-mills/rmpr4/pc141/ym-d7/`.
2. **10:50 AM CT — Primary source inspection:**
   - Read `assessment-1.pdf` (extracted text): Theorems 5.1, 6.1, 7.1, 7.2, §§7.1–7.5, §9.4, §§10–11.
   - Verified `OpenAI-YM-20261028` commit `3456e5e75cf8d4cd558955a5c7638fba2d68f464` and inspected `ChallengeSpec.lean`, `Construction.lean`, `Solution.lean`, `TraceBridge.lean`, `ConcreteSU2.lean`, `YM/Spec/Closed.lean`, `YM/Euclid/Stress.lean`, `YM/Gauge/Colors.lean`, `YM/Gauge/Casimir.lean`, `YM/TraceExtension/Foundation/Constant.lean`, `YM/TraceExtension/Chart/Nectar.lean`, `YM/TraceExtension/Verse/Day.lean`, `YM/Pert/Asymptotics/RawAxis.lean`, `YM/PertExtension/Running.lean`, `YM/Pert/Position/Four.lean`, `YM/Pert/Parity/End.lean`, `YM/Nonperturbative/HeadlineSpec.lean`, and `YM/Independent/Core.lean`.
   - Fetched and read `hairer/humanise-yang-mills@bd402a7` `appendix-generalized-free-field.tex` (all 390 lines).
3. **10:54 AM CT — Proof derivation & self-audit:**
   - Derived Theorems 1, 2A, 2B, and 3.
   - During self-audit of Theorem 2B's integration-by-parts step, caught that cutting off $e^{-|z|E}$ leaves a cusp at $z=0$ and replaced it with the smooth Euclidean Källén–Lehmann cutoff $C_\Lambda(z) = \int_0^\Lambda d\sigma(s) \int \psi(k/\Lambda)\frac{e^{ik\cdot z}}{k^2+s}\frac{d^4k}{(2\pi)^4} \in C^\infty(\mathbb{R}^4)$, yielding a 100% elementary, gap-free proof with sharp contrast against the single-mass free scalar.
   - Verified exact Casimir values in the $-\frac{1}{m}\operatorname{Tr}$ convention ($C_{\mathfrak{su}(N)} = 2N^2$, $C_{\mathfrak{so}(N)} = N(N-2)$, $C_{\mathfrak{sp}(n)} = 4n(n+1)$) via explicit $\mathbb{Q}[i]$-matrix commutators without square roots.
4. **10:56 AM CT — Exact-rational verification:**
   - Wrote `verify_certificate.py` (`fractions.Fraction` ONLY, zero floats, zero `math`, refuses `-O` with exit code `2`).
   - Executed `python3 -I -B verify_certificate.py > check_output.txt`: `ALL_CHECKS_PASSED` (6 check suites, 6 classical simple matrix groups, `9/9` negative controls `NC1`–`NC9`).
   - Executed `python3 -O -I -B verify_certificate.py`: exited with code `2` as required.
5. **10:58 AM CT — Deliverables finalized:** Wrote `proof.md`, `RESULTS.md`, `log.md`, and `issue_draft.md`. Left `_scratch/` outside repo deliverables.
