# RMPR 4.0.0-alpha.5 Research Log — YM-D16

- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-d16`
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest sha256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Date:** 2026-12-25 (America/Chicago)

## Chronological Log
1. **Startup & issue check:** Verified `rmpr4-alpha` runtime info (`4.0.0-alpha.5`), initialized `/workspace/yang-mills/rmpr4/pc141/ym-d16`, and queried Physics Commons issues for `YM-D16` (reviewed context from `#4870` and `#4220`).
2. **Primary source retrieval:** Downloaded `november-4-assessment.pdf` and `november-matching-assessment.pdf` (`yang-mills-group/submissions@923ac56b962c3981c9068f0b47ef47eb6ae3e9d7`), extracted text via `pdftotext`, and shallow-cloned `yang-mills-group/OpenAI-YM-20261104` at pinned commit `c1bb5a5566b2bad9d593980d470439f815895317` into `_scratch/` (uncommitted).
3. **Line-pinned Lean audit:** Inspected 20 Lean files directly (`Comparators/Matching/{Challenge,Solution}.lean`, `YangMills/PerturbativeMatching.lean`, `Reference.lean`, `Calibration.lean`, `Measurement.lean`, `Correlations.lean`, `OperatorProducts.lean`, `Asymptotics.lean`, `GraphCoefficients.lean`, `FormalConversion.lean`, `MSConversion.lean`, `MSFormalSeries.lean`, `MSPositionFrame.lean`, `MSPositionPrescription.lean`, `MSPositionLabels.lean`, `MSPositionCubic.lean`, `MSScalarReverse.lean`, `Geometry.lean`, `FreeFields.lean`, `MaxwellReference.lean`). Verified top-level quantifier order, `Subsingleton (Reference g)`, `MatchedRun.realizes`, commonness of `J_r` and `g_X(r)`, and four exact quantifier/scope subtleties.
4. **Theorem proofs & exact-rational verification:** Proved Theorems 1–4 in `proof.md` and implemented `verify_certificate.py` using `fractions.Fraction` only (zero floats in math/assertions, zero `math`, refuses `-O` with exit code `2`).
5. **Verification run:** `python3 -I -B verify_certificate.py > check_output.txt` exited `0` with `ALL_CHECKS_PASSED` in `1.1196s` (6/6 checks + 9/9 negative controls); `python3 -O -I -B verify_certificate.py` exited `2`.
6. **Deliverables finalized:** `proof.md`, `verify_certificate.py`, `check_output.txt`, `RESULTS.md`, `log.md`, `issue_draft.md`.
