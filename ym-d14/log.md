# YM-D14 Active Work Log

- **Date:** Friday, Dec 25, 2026 (America/Chicago, UTC-6)
- **RMPR runtime:** `4.0.0-alpha.5` (manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project root:** `/workspace/yang-mills/rmpr4/pc141/ym-d14`

## Chronology
1. **11:00 AM CT — Startup & primary-source acquisition:**
   - Verified RMPR 4.0.0-alpha.5 runtime via `activate.py --runtime-info`, initialized and activated `/workspace/yang-mills/rmpr4/pc141/ym-d14`.
   - Checked existing Physics Commons issues for `YM-D14` and `YM-D16` via `gh issue list`; read accepted issue `#4870` in full to build on it without duplication.
   - Downloaded and extracted text from `november-4-assessment.pdf` (53 lines) and `october-november-existence-comparison.pdf` (827 lines) into `_scratch/`.
   - Shallow-fetched pinned deposit `yang-mills-group/OpenAI-YM-20261104` at commit `c1bb5a5566b2bad9d593980d470439f815895317` into `_scratch/OpenAI-YM-20261104`.
2. **Direct Lean & prose audit:**
   - Opened and verified exact declarations and line numbers in:
     - `lean/Comparators/Existence/{Challenge,Solution}.lean`
     - `lean/Comparators/Matching/{Challenge,Solution}.lean`
     - `lean/YangMills/Existence.lean`
     - `lean/YangMills/PerturbativeMatching.lean`
     - `lean/YangMills/PerturbativeMatching/OperatorProducts.lean`
     - `lean/YangMills/WilsonProof/{Construction,PublishedLattice}.lean`
     - `lean/YangMills/WilsonProof/NativeSupport/{WilsonSharpPhysicalTreeGeometryElection,WilsonExistence,MatchingSpec}.lean`
     - `lean/YangMills/{ShortDistance,FieldMeasurements,CutoffTrajectory,LatticeFields,CorrelationHierarchy,StressTensor,VacuumReconstruction,MaxwellReference}.lean`
     - `lean/YM/OPE/Short/Gap.lean` and `lean/YM/PhysMS/Frame/Phases.lean`
   - Documented two-tier transport (`MatchedRun.realizes` vs. `WilsonSharpPhysicalTreeGeometryElection.retained`) and 5 exact prose-vs-Lean scope gaps.
3. **Theorem derivations & exact-rational verification:**
   - Proved Theorems 1–4 in `proof.md` (graded `FrameBounds` zero-loss phase-difference transfer + explicit rational non-perturbative threshold + `KillsBelow` necessity; centered-trace OS Schur-complement equivalence + spectral-mass divergence; diagonal-flat joint Schwartz `E0'` midpoint cancellation + centering binomial stability; finite-output OPE cutoff compatibility + exact square-root-free `C_G` and `WilsonTrajectory` band).
   - Wrote standalone pure-stdlib exact-`Fraction` verifier `verify_certificate.py` (zero floats, zero `math`, refuses `-O` with exit code `2`).
   - Executed `python3 -I -B verify_certificate.py > check_output.txt` → `ALL_CHECKS_PASSED` (`14,562` positive checks + `8/8` negative controls, `757.755 ms`).
   - Verified `python3 -O -I -B verify_certificate.py` exits with code `2`.
4. **Deliverables finalized:** `proof.md`, `verify_certificate.py`, `check_output.txt`, `RESULTS.md`, `log.md`, `issue_draft.md`.
