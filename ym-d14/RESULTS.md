# YM-D14 Results Summary

**Block:** `YM-D14` (*November Wilson scaling construction and strengthened existence checks*)  
**Pinned sources audited:**
- `yang-mills-group/OpenAI-YM-20261104` @ `c1bb5a5566b2bad9d593980d470439f815895317`
- `november-4-assessment.pdf` (`yang-mills-group/submissions`, `main`)
- `october-november-existence-comparison.pdf` (`yang-mills-group/submissions` @ `923ac56b962c3981c9068f0b47ef47eb6ae3e9d7`)

## 1. Independent Lean & Prose Audit Findings
1. **Two-tier transport to the `YM-D16` matching run (`publishedRun`):**
   - The entire public November `Existence` specification (`Wilson.Construction.Realizes` / `Wilson.ContinuumLimit`) transports unconditionally to `publishedRun g simple` via the 3-line projection `YangMills.PerturbativeMatching.MatchedRun.realizes` (`lean/YangMills/PerturbativeMatching.lean:62-65`).
   - The group's independent checks (centered-trace OS, common OPE, retained-construction predicates) do not follow from abstract `MatchedRun` alone, but transport onto `publishedRun g simple` via `YM.Integration.WilsonSharpPhysicalTreeGeometryElection.retained` (`lean/YangMills/WilsonProof/NativeSupport/WilsonSharpPhysicalTreeGeometryElection.lean:14-32`), which exposes the exact native witness `(V.pupil.last, V.pupil.P)` with definitional hierarchy equality (`rfl`), confirming and extending `#4870`.
2. **Five exact prose-vs-Lean scope clarifications:**
   - Public `FixedFields.PhaseBound` (`2 r^{1-δ}`, `j=0`) vs. internal `YM/PhysMS/Frame/Phases.lean` (`r^{4-ε}`, `≤ a g(r)^N`), which explicitly excludes fixed macroscopic spectators.
   - Diagonal-flat joint Schwartz `E0'` growth lives in the group's external review bridge (`YMReview.November.PublicOS`), not inside `OpenAI-YM-20261104`'s public `ContinuumLimit`.
   - `WilsonTrajectory.bare` alone pins only the factor-of-4 asymptotic band `[b_0, 4 b_0]` for `β_{N,p}/log D_N`; the exact slope `2 b_0` requires `WilsonData.running`.
   - `TraceTest.excludes` rules out finite Wick profiles of homogeneous `Mode.kernel`s, not arbitrary generalized free fields.
   - `OPEExpansion` bounds each output cutoff separately; cross-cutoff compatibility requires an `O(|g(r)|^{N+1})` frame-inclusion defect.

## 2. New Self-Contained Theorems Proved (`proof.md`)
- **Theorem 1 (Sharp Quantitative Phase-Difference Transfer under `FrameBounds`):** Proves directly from public `KillsBelow`, `FrameBounds.forward`, `TableLaws.multilinear`, and the `Δ_gap = 4` engineering gap that moving-frame phase differences inherit the exact exponent `4 - η` with zero degree-dependent loss, gives an explicit purely algebraic rational threshold `r^3 ≤ a^2 (3c/(2N))^{2N}` for `r^3 < a g(r)^N`, and proves strict necessity of `KillsBelow` via a degree-drop `m ≥ 4` obstruction.
- **Theorem 2 (Centered-Trace OS Schur-Complement Equivalence & Spectral-Mass Divergence):** Proves `G^{(Θ)} = G^{(τ)} - |c_χ|^2 Ī I^T ⪰ 0 ⟺ M ⪰ 0` via exact Schur complement, proves that `TraceTest.shortDistance` forces `Θ ∉ ℂ 1` and `∫_0^∞ dρ_Θ(m^2) = ∞`, and separates centered-trace OS positivity from uncentered OS positivity via a constant-correlator countermodel.
- **Theorem 3 (Diagonal-Flat Joint Schwartz `E0'` Cancellation & Centering Stability):** Proves the exact midpoint Taylor bound `|x - x^*| = d_{\min}(x)/\sqrt{2}`, weight-shift inequality `1 + |x| ≤ 2(1 + |y|)` on `d_{\min}(x) ≤ 1`, complete `d_{\min}^{-qn}` cancellation at `m = qn`, and exact binomial stability `M' = M + M_0` under centering `τ ↦ τ - c 1`.
- **Theorem 4 (Finite-Output OPE Cutoff Compatibility & Exact `WilsonTrajectory` Envelope):** Proves exact `O(|g(r)|^{N+1})` frame-defect sufficiency/necessity for cross-cutoff OPE partial-sum agreement, certifies `C_{SU(N)} = 2N^2` (`N=2,3,4`) and `C_{SO(3)} = 3` in square-root-free exact `Fraction` arithmetic, and proves `D_N ≥ 3^N` and the exact `[b_0, 4 b_0]` bare-band theorem.

## 3. Verification Receipt
- `python3 -I -B verify_certificate.py > check_output.txt` → `ALL_CHECKS_PASSED` (`14,562` positive exact-rational checks + `8/8` negative controls `NC1`–`NC8`, runtime `757.755 ms`).
- `python3 -O -I -B verify_certificate.py` → exits with code `2`.

## 4. Caveats / What Remains Open
- Conventional all-orders Landau-gauge `MS-bar` operator/graph identification (`YM-D8`, `YM-D16`).
- Macroscopic-spectator phase independence, unique infinite-volume limit, vacuum uniqueness, and spectral mass gap.
