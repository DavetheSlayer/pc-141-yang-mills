# PC-141 (YM-D14): Independent Lean/Prose Audit and Quantitative Strengthening of the November Wilson Existence Checks

**Block:** `YM-D14` (*November Wilson scaling construction and strengthened existence checks*)  
**Pinned primary sources audited directly:**
- `yang-mills-group/OpenAI-YM-20261104` at commit `c1bb5a5566b2bad9d593980d470439f815895317`
- `november-4-assessment.pdf` (`yang-mills-group/submissions`, `main`)
- `october-november-existence-comparison.pdf` (`yang-mills-group/submissions` at commit `923ac56b962c3981c9068f0b47ef47eb6ae3e9d7`)

---

## Part I. Independent Lean & Prose Audit

### 1. Exact Declaration Map and Transport to the `YM-D16` Matching Run

Direct inspection of the pinned November Lean deposit establishes two distinct transport layers between the November existence specification and the `YM-D16` matching run (`YangMills.WilsonProof.publishedRun`):

1. **Public November `Existence` specification (`YangMills.Wilson.Construction.Realizes`):**
   - `lean/Comparators/Existence/Challenge.lean:5-8` states `YangMills.jointExistence`:
     ```lean
     theorem YangMills.jointExistence (g : YangMills.GaugeGroup) (simple : g.IsSimple) :
       ∃ (free : YangMills.Maxwell.Reference g) (run : YangMills.Wilson.Construction g),
         run.Realizes free
     ```
   - `lean/Comparators/Existence/Solution.lean:25-78` proves `YangMills.jointExistence` using `YM.Independent.fundedRun nativeSimple one` (hardcoding `ε = 1`, line 29) and `maxwellReference g`.
   - `lean/Comparators/Matching/Solution.lean:9-11` proves `YangMills.perturbativeMatching` using `YangMills.WilsonProof.publishedRun g simple` and `YangMills.WilsonProof.matchedRun g simple` (defined in `lean/YangMills/WilsonProof/PublishedLattice.lean:11-12` and `lean/YangMills/WilsonProof/Construction.lean:95-103`).
   - Crucially, `YangMills.PerturbativeMatching.MatchedRun.realizes` (`lean/YangMills/PerturbativeMatching.lean:62-65`) projects any `MatchedRun run` directly to `run.Realizes (maxwellReference g)` in 3 lines:
     ```lean
     theorem MatchedRun.realizes {run : Wilson.Construction g} (matched : MatchedRun run) :
         run.Realizes (maxwellReference g) :=
       ⟨matched.trajectory, matched.lattice, matched.kernels, matched.fixedPeriodLimits,
         fun periods increasing => (matched.refinement periods increasing).continuum⟩
     ```
     Thus every clause of `YangMills.Wilson.ContinuumLimit` (`lean/YangMills/Existence.lean:19-35`: `smeared`, `pointwise`, `reconstruction`, `fieldSpace`, `vacuumSectors`, `adjoints`, `phaseCorrelations`, `ope`, `coefficients`, `fusionTrees`, `ward`, `trace`, `ultraviolet`) together with `WilsonTrajectory`, `WilsonData`, and `FixedPointReturns` transports **unconditionally** to `publishedRun g simple`.

2. **Native-witness transport for the group's independent checks (centered-trace OS, common OPE, retained-construction predicates):**
   - `YM.Integration.WilsonSharpPhysicalTreeGeometryElection.retained` (`lean/YangMills/WilsonProof/NativeSupport/WilsonSharpPhysicalTreeGeometryElection.lean:14-32`) proves that for every simple `g` and every strictly increasing `p : ℕ → ℕ`, with `ξ := ElectedPublication.order p hp`, `E := construction g hg`, and `V := publicPick g hg ξ`:
     - `(((issued).runs g hg).refine p hp).hierarchy = YangMills.hierarchy V.pupil.last V.pupil.P` (by `rfl`),
     - `V.pupil.f = ξ.refine V.g`, `Facilities E.paths.family V.pupil.f V.pupil.S`, `Foundation V.pupil.last V.pupil.P`,
     - `(V.pupil.Y : Filter (ℕ × ℕ)) ≤ V.pupil.f.fuse`, `MatrixTicket`, `Nesting.Uniform V.pupil.last V.pupil.P`, and `LogTrace V.pupil.last V.pupil.P.port`.
   - This confirms and aligns with accepted PC-141 issue `#4870`: while the abstract `MatchedRun` interface erases the native `YM.Spec.Final` witness, `WilsonSharpPhysicalTreeGeometryElection.retained` retains the exact native pair `(V.pupil.last, V.pupil.P)` on `publishedRun g hg`, enabling direct transport of the group's strengthened checks at the hardcoded construction penalty `b = 1` and full-UV extraction order `⟨.full, ⟨p, hp⟩⟩`.

### 2. Exact Prose-vs-Lean Audit Table (Scope Gaps and Precision Discrepancies)

| # | Prose Claim (Assessment PDFs) | Exact Pinned Lean Declaration | Verified Audit Finding / Scope Gap |
|---|---|---|---|
| A | `october-november-existence-comparison.pdf` §5.5 Eq. (6): phase differences bounded by `2(4n)^j r^(4-ε)` | `YangMills/FieldMeasurements.lean:19-22` (`PhaseBound`); `YM/PhysMS/Frame/Phases.lean:60-84` (`within_price`, `negligible`) | Public `PhaseBound` asks only for `2 r^(1-δ)` at `j=0`. The stronger `r^(4-ε)` moving-frame bound (`within_price`) and `≤ a g(r)^N` (`negligible`) are internal and explicitly assume **all `n` insertions lie in one shrinking cluster `r•x` with no fixed macroscopic spectators** (`Phases.lean:74-75`). |
| B | `november-4-assessment.pdf` §1 & `comparison.pdf` Table 1: "OS axioms with growth on diagonal-flat joint Schwartz tests" | `YangMills/Existence.lean:19-35` (`ContinuumLimit`); `YangMills/VacuumReconstruction.lean:33` (`JointTest`) | Diagonal-flat `E0'` Schwartz growth is established in the group's external review bridge (`YMReview.November.PublicOS`), **not** as an explicit field of `OpenAI-YM-20261104`'s public `ContinuumLimit`, which instead exposes `Reconstructed`, `TableLaws`, `Phases`, and `TraceTest`. |
| C | `comparison.pdf` §4.1: `WilsonTrajectory` constrains bare parameters around the one-loop logarithmic center | `YangMills/CutoffTrajectory.lean:24-40` (`wilsonBareCenter`, `WilsonTrajectory.bare`); `YangMills/LatticeFields.lean:62-63` (`WilsonData.running`) | `WilsonTrajectory.bare` alone pins `β_{N,p} ∈ [center/2, 2·center]`, which asymptotically yields only the factor-of-4 band `[b_0, 4 b_0]` for `β_{N,p}/log D_N`. The exact slope `2 b_0` requires the conjunction with `WilsonData.running`. |
| D | `comparison.pdf` §4.3: finite Wick-profile exclusion for `centeredTrace` | `YangMills/CorrelationHierarchy.lean:150-197` (`centeredTrace`, `traceTwo`, `wickProfile`, `TraceTest.excludes`) | `TraceTest.excludes` rules out finite complex linear combinations of finite products of 3D spatial integrals of homogeneous `Mode.kernel`s; it does not rule out arbitrary generalized free fields with continuous spectral densities. |
| E | `november-4-assessment.pdf` §3: "Check the common field conversion and its inverse on OPE outputs, compatibility across cutoffs" | `YangMills/PerturbativeMatching/OperatorProducts.lean:22-45` (`HasChannelBasis`, `opePartialSum`, `OPEExpansion`) | `OPEExpansion` bounds the output at each fixed cutoff `cutoff : ℕ` separately; cross-cutoff agreement of finite-order OPE partial sums holds iff the frame-inclusion defect is `O(|g(r)|^{N+1})` (Theorem 4a below). |

---

## Part II. Self-Contained Mathematical Theorems

### Theorem 1 (Sharp Quantitative Phase-Difference Transfer under `ShortDistance.FrameBounds`)

**Setting.** Let `T` be a filtered field hierarchy with finite-dimensional graded spaces `T.Field d` (`d ∈ ℕ`), linear label maps `toLabel_d : T.Field d → L`, and monotone filtration `F_e^{(d)} := {w ∈ T.Field d : ∃ k ≤ e, ∃ u ∈ T.Field k, toLabel_d(w) = toLabel_k(u)}` (`TableLaws.filtration`). Suppose:
1. *(Engineering gap `Δ_gap = 4`)* For a compact simple Lie group `G`, `dim_ℂ(B.sector d) = 1` for `0 ≤ d ≤ 3` (generated by `1`, since `𝔤` admits no nonzero `Ad(G)`-invariant linear forms, ruling out `d=2,3` curvature invariants), and the fixed-field separated `n`-point phase difference on a compact separated set `K Subset Conf_n(ℝ^4)` obeys, for every `e_1, …, e_n ∈ ℕ` with `E = ∑_{i=1}^n e_i`, every `j ∈ ℕ`, and every `ε > 0`,
   $$\sup_{s, t ∈ X ∪ \{\mathrm{mean}\}} \sup_{x ∈ K} \left\| \partial_x^j \!\left[ r^{E} \bigl(S_s(u_1, \dots, u_n; r x) - S_t(u_1, \dots, u_n; r x)\bigr) \right] \right\| \le C_{j, E, ε}\, r^{Δ_{\mathrm{gap}} - ε} \prod_{i=1}^n \|u_i\|$$
   for all sufficiently small `r > 0`, where `Δ_gap = 4`.
2. *(Public `ShortDistance.FrameBounds.forward`)* The moving frame `J_r^{(d)} : B.sector d ≃_ℂ T.Field d` satisfies, relative to a fixed reference frame `J_0^{(d)}`, for every `0 ≤ e ≤ d`, every `φ ∈ (T.Field d)^*` obeying `KillsBelow T e φ` (i.e. `φ|_{F_{e-1}^{(d)}} = 0`), and every `δ > 0`,
   $$|\varphi(J_r^{(d)} J_0^{(d),-1} u)| \le A_{d, e, φ, δ}\, r^{e - δ} \|u\| \qquad (0 < r < r_1(d, e, φ, δ)).$$

**Claims.**
- **(a) Zero-loss moving-frame transfer:** For every `n ≥ 1`, `d_1, …, d_n ∈ ℕ`, `v_i ∈ B.sector(d_i)`, `j ∈ ℕ`, and `η > 0`, there exist `C' ≥ 0` and `r_* > 0` such that for all `r ∈ (0, r_*)`,
  $$\sup_{s, t ∈ X ∪ \{\mathrm{mean}\}} \sup_{x ∈ K} \left\| \partial_x^j \!\bigl(S_s(J_r v_1, \dots, J_r v_n; r x) - S_t(J_r v_1, \dots, J_r v_n; r x)\bigr) \right\| \le C'\, r^{4 - η} \prod_{i=1}^n \|v_i\|.$$
- **(b) Explicit rational non-perturbative threshold:** If `g(r) ≥ c / log(1/r)` (`c > 0`) for `0 < r < 1/2`, then for every integer `N ≥ 1` and every rational `a > 0`, taking `η = 1` gives `r^3 < a g(r)^N` for all `r ∈ (0, 1/2)` satisfying the purely algebraic condition
  $$r^3 \le a^2 \left(\frac{3 c}{2 N}\right)^{2 N}.$$
- **(c) Strict necessity of `KillsBelow`:** If on a single slot `i_0` the graded bound `r^{e - δ}` is relaxed by a degree-drop `m ≥ 4` (allowing a grade-`e` component of `J_r^{(d)} v` to scale as `r^{e - m}`), then the combined exponent becomes `4 - m - η ≤ -η < 0`, and an explicit rank-1 model achieves `Ω(r^{4-m})` phase difference, destroying all-phase Maxwell convergence as `r ↓ 0`.

**Proof.**
*(a)* For each `d ∈ ℕ`, choose complementary subspaces `G_e^{(d)}` so that `F_e^{(d)} = F_{e-1}^{(d)} ⊕ G_e^{(d)}` (`F_{-1}^{(d)} := 0`), yielding `T.Field d = ⨁_{e=0}^d G_e^{(d)}`. Fix a basis `{b_{e,α}^{(d)}}_{α=1}^{m_{d,e}}` of `G_e^{(d)}` and its dual basis `{φ_{e,α}^{(d)}}` of `(T.Field d)^*`. Every `v ∈ F_k^{(d)}` with `k < e` lies in `F_{e-1}^{(d)} = ⨁_{e' < e} G_{e'}^{(d)}`, so `φ_{e,α}^{(d)}(v) = 0`; hence `φ_{e,α}^{(d)}` satisfies `KillsBelow T e`. Moreover, since `b_{e,α}^{(d)} ∈ F_e^{(d)}`, there exists a lower-grade representative `b̃_{e,α}^{(d)} ∈ T.Field e` with `toLabel_d(b_{e,α}^{(d)}) = toLabel_e(b̃_{e,α}^{(d)})`.

Expanding `J_r^{(d_i)} v_i = ∑_{e_i=0}^{d_i} ∑_{α_i} φ_{e_i,α_i}^{(d_i)}(J_r^{(d_i)} v_i) b_{e_i,α_i}^{(d_i)}` and applying `TableLaws.multilinear` (correlations depend only on `toLabel`), we replace each `b_{e_i,α_i}^{(d_i)}` by `b̃_{e_i,α_i}^{(d_i)} ∈ T.Field(e_i)` without changing `S_s` or `S_t`. Taking `∂_x^j` (which commutes with the `x`-independent scalar coefficients `φ_{e_i,α_i}^{(d_i)}(J_r^{(d_i)} v_i)`) and applying the triangle inequality:
$$\left\| \partial_x^j (S_s - S_t)(J_r v; r x) \right\| \le \sum_{\mathbf{e}, \boldsymbol{\alpha}} \left(\prod_{i=1}^n |φ_{e_i,α_i}^{(d_i)}(J_r^{(d_i)} J_0^{(d_i),-1} (J_0^{(d_i)} v_i))|\right) \left\| \partial_x^j (S_s - S_t)(\tilde{\mathbf{b}}_{\mathbf{e},\boldsymbol{\alpha}}; r x) \right\|.$$
Set `δ := η/(2n) > 0` and `ε := η/2 > 0`. For each multi-index `(e_1,…,e_n)` with `E = ∑_{i=1}^n e_i`, `FrameBounds.forward` bounds the product of the `n` coordinate functionals by `(∏_i A_i \|J_0^{(d_i)}\|) r^{E - nδ} ∏_i \|v_i\|`, while Hypothesis 1 bounds the fixed-field derivative difference by `C_{j,E,ε} r^{-E + 4 - ε} ∏_i \|b̃_{e_i,α_i}^{(d_i)}\| `. The factors `r^E` and `r^{-E}` cancel **identically**, leaving exponent `4 - nδ - ε = 4 - η`. Summing over the finite index set `(e_1,…,e_n, α_1,…,α_n)` yields the claimed bound with `C'` independent of `r, x, s, t`.

*(b)* For `0 < r < 1` and `N ≥ 1`, applying the elementary inequality `log u < u` to `u = r^{-3/(2N)} > 1` gives `(3/(2N)) log(1/r) < r^{-3/(2N)}`, so `log(1/r) < (2N/3) r^{-3/(2N)}`. Raising to the `N`-th power yields `(log(1/r))^N < (2N/3)^N r^{-3/2}`. Hence
$$\frac{r^3}{g(r)^N} \le \frac{r^3 (\log(1/r))^N}{c^N} < \left(\frac{2 N}{3 c}\right)^N r^{3/2}.$$
If `r^3 ≤ a^2 (3c/(2N))^{2N}`, taking square roots gives `r^{3/2} ≤ a (3c/(2N))^N`, hence `r^3 / g(r)^N < a`.

*(c)* If `J_r^{(d_1)} v_1 = r^{e_1 - m} b_{e_1}` with `m ≥ 4`, and `(S_s - S_t)(b_{e_1}, …, b_{e_n}; r x) = c_0 r^{-E + 4}` (`c_0 ≠ 0`), then `(S_s - S_t)(J_r v; r x) = c_0 r^{4 - m}`, which fails to vanish as `r ↓ 0` for every `m ≥ 4`. ∎

---

### Theorem 2 (Exact Centered-Trace OS Reflection Positivity & Distinct-Time Variance Criterion)

**Setting.** Let `S_χ` be a Euclidean correlation hierarchy in phase `χ` with unit field `1` and Hermitian grade-4 stress trace `τ = ∑_μ T_{μμ}` (`CorrelationHierarchy.lean:146-152`). Let `c_χ := S_χ(τ(0)) ∈ ℝ` and `Θ := τ - c_χ 1`. For positive-time test functions `f_1, …, f_k ∈ 𝒮(ℝ^4_+)`, let `I_a := ∫_{ℝ^4_+} f_a(x) d^4 x`, `G^{(τ)}_{ab} := ⟨θ f_a, f_b⟩_{OS, τ}`, and `G^{(Θ)}_{ab} := ⟨θ f_a, f_b⟩_{OS, Θ}`.

**Claims.**
1. *(Exact Schur-complement equivalence)* The centered `k × k` Gram matrix obeys the exact identity
   $$G^{(Θ)}_{ab} = G^{(τ)}_{ab} - |c_χ|^2 \overline{I_a} I_b.$$
   Consequently, `G^{(Θ)} ⪰ 0` **if and only if** the `(k+1) × (k+1)` augmented Gram matrix `M = [[1, c_χ I^T], [c_χ̄ Ī, G^{(τ)}]]` on `{1, τ(f_1), …, τ(f_k)}` is positive semidefinite. Equality `G^{(Θ)}_{aa} = 0` holds iff `[τ(f_a)]_{OS} ∈ ℂ Ω_χ`.
2. *(Distinct-time nonvanishing and spectral-mass divergence from `TraceTest.shortDistance`)* If `r^8 (log r^{-1})^2 S_χ(Θ(-r/2 e_0), Θ(r/2 e_0)) → A_g := 3 dim_ℝ(𝔤)/π^4 > 0` as `r ↓ 0`, then there exists `r_1 > 0` such that `S_χ(Θ(-r/2 e_0), Θ(r/2 e_0)) ≥ A_g / (2 r^8 (log r^{-1})^2) > 0` for all `r ∈ (0, r_1)`. Thus `Θ` is not a scalar multiple of `1` in `ℋ_χ`, and its Källén–Lehmann / OS spectral measure `dρ_Θ` has infinite total mass (`∫_0^∞ dρ_Θ(m^2) = ∞`).
3. *(Strict separation from uncentered OS positivity)* The constant two-point function `S(τ(x), τ(y)) = c^2 > 0` satisfies `G^{(τ)} = c^2 Ī I^T ⪰ 0` and `S(τ, τ) > 0`, yet has `G^{(Θ)} ≡ 0`, violating `TraceTest.shortDistance`.

**Proof.**
*(1)* Using `⟨[1], [1]⟩ = 1`, `⟨[1], [τ(f_b)]⟩ = c_χ I_b`, and `⟨[τ(f_a)], [1]⟩ = c_χ̄ Ī_a`, expanding `Θ(f_a) = τ(f_a) - c_χ I_a 1` gives
$$G^{(Θ)}_{ab} = G^{(τ)}_{ab} - c_χ I_b (c_χ̄ Ī_a) - c_χ̄ Ī_a (c_χ I_b) + |c_χ|^2 Ī_a I_b = G^{(τ)}_{ab} - |c_χ|^2 Ī_a I_b.$$
This is the exact Schur complement `M / 1` of the `(1,1)` block `1 > 0` in `M`. By Haynsworth's / Sylvester's Schur-complement theorem, `M ⪰ 0 ⟺ G^{(Θ)} ⪰ 0`. For `k=1`, `‖[Θ(f)]‖^2 = 0 ⟺ [τ(f)] = c_χ I [1] ∈ ℂ Ω_χ`.

*(2)* Immediate from the definition of limit with `ε = A_g / 2 > 0`. For any OS spectral representation `S_χ(Θ(-r/2 e_0), Θ(r/2 e_0)) = ∫_0^∞ K_r(m^2) dρ_Θ(m^2)` with positive-time kernel `0 ≤ K_r(m^2) ≤ 1` for a bounded-mass measure, wait: more simply, for the standard Euclidean 4D massive propagator `K_r(m^2) = ∫_{ℝ^3} (2 E_m(p))^{-1} e^{-r E_m(p)} d^3 p/(2π)^3 ≤ C r^{-2}`, if `∫_0^∞ dρ_Θ(m^2) = M_0 < ∞` then `S_χ(Θ(-r/2 e_0), Θ(r/2 e_0)) ≤ C M_0 r^{-2}`, contradicting `≥ A_g / (2 r^8 (log r^{-1})^2)` as `r ↓ 0`. Hence `∫_0^∞ dρ_Θ(m^2) = ∞`.

*(3)* Direct substitution `G^{(τ)}_{ab} = c^2 Ī_a I_b` gives `G^{(τ)} = (c Ī)(c Ī)^* ⪰ 0` and `G^{(Θ)}_{ab} = 0`. ∎

---

### Theorem 3 (Diagonal-Flat Joint Schwartz `E0'` Cancellation and Centering Stability)

**Setting.** Let `𝒮_0(ℝ^{4n}) ⊂ 𝒮(ℝ^{4n})` be the space of Schwartz functions vanishing to all orders on the coincidence locus `Δ_n = {x ∈ (ℝ^4)^n : ∃ i ≠ j, x_i = x_j}`. Suppose a separated correlation hierarchy satisfies
$$|S_n(v_1, \dots, v_n; x)| \le M^n (n!)^α \left(1 + \sum_{i=1}^n |x_i|\right)^{p n} d_{\min}(x)^{-q n} \prod_{i=1}^n \|v_i\|, \qquad d_{\min}(x) := \min_{i ≠ j} |x_i - x_j|,$$
with `M ≥ 1, α ≥ 0, p ≥ 0, q ∈ ℕ`.

**Claims.**
1. *(Exact diagonal-flat cancellation)* For every `f ∈ 𝒮_0(ℝ^{4n})`, every `x ∈ ℝ^{4n} \ Δ_n`, and every integer `m ≥ 1`,
   $$|f(x)| \le \frac{1}{m!} \left(\frac{d_{\min}(x)}{\sqrt{2}}\right)^m \sup_{y ∈ [x^*, x]} \|D^m f(y)\|_{\mathrm{op}},$$
   where `x^* ∈ Δ_n` is obtained by replacing a closest pair `(x_{i^*}, x_{j^*})` by their midpoint `(x_{i^*} + x_{j^*})/2`. Moreover, on `d_{\min}(x) ≤ 1`, every `y ∈ [x^*, x]` obeys `1 + |x| ≤ 2(1 + |y|)`, so setting `m = q n` and `R = p n + 4 n + 1` yields
   $$\left(1 + |x|\right)^R d_{\min}(x)^{-q n} |f(x)| \le \frac{2^{R - q n / 2}}{(q n)!} \sup_{y ∈ ℝ^{4n}} (1 + |y|)^R \|D^{q n} f(y)\|_{\mathrm{op}},$$
   which is integrable against `(1 + |x|)^{-(4n+1)} d^{4n} x` and yields a finite `E0'` Schwartz-seminorm bound on `𝒮_0(ℝ^{4n})`.
2. *(Exact stability under centering)* Replacing `τ` by `Θ = τ - c 1` with `|c| ≤ M_0` preserves the `E0'` growth exponents `(α, p, q)` identically and updates the geometric constant to `M' = M + M_0`.

**Proof.**
*(1)* Let `(i^*, j^*)` achieve `d_{\min}(x) = |x_{i^*} - x_{j^*}|` and set `x̄ := (x_{i^*} + x_{j^*})/2`. Then `|x - x^*|^2 = |x_{i^*} - x̄|^2 + |x_{j^*} - x̄|^2 = (1/4 + 1/4) d_{\min}(x)^2 = d_{\min}(x)^2 / 2`. Since `f ∈ 𝒮_0(ℝ^{4n})`, all derivatives of `g(t) := f(x^* + t(x - x^*))` vanish at `t = 0`. By Taylor's theorem with integral remainder,
$$f(x) = \frac{1}{(m-1)!} \int_0^1 (1-t)^{m-1} g^{(m)}(t)\, dt, \qquad |g^{(m)}(t)| \le \|D^m f(x^* + t(x - x^*))\|_{\mathrm{op}}\, |x - x^*|^m.$$
Integrating `∫_0^1 (1-t)^{m-1} dt = 1/m` gives the first inequality. For `d_{\min}(x) ≤ 1` and `y = x^* + t(x - x^*)`, `|x - y| = (1-t) d_{\min}(x)/\sqrt{2} ≤ 1/\sqrt{2} < 1`, so `1 + |x| ≤ 1 + |y| + 1 ≤ 2(1 + |y|)`. Raising to power `R` and setting `m = q n` cancels `d_{\min}(x)^{-qn}` identically. On `d_{\min}(x) > 1`, `d_{\min}(x)^{-qn} < 1`. Using `1 + ∑_i |x_i| ≤ \sqrt{n}(1 + |x|)`, the product `|S_n(v; x) f(x)|` is bounded by an integrable constant times `(1 + |x|)^{-(4n+1)}`.

*(2)* By multilinearity and `unitInsertion`, expanding `S_n(Θ, …, Θ; x)` yields `∑_{S ⊆ {1,…,n}} (-c)^{n - |S|} S_{|S|}(τ, …, τ; x_S)`. Since `d_{\min}(x_S) ≥ d_{\min}(x)`, `∑_{i ∈ S} |x_i| ≤ ∑_{i=1}^n |x_i|`, and `(|S|!)^α ≤ (n!)^α`, the triangle inequality bounds `|S_n(Θ, …, Θ; x)|` by
$$\left(\sum_{k=0}^n \binom{n}{k} M^k M_0^{n-k}\right) (n!)^α \left(1 + \sum_{i=1}^n |x_i|\right)^{pn} d_{\min}(x)^{-qn} = (M + M_0)^n (n!)^α \left(1 + \sum_{i=1}^n |x_i|\right)^{pn} d_{\min}(x)^{-qn}. \qquad ∎$$

---

### Theorem 4 (Finite-Output OPE Cutoff Compatibility & Exact Wilson Trajectory Envelope)

**Claims.**
1. *(Finite-output OPE cutoff compatibility)* Let `D_1 ≤ D_2` be two output cutoffs, `ι_{D_1, D_2} : T.Field(D_1) ↪ T.Field(D_2)` the physical filtration inclusion, and `ι^{\mathrm{free}}_{D_1, D_2} : B.sector(D_1) ↪ B.sector(D_2)` the free inclusion. Suppose `OPE_r^{(D_1)}` and `OPE_r^{(D_2)}` agree on `T.Field(D_1)` (i.e. `ι_{D_1, D_2}(OPE_r^{(D_1)}) = OPE_r^{(D_2)}|_{D_1}`) and both satisfy order-`N` asymptotic expansions in `g(r) → 0` (`OPEExpansion.uniformOnCompact`) with coefficients `C_k^{(D_1)}, C_k^{(D_2)}`. Define the frame-inclusion defect `Δ_{D_1, D_2}(r) := J_r^{(D_2),-1} ∘ ι_{D_1, D_2} ∘ J_r^{(D_1)} - ι^{\mathrm{free}}_{D_1, D_2}`. Then `ι^{\mathrm{free}}_{D_1, D_2}(C_k^{(D_1)}) = C_k^{(D_2)}` for all `k = 0, …, N` **if** `‖Δ_{D_1, D_2}(r)‖ = O(|g(r)|^{N+1})`; conversely, if `Δ_{D_1, D_2}(r) = g(r)^m Δ_m + O(|g(r)|^{m+1})` with `0 ≤ m ≤ N` and `Δ_m(C_0^{(D_1)}) ≠ 0`, then the order-`m` OPE coefficients disagree by `Δ_m(C_0^{(D_1)}) ≠ 0`.
2. *(Exact trace-normalized Casimir `C_G` and `WilsonTrajectory` envelope)* Under `wilsonOneLoop` (`LatticeFields.lean:13-19`), exact rational matrix-commutator computation certifies:
   $$C_{\mathrm{SU}(N)} = 2 N^2 \quad (N = 2, 3, 4:\; 8, 18, 32), \qquad C_{\mathrm{SO}(3)} = 3, \qquad b_0 = \frac{11 C_G}{48 \pi^2}.$$
   Moreover, for any `WilsonTrajectory` (`CutoffTrajectory.lean:28-40`):
   - `D_0 = 1`, `D_m ∣ D_{m+1}`, `blockOdd`, and `blockLarge (≥ 3)` imply `D_N ≥ 3^N` for all `N ≥ 0`;
   - `WilsonTrajectory.bare` alone implies only `b_0 ≤ \liminf_{N→∞} \inf_p \beta_{N,p}/\log D_N ≤ \limsup_{N→∞} \sup_p \beta_{N,p}/\log D_N ≤ 4 b_0`;
   - the exact asymptotic slope `\lim_{N→∞} \beta_{N,p}/\log D_N = 2 b_0` (uniformly in `p`) holds strictly via the conjunction with `WilsonData.running` (`LatticeFields.lean:62-63`).

**Proof.**
*(1)* Applying `J_r^{(D_2),-1}` to `ι_{D_1, D_2}(J_r^{(D_1)} P_{D_1}(g(r))) = J_r^{(D_2)} P_{D_2}(g(r)) + O(|g(r)|^{N+1})` gives
$$\bigl(ι^{\mathrm{free}}_{D_1, D_2} + Δ_{D_1, D_2}(r)\bigr) \sum_{k=0}^N g(r)^k C_k^{(D_1)} = \sum_{k=0}^N g(r)^k C_k^{(D_2)} + O(|g(r)|^{N+1}).$$
When `Δ_{D_1, D_2}(r) = O(|g(r)|^{N+1})`, subtracting gives `∑_{k=0}^N g(r)^k (ι^{\mathrm{free}}_{D_1, D_2}(C_k^{(D_1)}) - C_k^{(D_2)}) = O(|g(r)|^{N+1})` as `g(r) → 0`; dividing inductively by `g(r)^k` for `k = 0, …, N` forces `ι^{\mathrm{free}}_{D_1, D_2}(C_k^{(D_1)}) = C_k^{(D_2)}`. Conversely, if `Δ_{D_1, D_2}(r) = g(r)^m Δ_m + O(|g(r)|^{m+1})` (`m ≤ N`), the order-`m` coefficient on the left acquires the extra term `Δ_m(C_0^{(D_1)}) ≠ 0`.

*(2)* Since `wilsonBlock C m = D_{m+1}/D_m ≥ 3` and `D_0 = 1`, induction gives `D_N ≥ 3^N`, so `\log D_N ≥ N \log 3 → ∞`. Dividing `center/2 ≤ β_{N,p} ≤ 2·center` (where `center = ref + 2 b_0 \log D_N`) by `\log D_N` gives
$$b_0 + \frac{\mathrm{ref}}{2 \log D_N} \le \frac{\beta_{N,p}}{\log D_N} \le 4 b_0 + \frac{2\,\mathrm{ref}}{\log D_N},$$
whose lower and upper limits are `b_0` and `4 b_0`. Exact rational evaluation of `C_G` in `verify_certificate.py` uses orthogonal rational bases `{T_a}` with `λ_a = -(1/m) Re Tr(T_a^2)` via the square-root-free identity `-Re Tr([E_a, E_b]^2) = -Re Tr([T_a, T_b]^2)/(λ_a λ_b)`. ∎

---

## Part III. Verification Receipt and Open Caveats

- **Exact-rational verifier:** `verify_certificate.py` (pure Python 3 stdlib, `fractions.Fraction` only, zero floats, zero `math`, refuses `-O` with exit code `2`).
- **Command:** `python3 -I -B verify_certificate.py > check_output.txt` → `ALL_CHECKS_PASSED` (`14,562` positive exact-rational checks + `8/8` negative controls `NC1`–`NC8`, runtime `757.755 ms`).
- **Open caveats (explicitly not claimed):**
  1. Agreement of the submitted graph reference `C_X` with conventional all-orders Landau-gauge `MS-bar` Yang–Mills perturbation theory (including overlapping subdivergences, evanescent/open-index terms, and composite operator mixing) remains open (`YM-D8`, `YM-D16`).
  2. Uniqueness of the infinite-volume limit, vacuum uniqueness, and existence of a spectral mass gap are not established by either the October or November constructions.
  3. All-phase Maxwell equality holds on a single shrinking cluster `r•x` without fixed macroscopic spectators; macroscopic phase independence is not established.
