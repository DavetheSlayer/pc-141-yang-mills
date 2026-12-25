# PC-141 `YM-D7`: Independent Witness Audit and Human-Checkable Obstruction & Cancellation Theorems

**Target block:** `YM-D7` (*4D Wightman theory from subsequential Wilson limits*, Physics Commons `PC-000141`).
**Primary sources audited directly:**
- Technical assessment: `yang-mills-group/YM/docs/assessment-1.pdf` (Nov 10, 2026 release companion; Theorems 5.1, 6.1, 7.1, 7.2, §§7.1–7.5, §9.4, §§10–11).
- Pinned Lean deposit: `yang-mills-group/OpenAI-YM-20261028` at commit `3456e5e75cf8d4cd558955a5c7638fba2d68f464`.
- Generalized free field appendix: `hairer/humanise-yang-mills` at commit `bd402a7abc4d2fe6d06bf379084ac6e603f073f5`, `manuscript/HumanizeYM_v3/chapters/appendix-generalized-free-field.tex`.
- Physics Commons challenge record: `OpenRSI-Foundation/physics-commons#4204` (partly upheld; updated `YM-D6`, `YM-D7`, `YM-D15`).

---

## Part I. Exact Independent Witness Audit (`OpenAI-YM-20261028@3456e5e`)

We trace the exact Lean declarations connecting the Wilson lattice family to the reconstructed Wightman theories, the stress-tensor Ward identity `(a)`, the trace-anomaly short-distance law `(b)`, the running-coupling asymptotics `(c)`, and the exact boundary between the weaker public proposition `YangMills.JointExistence` and the stronger release theorem `YangMills.constructed`.

### 1.1 Field-labelling quotient, phase decomposition, and reconstruction
- **Public comparator target (`ChallengeSpec.lean:24-190`, `Solution.lean:1-13`):**
  `YangMills.JointExistence` (`ChallengeSpec.lean:186-188`) quantifies over every closed matrix subgroup `g : GaugeGroup` with `g.IsSimple` and asks for a single `WilsonFamily g` satisfying `WilsonRegularity C` (`ChallengeSpec.lean:11-22`: running bare coupling with positive slope, continuity, gauge invariance, and fixed finite lattice stencil) such that for every strictly increasing volume sequence `p`, there exist a refinement `q` and a `Hierarchy C` satisfying `T.Properties (p ∘ q)` (`ChallengeSpec.lean:178-182`): `wilson`, `reconstruction`, `ope`, and `nonfree`.
  In `ChallengeSpec.lean:121-145`, `Hierarchy.Reconstructed` reconstructs a Wightman theory **only in the single selected character** `T.selected` (`root` and `boundary` reference `some T.selected` only), while `mixture` (`ChallengeSpec.lean:136-137`) ties only the phase average `∫ i, T.correlation (some i) a x ∂T.phaseMeasure = T.correlation none a x` to the Wilson limit.
- **Stronger release witness (`Construction.lean:16-41`, `YM/Spec/Closed.lean:20-92`, `YM/Nonperturbative/HeadlineSpec.lean:65-115`):**
  `YangMills.constructed` (`Construction.lean:16-30`) produces one calibrated Wilson family `C : YM.Family g.core` (`C.Makes`, `Spec.Calibrated C`), one extraction table `S : Table C.book`, one `F : Spec.Final C (p.refine q) S`, one `L : EveryPhase.Almanac F`, one OPE reader `Q`, one contact device `M`, and one scaling `X`, on which:
  1. `Spec.Locals` (`YM/Spec/Closed.lean:33-42`) fixes the filtered field quotients, inclusions, derivatives, `O(4)` rotations, Maxwell rank comparison, and the stress tensor `X.energy : Stress S` (`Conserved`, `Tensorial`, `StressLaws`).
  2. `Headline.Reconstruction F L` (`YM/Nonperturbative/HeadlineSpec.lean:77-83`) proves `WightmanAxioms` **for every character** `i : F.α.space.X` (`characters (i)`), not only `selected`, and `Construction.lean:25` exposes `∀ i, (view (L.actors i)).Axioms`.
  3. `YM/Independent/Core.lean:17-37` bundles `EveryPhase.Completed F L`, `ManuscriptTraceTests.Tests F hG`, `OPE.Foundation F Q`, and joint bounded-total-variation OPE estimates on the same `(C, F, L, Q)`.

### 1.2 Stress-tensor translation and rotation Ward identity `(a)`
- **Lean witness:** `YM/Euclid/Stress.lean:57-105`.
  A stress tensor `J : Stress S := Axis → Axis → S.Field 4` satisfies:
  - `Conserved` (`lines 59-62`): `J a b = J b a`, real under field conjugation `S.conj H 4 (J a b) = J a b`, and divergence-free `∑ a : Axis, P.deriv 4 a (J a b) = 0` in `S.Field 5`.
  - `Tensorial` (`lines 64-66`): rank-2 `O(4)` transformation law `R.act 4 K (J a b) = ∑ i j, (K i a * K j b) • J i j`.
  - `Window x χ` (`lines 72-73`): `χ ∈ C_c^∞(ℝ^4)`, `χ ≡ 1` on a neighborhood of `x 0`, and `x i.succ ∉ tsupport χ` for all spectators `i : Fin n`.
  - `StressLaws.translation` (`lines 80-81, 90-94`):
    $$-\sum_{\mu=0}^3 \int_{\mathbb{R}^4} \partial_\mu \chi(y)\, S^T_{T_{\mu\nu}, B, q}(y, x_0, x_1, \dots, x_n)\,dy = S^T_{\partial_\nu B, q}(x_0, x_1, \dots, x_n),$$
    matching `assessment-1.pdf` Eq. (13) (p. 10). As noted in the source comment (`YM/Euclid/Stress.lean:88-89`), this is evaluated on `Conf_{n+1}` and avoids coincidences because `∂χ` vanishes near every `x_k`; it does not constrain contact terms at `y = x_0`.

### 1.3 Trace-anomaly short-distance asymptotic `(b)`
- **Lean witness:** `ChallengeSpec.lean:148-177`, `TraceBridge.lean:20-38`, `YM/TraceExtension/Foundation/Constant.lean:10-55`, `YM/TraceExtension/Chart/Nectar.lean:60-63`, `YM/TraceExtension/Verse/Day.lean:41-68`, `YM/Nonperturbative/HeadlineSpec.lean:86-115`.
  - In `YM/Gauge/Colors.lean:7, 62, 180-184` and `YM/Gauge/Casimir.lean:141-174`, the Lie algebra `G.Alg ⊂ M_m(ℂ)` carries the physical inner product
    $$\langle X, Y\rangle_{\mathrm{phys}} = \frac{1}{m}\operatorname{Re}\operatorname{Tr}(X Y^*) = -\frac{1}{m}\operatorname{Re}\operatorname{Tr}(XY),$$
    and the adjoint Casimir is `G.casimir = -(1/d_g) ∑_i Tr(ad(b_i)^2) > 0` for any `⟨·,·⟩_phys`-orthonormal basis `{b_i}`.
  - `YM/TraceExtension/Chart/Nectar.lean:60-63` defines `b0 G := 11 * G.casimir / (48 * π^2)`, proves `beta_eq : G.slopeConstant = 2 * b0 G`, and proves `force_b : d2 G = -b0 G / 2`.
  - `YM/TraceExtension/Foundation/Constant.lean:24, 38-55` proves `curl_squares = 24 * (scaleP x)^2` and `wick_norm`: the free Maxwell curvature-squared two-point function is `3 * d_g / (π^4 |x|^8)`.
  - `YM/TraceExtension/Verse/Day.lean:41` defines `award G := 12 * (d2 G^2 / b0 G^2) * G.lieDim / π^4`, and `TraceBridge.lean:20-32` (`award_eq`) cancels `b0 G` (using `casimir_pos`) to obtain `3 * dim_ℝ(g) / π^4`.
  - `Headline.TraceExclusions` (`YM/Nonperturbative/HeadlineSpec.lean:86-115`) identifies `Θ` with the centered stress trace `∑_μ T_{μμ} - ⟨∑_μ T_{μμ}⟩_{ξ_*} 1`, proves `r^8 log^2(1/r) S^{ξ_*}_{Θ,Θ}(-re_0/2, re_0/2) → 3 dim_ℝ(g)/π^4`, and excludes finite linear combinations of products of mass-shell kernels `K_{m,k,h}` (`wick`, `maxwell`, `invariant`).

### 1.4 Running-coupling asymptotic `(c)`
- **Lean witness:** `YM/Pert/Asymptotics/RawAxis.lean:13-48`, `YM/PertExtension/Running.lean:21-173`, `YM/Pert/Position/Four.lean:26-62`, `YM/Pert/Parity/End.lean:22-27`.
  - `YM/Pert/Asymptotics/RawAxis.lean:36` (`comparison`) proves `regulatorRun C (N i) (k i) i * sqrt(log(a_i^{-1})) → (sqrt(2 b0 G))^{-1}`, i.e., `g_W^2 log(1/a) → 1/(2 b_0)`.
  - `YM/PertExtension/Running.lean:130-169` constructs the ordered-limit RG ledger coupling `gLedger C B μ := (sqrt(B (choose C μ)))^{-1}`, proves positivity (`ledger_positive`), proves `gLedger(μ) * (2 b_0 log μ)^{1/2} → 1` (`ratio`), and proves asymptotic freedom `gLedger(μ) → 0` (`vanishes`).
  - `YM/Pert/Position/Four.lean:45-62` (`FourMeters`, `normalized_four`) and `YM/Pert/Parity/End.lean:24` (`parityEndpoint`) establish the horizon-4 position-space calibration on the same scaling sequence. As explicitly flagged in the source headers (`RawAxis.lean:4`, `Running.lean:6-9`, `Four.lean:3-4`), these results prove the leading-log running law and leading position match, **not** all-order perturbative agreement or identification of the finite scheme constant relative to `\overline{\mathrm{MS}}`.

### 1.5 Exact boundary with the generalized free field (`humanise-yang-mills@bd402a7`)
In `appendix-generalized-free-field.tex:195-389`, a single generalized free scalar `φ` with spectral measure
$$d\rho_\phi(p) = \mathbf{1}_{\overline{V}_+}(p)\,\frac{(p^2)^2}{\log^2(e+p^2)}\,d^3\mathbf{p}\,dE$$
satisfies `YangMills.JointExistence` using **link-independent** constant lattice insertions `I_{N,p}(A,y;U) = m(A)` (equal to `1` if `A=(0,0)`, `0` otherwise) and a two-phase space `Ξ = {+, -}` with uniform measure `ν({+}) = ν({-}) = 1/2`, `S^+ = S^{\mathrm{GFF}}`, `S = M`, `S^- = 2M - S^+`, and `Θ = λφ` with `λ^2 = d_{\mathfrak{g}}/(128\pi^5)`. As Theorems 2A and 2B below prove rigorously, this construction fails `YM-D7`'s stronger acceptance target (`YangMills.constructed`) on **two independent, unfixable structural grounds**: every-phase OS reflection positivity and the stress-tensor translation Ward identity `(a)`.

---

## Part II. New Self-Contained Human-Checkable Theorems

### Theorem 1 (Exact $b_0$-Cancellation, Free-Maxwell Wick Amplitude, and Embedding-Invariance of $\mathcal{A}_G$)

Let $G \subset U(m)$ be a closed matrix subgroup with simple nonabelian real Lie algebra $\mathfrak{g} \subset \mathfrak{u}(m)$ of real dimension $d_{\mathfrak{g}} = \dim_{\mathbb{R}}\mathfrak{g}$, equipped with the physical inner product $\langle X, Y\rangle_{\mathrm{phys}} = -\frac{1}{m}\operatorname{Re}\operatorname{Tr}(XY)$ (`YM/Gauge/Colors.lean:7,62`). Let $C_{\mathfrak{g}} > 0$ be the adjoint Casimir (`YM/Gauge/Casimir.lean:141-174`), $b_0(G) = \frac{11 C_{\mathfrak{g}}}{48\pi^2}$, $\sigma_G = 2b_0(G)$, and $d_2(G) = -\frac{b_0(G)}{2}$.

1. **(Conformal-inversion Wick identity):** For every $x \in \mathbb{R}^4 \setminus \{0\}$, let $I_{\mu\nu}(x) := \delta_{\mu\nu} - \frac{2 x_\mu x_\nu}{|x|^2}$. Then $I(x) \in O(4)$ ($I(x)^T I(x) = I_4$), and
   $$\sum_{\mu,\nu,\rho,\sigma=0}^3 \bigl(I_{\mu\rho}(x) I_{\nu\sigma}(x) - I_{\mu\sigma}(x) I_{\nu\rho}(x)\bigr)^2 = 24.$$
   Consequently, for $d_{\mathfrak{g}}$ independent free 4D Euclidean Maxwell fields with curvature two-point function $G^{ab}_{\mu\nu,\rho\sigma}(x) = \frac{\delta^{ab}}{\pi^2 |x|^4}(I_{\mu\rho}I_{\nu\sigma} - I_{\mu\sigma}I_{\nu\rho})$, the Wick-ordered curvature-squared scalar $\mathcal{O}_4(x) := \frac{1}{4}\sum_{a=1}^{d_{\mathfrak{g}}}\sum_{\mu,\nu=0}^3 :(F^a_{\mu\nu}(x))^2:$ has exact two-point function
   $$\langle \mathcal{O}_4(x)\,\mathcal{O}_4(0)\rangle_{\mathrm{free}} = \frac{3 d_{\mathfrak{g}}}{\pi^4 |x|^8}.$$
2. **(Exact $b_0$-cancellation and embedding-invariance):** Under the RG trace-anomaly scaling $\Theta_{\mathrm{zoom}}(r) \sim \frac{4 d_2(G)}{\sigma_G \log(1/r)} \mathcal{O}_4$, the leading amplitude of $r^8 \log^2(1/r)\, S^{\xi_*}_{\Theta,\Theta}(-re_0/2, re_0/2)$ is
   $$\mathcal{A}_G = \left(\frac{4 d_2(G)}{\sigma_G}\right)^2 \frac{3 d_{\mathfrak{g}}}{\pi^4} = 12\,\frac{d_2(G)^2}{b_0(G)^2}\,\frac{d_{\mathfrak{g}}}{\pi^4} = \frac{3 d_{\mathfrak{g}}}{\pi^4}.$$
   In particular, while $C_{\mathfrak{g}}$ and $b_0(G)$ **depend on the defining matrix embedding** $G \subset U(m)$ via the trace normalization $-\frac{1}{m}\operatorname{Tr}$:
   - $SU(N) \subset U(N)$ ($m=N$, $d_{\mathfrak{g}} = N^2-1$): $C_{\mathfrak{su}(N)} = 2N^2$, $\pi^2 b_0 = \frac{11 N^2}{24}$;
   - $SO(N) \subset U(N)$ ($m=N$, $d_{\mathfrak{g}} = \frac{N(N-1)}{2}$, $N \ge 3, N \neq 4$): $C_{\mathfrak{so}(N)} = N(N-2)$, $\pi^2 b_0 = \frac{11 N(N-2)}{48}$;
   - $Sp(n) \subset U(2n)$ ($m=2n$, $d_{\mathfrak{g}} = n(2n+1)$): $C_{\mathfrak{sp}(n)} = 4n(n+1)$, $\pi^2 b_0 = \frac{11 n(n+1)}{12}$;
   the trace-anomaly amplitude $\mathcal{A}_G = \frac{3 d_{\mathfrak{g}}}{\pi^4}$ is **strictly independent of the embedding** $G \subset U(m)$ (for instance, $SU(2) \subset U(2)$ and $SO(3) \subset U(3)$ have $b_0(SU(2))/b_0(SO(3)) = 8/3$ yet identical $\mathcal{A}_G = 9/\pi^4$).

#### Proof of Theorem 1
1. **Orthogonality and sum of squares:** For $x \neq 0$,
   $$(I^T I)_{\alpha\beta} = \sum_{\gamma=0}^3 \Bigl(\delta_{\gamma\alpha} - \frac{2 x_\gamma x_\alpha}{|x|^2}\Bigr)\Bigl(\delta_{\gamma\beta} - \frac{2 x_\gamma x_\beta}{|x|^2}\Bigr) = \delta_{\alpha\beta} - \frac{4 x_\alpha x_\beta}{|x|^2} + \frac{4 |x|^2 x_\alpha x_\beta}{|x|^4} = \delta_{\alpha\beta}.$$
   Expanding the square and summing over $\rho, \sigma$ using $\sum_\rho I_{\mu\rho} I_{\nu\rho} = \delta_{\mu\nu}$:
   $$\sum_{\rho,\sigma=0}^3 (I_{\mu\rho} I_{\nu\sigma} - I_{\mu\sigma} I_{\nu\rho})^2 = \sum_{\rho,\sigma} (I_{\mu\rho}^2 I_{\nu\sigma}^2 + I_{\mu\sigma}^2 I_{\nu\rho}^2 - 2 I_{\mu\rho} I_{\nu\rho} I_{\nu\sigma} I_{\mu\sigma}) = 1 + 1 - 2\delta_{\mu\nu}^2 = 2 - 2\delta_{\mu\nu}.$$
   Summing over $\mu, \nu \in \{0,1,2,3\}$ gives $\sum_{\mu,\nu} (2 - 2\delta_{\mu\nu}) = 2(16 - 4) = 24$.
   By Wick's theorem, contracting two copies of $\mathcal{O}_4 = \frac{1}{4}\sum_{a,\mu,\nu} :(F^a_{\mu\nu})^2:$ produces two identical cross-pairings per $(a,\mu,\nu; b,\rho,\sigma)$:
   $$\langle \mathcal{O}_4(x)\,\mathcal{O}_4(0)\rangle_{\mathrm{free}} = \frac{1}{16}\sum_{a,b=1}^{d_{\mathfrak{g}}}\sum_{\mu,\nu,\rho,\sigma=0}^3 2\,\bigl(G^{ab}_{\mu\nu,\rho\sigma}(x)\bigr)^2 = \frac{2 d_{\mathfrak{g}}}{16\pi^4 |x|^8} \cdot 24 = \frac{3 d_{\mathfrak{g}}}{\pi^4 |x|^8}.$$
2. **$b_0$-cancellation and Casimir evaluation:** Since $\sigma_G = 2 b_0(G) > 0$ (by simplicity, $C_{\mathfrak{g}} > 0$) and $4 d_2(G) = -2 b_0(G)$,
   $$\left(\frac{4 d_2(G)}{\sigma_G}\right)^2 = \left(\frac{-2 b_0(G)}{2 b_0(G)}\right)^2 = 1, \qquad 12\,\frac{d_2(G)^2}{b_0(G)^2}\,\frac{d_{\mathfrak{g}}}{\pi^4} = 12\cdot\frac{1}{4}\cdot\frac{d_{\mathfrak{g}}}{\pi^4} = \frac{3 d_{\mathfrak{g}}}{\pi^4}.$$
   For any orthogonal basis $\{E_a\}_{a=1}^{d_{\mathfrak{g}}}$ of $(\mathfrak{g}, \langle\cdot,\cdot\rangle_{\mathrm{phys}})$ with $\nu_a := \langle E_a, E_a\rangle_{\mathrm{phys}} > 0$, setting $e_a = \nu_a^{-1/2} E_a$ yields $C_{\mathfrak{g}} = -\frac{1}{\nu_a}\operatorname{Tr}_{\mathfrak{g}}(\operatorname{ad}_{E_a}^2)$ for every $a$ (by Schur's lemma on the simple Lie algebra $\mathfrak{g}$, `YM/Gauge/Casimir.lean:141-161`). In general, if the defining representation $R$ has standard Dynkin index $T_R$ (so $-\operatorname{Tr}_R(X^2) = 2 T_R \|X\|^2_{\mathrm{std}}$) and dual Coxeter / adjoint Casimir $C_2(\mathrm{adj})$ in the same standard normalization, then $\nu_X = \frac{2 T_R}{m}\|X\|^2_{\mathrm{std}}$, hence $C_{\mathfrak{g}} = \frac{m}{T_R} C_2(\mathrm{adj})$:
   - $SU(N) \subset U(N)$: $m=N$, $T_R = 1/2$, $C_2(\mathrm{adj}) = N \implies C_{\mathfrak{su}(N)} = 2N^2$.
   - $SO(N) \subset U(N)$: $m=N$, $T_R = 1$, $C_2(\mathrm{adj}) = N-2 \implies C_{\mathfrak{so}(N)} = N(N-2)$.
   - $Sp(n) \subset U(2n)$: $m=2n$, $T_R = 1/2$, $C_2(\mathrm{adj}) = n+1 \implies C_{\mathfrak{sp}(n)} = 4n(n+1)$.
   Every formula is additionally checked directly from explicit $\mathbb{Q}[i]$-matrix commutators in `verify_certificate.py` (`CHECK_1`, `CHECK_2`). $\square$

---

### Theorem 2 (Sharp Structural Obstructions Separating the Generalized Free Field from `YM-D7`)

Let $G \subset U(m)$ be simple with $d_{\mathfrak{g}} = \dim_{\mathbb{R}}\mathfrak{g} > 0$.

#### Theorem 2A (Every-Phase Positivity Obstruction for Link-Independent Wilson Families)
Suppose a hierarchy has phase decomposition $S^{\mathrm{mix}}_n(v; x) = \int_\Xi S^\xi_n(v; x)\,d\nu(\xi)$ over a compact metric space $\Xi$ with Borel probability measure $\nu$ of full support (`ChallengeSpec.lean:130-137`), where $S^\xi_2(\Theta, \Theta; x, y)$ is continuous in $\xi$ on separated points, and the lattice insertion $I_{N,p}(\Theta, y; U) \equiv m(\Theta)$ is constant in the link configuration $U$ with $m(\Theta) = 0$ (as in `humanise-yang-mills@bd402a7`, `appendix-generalized-free-field.tex:345-375`). Then:
1. $S^{\mathrm{mix}}_2(\Theta, \Theta; x, y) \equiv 0$ on $\operatorname{Conf}_2$.
2. If **every** phase $\xi \in \Xi$ satisfies Osterwalder–Schrader reflection positivity on separated half-space tests (i.e., $\langle \theta f, f\rangle_{S^\xi} := \int_{\mathbb{R}^4_+ \times \mathbb{R}^4_+} \overline{f(\theta x)}\,f(y)\,S^\xi_2(\Theta,\Theta; x,y)\,dx\,dy \ge 0$ for all $f \in C_c^\infty(\mathbb{R}^4_+)$), then $S^\xi_2(\Theta, \Theta; \theta f, f) = 0$ for **every** $\xi \in \Xi$ and every $f \in C_c^\infty(\mathbb{R}^4_+)$.
3. Consequently, **no** link-independent constant-insertion Wilson family can simultaneously satisfy every-phase OS reflection positivity (`Headline.Reconstruction.characters`) and the nonzero trace-anomaly law $\lim_{r\downarrow 0} r^8 \log^2(1/r) S^{\xi_*}_{\Theta,\Theta}(-re_0/2, re_0/2) = \frac{3 d_{\mathfrak{g}}}{\pi^4} > 0$. In particular, for the two-phase GFF construction $\Xi = \{+,-\}$, $S^-_2(\Theta,\Theta; \theta f, f) = -S^+_2(\Theta,\Theta; \theta f, f) < 0$ for every nonzero $f \in C_c^\infty(\mathbb{R}^4_+)$.

#### Proof of Theorem 2A
1. Since $I_{N,p}(\Theta, y; U) \equiv 0$, every lattice correlation $C^{\mathrm{lat}}_{N,p}(\Theta,\Theta; f) = 0$, hence $C^{\mathrm{UV}}_p(\Theta,\Theta; f) = 0$ and $S^{\mathrm{mix}}_2(\Theta,\Theta; x,y) = 0$ on $\operatorname{Conf}_2$.
2. Fix any $f \in C_c^\infty(\mathbb{R}^4_+)$, where $\mathbb{R}^4_+ = \{x \in \mathbb{R}^4 : x_0 > 0\}$ and $\theta(x_0, \mathbf{x}) = (-x_0, \mathbf{x})$. Because $\operatorname{supp}(f) \subset \mathbb{R}^4_+$ is compact, $\theta(\operatorname{supp}(f)) \times \operatorname{supp}(f)$ is a compact subset of $\operatorname{Conf}_2$. By continuity of $\xi \mapsto S^\xi_2(\Theta,\Theta; x,y)$ and Fubini's theorem, the function $q_f(\xi) := \langle \theta f, f\rangle_{S^\xi}$ is continuous on $\Xi$ and satisfies
   $$\int_\Xi q_f(\xi)\,d\nu(\xi) = \langle \theta f, f\rangle_{S^{\mathrm{mix}}} = 0.$$
   If $q_f(\xi) \ge 0$ for all $\xi \in \Xi$, then the open set $\{\xi \in \Xi : q_f(\xi) > 0\}$ has $\nu$-measure zero; since $\nu$ has full support (`IsOpenPosMeasure`), this open set is empty, so $q_f(\xi) = 0$ for all $\xi \in \Xi$.
3. On the other hand, if $S^{\xi_*}_{\Theta,\Theta}(-re_0/2, re_0/2) \sim \frac{3 d_{\mathfrak{g}}}{\pi^4 r^8 \log^2(1/r)} > 0$ as $r \downarrow 0$, then by smoothness on $\operatorname{Conf}_2$ there exists $r_0 > 0$ such that $\operatorname{Re} S^{\xi_*}_{\Theta,\Theta}(x, y) > 0$ on $B_\delta(-r_0 e_0/2) \times B_\delta(r_0 e_0/2)$ for small $\delta \in (0, r_0/4)$. Choosing a nonzero nonnegative $f \in C_c^\infty(B_\delta(r_0 e_0/2)) \subset C_c^\infty(\mathbb{R}^4_+)$ gives $q_f(\xi_*) > 0$, contradicting (2). For $\Xi = \{+,-\}$ with $S^- = 2M - S^+ = -S^+$, $q_f(-) = -q_f(+) < 0$. $\square$

---

#### Theorem 2B (Non-Existence of a Local Stress Tensor Satisfying the Translation Ward Identity on a Continuous-Mass Generalized Free Scalar)
Let $\phi$ be the generalized free Euclidean scalar field on symmetric Fock space $\mathcal{F}_s(L^2(\rho_\phi))$ whose two-point spectral measure $\rho_\phi$ has strictly positive continuous density on the open forward lightcone $\operatorname{int}(\overline{V}_+)$ with polynomial growth — specifically including `humanise-yang-mills@bd402a7`'s $d\rho_\phi(p) = \mathbf{1}_{\overline{V}_+}(p) (p^2)^2 \log^{-2}(e+p^2)\,d^4p$ (`appendix-generalized-free-field.tex:207-212`). Let $F = \bigcup_{d \ge 0} F_d$ be the space of finite Wick polynomials in $\phi$ and its derivatives, and let $T_{\mu\nu} \in F$ ($\mu,\nu \in \{0,1,2,3\}$) be **any** finite Wick-polynomial tensor field that is conserved at separated points:
$$\sum_{\mu=0}^3 \partial_{y_\mu} S^+_3(T_{\mu\nu}, \phi, \phi; y, x_0, x_1) = 0 \qquad \text{for all distinct } (y, x_0, x_1) \in \operatorname{Conf}_3.$$
Then for every pair of distinct points $x_0 \neq x_1$ and every admissible Ward window $\chi \in C_c^\infty(\mathbb{R}^4)$ with $\chi \equiv 1$ near $x_0$ and $x_1 \notin \operatorname{supp}(\chi)$ (`YM/Euclid/Stress.lean:72-73`),
$$-\sum_{\mu=0}^3 \int_{\mathbb{R}^4} \partial_\mu \chi(y)\, S^+_3(T_{\mu\nu}, \phi, \phi; y, x_0, x_1)\,dy = 0 \neq \partial_{x_0^\nu} S^+_2(\phi, \phi; x_0, x_1)$$
(whenever $\partial_{x_0^\nu} C(x_0 - x_1) \neq 0$, e.g., $x_0 - x_1 = r e_0$ and $\nu = 0$, where $\partial_{x_0^0} C(r e_0) = -\int_{\overline{V}_+} E e^{-rE}\,d\rho_\phi(p) < 0$). Hence **no** finite Wick-polynomial stress tensor $T_{\mu\nu}$ in the `humanise-yang-mills@bd402a7` generalized free field can satisfy the `YM-D7` translation Ward identity `(a)` (`assessment-1.pdf` Eq. (13)).

#### Proof of Theorem 2B
1. **Wick-degree reduction:** Decompose $T_{\mu\nu} = \sum_{k=0}^K T^{(k)}_{\mu\nu}$ by homogeneous Wick degree $k$ in $\phi$. By Wick's theorem on $\mathcal{F}_s(L^2(\rho_\phi))$ (where normal ordering forbids internal contractions at $y$), for distinct $(y, x_0, x_1)$:
   - $k = 0$ contributes $c_{\mu\nu}\, C(x_0 - x_1)$ ($c_{\mu\nu} \in \mathbb{C}$ constant), whose flux integral vanishes because $\int_{\mathbb{R}^4} \partial_\mu \chi(y)\,dy = 0$.
   - Odd $k$ contributes $0$ identically (odd number of $\phi$ legs).
   - Even $k \ge 4$ contributes $0$ identically (at most two legs can contract with $x_0, x_1$, leaving $k - 2 \ge 2$ uncontracted legs at $y$).
   - Only $k = 2$ contributes a connected term:
     $$K_{\mu\nu}(y; x_0, x_1) := S^+_3(T^{(2)}_{\mu\nu}, \phi, \phi; y, x_0, x_1) = \Bigl[P_{\mu\nu}(\partial_{z_1}, \partial_{z_2})\bigl(C(z_1) C(z_2)\bigr)\Bigr]_{z_1 = y - x_0,\; z_2 = y - x_1},$$
     where $P_{\mu\nu}(q_1, q_2) = P_{\mu\nu}(q_2, q_1)$ is a complex polynomial in $(q_1, q_2) \in \mathbb{C}^4 \times \mathbb{C}^4$.
2. **Vanishing of the divergence polynomial $Q_\nu(q_1, q_2)$:** For $y_0 > \max(x_{0,0}, x_{1,0})$, both $z_1 = y - x_0$ and $z_2 = y - x_1$ lie in the positive half-space $\mathbb{R}^3 \times (0,\infty)$, where the Källén–Lehmann / Laplace–Fourier representation holds:
   $$C(z) = \int_{\overline{V}_+} e^{-z_0 E + i \mathbf{p}\cdot\mathbf{z}}\,d\rho_\phi(\mathbf{p}, E) \qquad (z_0 > 0).$$
   Differentiating under the integral sign (justified by exponential decay $e^{-z_0 E}$ against polynomial growth of $\rho_\phi$), conservation $\sum_{\mu=0}^3 \partial_{y_\mu} K_{\mu\nu}(y; x_0, x_1) = 0$ on $y_0 > \max(x_{0,0}, x_{1,0})$ becomes
   $$\int_{\overline{V}_+ \times \overline{V}_+} e^{-z_{1,0} E_1 - z_{2,0} E_2 + i\mathbf{p}_1\cdot\mathbf{z}_1 + i\mathbf{p}_2\cdot\mathbf{z}_2}\, Q_\nu(q_1, q_2)\, d\rho_\phi(p_1)\, d\rho_\phi(p_2) = 0$$
   for all $(z_1, z_2) \in (\mathbb{R}^3 \times (0,\infty))^2$, where $q_j := (-E_j, i\mathbf{p}_j)$ and $Q_\nu(q_1, q_2) := \sum_{\mu=0}^3 (q_1 + q_2)_\mu P_{\mu\nu}(q_1, q_2)$. By uniqueness of the tempered Fourier–Laplace transform, $Q_\nu(q_1, q_2) = 0$ for $(\rho_\phi \otimes \rho_\phi)$-a.e. $(p_1, p_2) \in \overline{V}_+ \times \overline{V}_+$. Because $\rho_\phi$ has strictly positive continuous density on the open cone $\operatorname{int}(\overline{V}_+)$, the polynomial $Q_\nu(q_1, q_2)$ vanishes on the open subset $\{(-E_1, i\mathbf{p}_1, -E_2, i\mathbf{p}_2) : (\mathbf{p}_j, E_j) \in \operatorname{int}(\overline{V}_+)\} \subset (\mathbb{R} \times i\mathbb{R}^3)^2$, which is Zariski-dense in $\mathbb{C}^4 \times \mathbb{C}^4$. Hence
   $$Q_\nu(q_1, q_2) = \sum_{\mu=0}^3 (q_1 + q_2)_\mu P_{\mu\nu}(q_1, q_2) \equiv 0 \qquad \text{identically as a polynomial on } \mathbb{C}^4 \times \mathbb{C}^4.$$
3. **UV-regulated integration by parts (zero flux):** Write $C(z)$ in Euclidean Källén–Lehmann form $C(z) = \int_0^\infty d\sigma(s) \int_{\mathbb{R}^4} \frac{e^{ik\cdot z}}{k^2 + s}\frac{d^4k}{(2\pi)^4}$ (with $d\sigma(s) = \mathrm{const}\cdot s^2 \log^{-2}(e+s)\,ds$). Fix a radial cutoff $\psi \in C_c^\infty(\mathbb{R}^4)$ with $\psi \equiv 1$ near $0$, and define the smooth UV-regulated propagator
   $$C_\Lambda(z) := \int_0^\Lambda d\sigma(s) \int_{\mathbb{R}^4} \psi(k/\Lambda)\,\frac{e^{ik\cdot z}}{k^2 + s}\,\frac{d^4k}{(2\pi)^4} \in C^\infty(\mathbb{R}^4).$$
   For every finite $\Lambda > 0$, because $\sum_{\mu=0}^3 (\partial_{1\mu} + \partial_{2\mu}) P_{\mu\nu}(\partial_1, \partial_2) = 0$ identically as a polynomial differential operator, we have
   $$\sum_{\mu=0}^3 \partial_{y_\mu} \Bigl[P_{\mu\nu}(\partial_{z_1}, \partial_{z_2})\bigl(C_\Lambda(z_1) C_\Lambda(z_2)\bigr)\Bigr]_{z_1=y-x_0,\, z_2=y-x_1} \equiv 0 \qquad \text{everywhere on } \mathbb{R}^4.$$
   Integrating by parts against $\chi \in C_c^\infty(\mathbb{R}^4)$ therefore yields
   $$-\sum_{\mu=0}^3 \int_{\mathbb{R}^4} \partial_\mu \chi(y)\, P_{\mu\nu}(\partial_1, \partial_2)\bigl[C_\Lambda(y-x_0) C_\Lambda(y-x_1)\bigr]\,dy = 0 \qquad (\forall \Lambda > 0).$$
   Since $\operatorname{supp}(\partial\chi)$ is a compact subset of $\mathbb{R}^4 \setminus \{x_0, x_1\}$, $C_\Lambda$ and all its derivatives converge uniformly to $C$ on $\operatorname{supp}(\partial\chi) - x_j$ ($j=0,1$) as $\Lambda \to \infty$. Passing to the limit $\Lambda \to \infty$ gives
   $$-\sum_{\mu=0}^3 \int_{\mathbb{R}^4} \partial_\mu \chi(y)\, S^+_3(T_{\mu\nu}, \phi, \phi; y, x_0, x_1)\,dy = 0.$$
   By contrast, for $x_0 - x_1 = r e_0$ ($r > 0$) and $\nu = 0$, $\partial_{x_0^0} C(r e_0) = -\int_{\overline{V}_+} E e^{-rE}\,d\rho_\phi(p) < 0$. $\square$

**Remark (Sharp contrast with a single-mass free scalar):** For a single-mass free scalar $d\sigma(s) = \delta(s - m^2)\,ds$, the canonical stress tensor $P^{(m)}_{\mu\nu}(q_1, q_2) = q_{1\mu} q_{2\nu} + q_{2\mu} q_{1\nu} - \delta_{\mu\nu}(q_1\cdot q_2 - m^2)$ has $Q^{(m)}_\nu(q_1, q_2) = (q_1^2 + m^2) q_{2\nu} + (q_2^2 + m^2) q_{1\nu}$, which vanishes **only on the mass shell** $q_1^2 = q_2^2 = -m^2$, NOT identically as a polynomial; hence on $C_{m,\Lambda}$, $(-\Delta + m^2) C_{m,\Lambda} = \eta_\Lambda \to \delta$, producing the exact nonzero Ward RHS. In `verify_certificate.py` (`CHECK_5`, `NC7`, `NC8`), we explicitly verify both the single-mass on-shell identity and the exact 1D purely transverse kernel $P_{\mu\nu} = c\,((q_1+q_2)^2\delta_{\mu\nu} - (q_1+q_2)_\mu (q_1+q_2)_\nu)$ on degree-$\le 2$ covariant symmetric tensors.

---

### Theorem 3 (Running-Coupling Compatibility, One-Loop Scheme-Shift Ambiguity, and the `#4204` Ratio Diagnostic)

1. **(Asymptotic equivalence and scheme-shift blindness):** Let $g_1(r) > 0$ satisfy $g_1(r)^2 \log(1/r) \to \frac{1}{2b_0}$ as $r \downarrow 0$. For any coupling $g_2(r) > 0$:
   - If $g_2(r)/g_1(r) \to 1$, then $g_2(r)^2 \log(1/r) \to \frac{1}{2b_0}$.
   - Conversely, for **every** finite scheme constant $c_{12} \in \mathbb{R}$, the shifted coupling $g_2(r)^{-2} := g_1(r)^{-2} + c_{12}$ satisfies
     $$\left|\frac{g_2(r)^2}{g_1(r)^2} - 1\right| = \frac{|c_{12}|\,g_1(r)^2}{1 + c_{12}\,g_1(r)^2} \longrightarrow 0 \qquad (r \downarrow 0),$$
     hence $g_2(r)/g_1(r) \to 1$, while $g_2(r)^{-2} - g_1(r)^{-2} \equiv c_{12}$ remains completely undetermined. Thus Theorem 7.2 (`g_W(r)^2 log(1/r) → 1/(2b_0)` and `g_corr(r)/g_W(r) → 1`) establishes the universal one-loop slope $b_0$ but cannot by itself fix the finite scheme-matching constant $\Lambda_{\mathrm{YM}} / \Lambda_{\overline{\mathrm{MS}}}$ (which remains open in `YM-D8`).
2. **(Exact leading ratio algebra for the `#4204` topological-to-trace diagnostic):** For $G = SU(N)$ in standard physics normalization, with topological density $q = \frac{g^2}{32\pi^2} F^a_{\mu\nu}\tilde{F}^a_{\mu\nu}$ and trace anomaly $\Theta = -\frac{\beta(g)}{2g} (F^a_{\mu\nu})^2 \sim \frac{11 N g^2}{96\pi^2} \frac{1}{2} (F^a_{\mu\nu})^2$ (equivalently $\langle q(x) q(0)\rangle / \langle \Theta(x) \Theta(0)\rangle$ using the identical free-Maxwell Wick norm of $F^2$ and $F\tilde{F}$ up to sign), the leading short-distance ratio is
   $$R(0^+) = \lim_{r\downarrow 0} \left(-\frac{\langle q(x) q(0)\rangle}{\langle \Theta(x) \Theta(0)\rangle}\right) = \frac{(1/32)^2}{(11N/96)^2} = \frac{9}{121 N^2}.$$
   *Caveat:* The subleading one-loop slope $\frac{30}{121}$ for $N=3$ noted in `#4204` Comments 7 and 10 is **conditional** on external published $\overline{\mathrm{MS}}$ absorptive coefficients $\frac{73}{4}$ and $\frac{97}{4}$ (`hep-ph/9705240`, `hep-ph/9807241`), which we verify algebraically ($(\frac{97-73}{4} - \frac{51}{11})\cdot\frac{2}{11} = \frac{30}{121}$) without claiming an independent diagrammatic re-derivation.

---

## Part III. Zero-Trust Exact-Rational Verification Summary

The standalone verifier `verify_certificate.py` uses **only** Python 3 standard-library `fractions.Fraction` (zero `float`, zero `math`, zero third-party packages; refuses `-O` with exit code `2`). All 6 verification blocks and 9 negative controls (`NC1`–`NC9`) pass under `python3 -I -B verify_certificate.py` (`ALL_CHECKS_PASSED`).

---

## Part IV. Honest Scope & Remaining Open Problems

- **What is proved here:** Exact line-pinned witness audit of `OpenAI-YM-20261028@3456e5e` and `assessment-1.pdf`; complete human-checkable proofs of Theorem 1 ($b_0$-cancellation, free-Maxwell Wick amplitude, and embedding-invariance of $\mathcal{A}_G$ across simple $G \subset U(m)$), Theorem 2A (every-phase OS positivity obstruction for link-independent Wilson families), Theorem 2B (exact non-existence of a finite Wick-polynomial stress tensor satisfying the translation Ward identity on a continuous-mass GFF), and Theorem 3 (running-coupling scheme-shift blindness and `#4204` leading ratio algebra).
- **What remains open in `YM-D7` / `PC-141`:**
  1. Uniqueness of the infinite-volume limit (removing subsequential dependence on $q$);
  2. Continuum mass gap / exponential clustering and area law for Wilson loops;
  3. All-order perturbative agreement and finite scheme matching to $\overline{\mathrm{MS}}$ (`YM-D8`);
  4. Uniqueness and full OS positivity of Euclidean contact extensions across coincidence diagonals (`assessment-1.pdf` §7.5, §10);
  5. Independent human-checkable proof of the full nonperturbative UV/IR compactness and RG estimates inside `OpenAI-YM-20261028` (which remain Lean-verified analytic inputs).
