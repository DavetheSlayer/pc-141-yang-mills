# YM-D6: Independent Lean Witness Trace and Finite-Torus Regularisation Comparison

**Physics Commons problem:** `PC-141` (`PC-000141`, Yang–Mills existence and mass gap), preprint block **YM-D6** (*4D Wilson ultraviolet limit at selected fixed volumes*).  
**Primary sources inspected directly:**
- Technical assessment: `assessment-1.pdf` (`https://raw.githubusercontent.com/yang-mills-group/YM/main/docs/assessment-1.pdf`, §§4.1–4.3, Theorem 4.1 (6)–(8), §12.3, and Appendix A).
- Pinned Lean 4 deposit: `OpenAI-YM-20261028` at commit `3456e5e75cf8d4cd558955a5c7638fba2d68f464` (Lean `v4.32.0`, `lean-toolchain`, `comparator.json`, `verification/joint-headlines.txt`).
- Related Physics Commons challenge: `#4204` (`challenge-partly-upheld`, noting that field identification in `YM-D6`/`YM-D7`/`YM-D15` is separate from fixed-volume UV convergence).

---

## Part I. Independent Audit & Exact Witness Trace in `OpenAI-YM-20261028@3456e5e`

### 1.1 Axiom, `sorry`, and Comparator Integrity Audit

1. **`sorry` / custom axioms:** A repository-wide search across all `.lean` files in `OpenAI-YM-20261028@3456e5e` finds exactly one `sorry`, located in the public challenge stub `Challenge.lean:6`. No `sorry` or custom `axiom` appears anywhere in the solution or `YM/` proof tree.
2. **Permitted axioms and kernel replay:** `comparator.json` pins `challenge_module: "Challenge"`, `solution_module: "Solution"`, `theorem_names: ["YangMills.jointExistence"]`, and `permitted_axioms: ["propext", "Quot.sound", "Classical.choice"]`. `VerifyJoint.lean:15–82` (`IndependentAudit.replayProofs`) independently verifies type equality between `Challenge` and `Solution` on `YangMills.jointExistence`, rejects any non-standard axiom, `unsafe`, `partial`, or project `axiomInfo`, and replays all 17 headline theorems listed in `verification/joint-headlines.txt` in a clean kernel environment containing only external libraries.

### 1.2 End-to-End Witness Chain for `YM-D6` (Theorem 4.1 (6)–(8))

Every component of Theorem 4.1 (6)–(8) in `assessment-1.pdf` traces verbatim through the following Lean declarations:

| Mathematical Object (Theorem 4.1) | Exact Lean Declaration | File & Lines Inspected | Witness / Mathematical Mechanism |
|---|---|---|---|
| Public endpoint | `YangMills.jointExistence : YangMills.JointExistence` | `Solution.lean:4–10` | Calls `YangMills.constructed.{0,0} g hg 1 zero_lt_one` and packages `wilsonFamily C`, `regular`, and `hierarchy F Q`. |
| Unified construction witness | `YangMills.constructed` | `Construction.lean:14–40` | Invokes `YM.Nonperturbative.existence` to obtain a single `C : YM.Family g.core` with `C.Makes`, `WilsonRegularity (wilsonFamily C)`, `Ordered`, `FullVolume.PositionsUV`, and `Spec.Calibrated C`. |
| Periodic 4D lattice & Wilson law | `YangMills.wilsonEnergy`, `YangMills.wilsonLaw`, `YangMills.WilsonFamily` | `PublicWilson.lean:24–55` | Defines $E_W(U) = \sum_{\square} (1 - \frac{1}{m}\operatorname{Re}\operatorname{Tr} U_\square)$ with $m = g.n + 1$, normalized Haar prior, and `smear` = $a_N^{4n} \sum_x t(a_N x)\,\mathbb{E}_{\mu_{N,p}}[\prod_i I_{N,p}(v_i, x_i; U)]$ (`PublicWilson.lean:77–79`). |
| Bridge to internal `YM.Family` | `YangMills.wilsonFamily`, `energy_eq`, `law_eq`, `moment_eq`, `smear_eq`, `fromWilson` | `WilsonBridge.lean:19–65` | Proves definitional/measure equality between public `wilsonLaw`/`smear` and internal `YM.Wilson.law`/`YM.Extraction.Order.smears`, translating `Ordered` into `WilsonFamily.Converges`. |
| Selected four-tori $L_p \to \infty$ & common spacings $a_N = D_N^{-1} \to 0$ | `YM.Schedule`, `denominator`, `den_strict`, `side`, `a`, `shrinks`, `scale`, `Gentle`, `mesh_inequality` | `YM/Lattice/Scale.lean:28–160` | $D_0 = 1$, $D_{k+1} = D_k b_k$ with $b_k \ge 3$ odd; $4 \mid L_p$ strictly increasing; `side N p = L_p * D_N`; `span_side` proves $a_N (L_p D_N) = L_p$; `Gentle` ($\log b_N / \log D_N \to 0$) implies $c a_N^2 \le a_{N+1}$. |
| Adjoint Casimir & universal 1-loop slope | `YM.Gauge.colorIso`, `trace_color`, `casimir`, `slopeConstant`, `trace_adjoint`, `casimir_pos` | `YM/Gauge/Colors.lean:45–185`, `YM/Gauge/Casimir.lean:133–160` | Fixes orthonormal color coordinates with $-\operatorname{Re}\operatorname{Tr}_{\mathbb{C}^m}(T_a T_b) = m\,\delta_{ab}$; defines $C_{\mathfrak{g}} = -\frac{1}{\dim \mathfrak{g}}\sum_a \operatorname{Tr}_{\mathrm{ad}}(\operatorname{ad}_{T_a}^2) > 0$ and `slopeConstant := 11 * G.casimir / (24 * π^2)`. |
| Running bare coupling $\beta_{N,p}$ | `YM.Pert.Asymptotics.b0`, `b0_normalizes`, `zeroUp_bound`, `YangMills.regular` | `YM/Pert/Asymptotics/RawAxis.lean:14–30`, `HierarchyBridge.lean:16–25` | `b0 := 11 * G.casimir / (48 * π^2)`, `2 * b0 = slopeConstant`; `zeroUp_bound` proves uniform-in-$p$ convergence $|\beta_{N,p}/\log(a_N^{-1}) - 2 b_0| < \varepsilon$. |
| Gauge-invariant local stencils $S_d$ & polynomials $P_{d,j}$ | `YM.Source.SectionData`, `places`, `footprint`, `Sound`, `placed_invariant`, `placed_local` | `YM/Source/Local.lean:103–157` | Finite offset stencil `stencil : Finset Cover` ($0 \in S_d$, hypercubic-invariant `stable`), polynomial map `evalC : F.Coeff →ₗ[ℂ] Formula G stencil`, gauge invariance and local support independent of $N, p, x$. |
| Degree-$d$ mixing coefficients $c_j(N,p;v)$ & reference scale $r(d)$ | `YM.Source.TransferData`, `initial`, `unitVec`, `cylinder`, `Based`, `YM.Family.O`, `Makes` | `YM/Source/Insertion.lean:73–145`, `YM/Source/Construction.lean:24–115` | Fixed reference level `ref d` ($r(d) \le N$); invertible RG transport `terminal : F.Coeff ≃ₗ[ℂ] F.Coeff`; insertion `O N p v = (factory d N p).cylinder (localSection d) v = a_N^{-d} · places (scaled (threshold N)^{-1} (terminal.symm v))`. |
| Fixed-volume full-$N$ UV convergence (Eq. (8)) | `YM.Extraction.Order.Ordered`, `Meshes`, `YM.FullVolume.PositionsUV`, `YangMills.wilsonLimit` | `YM/Extraction/Limits.lean:32–88`, `YM/FullVolume/Profiles.lean:25–58`, `HierarchyBridge.lean:43–54` | For every fixed $p$ with `suitable p t`, `smear N p v t` converges as $N \to \infty$ along the full sequence `Extraction.Sequence.full` to a smooth kernel $S_p(v; x)$ off coincidences modulo $L_p$. |

### 1.3 Key Structural Audit Observation: Public Target vs. Constructed Witness

A critical distinction appears between the public specification `ChallengeSpec.lean:12–15` and the constructed witness `HierarchyBridge.lean:16–25`:
- **Public target (`WilsonRegularity.running`):** asserts only `∃ slope : ℝ, 0 < slope ∧ ∀ ε > 0, ∀ᶠ N in atTop, ∀ p, |C.beta N p / Real.log (C.mesh N)⁻¹ - slope| < ε` (existence of *some* positive uniform slope).
- **Constructed witness (`YangMills.regular`):** explicitly witnesses `slope = 2 * Pert.Asymptotics.b0 g.core = 11 * g.core.casimir / (24 * π^2)`, using `YM.Gauge.casimir_pos` and `YM.Pert.Asymptotics.zeroUp_bound`.
- **Non-explicit inverse mixing coefficients:** `YM.Source.TransferData.cylinder` (`YM/Source/Insertion.lean:87`) applies `T.terminal.symm` (an abstract linear equivalence `F.Coeff ≃ₗ[ℂ] F.Coeff`) without closed-form matrix entries—consistent with `assessment-1.pdf` Appendix A (p. 24). This directly motivates Theorem 3A below, which proves UV-limit stability under regularisation/calibration perturbations *without* requiring any bound on $\|T_{d,N,p}^{-1}\|$ or the condition number $\kappa(T_{d,N,p})$.

---

## Part II. New Mathematical Theorems Advancing `YM-D6`

### Theorem 1 (Exact Representation-Normalized Adjoint Casimir Across All Compact Simple $G \subset U(m)$)

Let $G \subset U(m)$ be a closed connected matrix subgroup with simple real Lie algebra $\mathfrak{g} \subset \mathfrak{u}(m)$ given by a faithful unitary representation $\rho : G \hookrightarrow U(m)$ ($m = \dim \rho$). Let $h^\vee$ denote the dual Coxeter number of $\mathfrak{g}$, and let $I_2(\rho) \in \mathbb{Q}_{>0}$ be the Dynkin index of $\rho$ normalized so that long roots have squared length $2$ (equivalently $I_2(\mathrm{adj}) = 2 h^\vee$, and $I_2(\mathbf{N}) = 1$ for the defining representation of $SU(N)$). Then the Lean Casimir constant $C_{\mathfrak{g}}(\rho)$ defined in `YM/Gauge/Colors.lean:180–182` satisfies the exact identity
$$
C_{\mathfrak{g}}(\rho) \;=\; \frac{2 h^\vee \dim(\rho)}{I_2(\rho)}.
$$
In particular:
1. **Universal adjoint identity:** For the adjoint embedding $\rho = \mathrm{adj} : G/Z(G) \hookrightarrow U(\dim \mathfrak{g})$, $C_{\mathfrak{g}}(\mathrm{adj}) = \dim(\mathfrak{g})$.
2. **Exact closed forms for all compact simple Lie groups in their minimal faithful unitary representations:**
   - $A_n = SU(n+1)$ ($m = n+1$, $h^\vee = n+1$, $I_2 = 1$): $C_{\mathfrak{su}(n+1)}(\mathbf{n+1}) = 2(n+1)^2$.
   - $B_r = SO(2r+1)$ ($r \ge 2$, $m = 2r+1$, $h^\vee = 2r-1$, $I_2 = 2$): $C_{\mathfrak{so}(2r+1)}(\mathbf{2r+1}) = (2r+1)(2r-1)$.
   - $C_n = Sp(n)$ ($n \ge 1$, $m = 2n$, $h^\vee = n+1$, $I_2 = 1$): $C_{\mathfrak{sp}(n)}(\mathbf{2n}) = 4n(n+1)$.
   - $D_r = SO(2r)$ ($r \ge 3$, $m = 2r$, $h^\vee = 2r-2$, $I_2 = 2$): $C_{\mathfrak{so}(2r)}(\mathbf{2r}) = 2r(2r-2)$.
   - $G_2 \subset U(7)$ ($h^\vee = 4, I_2 = 2$): $C_{\mathfrak{g}_2}(\mathbf{7}) = 28$.
   - $F_4 \subset U(26)$ ($h^\vee = 9, I_2 = 6$): $C_{\mathfrak{f}_4}(\mathbf{26}) = 78$.
   - $E_6 \subset U(27)$ ($h^\vee = 12, I_2 = 6$): $C_{\mathfrak{e}_6}(\mathbf{27}) = 108$.
   - $E_7 \subset U(56)$ ($h^\vee = 18, I_2 = 12$): $C_{\mathfrak{e}_7}(\mathbf{56}) = 168$.
   - $E_8 \subset U(248)$ ($h^\vee = 30, I_2 = 60$): $C_{\mathfrak{e}_8}(\mathbf{248}) = 248$.
3. **Representation change law:** For any two faithful unitary representations $\rho_1, \rho_2$ of the same simple group $G$, the one-loop `YM.Gauge.slopeConstant` values $b_*(\rho_i) = \frac{11 C_{\mathfrak{g}}(\rho_i)}{24\pi^2}$ satisfy
   $$
   \frac{b_*(\rho_1)}{b_*(\rho_2)} = \frac{C_{\mathfrak{g}}(\rho_1)}{C_{\mathfrak{g}}(\rho_2)} = \frac{\dim(\rho_1)/I_2(\rho_1)}{\dim(\rho_2)/I_2(\rho_2)}.
   $$

#### Proof of Theorem 1
Fix the standard $\operatorname{Ad}$-invariant positive-definite inner product $\langle \cdot, \cdot \rangle_0$ on $\mathfrak{g}$ in which long roots have squared length $2$. By simplicity of $\mathfrak{g}$, every $\operatorname{Ad}$-invariant symmetric bilinear form on $\mathfrak{g}$ is a scalar multiple of $\langle \cdot, \cdot \rangle_0$ (the exact content of `YM.Gauge.invariant_scalar`, `YM/Gauge/Casimir.lean:97–120`). By definition of the Dynkin index $I_2(\rho)$ and the dual Coxeter number $h^\vee$, for all $X, Y \in \mathfrak{g}$:
$$
-\operatorname{Re}\operatorname{Tr}_\rho(XY) = I_2(\rho)\,\langle X, Y \rangle_0, \qquad -\operatorname{Tr}_{\mathrm{ad}}(\operatorname{ad}_X \operatorname{ad}_Y) = 2 h^\vee \langle X, Y \rangle_0.
$$
In `YM/Gauge/Colors.lean:64–74`, an orthonormal basis $\{T_a\}_{a=1}^{\dim \mathfrak{g}}$ of `G.Color` is normalized by $-\operatorname{Re}\operatorname{Tr}_\rho(T_a T_b) = m\,\delta_{ab}$ with $m = \dim(\rho)$. Comparing with $-\operatorname{Re}\operatorname{Tr}_\rho(T_a T_b) = I_2(\rho)\langle T_a, T_b \rangle_0$ yields $\langle T_a, T_b \rangle_0 = \frac{m}{I_2(\rho)}\,\delta_{ab}$. Substituting into the Killing form gives
$$
-\operatorname{Tr}_{\mathrm{ad}}(\operatorname{ad}_{T_a} \operatorname{ad}_{T_b}) = 2 h^\vee \frac{m}{I_2(\rho)}\,\delta_{ab} = \frac{2 h^\vee \dim(\rho)}{I_2(\rho)}\,\delta_{ab}.
$$
Averaging over $a = 1, \dots, \dim \mathfrak{g}$ gives $C_{\mathfrak{g}}(\rho) = \frac{2 h^\vee \dim(\rho)}{I_2(\rho)}$.
For $\rho = \mathrm{adj}$, $I_2(\mathrm{adj}) = 2 h^\vee$ and $\dim(\mathrm{adj}) = \dim(\mathfrak{g})$, giving $C_{\mathfrak{g}}(\mathrm{adj}) = \dim(\mathfrak{g})$.
For the classical families, the values $I_2(\mathbf{n+1}_{A_n}) = 1$, $I_2(\mathbf{N}_{SO(N)}) = 2$, $I_2(\mathbf{2n}_{Sp(n)}) = 1$ follow directly from evaluating $-\operatorname{Tr}_\rho(H^2)$ on the long-root $SU(2)$ coroot $H$ (where $\langle H, H \rangle_0 = 2$). For the five exceptional groups, the index-1 maximal subgroup chain $G_2 \subset SO(7)$ ($\mathbf{7} \to \mathbf{7}$), $SO(10) \subset E_6$ ($\mathbf{27} \to \mathbf{16} \oplus \mathbf{10} \oplus \mathbf{1}$, giving $I_2 = 4 + 2 = 6$), $F_4 \subset E_6$ ($\mathbf{27} \to \mathbf{26} \oplus \mathbf{1}$, giving $I_2 = 6$), $E_6 \subset E_7$ ($\mathbf{56} \to \mathbf{27} \oplus \overline{\mathbf{27}} \oplus \mathbf{1}^2$, giving $I_2 = 6 + 6 = 12$), and $E_7 \subset E_8$ ($\mathbf{248} \to \mathbf{133} \oplus \mathbf{56}^2 \oplus \mathbf{1}^3$, giving $I_2 = 36 + 12 + 12 = 60 = 2 h^\vee(E_8)$) yields the exact values above. Part 3 is immediate from $b_*(\rho) = \frac{11 C_{\mathfrak{g}}(\rho)}{24\pi^2}$. $\blacksquare$

*Remark (Low-rank isomorphisms):* Theorem 1 explains the exact rational slope ratios between locally isomorphic matrix groups in `OpenAI-YM-20261028`: $C_{\mathfrak{su}(2)}(\mathbf{2}) / C_{\mathfrak{so}(3)}(\mathbf{3}) = 8/3$, $C_{\mathfrak{sp}(2)}(\mathbf{4}) / C_{\mathfrak{so}(5)}(\mathbf{5}) = 24/15 = 8/5$, and $C_{\mathfrak{su}(4)}(\mathbf{4}) / C_{\mathfrak{so}(6)}(\mathbf{6}) = 32/24 = 4/3$.

---

### Theorem 2 (Exact Finite-Torus Comparison of Alternative Lattice Regularisations on $\Lambda_{N,p}$)

Fix a periodic 4D lattice $\Lambda_{N,p} = (\mathbb{Z}/L_{\mathrm{lat}}\mathbb{Z})^4$ with $L_{\mathrm{lat}} = L_p D_N \ge 3$ and a closed matrix subgroup $G \subset U(m)$. Let $\mathcal{L}(U) := 1 - \frac{1}{m}\operatorname{Re}\operatorname{Tr}(U)$ and $E_W(U) = \sum_{\square \in \mathcal{P}(\Lambda_{N,p})} \mathcal{L}(U_\square)$ be the Wilson energy of `PublicWilson.lean:24–26`.

#### Part 2A (Multi-Representation & Mixed Fundamental–Adjoint Actions)
1. For any finite collection of unitary representations $\{\rho_r\}_{r=1}^K$ of $G$ and couplings $\beta_r \in \mathbb{R}$, the multi-representation plaquette action $S_{\mathrm{mix}}(U) = \sum_{r=1}^K \beta_r E_{\rho_r}(U)$ has classical continuum density matching the defining-representation Wilson action at the exact tree-level effective inverse coupling
   $$
   \beta_{\mathrm{eff}} = \sum_{r=1}^K \frac{C_{\mathfrak{g}}(\rho_0)}{C_{\mathfrak{g}}(\rho_r)}\,\beta_r = \sum_{r=1}^K \frac{I_2(\rho_r)/\dim(\rho_r)}{I_2(\rho_0)/\dim(\rho_0)}\,\beta_r.
   $$
2. For $G = SU(N)$ ($N \ge 2$) with fundamental density $e_F(U) = 1 - \frac{1}{N}\operatorname{Re}\operatorname{Tr}_F(U) \in [0,2]$, imaginary trace $y(U) = \frac{1}{N}\operatorname{Im}\operatorname{Tr}_F(U)$, and adjoint density $e_A(U) = 1 - \frac{1}{N^2-1}\operatorname{Tr}_A(U)$, every $U \in SU(N)$ satisfies the exact algebraic identity
   $$
   e_A(U) = \frac{N^2}{N^2 - 1}\bigl(2 e_F(U) - e_F(U)^2 - y(U)^2\bigr).
   $$
   Consequently, $\beta_{\mathrm{eff}} = \beta_F + \frac{2N^2}{N^2-1}\beta_A$, and globally on $SU(N)$:
   $$
   0 \le e_A(U) \le \frac{2N^2}{N^2-1}\,e_F(U).
   $$
   For $G = SU(2)$ ($y \equiv 0$), $e_A(U) = \frac{4}{3} e_F(U)(2 - e_F(U))$, so on the small-field set $\{e_F \le \varepsilon\}$ ($0 < \varepsilon < 2$),
   $$
   \frac{4}{3}(2 - \varepsilon)\,e_F(U) \le e_A(U) \le \frac{8}{3}\,e_F(U).
   $$
   No global lower bound $e_A \ge c e_F$ ($c > 0$) holds on $SU(N)$ because $e_A(\omega I_N) = 0 < e_F(\omega I_N)$ for every nontrivial center element $\omega \in \mathbb{Z}_N \setminus \{1\}$.

#### Part 2B (Exact Global Coercivity, Free-Energy, and KL-Divergence Sandwich for Planar Symanzik Actions)
Let $E_{1\times 2}(U) := \sum_{R \in \mathcal{R}_{1\times 2}(\Lambda_{N,p})} \mathcal{L}(U_R)$ be the sum over all oriented $1\times 2$ and $2\times 1$ planar rectangles on $\Lambda_{N,p}$, and consider any tree-level normalized planar Symanzik action
$$
E_{\mathrm{Sym}}(U) := c_0 E_W(U) + c_1 E_{1\times 2}(U), \qquad c_0 + 8 c_1 = 1, \qquad c_1 \le 0
$$
(which includes Wilson $c_1 = 0$, Lüscher–Weisz $c_1 = -1/12$, Iwasaki $c_1 = -331/1000$, and DBW2 $c_1 = -1761/1250$). Then:
1. **Sharp global energy sandwich on $\Lambda_{N,p}$:** For every configuration $U \in G^{\mathrm{Edges}(\Lambda_{N,p})}$,
   $$
   0 \le E_{1\times 2}(U) \le 8\,E_W(U), \qquad E_W(U) \le E_{\mathrm{Sym}}(U) \le (1 - 8 c_1)\,E_W(U).
   $$
   The constant $8$ is sharp: for Abelian constant-curvature configurations with plaquette phase $e^{i\theta}$ ($\theta \to 0$), $E_{1\times 2}(U) / E_W(U) = 4(1 + \cos\theta) \to 8$.
2. **Volume- and cutoff-uniform partition-function & free-energy sandwich:** For every $\beta > 0$,
   $$
   Z_W\bigl((1 - 8 c_1)\beta\bigr) \le Z_{\mathrm{Sym}}(\beta) \le Z_W(\beta), \qquad f_W(\beta) \le f_{\mathrm{Sym}}(\beta) \le f_W\bigl((1 - 8 c_1)\beta\bigr),
   $$
   where $f(\beta) = -|\mathcal{P}(\Lambda_{N,p})|^{-1} \log Z(\beta)$.
3. **Exact relative entropy (KL divergence) bound:** For every $\beta > 0$,
   $$
   0 \le D_{\mathrm{KL}}\bigl(\mu_{\mathrm{Sym}}(\beta) \,\|\, \mu_W(\beta)\bigr) \le (-8 c_1)\,\beta\,\mathbb{E}_{\mu_W(\beta)}[E_W].
   $$

#### Proof of Theorem 2
**Part 2A:** On smooth links $U_{\mu\nu} = \exp(a_N^2 F_{\mu\nu} + O(a_N^3))$, expanding $\operatorname{Tr}_\rho(U_{\mu\nu}) = \dim(\rho) + \frac{a_N^4}{2}\operatorname{Tr}_\rho(F_{\mu\nu}^2) + O(a_N^5)$ and using $-\operatorname{Re}\operatorname{Tr}_\rho(F^2) = I_2(\rho)\langle F, F\rangle_0 = \frac{I_2(\rho)}{I_2(\rho_0)}(-\operatorname{Re}\operatorname{Tr}_{\rho_0}(F^2))$ gives
$$
1 - \frac{1}{\dim\rho}\operatorname{Re}\operatorname{Tr}_\rho(U_{\mu\nu}) = \frac{I_2(\rho)/\dim(\rho)}{I_2(\rho_0)/\dim(\rho_0)}\left(1 - \frac{1}{\dim\rho_0}\operatorname{Re}\operatorname{Tr}_{\rho_0}(U_{\mu\nu})\right) + O(a_N^5),
$$
and by Theorem 1 the prefactor equals $C_{\mathfrak{g}}(\rho_0)/C_{\mathfrak{g}}(\rho)$. For $SU(N)$, the character identity $\operatorname{Tr}_A(U) = |\operatorname{Tr}_F(U)|^2 - 1$ with $\frac{1}{N}\operatorname{Tr}_F(U) = (1 - e_F) + i y$ gives
$$
e_A(U) = 1 - \frac{N^2((1 - e_F)^2 + y^2) - 1}{N^2 - 1} = \frac{N^2}{N^2 - 1}\bigl(1 - (1 - e_F)^2 - y^2\bigr) = \frac{N^2}{N^2 - 1}\bigl(2 e_F - e_F^2 - y^2\bigr).
$$
Since $|\operatorname{Tr}_F(U)| \le N$, $e_A(U) \ge 0$; since $e_F^2 + y^2 \ge 0$, $e_A(U) \le \frac{2N^2}{N^2-1} e_F(U)$. For $SU(2)$, $\operatorname{Tr}_F(U) \in \mathbb{R}$ so $y \equiv 0$, giving $e_A = \frac{4}{3}e_F(2 - e_F)$.

**Part 2B:** For any $U \in U(m)$, $(U - I_m)^*(U - I_m) = 2 I_m - U - U^*$, so
$$
\mathcal{L}(U) = 1 - \frac{1}{m}\operatorname{Re}\operatorname{Tr}(U) = \frac{1}{2m}\|U - I_m\|_F^2.
$$
For any $A, B \in U(m)$, unitary invariance of the Frobenius norm and the triangle inequality give
$$
\|AB - I_m\|_F = \|(A - I_m)B + (B - I_m)\|_F \le \|A - I_m\|_F + \|B - I_m\|_F.
$$
Squaring and applying $(u + v)^2 \le 2(u^2 + v^2)$ yields the exact subadditivity bound
$$
\mathcal{L}(AB) \le 2\bigl(\mathcal{L}(A) + \mathcal{L}(B)\bigr).
$$
Every $1\times 2$ rectangle $R$ in the $(\mu,\nu)$-plane decomposes into two adjacent plaquettes $\square_1, \square_2$ via the exact holonomy factorization $U_R = (U_{x,\mu} U_{\square_2} U_{x,\mu}^{-1})\,U_{\square_1}$. By conjugation invariance of $\mathcal{L}$,
$$
\mathcal{L}(U_R) \le 2\bigl(\mathcal{L}(U_{\square_1}) + \mathcal{L}(U_{\square_2})\bigr).
$$
Because $L_{\mathrm{lat}} \ge 3$, $\square_1$ and $\square_2$ are distinct plaquettes. Each plaquette $\square$ lies in a unique 2-plane $(\mu < \nu)$ and belongs to exactly $4$ rectangles in $\mathcal{R}_{1\times 2}(\Lambda_{N,p})$ (two of shape $2\times 1$, two of shape $1\times 2$). Summing over all $R \in \mathcal{R}_{1\times 2}(\Lambda_{N,p})$ counts each plaquette exactly $4$ times:
$$
0 \le E_{1\times 2}(U) \le 2 \cdot 4\,E_W(U) = 8\,E_W(U).
$$
Multiplying by $c_1 \le 0$ and adding $c_0 E_W(U)$ with $c_0 = 1 - 8 c_1$ gives $E_W(U) \le E_{\mathrm{Sym}}(U) \le (1 - 8 c_1) E_W(U)$. Integrating $e^{-\beta E_{\mathrm{Sym}}(U)}$ against the normalized Haar product measure yields $Z_W((1 - 8 c_1)\beta) \le Z_{\mathrm{Sym}}(\beta) \le Z_W(\beta)$ and hence the free-energy sandwich. Finally,
$$
D_{\mathrm{KL}}\bigl(\mu_{\mathrm{Sym}}(\beta) \,\|\, \mu_W(\beta)\bigr) = \log\frac{Z_W(\beta)}{Z_{\mathrm{Sym}}(\beta)} - \beta\,\mathbb{E}_{\mu_{\mathrm{Sym}}(\beta)}[E_{\mathrm{Sym}} - E_W] \le \log Z_W(\beta) - \log Z_W\bigl((1 - 8 c_1)\beta\bigr).
$$
Since $g(\beta) := \log Z_W(\beta)$ is convex ($g''(\beta) = \operatorname{Var}_{\mu_W(\beta)}(E_W) \ge 0$) with $g'(\beta) = -\mathbb{E}_{\mu_W(\beta)}[E_W]$, convexity at $\beta_2 = (1 - 8 c_1)\beta \ge \beta$ gives $g(\beta) - g(\beta_2) \le -g'(\beta)(\beta_2 - \beta) = (-8 c_1)\beta\,\mathbb{E}_{\mu_W(\beta)}[E_W]$. $\blacksquare$

---

### Theorem 3 (Condition-Number-Free Calibration-Drift Stability and Periodic Stencil Disjointness)

#### Part 3A (Reference-Scale Transport Perturbation Bound)
Fix a volume index $p$ and label degrees $d_1, \dots, d_n$, and let $T_{d,N,p} : V_d \xrightarrow{\sim} V_d$ denote the invertible RG transport operator `TransferData.terminal` (`YM/Source/Insertion.lean:75`) defining the insertions $I_{N,p}(v, x; U)$ and smeared correlators $C_{N,p}(v; f)$ (`PublicWilson.lean:77–79`). Suppose $\widetilde{T}_{d,N,p} : V_d \to V_d$ is a perturbed transport operator whose reference-scale relative defect
$$
E_{d,N,p} := \widetilde{T}_{d,N,p}\,T_{d,N,p}^{-1} - I
$$
satisfies $\|E_{d,N,p}\| \le \varepsilon_{d,N,p} < 1$ (in any fixed operator norm on $\operatorname{End}(V_d)$). Then:
1. $\widetilde{T}_{d,N,p}$ is invertible, and the perturbed insertion $\widetilde{I}_{N,p}(v, x; U)$ built with $\widetilde{T}_{d,N,p}^{-1}$ on the same stencil basis satisfies the exact identity
   $$
   \widetilde{I}_{N,p}(v, x; U) = I_{N,p}\bigl((I + E_{d,N,p})^{-1} v, x; U\bigr).
   $$
2. If $|C_{N,p}(w_1, \dots, w_n; f)| \le B_p(f) \prod_{i=1}^n \|w_i\|$ for all $w_i \in V_{d_i}$ (which holds uniformly in $N \ge N_0$ by multilinearity `YM.Family.ensemble` and fixed-volume convergence), then the perturbed smeared correlator $\widetilde{C}_{N,p}(v; f)$ satisfies the **condition-number-free** bound
   $$
   \bigl|\widetilde{C}_{N,p}(v; f) - C_{N,p}(v; f)\bigr| \le B_p(f)\left(\prod_{i=1}^n \|v_i\|\right)\left[\prod_{i=1}^n \frac{1}{1 - \varepsilon_{d_i, N, p}} - 1\right].
   $$
3. In particular, if $\lim_{N\to\infty} \varepsilon_{d,N,p} = 0$ for each fixed $d, p$, then $\lim_{N\to\infty} \widetilde{C}_{N,p}(v; f) = \lim_{N\to\infty} C_{N,p}(v; f) = S_p(v; f)$ for every allowed separated test function $f$.

#### Part 3B (Exact Periodic Stencil-Footprint Disjointness Threshold)
For any separated test function $f \in C_c^\infty(\mathrm{separated}_n)$ satisfying `suitable p f` (`PublicWilson.lean:72–75`), define
$$
\delta_{\mathrm{sep}}(f) := \inf_{(y_1,\dots,y_n) \in \operatorname{supp}(f)} \min_{i \ne j} \|y_i - y_j\|_\infty > 0, \qquad \delta_{\mathrm{seam}}(f, p) := \frac{L_p}{2} - \sup_{(y_1,\dots,y_n) \in \operatorname{supp}(f)} \max_{i,\mu} |y_{i,\mu}| > 0,
$$
and let $R_d := \max_{z \in S_d} \|z\|_\infty$ be the $\ell^\infty$-radius of the stencil `(C.localSection d).stencil`. Whenever the lattice spacing $a_N = D_N^{-1}$ satisfies
$$
a_N (R_{d_i} + R_{d_j}) < \min\bigl(\delta_{\mathrm{sep}}(f),\ 2\delta_{\mathrm{seam}}(f, p)\bigr) \quad (\forall\, i \ne j) \qquad \text{and} \qquad a_N R_{d_i} < \delta_{\mathrm{seam}}(f, p) \quad (\forall\, i),
$$
for every lattice tuple $(x_1, \dots, x_n) \in \Lambda_{N,p}^n$ with $(a_N x_1, \dots, a_N x_n) \in \operatorname{supp}(f)$, the $n$ translated periodic footprints $\operatorname{footprint}(S_{d_i}, x_i) \subset \Lambda_{N,p}$ are strictly pairwise site-disjoint (hence link-disjoint) and lie strictly inside the open fundamental cell $(-L_p/2, L_p/2)^4$.

#### Proof of Theorem 3
**Part 3A:** Since $\|E_{d,N,p}\| \le \varepsilon_{d,N,p} < 1$, the Neumann series $(I + E_{d,N,p})^{-1} = \sum_{k=0}^\infty (-E_{d,N,p})^k$ converges with $\|(I + E_{d,N,p})^{-1} - I\| \le \frac{\varepsilon_{d,N,p}}{1 - \varepsilon_{d,N,p}}$. Since $\widetilde{T}_{d,N,p} = (I + E_{d,N,p}) T_{d,N,p}$, we have $\widetilde{T}_{d,N,p}^{-1} = T_{d,N,p}^{-1}(I + E_{d,N,p})^{-1}$. Because `initial` is linear in its coefficient argument (`YM/Source/Insertion.lean:77–79`, `YM/Source/Construction.lean:105–114`), $\widetilde{I}_{N,p}(v, x; U) = I_{N,p}(\tilde{v}, x; U)$ where $\tilde{v} = (I + E_{d,N,p})^{-1} v = v + \eta$ with $\|\eta\| \le \frac{\varepsilon_{d,N,p}}{1 - \varepsilon_{d,N,p}}\|v\|$. Hence $\widetilde{C}_{N,p}(v; f) = C_{N,p}(v_1 + \eta_1, \dots, v_n + \eta_n; f)$. Expanding by multilinearity over all nonempty subsets $\emptyset \ne J \subseteq \{1, \dots, n\}$ and applying the bound on $|C_{N,p}|$ gives
$$
\bigl|\widetilde{C}_{N,p}(v; f) - C_{N,p}(v; f)\bigr| \le B_p(f)\left(\prod_{i=1}^n \|v_i\|\right)\sum_{\emptyset \ne J \subseteq \{1,\dots,n\}} \prod_{i \in J} \frac{\varepsilon_{d_i, N, p}}{1 - \varepsilon_{d_i, N, p}} = B_p(f)\left(\prod_{i=1}^n \|v_i\|\right)\left[\prod_{i=1}^n \left(1 + \frac{\varepsilon_{d_i,N,p}}{1 - \varepsilon_{d_i,N,p}}\right) - 1\right],
$$
and $1 + \frac{\varepsilon}{1 - \varepsilon} = \frac{1}{1 - \varepsilon}$.

**Part 3B:** For any $y_i = a_N x_i, y_j = a_N x_j$ in $\operatorname{supp}(f)$ ($i \ne j$), there is an axis $\mu$ with $|y_{i,\mu} - y_{j,\mu}| \ge \delta_{\mathrm{sep}}(f)$. Since $|y_{i,\mu}|, |y_{j,\mu}| \le \frac{L_p}{2} - \delta_{\mathrm{seam}}(f, p)$, we also have $|y_{i,\mu} - y_{j,\mu}| \le L_p - 2\delta_{\mathrm{seam}}(f, p)$, so $L_p - |y_{i,\mu} - y_{j,\mu}| \ge 2\delta_{\mathrm{seam}}(f, p)$. Thus the periodic distance in coordinate $\mu$ satisfies
$$
\operatorname{dist}_{\mathbb{R}/L_p\mathbb{Z}}(y_{i,\mu}, y_{j,\mu}) = \min\bigl(|y_{i,\mu} - y_{j,\mu}|,\ L_p - |y_{i,\mu} - y_{j,\mu}|\bigr) \ge \min\bigl(\delta_{\mathrm{sep}}(f),\ 2\delta_{\mathrm{seam}}(f, p)\bigr) > a_N(R_{d_i} + R_{d_j}).
$$
Any site in $\operatorname{footprint}(S_{d_i}, x_i)$ has coordinate within $a_N R_{d_i}$ of $y_{i,\mu}$ modulo $L_p$, so by the triangle inequality no site can lie in both footprints. Similarly, $|y_{i,\mu}| + a_N R_{d_i} \le \frac{L_p}{2} - \delta_{\mathrm{seam}}(f, p) + a_N R_{d_i} < \frac{L_p}{2}$, keeping every footprint strictly inside the open fundamental cell. $\blacksquare$

---

## Part III. Scope, Caveats, and Open Parts

1. **No universality over arbitrary trajectories or actions:** Theorem 2 proves exact global finite-torus energy, free-energy, and KL-divergence comparisons between planar Symanzik ($c_1 \le 0$) and Wilson actions at *fixed* $(N, p, \beta)$, and Theorem 1 proves exact matching of the one-loop slope $b_*(\rho) = \frac{11 C_{\mathfrak{g}}(\rho)}{24\pi^2}$. They do **not** prove nonperturbative continuum-limit equality (universality) between Wilson and Symanzik/mixed-action limits as $a_N \to 0$ along arbitrary trajectories, nor do they extend `YM-D6` from the selected gentle odd-block spacing sequence $a_N = D_N^{-1}$ to arbitrary sequences $a_k \to 0$.
2. **Fixed boundary conditions & separated test functions:** All comparisons hold on the periodic 4-torus $\Lambda_{N,p}$ with separated compactly supported test functions (`SeparatedTest n`). Coincident points, non-periodic boundary conditions, conventional local field identification (`YM-D15`, cf. `#4204`), and the infinite-volume mass gap (`YM-E1`/`YM-E5`/`YM-E6`) remain open.
