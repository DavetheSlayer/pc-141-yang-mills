# YM-D6 Results Summary

## 1. Independent Lean Witness Audit (`OpenAI-YM-20261028@3456e5e`)
- **Axioms / `sorry`:** Zero `sorry` or custom axioms outside the challenge stub `Challenge.lean:6`; `comparator.json` and `VerifyJoint.lean` restrict to `[propext, Quot.sound, Classical.choice]` and replay all 17 headlines in `verification/joint-headlines.txt`.
- **Full witness chain verified:** `Solution.lean` (`YangMills.jointExistence`) $\leftarrow$ `Construction.lean` (`YangMills.constructed`) $\leftarrow$ `WilsonBridge.lean` (`wilsonFamily`, `energy_eq`, `law_eq`, `smear_eq`, `fromWilson`) + `HierarchyBridge.lean` (`regular`, `wilsonLimit`) $\leftarrow$ `YM/Pert/Asymptotics/RawAxis.lean` (`b0`, `zeroUp_bound`) + `YM/Gauge/Colors.lean`/`Casimir.lean` (`casimir`, `slopeConstant`, `casimir_pos`) + `YM/Lattice/Scale.lean` (`Schedule`, `denominator`, `Gentle`) + `YM/Source/Local.lean`/`Insertion.lean`/`Construction.lean` (`SectionData`, `TransferData.cylinder`, `YM.Family.O`, `Makes`) + `YM/Extraction/Limits.lean`/`YM/FullVolume/Profiles.lean` (`Ordered`, `PositionsUV`).
- **Public vs. constructed slope:** `ChallengeSpec.lean:12–14` only requires `∃ slope > 0`, while `HierarchyBridge.lean:16–25` witnesses the exact universal slope $2 b_0 = 11 C_{\mathfrak{g}} / (24\pi^2)$.

## 2. New Strict Mathematical Theorems Proved
- **Theorem 1 (Representation-Normalized Casimir Classification):** Exact formula $C_{\mathfrak{g}}(\rho) = \frac{2 h^\vee \dim(\rho)}{I_2(\rho)}$ for all compact simple $G \subset U(m)$ under `YM.Gauge.Colors` normalization, giving $C_{\mathfrak{g}}(\mathrm{adj}) = \dim(\mathfrak{g})$, closed forms for all classical ($A_n, B_r, C_n, D_r$) and exceptional ($G_2, F_4, E_6, E_7, E_8$) minimal embeddings, and exact slope ratios across locally isomorphic embeddings ($SU(2)/SO(3) = 8/3$, $Sp(2)/SO(5) = 8/5$, $SU(4)/SO(6) = 4/3$).
- **Theorem 2 (Finite-Torus Regularisation Comparison):**
  - *Part 2A:* Exact tree-level coupling matching $\beta_{\mathrm{eff}} = \sum_r \frac{C_{\mathfrak{g}}(\rho_0)}{C_{\mathfrak{g}}(\rho_r)}\beta_r$, exact pointwise $SU(N)$ fundamental–adjoint identity $e_A(U) = \frac{N^2}{N^2-1}(2 e_F - e_F^2 - y^2)$ with global bound $0 \le e_A \le \frac{2N^2}{N^2-1} e_F$ and $SU(2)$ small-field two-sided bound.
  - *Part 2B:* Exact global coercivity sandwich $E_W(U) \le E_{\mathrm{Sym}}(U) \le (1 - 8 c_1) E_W(U)$ (sharp constant $8$) for every planar Symanzik action with $c_0 + 8 c_1 = 1$, $c_1 \le 0$ (Wilson, Lüscher–Weisz, Iwasaki, DBW2) on every finite 4-torus $\Lambda_{N,p}$ ($L_p D_N \ge 3$), implying volume- and cutoff-uniform free-energy bounds $f_W(\beta) \le f_{\mathrm{Sym}}(\beta) \le f_W((1-8c_1)\beta)$ and KL-divergence bound $D_{\mathrm{KL}}(\mu_{\mathrm{Sym}}(\beta)\|\mu_W(\beta)) \le (-8c_1)\beta\,\mathbb{E}_{\mu_W(\beta)}[E_W]$.
- **Theorem 3 (Calibration-Drift Stability & Periodic Stencil Disjointness):**
  - *Part 3A:* Condition-number-free reference-scale perturbation bound $|\widetilde{C}_{N,p}(v; f) - C_{N,p}(v; f)| \le B_p(f)(\prod_i \|v_i\|)(\prod_i (1 - \varepsilon_{d_i,N,p})^{-1} - 1)$ whenever $\|\widetilde{T}_{d,N,p} T_{d,N,p}^{-1} - I\| \le \varepsilon_{d,N,p} < 1$, preserving fixed-volume UV limits as $\varepsilon_{d,N,p} \to 0$ without bounding $\|T_{d,N,p}^{-1}\|$.
  - *Part 3B:* Explicit periodic 4-torus stencil-footprint disjointness threshold $a_N(R_{d_i} + R_{d_j}) < \min(\delta_{\mathrm{sep}}(f), 2\delta_{\mathrm{seam}}(f, p))$.

## 3. Zero-Trust Verification
- `python3 -I -B verify_certificate.py`: exit `0`, `ALL_CHECKS_PASSED` in `2.6266s`, using `fractions.Fraction` ONLY (zero floats, zero `math` imports), with **9 negative controls** (`NC1`–`NC8` mathematical + `NC9` `python3 -O` exit `2`).

## 4. Open Parts & Caveats
- Does not establish nonperturbative continuum-limit universality across different lattice actions or arbitrary spacing sequences $a_k \to 0$.
- Does not address field identification (`YM-D15`, cf. `#4204`), coincident points, non-periodic boundary conditions, or the infinite-volume mass gap.
