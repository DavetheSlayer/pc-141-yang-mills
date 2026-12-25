# PC-141 Block YM-R10 — Results Summary

**Block:** `YM-R10` (*Nonexplosion in the 3D pure stochastic equation*)  
**Prior Physics Commons issues for YM-R10:** None (`0` existing issues).  
**Status:** Substantial structural, quantitative, discrete-lattice, and conditional advances certified in exact rational arithmetic; **unconditional continuum nonexplosion $\mathbb{P}_x(\zeta = \infty) = 1$ in the CCHS24 distributional orbit space $\mathfrak{O}$ remains open**.

## Exact Comparison Against Prior Baselines

| Aspect | Prior Baseline ([CCHS24], [CS26], [Sev26], [AS26]) | New YM-R10 Certified Results |
|---|---|---|
| **Pure YM vs $\Phi^4_3$ cubic coercivity** | Qualitative remark that gauge invariance obstructs scalar $\Phi^4_3$ damping; [Sev26] adds bare mass (breaking gauge covariance by [CS26] YM-R5) | **Theorem 1:** Exact Gram identity $\mathcal{Q}_4(A) = (\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2)$, sharp envelope $0 \le \mathcal{Q}_4(A) \le \frac{2}{3}|A|^4$, codimension-$4$ Abelian null cone $\mathcal{N}_{\mathrm{ab}}$, and sharp transverse bound $\mathcal{Q}_4(A) \le 4\lambda_2(A)|A|^2$ |
| **Bare $L^{2p}$ Lyapunov functionals for 3D DeTurck–YM** | No explicit closed-form counterexample ruling out $L^{2p}$ monotonicity in Coulomb gauge | **Theorem 2:** Exact Hodge–DeTurck factorization $\langle A,\mathcal{D}(A)\rangle_{L^2} = -\|d^*A\|_2^2 - \frac{1}{2}\sum_{i,j}\|F_{ij}+\frac{1}{2}[A_i,A_j]\|_2^2 + \frac{1}{8}\int\mathcal{Q}_4(A)$ (discriminant $\frac{1}{4}>0$, sharp constant $\frac{1}{8}$ attained at $b=-\frac{2}{3}k$) + closed-form divergence-free invariant submanifold ($\dot{a}=-(k+b)^2a$, $\dot{b}=-a^2(k+b)$, first integral $(k+b)^2-a^2=\mathrm{const}$) with strictly positive $L^{2p}$ growth for **all** $1 \le p \le \infty$ on $b \in (-k,-k/2)$ |
| **3D curvature $L^{2p}$ vs $L^2$ dissipation** | Råde $L^2$ deterministic monotonicity; no sharp $SU(2)$ magnetic-stretching constant in DeTurck flow | **Theorem 3:** Exact 3D Weitzenböck–Bochner equation $\frac{1}{2}\partial_t|B|^2 = \frac{1}{2}\Delta|B|^2 - |D_A B|^2 - 6\det(B)$ (identical for YM gradient flow and DeTurck–YM via $\langle F_{ij},[d^*A,F_{ij}]\rangle\equiv 0$), sharp rational Hadamard bound $(-6\det B)^2 \le \frac{4}{3}|B|^6$ (attained at $B=-cI_3$), and exact global $L^2$ cancellation $\int(|D_A B|^2+6\det B)=\|d_A^* F\|_2^2$ |
| **3D lattice Wilson-Langevin nonexplosion & UV scaling** | [AS26] tentative stationary limits without arbitrary-initial-data stopped maximal bound or exact UV divergence coefficient | **Theorem 4:** Exact $SU(n)$ Casimir Foster–Lyapunov identity ($\kappa_n = \frac{2(n^2-1)}{n}$: $3$ for $SU(2)$, $\frac{16}{3}$ for $SU(3)$), exact rational stopping-level-uniform Doob maximal bound $\mathbb{E}_{U_0}[\sup_{s\le T} S_W(U_{s\wedge\tau_R})] \le (1+\frac{2}{\beta})(S_W(U_0)+3|P|T)+1$, and exact physical-time UV-divergence law $36 L^3 a^{-5}$ (lattice-time $\frac{36 L^3}{g_0^2}a^{-4}$) |
| **Conditional $L^2$ nonexplosion criterion** | Standard $L^\infty$ Grönwall bounds fail to separate Abelian-cone drift from non-Abelian modes | **Theorem 5:** Sharp transverse Grönwall criterion $\frac{d}{dt}\|A\|_2^2 \le (\|\lambda_2(A)\|_\infty + 2C + 1)\|A\|_2^2 + \|f\|_2^2$ — finite-time $L^2$-explosion requires $\int_0^{T^*}\|\lambda_2(A)\|_\infty\,ds = +\infty$ (Abelian direction $\lambda_1$ alone cannot cause blow-up) |

## Verification Receipt

- **Command:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-r10/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED (5 theorems, 8/8 negative controls, exact rationals, 67 ms)`
- **`-O` refusal check:** `python3 -O .../verify_certificate.py` exits with code `2` (`ERROR: Refusing to run under -O (assertions disabled).`)
- **AST audit:** `AST_AUDIT_CLEAN` — zero `float` constants, zero `float()` calls, zero `math.*` imports, pure stdlib `fractions.Fraction`.

## Deliverables

- `/workspace/yang-mills/rmpr4/pc141/ym-r10/proof.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-r10/verify_certificate.py`
- `/workspace/yang-mills/rmpr4/pc141/ym-r10/check_output.txt`
- `/workspace/yang-mills/rmpr4/pc141/ym-r10/RESULTS.md`
- `/workspace/yang-mills/rmpr4/pc141/ym-r10/log.md`
