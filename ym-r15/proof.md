# YM-R15: Non-Perturbative Decompactification, Electric-Flux Sector Decoupling, Free-Gap Obstruction, and Spectral-Gap Persistence for Twisted 4D $SU(2)$ Lattice Yang–Mills Theory

**Problem:** Physics Commons PC-141 (*Yang–Mills existence and mass gap*), roadmap node **YM-R15** (*Decompactification of the twisted weak-coupling theory*), building on **YM-R12** (T. Misumi, `arXiv:2612.00849v1`, and the `YM-R12` audit `#6909`) and **YM-A7** (*Gap from a dense set of time correlations*).

**Claim scope:** Unconditional partial result for `YM-R15`. We establish four self-contained theorems (with every rational, algebraic, combinatorial, and analytic certificate verified in pure Python 3 `fractions.Fraction` arithmetic via `verify_certificate.py`):
1. **Theorem 1 (All-coupling twisted-vs-untwisted decompactification bounds):** Exact non-negativity of the 't Hooft vortex free energy, exact single-plaquette $SU(2)$ Riccati–Bessel upper bound, exact $O(b/N^2)$ two-sided free-energy density comparison for all $b > 0$, $M_0, M_1 \ge 2$, $N \ge 2$, and exact Griffiths convexity comparison for all local center-neutral observables and physical-time transfer pairings.
2. **Theorem 2 (Exact $\mathbb{Z}_2^2$ sector decomposition and strong-coupling exponential decompactification + linear-in-$N$ winding decoupling):** Exact orthogonal decomposition $\mathcal{H}_{b,N}^{(1)} = \bigoplus_{e \in \mathbb{Z}_2^2} \mathcal{H}_{b,N}^{(1),e}$ with exact local-neutral decoupling for all $b > 0$ and $N \ge 2$, together with a self-contained Kotecký–Preiss polymer proof for $0 < b \le \frac{1}{1000}$ proving both exponential vortex free-energy decay $0 \le f_b^{(0)} - f_b^{(1)} \le \frac{1}{2 N^2}(612 b)^{N^2}$ and the uniform-in-$M_1$ linear-in-$N$ winding-sector mass gap $a m_e(b, N) \ge N \log(\frac{1}{612 b})$ for all $e \in \{(1,0), (0,1), (1,1)\}$.
3. **Theorem 3 (Exact rational free-gap envelope, no-go theorem for free-gap trajectories, and asymptotic-freedom crossover law):** Unconditional all-$N \ge 2$ polynomial-certified envelope for $\omega_0(N) = 2\operatorname{arsinh}(\sin\frac{\pi}{2N})$, unconditional no-go theorem showing that any decompactification trajectory remaining in the free-gap regime has vanishing physical gap in *both* the full and neutral sectors, and the exact $SU(2)$ two-loop asymptotic-freedom crossover curve $N_{\mathrm{cross}}(b)$.
4. **Theorem 4 (Discrete-to-continuum `YM-A7` spectral-gap persistence and untwisted identification on the surviving neutral sector):** Unconditional Osterwalder–Schrader GNS reconstruction strictly inside the surviving neutral sector $e = (0,0)$, proof that $\liminf_{k\to\infty} m_{\mathrm{neutral}}^{\mathrm{phys}} \ge m > 0$ suffices for $\sigma(H_\infty) \subset [m, \infty)$ independently of winding-sector divergence, and unitary equivalence with the untwisted continuum limit whenever twisted-vs-untwisted local neutral pairings vanish in the limit.

The existence of an interacting 4D $SU(2)$ continuum limit with positive physical mass gap at weak coupling along an asymptotic-freedom trajectory (`YM-E5`/`YM-E6` and the full weak-coupling construction of `YM-R15`) remains open.

---

## 1. Lattice Setup and Conventions

Let $\Lambda_{M_0, M_1, N} := \Lambda_2 \times T_N^2$, where:
- $\Lambda_2$ is either the open rectangle $\{0, \dots, M_0 - 1\} \times \{0, \dots, M_1 - 1\} \subset \mathbb{Z}^2$ or the periodic 2-torus $(\mathbb{Z}/M_0\mathbb{Z}) \times (\mathbb{Z}/M_1\mathbb{Z})$ in the two noncompact directions $\mu \in \{0, 1\}$ ($0$ = Euclidean time, $1$ = noncompact space), with $M_0, M_1 \ge 2$;
- $T_N^2 := (\mathbb{Z}/N\mathbb{Z})^2$ ($N \ge 2$) is the compact 2-torus in directions $\mu \in \{2, 3\}$, with physical size $L = aN$ at lattice spacing $a > 0$.

Each oriented link $e = (x, \mu)$ carries a variable $U_e \in SU(2)$ (with $U_{(x+\hat\mu, -\mu)} = U_{(x,\mu)}^{-1}$) equipped with normalized Haar measure $dU_e$. For each unoriented plaquette $p = (x; \mu, \nu)$ ($\mu < \nu$), let $U_p := U_{(x,\mu)} U_{(x+\hat\mu,\nu)} U_{(x+\hat\nu,\mu)}^{-1} U_{(x,\nu)}^{-1} \in SU(2)$. Following `YM-A1` and Challenge `#4208`, the bare coupling is $b = \frac{2}{g_0^2} = \frac{\beta_W}{2} > 0$, so the Wilson Boltzmann weight is
$$d\mu_b^{(n)}(U) := \frac{1}{Z_b^{(n)}} \exp\!\Bigl(b \sum_{p \in \mathcal{P}} \zeta_p^{(n)} \operatorname{Tr} U_p\Bigr) \prod_{e \in \mathcal{E}} dU_e, \qquad n \in \{0, 1\},$$
where $\operatorname{Tr}$ is the defining 2-dimensional trace ($\operatorname{Tr} U \in [-2, 2]$ for all $U \in SU(2)$), $\zeta_p^{(0)} \equiv +1$ (untwisted sector), and in the twisted sector ($n = 1$, one unit of magnetic 't Hooft flux in the compact $(2,3)$-plane),
$$\zeta_p^{(1)} := \begin{cases} -1 & \text{if } p \in \mathcal{P}_* := \{(x_\parallel; N-1, 0; 2, 3) : x_\parallel \in \Lambda_2\}, \\ +1 & \text{otherwise.} \end{cases}$$
Let $f_b^{(n)}(M_0, M_1, N) := \frac{1}{M_0 M_1 N^2} \log Z_b^{(n)}(M_0, M_1, N)$ denote the free-energy density per lattice site.

### Exact Static $\mathbb{Z}_2$ Translation Covariance on $T_N^2$
For any fixed compact link $(y_2, y_3; \mu) \in T_N^2 \times \{2, 3\}$, the static $\mathbb{Z}_2$ sheet transformation
$$U_{(x_\parallel, y_2, y_3; \mu)} \longmapsto -U_{(x_\parallel, y_2, y_3; \mu)} \qquad (\forall x_\parallel \in \Lambda_2)$$
leaves every $(0, \mu)$ and $(1, \mu)$ plaquette invariant (each contains two flipped links, $(-1)(-1) = +1$, for both open and periodic $\Lambda_2$) and flips $\zeta_p^{(1)}$ on the two $(2,3)$-plaquettes adjacent to $(y_2, y_3; \mu)$ uniformly across all $x_\parallel \in \Lambda_2$. Composing such flips moves the twist sheet $\mathcal{P}_*$ to any position $(x_2^*, x_3^*) \in T_N^2$ without changing $Z_b^{(1)}$. Consequently, $\langle \zeta_p^{(1)} \operatorname{Tr} U_p \rangle_b^{(1)}$ is strictly independent of $(x_2, x_3) \in T_N^2$.

---

## 2. Theorem 1: All-Coupling Twisted-vs-Untwisted Decompactification Bounds

**Theorem 1.** *For every $b > 0$, every $M_0, M_1 \ge 2$ (open or periodic $\Lambda_2$), and every integer $N \ge 2$:*
1. *(Positivity of the 't Hooft vortex free energy)* $0 < Z_b^{(1)}(M_0, M_1, N) \le Z_b^{(0)}(M_0, M_1, N)$.
2. *(Universal single-plaquette $SU(2)$ Riccati–Bessel bound)* For every plaquette $p \in \mathcal{P}$ and $n \in \{0, 1\}$,
   $$\bigl|\langle \zeta_p^{(n)} \operatorname{Tr} U_p \rangle_b^{(n)}\bigr| \le 2 \frac{I_2(12 b)}{I_1(12 b)} < \min\!\Bigl(6 b,\; \frac{48 b}{3 + \sqrt{9 + 576 b^2}},\; 2 - \frac{1}{4b + 1}\Bigr).$$
3. *(Exact $O(b/N^2)$ free-energy decompactification bound)*
   $$0 \le f_b^{(0)}(M_0, M_1, N) - f_b^{(1)}(M_0, M_1, N) \le \frac{4 b}{N^2} \frac{I_2(12 b)}{I_1(12 b)} < \frac{4 b}{N^2} \min\!\Bigl(3 b,\; 1 - \frac{1}{8b + 2}\Bigr).$$
   In particular, along any asymptotic-freedom decompactification trajectory with $b(a) = O(\log(1/a))$ and $N = L/a \to \infty$, $0 \le f_{b(a)}^{(0)} - f_{b(a)}^{(1)} = O((\log N)/N^2) \to 0$.
4. *(Griffiths convexity comparison for local center-neutral observables)* Let $\mathcal{O}(U)$ be any local gauge-invariant center-neutral observable with $\|\mathcal{O}\|_\infty \le K$ whose support in $T_N^2$ lies inside a box of side length $r < N - 1$, and let $\tilde{\mathcal{O}}_x$ be its $\zeta^{(1)}$-covariant translate. For every $J \in \mathbb{R}$, the source-perturbed free-energy densities $f_{b,J}^{(n)} := \frac{1}{M_0 M_1 N^2} \log \int \exp(b \sum_p \zeta_p^{(n)} \operatorname{Tr} U_p + J \sum_x \tilde{\mathcal{O}}_x^{(n)}) \prod_e dU_e$ satisfy
   $$\bigl|f_{b,J}^{(0)} - f_{b,J}^{(1)}\bigr| \le \frac{4 b + 2 |J| K (r+1)^2}{N^2}.$$
   Consequently, for every $h > 0$,
   $$\frac{f_{b,0}^{(0)} - f_{b,-h}^{(0)}}{h} - \frac{8b + 2h K(r+1)^2}{h N^2} \le \langle \tilde{\mathcal{O}} \rangle_b^{(1)} \le \frac{f_{b,h}^{(0)} - f_{b,0}^{(0)}}{h} + \frac{8b + 2h K(r+1)^2}{h N^2}.$$
   In particular, if $f_{b,J}^{(0)}$ has bounded second derivative $\chi_{\mathcal{O}} := \sup_{|J| \le h} \partial_J^2 f_{b,J}^{(0)} < \infty$, optimizing $h = \sqrt{16 b / (\chi_{\mathcal{O}} N^2)}$ yields
   $$\bigl|\langle \tilde{\mathcal{O}} \rangle_b^{(1)} - \langle \mathcal{O} \rangle_b^{(0)}\bigr| \le \frac{4\sqrt{b\,\chi_{\mathcal{O}}}}{N} + \frac{2 K (r+1)^2}{N^2}.$$

### Proof of Theorem 1

**Part 1.** Slice $\Lambda_2 \times T_N^2$ along the periodic compact direction $x_2 \in \mathbb{Z}/N\mathbb{Z}$. Let $\mathcal{T}_2$ be the gauge-invariant Wilson transfer matrix along $x_2$ acting on $L^2(SU(2)^{E_{\mathrm{slice},2}})$:
$$\mathcal{T}_2(U, U') = e^{\frac{1}{2} S_{\mathrm{slice}}(U)} \Bigl(\int \prod_{e_\parallel} dV_{e_\parallel} \exp\!\Bigl(b \sum_{p_{\mathrm{bridge}}} \operatorname{Tr} U_{p_{\mathrm{bridge}}}\Bigr)\Bigr) e^{\frac{1}{2} S_{\mathrm{slice}}(U')}.$$
Expanding each bridging plaquette weight in irreducible $SU(2)$ characters,
$$\exp(b \operatorname{Tr}(A B^{-1})) = \sum_{j \in \frac{1}{2}\mathbb{Z}_{\ge 0}} c_j(b) \chi_j(A B^{-1}) = \sum_{j} c_j(b) \sum_{m,m'} D_{mm'}^j(A) \overline{D_{mm'}^j(B)},$$
with $c_j(b) = \frac{2j+1}{b} I_{2j+1}(2b) > 0$ (verified via Weyl integration $\frac{2}{\pi}\int_0^\pi \sin\theta \sin((2j+1)\theta) e^{2b\cos\theta} d\theta = I_{2j}(2b) - I_{2j+2}(2b) = \frac{2j+1}{b} I_{2j+1}(2b)$), each bridging factor is a positive-definite kernel. By the Schur product theorem and Haar integration over the bridging links $V$, $\mathcal{T}_2$ is a positive self-adjoint trace-class operator ($\mathcal{T}_2 \ge 0$) with $Z_b^{(0)} = \operatorname{Tr}(\mathcal{T}_2^N)$.

Define the unitary involution $C_3$ on $L^2(SU(2)^{E_{\mathrm{slice},2}})$ flipping $U_{(x_\parallel, x_3=0; 3)} \mapsto -U_{(x_\parallel, x_3=0; 3)}$ for all $x_\parallel \in \Lambda_2$. Every $(0,3)$ and $(1,3)$ slice plaquette contains two links from this static sheet (for both open and periodic $\Lambda_2$), so $C_3$ preserves $S_{\mathrm{slice}}$; flipping both $U$ and $U'$ preserves every $(2,3)$-bridging plaquette, so $[C_3, \mathcal{T}_2] = 0$. Inserting $C_3$ into the trace flips $U'$ on $(x_\parallel, 0; 3)$ only in the gluing step between slices $x_2 = N - 1$ and $x_2 = 0$, reversing the sign of precisely the twist plaquettes $\mathcal{P}_*$. Thus $Z_b^{(1)} = \operatorname{Tr}(\mathcal{T}_2^N C_3)$. Simultaneously diagonalizing $\mathcal{T}_2 \ge 0$ (eigenvalues $\mu_k \ge 0$) and $C_3$ (eigenvalues $\epsilon_k \in \{\pm 1\}$) yields
$$0 < Z_b^{(1)} = \sum_k \epsilon_k \mu_k^N \le \sum_k \mu_k^N = Z_b^{(0)}.$$

**Part 2.** Fix any plaquette $p$ and one of its links $e_1$, and condition on all other links $U_{e'}$ ($e' \ne e_1$). Write the 6 plaquettes touching $e_1$ as $U_{e_1} V_m$ ($m = 1, \dots, 6$, $V_m \in SU(2)$) with signs $\eta_m = \zeta_{p_m}^{(n)} \in \{\pm 1\}$ and $p_1 = p$. The conditional density of $U_{e_1}$ is proportional to $\exp(b \operatorname{Tr}(U_{e_1} W))$ where $W = \sum_{m=1}^6 \eta_m V_m$. Since $SU(2) \cong S^3 \subset \mathbb{H} \cong \mathbb{R}^4$ is closed under real linear combinations up to non-negative scaling, there exist $r \in [0, 6]$ and $V_0 \in SU(2)$ such that $W = r V_0$. Changing variables $U = U_{e_1} V_0$ and using $\int_{SU(2)} U e^{2br \cos\theta} dU = \frac{I_2(2br)}{I_1(2br)} I_2$ (by conjugation invariance and Weyl integration),
$$\mathbb{E}\bigl[\eta_1 \operatorname{Tr}(U_{e_1} V_1) \mid U_{\ne e_1}\bigr] = \eta_1 \frac{\operatorname{Tr}(V_0^{-1} V_1)}{2} \cdot 2\frac{I_2(2br)}{I_1(2br)}.$$
Taking absolute values and using $|\frac{1}{2}\operatorname{Tr}(V_0^{-1} V_1)| \le 1$, $r \le 6$, and monotonicity of $x \mapsto r(x) := I_2(x)/I_1(x)$ on $[0, \infty)$ (since $r'(x) > 0$, see below), we obtain $|\langle \zeta_p^{(n)} \operatorname{Tr} U_p \rangle_b^{(n)}| \le 2 I_2(12b)/I_1(12b)$.

To bound $r(x) = I_2(x)/I_1(x)$ for all $x > 0$:
- From the power series $I_\nu(x) = \sum_{k=0}^\infty \frac{(x/2)^{\nu+2k}}{k!(\nu+k)!}$ and $\frac{1}{k+2} \le \frac{1}{2}$, we have $r(x) < \frac{x}{4}$ for all $x > 0$ (strict since $\frac{1}{k+2} < \frac{1}{2}$ for $k \ge 1$).
- From the Bessel identities $I_1' = I_2 + \frac{1}{x} I_1$ and $I_2' = I_1 - \frac{2}{x} I_2$, $r(x)$ satisfies the Riccati ODE
  $$r'(x) = 1 - \frac{3}{x} r(x) - r(x)^2, \qquad \lim_{x\to 0^+} \frac{r(x)}{x} = \frac{1}{4}.$$
  Let $B_0(x) := \frac{2x}{3 + \sqrt{9 + 4x^2}}$ be the unique positive root of $1 - \frac{3}{x} B - B^2 = 0$. Since $B_0(x) = \frac{x}{3} + O(x^3) > r(x)$ near $0^+$ and $B_0'(x) = \frac{6}{\sqrt{9+4x^2}(3+\sqrt{9+4x^2})} > 0$ on $(0, \infty)$, at any putative first crossing $r(x_0) = B_0(x_0)$ we would have $r'(x_0) = 0 < B_0'(x_0)$, impossible. Thus $r(x) < B_0(x)$ for all $x > 0$ (which also gives $r'(x) > 0$ everywhere!).
- Finally, setting $u(x) := 1 - \frac{3}{2x+6} = \frac{2x+3}{2x+6}$, exact rational algebra (verified in Suite 1 of `verify_certificate.py`) gives
  $$u(x)^2 + \frac{3}{x} u(x) - 1 = \frac{27 x + 54}{x(2x + 6)^2} > 0 \qquad (\forall x > 0),$$
  hence $B_0(x) < 1 - \frac{3}{2x + 6}$. Substituting $x = 12 b$ gives all three upper bounds in Part 2.

**Part 3.** Writing $Z_b^{(1)} / Z_b^{(0)} = \langle \exp(-2b \sum_{p \in \mathcal{P}_*} \operatorname{Tr} U_p) \rangle_b^{(0)}$ and applying Jensen's inequality gives
$$\log Z_b^{(0)} - \log Z_b^{(1)} \le 2b \sum_{p \in \mathcal{P}_*} \langle \operatorname{Tr} U_p \rangle_b^{(0)} \le 2b\, M_0 M_1 \cdot 2\frac{I_2(12b)}{I_1(12b)} = 4b\, M_0 M_1 \frac{I_2(12b)}{I_1(12b)}.$$
Dividing by $M_0 M_1 N^2$ and combining with Part 1 yields Part 3.

**Part 4.** Since $\mathcal{O}$ has compact $(2,3)$-span $\le r$, at most $(r+1)^2$ translates $\tilde{\mathcal{O}}_x$ per base site $x_\parallel \in \Lambda_2$ overlap the twist sheet $\mathcal{P}_*$. Pointwise on every configuration $U$, the log-ratio of the perturbed Boltzmann weights is bounded by $(4b + 2|J|K(r+1)^2) M_0 M_1$, giving $|f_{b,J}^{(0)} - f_{b,J}^{(1)}| \le \frac{4b + 2|J|K(r+1)^2}{N^2}$. By convexity of $J \mapsto f_{b,J}^{(1)}$ with $\partial_J|_{J=0} f_{b,J}^{(1)} = \langle \tilde{\mathcal{O}} \rangle_b^{(1)}$,
$$\frac{f_{b,0}^{(1)} - f_{b,-h}^{(1)}}{h} \le \langle \tilde{\mathcal{O}} \rangle_b^{(1)} \le \frac{f_{b,h}^{(1)} - f_{b,0}^{(1)}}{h} \qquad (\forall h > 0).$$
Replacing $f^{(1)}$ by $f^{(0)}$ via the pointwise bound yields the stated Griffiths inequality; when $\partial_J^2 f_{b,J}^{(0)} \le \chi_{\mathcal{O}}$ on $[-h, h]$, Taylor's theorem gives $\frac{f_{b,h}^{(0)} - f_{b,0}^{(0)}}{h} - \langle \mathcal{O} \rangle_b^{(0)} \le \frac{1}{2}\chi_{\mathcal{O}} h$, and optimizing $h = \sqrt{16b/(\chi_{\mathcal{O}} N^2)}$ yields the final bound. $\square$

---

## 3. Theorem 2: Exact $\mathbb{Z}_2^2$ Sector Decomposition and Strong-Coupling Decoupling

Let $T_{b,N}^{(1)} \ge 0$ be the Euclidean-time (direction $x_0$) transfer matrix of the twisted theory on $\Lambda_1 \times T_N^2$ ($\Lambda_1 = \mathbb{Z}/M_1\mathbb{Z}$, $M_1 \ge 2$). Because $\zeta_p^{(1)}$ is independent of $x_0$, the exact same Schur-product character expansion as in Theorem 1 shows $T_{b,N}^{(1)}$ is a positive self-adjoint trace-class operator on $\mathcal{H}_{b,N}^{(1)} = L^2(SU(2)^{E_{\mathrm{slice},0}})$. Define the unitary compact center-symmetry involutions $\Gamma_2, \Gamma_3$ on $\mathcal{H}_{b,N}^{(1)}$ by flipping $U_{(x_1, 0, x_3; 2)} \mapsto -U_{(x_1, 0, x_3; 2)}$ (for $\Gamma_2$) and $U_{(x_1, x_2, 0; 3)} \mapsto -U_{(x_1, x_2, 0; 3)}$ (for $\Gamma_3$) for all $x_1 \in \Lambda_1$.

**Theorem 2.**
1. *(Exact $\mathbb{Z}_2^2$ block diagonalization and local-neutral decoupling — all $b > 0$, $M_1 \ge 2$, $N \ge 2$)* The operators $\Gamma_2, \Gamma_3$ satisfy $\Gamma_2^2 = \Gamma_3^2 = I$, $[\Gamma_2, \Gamma_3] = 0$, and $[T_{b,N}^{(1)}, \Gamma_2] = [T_{b,N}^{(1)}, \Gamma_3] = 0$. Hence $\mathcal{H}_{b,N}^{(1)} = \bigoplus_{e \in \mathbb{Z}_2^2} \mathcal{H}_{b,N}^{(1),e}$ orthogonally with $T_{b,N}^{(1)} = \bigoplus_{e \in \mathbb{Z}_2^2} T_{b,N}^{(1),e}$, where $P_e := \frac{1}{4}\sum_{e' \in \mathbb{Z}_2^2} (-1)^{e\cdot e'} \Gamma_2^{e'_2}\Gamma_3^{e'_3}$ projects onto $\mathcal{H}_{b,N}^{(1),e}$. The unique Perron–Frobenius ground state $\Omega_{b,N}^{(1)}$ lies in the neutral sector $\mathcal{H}_{b,N}^{(1),(0,0)}$. Moreover, every gauge-invariant observable $\mathcal{O}$ whose compact support lies in a contractible box of side length $r < N - 1$ commutes with $\Gamma_2$ and $\Gamma_3$, so $\mathcal{O}\Omega_{b,N}^{(1)} \in \mathcal{H}_{b,N}^{(1),(0,0)}$ has identically zero transfer pairing with all three nontrivial winding sectors $e \in \{(1,0), (0,1), (1,1)\}$.
2. *(Strong-coupling exponential decompactification and uniform linear-in-$N$ winding-sector decoupling)* For every $b \in (0, \frac{1}{1000}]$, every $M_0, M_1 \ge 2$, and every $N \ge 2$:
   $$0 \le f_b^{(0)}(M_0, M_1, N) - f_b^{(1)}(M_0, M_1, N) \le \frac{1}{2 N^2} (612 b)^{N^2},$$
   and for each nontrivial winding sector $e \in \{(1,0), (0,1), (1,1)\}$, the lattice winding-sector mass gap $a m_e(b, N) := -\log(\|T_{b,N}^{(1),e}\| / \|T_{b,N}^{(1),(0,0)}\|)$ satisfies the $M_1$-uniform linear lower bound
   $$a m_e(b, N) \ge N \log\!\Bigl(\frac{1}{612 b}\Bigr) > 0.$$

### Proof of Theorem 2

**Part 1.** Commutation of $\Gamma_2, \Gamma_3$ with $T_{b,N}^{(1)}$ holds because flipping a static sheet of direction-$2$ (resp. direction-$3$) links on both slices $U$ and $U'$ flips an even number of links in every plaquette. The integral kernel of $(T_{b,N}^{(1)})^2$ is strictly positive on the connected compact manifold $SU(2)^{E_{\mathrm{slice},0}}$, so by the Perron–Frobenius / Krein–Rutman theorem the top eigenvalue $\lambda_0 > 0$ is simple with a strictly positive eigenfunction $\Omega_{b,N}^{(1)} > 0$. Since $\Gamma_2 \Omega_{b,N}^{(1)} > 0$ is also a top eigenfunction, $\Gamma_2 \Omega_{b,N}^{(1)} = \Omega_{b,N}^{(1)}$ and similarly $\Gamma_3 \Omega_{b,N}^{(1)} = \Omega_{b,N}^{(1)}$, proving $\Omega_{b,N}^{(1)} \in \mathcal{H}_{b,N}^{(1),(0,0)}$. If $\mathcal{O}$ is gauge-invariant and supported in a box $[a_2, a_2+r] \times [a_3, a_3+r] \subset T_N^2$ with $r < N - 1$, then there exist coordinates $y_2 \notin [a_2, a_2+r]$ and $y_3 \notin [a_3, a_3+r]$. Moving the flip sheet of $\Gamma_2$ from $x_2 = 0$ to $x_2 = y_2$ differs by a $\mathbb{Z}_2$-valued local gauge transformation (acting trivially on $\mathcal{O}$), and the moved flip sheet is disjoint from $\operatorname{supp}(\mathcal{O})$, so $[\Gamma_2, \mathcal{O}] = 0$ and likewise $[\Gamma_3, \mathcal{O}] = 0$.

**Part 2 (Self-contained Kotecký–Preiss polymer proof).** Expand $\exp(b \zeta_p \operatorname{Tr} U_p) = c_0(b)\bigl(1 + \sum_{m=1}^\infty (m+1)\beta_{m/2}(b) \zeta_p^m \chi_{m/2}(U_p)\bigr)$, where $c_0(b) = I_1(2b)/b$ and $\beta_{m/2}(b) = I_{m+1}(2b)/I_1(2b)$. Grouping plaquettes into link-connected components gives the exact polymer representation
$$\frac{Z_b^{(\zeta)}}{c_0(b)^{|\mathcal{P}|}} = \sum_{\Gamma} \prod_{\gamma \in \Gamma} w^{(\zeta)}(\gamma),$$
where each polymer $\gamma = (S, j)$ consists of a link-connected plaquette set $S \subset \mathcal{P}$ with spins $j_p = m_p/2 \in \frac{1}{2}\mathbb{Z}_{>0}$, two polymers are incompatible ($\gamma_1 \not\sim \gamma_2$) iff their link-supports intersect, and
$$w^{(\zeta)}(\gamma) = \Bigl(\prod_{p \in S} \zeta_p^{2 j_p} (2j_p + 1) \beta_{j_p}(b)\Bigr) \int \Bigl(\prod_{p \in S} \chi_{j_p}(U_p)\Bigr) \prod_{e \in E(S)} dU_e.$$

We establish four elementary lemmas (all rational constants verified in Suite 2 of `verify_certificate.py`):
- **Lemma 2.1 (Minimal closed surface $|S| \ge 4$).** If $w^{(\zeta)}(\gamma) \ne 0$, every link $e \in E(S)$ belongs to at least two plaquettes of $S$ (since $\int_{SU(2)} \chi_j(U V) dU = 0$ for $j \ge 1/2$). Any two distinct plaquettes share at most 2 links (and share 2 only on a size-2 torus, along opposite sides). Thus $|S| = 1, 2$ are impossible, and for $|S| = 3$ covering all 4 links of $p_1$ forces $p_2$ and $p_3$ to be disjoint and leave 4 uncovered links. Hence $|S(\gamma)| \ge 4$ for all $M_0, M_1, N \ge 2$ (verified exhaustively on $(\mathbb{Z}/2\mathbb{Z})^2$).
- **Lemma 2.2 (Single-plaquette spin weight).** From $I_\nu(2b) = \sum_{r=0}^\infty \frac{b^{\nu+2r}}{r!(\nu+r)!}$ and $\frac{(1+r)!}{(m+1+r)!} \le \frac{1}{(m+1)!}$ for all $r \ge 0, m \ge 1$, we have $\beta_{m/2}(b) \le \frac{b^m}{(m+1)!}$. Since $|\chi_{m/2}(U)| \le m+1$, summing over $m \ge 1$ per plaquette gives
  $$\rho(b) := \sum_{m=1}^{\infty} (m+1)^2 \beta_{m/2}(b) \le \sum_{m=1}^{\infty} \frac{m+1}{m!} b^m = (1+b)e^b - 1 < \frac{9}{4} b \qquad \bigl(0 < b \le \tfrac{1}{500}\bigr),$$
  since $e^b < 1 + b + b^2$ and $2b + b^2 < \frac{1}{4}$ for $b \le \frac{1}{500}$.
- **Lemma 2.3 (Percolation bound for link-connected plaquette sets).** In the plaquette link-adjacency graph $G = (\mathcal{P}, \mathcal{E})$, every plaquette has degree $\Delta \le 4 \times 5 = 20$. Any connected subset $S \ni p_0$ of size $k$ contains a spanning tree of $k-1$ edges, leaving at most $20 k - 2(k-1) = 18 k + 2$ external boundary vertices $|\partial_G S| \le 18 k + 2$. Assigning i.i.d. $\mathrm{Bernoulli}(1/19)$ variables to $\mathcal{P}$, the events $E_S = \{S \text{ open}, \partial_G S \text{ closed}\}$ are pairwise disjoint, so
  $$\#\{S \ni p_0 : |S| = k,\; S \text{ link-connected}\} \le \Bigl(\frac{19}{18}\Bigr)^2 \Bigl(19 \Bigl(\frac{19}{18}\Bigr)^{18}\Bigr)^k < \frac{9}{8} \cdot 51^k.$$
- **Lemma 2.4 ($\mathbb{Z}_2$ homology area floor).** By Haar invariance under $U_e \mapsto -U_e$, $w^{(\zeta)}(\gamma) = 0$ unless $S_{\mathrm{odd}}(\gamma) := \{p \in S : 2 j_p \equiv 1 \pmod 2\}$ is a closed $\mathbb{Z}_2$ 2-cycle ($\partial S_{\mathrm{odd}} = 0 \pmod 2$). Therefore:
  - Comparing $Z_b^{(1)}$ and $Z_b^{(0)}$: $w^{(1)}(\gamma) \ne w^{(0)}(\gamma)$ iff $|S_{\mathrm{odd}} \cap \mathcal{P}_*| \equiv 1 \pmod 2$. Since moving $\mathcal{P}_*$ to any $(x_2, x_3) \in T_N^2$ is a $\mathbb{Z}_2$ coboundary preserving the parity of intersection, $S_{\mathrm{odd}}$ must contain at least one $(2,3)$-plaquette at every $(x_2, x_3) \in T_N^2$, so $|S(\gamma)| \ge N^2$.
  - Comparing $Z_b^{(1)}$ and $Z_b^{(1; e)}$ (where $Z_b^{(1; e)} := \operatorname{Tr}((T_{b,N}^{(1)})^{M_0} \Gamma_2^{e_2} \Gamma_3^{e_3})$ twists the $(0,2)$-sheet $\mathcal{P}_{(1,0)}$ of $M_1 N$ plaquettes for $e_2 = 1$ and/or the $(0,3)$-sheet $\mathcal{P}_{(0,1)}$ of $M_1 N$ plaquettes for $e_3 = 1$): any polymer with $w^{(1;e)}(\gamma) \ne w^{(1)}(\gamma)$ has odd intersection with at least one $(0,2)$- or $(0,3)$-twist sheet, hence must intersect every $(x_0, x_2)$ or $(x_0, x_3)$ coordinate, giving $|S(\gamma)| \ge M_0 N$.

**Kotecký–Preiss convergence and consequences.** Set $a(\gamma) := \alpha |S(\gamma)|$ with $\alpha = \frac{1}{4}$ and $d(\gamma) := \delta |S(\gamma)|$ with $e^\delta := \frac{1}{612 b} > 1$ (for $0 < b \le \frac{1}{1000}$). Since $e^{1/4} < \frac{4}{3}$, we have $x := 51 \rho(b) e^{\alpha + \delta} < 51 \cdot \frac{9}{4} b \cdot \frac{4}{3} \cdot \frac{1}{612 b} = \frac{1}{4}$. Every polymer $\gamma_0$ has at most $21 |S(\gamma_0)|$ plaquettes intersecting $E(\gamma_0)$, so
$$\sum_{\gamma \not\sim \gamma_0} |w^{(\zeta)}(\gamma)| e^{a(\gamma) + d(\gamma)} \le 21 |S(\gamma_0)| \cdot \frac{9}{8} \sum_{k=4}^{\infty} \Bigl(\frac{1}{4}\Bigr)^k = \frac{63}{512} |S(\gamma_0)| < \frac{1}{4} |S(\gamma_0)| = a(\gamma_0).$$
By the Kotecký–Preiss cluster expansion theorem, $\log(Z_b^{(\zeta)} / c_0(b)^{|\mathcal{P}|}) = \sum_X \Phi_T(X) \prod_{\gamma \in X} w^{(\zeta)}(\gamma)$ converges absolutely, and for every single-plaquette pinning site $p_*$, $\sum_{X \not\sim p_*} |\Phi_T(X)| (\prod_{\gamma \in X} |w(\gamma)|) e^{\delta \sum_{\gamma \in X} |S(\gamma)|} \le \alpha = \frac{1}{4}$.
- **Vortex free energy:** Every cluster $X$ contributing to $\log Z_b^{(0)} - \log Z_b^{(1)}$ contains a polymer intersecting $\mathcal{P}_*$ ($|\mathcal{P}_*| = M_0 M_1$) with $\sum_{\gamma \in X} |S(\gamma)| \ge N^2$. Multiplying by $2$ (for $|w^{(0)} - w^{(1)}| \le 2 |w^{(0)}|$) and summing over $p_* \in \mathcal{P}_*$ yields
  $$0 \le \log Z_b^{(0)} - \log Z_b^{(1)} \le 2 \cdot \frac{1}{4} M_0 M_1 e^{-\delta N^2} = \frac{1}{2} M_0 M_1 (612 b)^{N^2}.$$
- **Winding-sector mass gap:** For each $e' \in \mathbb{Z}_2^2 \setminus \{(0,0)\}$, the electric-flux twist sheet has at most $2 M_1 N$ plaquettes and every contributing cluster has $\sum |S(\gamma)| \ge M_0 N$, giving $0 \le \log Z_b^{(1)} - \log Z_b^{(1; e')} \le M_1 N (612 b)^{M_0 N}$, and hence $0 \le (Z_b^{(1)} - Z_b^{(1; e')})/Z_b^{(1)} \le M_1 N (612 b)^{M_0 N}$. By exact $\mathbb{Z}_2^2$ Fourier inversion (verified in Suite 2), for every $e \ne (0,0)$,
  $$\Bigl(\frac{\|T_{b,N}^{(1),e}\|}{\lambda_0}\Bigr)^{M_0} \le \frac{\operatorname{Tr}_{\mathcal{H}^{(1),e}}((T_{b,N}^{(1)})^{M_0})}{\lambda_0^{M_0}} = \frac{Z_b^{(1)}}{\lambda_0^{M_0}} \cdot \frac{1}{4} \sum_{e' \ne (0,0)} (-1)^{e \cdot e'} \frac{Z_b^{(1; e')} - Z_b^{(1)}}{Z_b^{(1)}} \le \frac{Z_b^{(1)}}{\lambda_0^{M_0}} \cdot \frac{3}{4} M_1 N (612 b)^{M_0 N}.$$
  Taking $-\frac{1}{M_0}\log(\cdot)$ and letting $M_0 \to \infty$ (with $Z_b^{(1)}/\lambda_0^{M_0} \to 1$ by vacuum uniqueness) yields $a m_e(b, N) \ge N \log(\frac{1}{612 b})$ uniformly in $M_1 \ge 2$. $\square$

---

## 4. Theorem 3: Exact Rational Free-Gap Envelope, No-Go Theorem, and Crossover Law

In the twisted weak-coupling theory (`YM-R12`), the free lattice gap is $\omega_0(N) := 2\operatorname{arsinh}(\sin\frac{\pi}{2N})$ ($N \ge 2$).

**Theorem 3.**
1. *(Exact all-$N \ge 2$ envelope)* For every integer $N \ge 2$,
   $$\frac{\pi}{N} - \frac{\pi^3}{12 N^3} < \omega_0(N) < \frac{\pi}{N} - \frac{\pi^3}{12 N^3} + \frac{\pi^5}{96 N^5} < \frac{\pi}{N}.$$
   In exact rational form, $\omega_0(N) < \frac{355}{113 N}$ for all $N \ge 2$, $\omega_0(N) > \frac{249}{100 N}$ for all $N \ge 2$, and $\omega_0(N) > \frac{3}{N}$ for all $N \ge 5$.
2. *(Unconditional no-go theorem for free-gap trajectories — full and neutral sectors)* Let $(a_k, N_k, b_k)$ be any decompactification trajectory with $a_k \to 0$, $N_k \to \infty$, and $L_k := a_k N_k \to \infty$.
   - If $a_k m_{\mathrm{gap}}(b_k, N_k) \le C \omega_0(N_k)$ for some constant $C < \infty$, then $m_{\mathrm{gap}}^{\mathrm{phys}}(a_k, N_k, b_k) \le \frac{C \pi}{L_k} \to 0$.
   - If $a_k m_{\mathrm{neutral}}(b_k, N_k) \le 2 C' \omega_0(N_k)$ for some constant $C' < \infty$ (as holds throughout the `YM-R12` weak-coupling bound-state regime where $a m_{\mathrm{neutral}} \to 2\omega_0(N)$), then $m_{\mathrm{neutral}}^{\mathrm{phys}}(a_k, N_k, b_k) \le \frac{2 C' \pi}{L_k} \to 0$.
3. *(Exact asymptotic-freedom crossover curve)* Along the $SU(2)$ two-loop asymptotic-freedom scaling trajectory $a(b) \Lambda_L = \exp(-\frac{6\pi^2}{11} b)(\frac{12\pi^2}{11} b)^{51/121}$ (where $b_0 = \frac{11}{24\pi^2}$ and $\frac{b_1}{2 b_0^2} = \frac{51}{121}$), a physical mass gap $m_{\mathrm{phys}} = \kappa \Lambda_L > 0$ overtakes the free twisted gap $\omega_0(N)/a$ (resp. $2\omega_0(N)/a$) at the $a$-independent physical scale $\Lambda_L L_{\mathrm{cross}} = \frac{\pi}{\kappa}$ (resp. $\frac{2\pi}{\kappa}$), corresponding in bare-coupling coordinates to the exponential curve
   $$N_{\mathrm{cross}}(b) = \frac{\pi}{\kappa} \exp\!\Bigl(\frac{6\pi^2}{11} b\Bigr) \Bigl(\frac{12\pi^2}{11} b\Bigr)^{-51/121}.$$

### Proof of Theorem 3

**Part 1.** Set $f(t) := \operatorname{arsinh}(\sin t)$ for $t \in [0, \frac{\pi}{4}]$, so $\omega_0(N) = 2 f(\frac{\pi}{2N})$ and $f'(t) = \frac{\cos t}{\sqrt{2 - \cos^2 t}}$. Put $u := t^2 \in (0, (\frac{\pi}{4})^2] \subset (0, \frac{5}{8}]$ (verified via $\frac{355}{452} < \sqrt{5/8}$). By the alternating Taylor series of $\cos(2t)$,
$$c_{\mathrm{lb}}(u) := 1 - u + \frac{u^2}{3} - \frac{2 u^3}{45} \le \cos^2 t \le 1 - u + \frac{u^2}{3} - \frac{2 u^3}{45} + \frac{u^4}{315} =: c_{\mathrm{ub}}(u).$$
- *Lower bound $1 - u < f'(t)$:* Equivalently $\cos^2 t \cdot (1 + (1-u)^2) - 2(1-u)^2 > 0$. Replacing $\cos^2 t$ by $c_{\mathrm{lb}}(u)$ gives the exact polynomial (verified in Suite 3 of `verify_certificate.py`)
  $$P_{\mathrm{lo}}(u) = u^2\Bigl(\frac{5}{3} - \frac{79}{45} u + \frac{19}{45} u^2 - \frac{2}{45} u^3\Bigr) \ge \frac{41}{72} u^2 > 0 \qquad \bigl(u \in (0, \tfrac{5}{8}]\bigr).$$
- *Upper bound $f'(t) < 1 - u + \frac{5}{6} u^2 =: H(u)$:* Equivalently $2 H(u)^2 - \cos^2 t \cdot (1 + H(u)^2) > 0$. Replacing $\cos^2 t$ by $c_{\mathrm{ub}}(u)$ gives the exact polynomial (verified in Suite 3)
  $$P_{\mathrm{hi}}(u) = u^3\Bigl(\frac{79}{45} - \frac{493}{252} u + \frac{5197}{3780} u^2 - \frac{1187}{3780} u^3 + \frac{41}{1134} u^4 - \frac{5}{2268} u^5\Bigr) \ge \frac{5371}{10080} u^3 > \frac{1}{2} u^3 > 0 \qquad \bigl(u \in (0, \tfrac{5}{8}]\bigr).$$
Integrating $1 - t^2 < f'(t) < 1 - t^2 + \frac{5}{6} t^4$ over $[0, \frac{\pi}{2N}]$ and multiplying by $2$ yields $\frac{\pi}{N} - \frac{\pi^3}{12 N^3} < \omega_0(N) < \frac{\pi}{N} - \frac{\pi^3}{12 N^3} + \frac{\pi^5}{96 N^5}$. Since $\pi^2 < 32 \le 8 N^2$ for all $N \ge 2$, the final term is strictly smaller than $\frac{\pi^3}{12 N^3}$, giving $\omega_0(N) < \frac{\pi}{N}$. The rational brackets follow immediately from $\pi \in (\frac{314159265}{10^8}, \frac{314159266}{10^8}) \subset (0, \frac{355}{113})$.

**Parts 2 & 3.** Dividing Part 1 by $a_k$ gives $\frac{\omega_0(N_k)}{a_k} < \frac{\pi}{a_k N_k} = \frac{\pi}{L_k}$, immediately yielding Part 2. For Part 3, $b_0 = \frac{11 \cdot 2}{48\pi^2} = \frac{11}{24\pi^2}$ and $b_1 = \frac{34 \cdot 4}{3 (16\pi^2)^2}$ give $\frac{1}{4 b_0} = \frac{6\pi^2}{11}$ and $\frac{b_1}{2 b_0^2} = \frac{51}{121}$ (verified in Suite 3), and setting $\kappa \Lambda_L = \frac{\pi}{a(b) N_{\mathrm{cross}}(b)}$ yields the stated crossover curve. $\square$

---

## 5. Theorem 4: Discrete-to-Continuum `YM-A7` Spectral-Gap Persistence on the Surviving Neutral Sector

**Theorem 4.** *Let $(a_k, N_k, b_k)$ be any decompactification trajectory ($a_k \to 0$, $N_k \to \infty$, $a_k N_k \to \infty$), with normalized time transfer matrices $\widehat{T}_k := \lambda_{0,k}^{-1} T_{b_k, N_k}^{(1)}$ ($0 \le \widehat{T}_k \le I$, $\widehat{T}_k \Omega_k = \Omega_k$). Let $\mathcal{D}$ be a family of local gauge-invariant observables of bounded physical diameter, and for $\mathcal{O} \in \mathcal{D}$ set $\psi_k(\mathcal{O}) := \mathcal{O}\Omega_k - \langle \mathcal{O} \rangle_k \Omega_k \in \Omega_k^\perp$. Assume that for all $\mathcal{O}_1, \mathcal{O}_2 \in \mathcal{D}$ and $\tau \ge 0$, the centered physical-time transfer pairings*
$$G_k^{(1)}(\mathcal{O}_1, \mathcal{O}_2; \tau) := \bigl\langle \psi_k(\mathcal{O}_1),\; \widehat{T}_k^{\lfloor \tau / a_k \rfloor} \psi_k(\mathcal{O}_2) \bigr\rangle$$
*converge to a limit $G_\infty(\mathcal{O}_1, \mathcal{O}_2; \tau)$ that is right-continuous at $\tau = 0^+$ (with $G_\infty(\mathcal{O}, \mathcal{O}; \tau) \to G_\infty(\mathcal{O}, \mathcal{O}; 0)$ as $\tau \downarrow 0$). Then:*
1. *(Neutral-sector GNS reconstruction)* For each $\mathcal{O} \in \mathcal{D}$, $\psi_k(\mathcal{O}) \in \mathcal{H}_k^{(0,0)} \cap \Omega_k^\perp$ for all sufficiently large $k$, and $G_\infty$ defines a unique continuum Hilbert space $\mathcal{H}_\infty^\perp$ (carrying the dense linear span $D = \operatorname{span}\{\Psi(\mathcal{O}) : \mathcal{O} \in \mathcal{D}\}$) and a unique self-adjoint Hamiltonian $H_\infty \ge 0$ such that $G_\infty(\mathcal{O}_1, \mathcal{O}_2; \tau) = \langle \Psi(\mathcal{O}_1), e^{-\tau H_\infty} \Psi(\mathcal{O}_2) \rangle$.
2. *(Exact `YM-A7` equivalence and sufficiency of the neutral-sector gap)* $\sigma(H_\infty) \subset [m, \infty)$ ($m > 0$) if and only if for every $\mathcal{O} \in \mathcal{D}$ there exist $C_{\mathcal{O}} < \infty$ and $\tau_0(\mathcal{O}) \ge 0$ with $\limsup_{k\to\infty} G_k^{(1)}(\mathcal{O}, \mathcal{O}; \tau) \le C_{\mathcal{O}} e^{-m \tau}$ for all $\tau \ge \tau_0(\mathcal{O})$. In particular, $\liminf_{k\to\infty} m_{\mathrm{neutral}}^{\mathrm{phys}}(a_k, N_k, b_k) \ge m > 0$ unconditionally implies $\sigma(H_\infty) \subset [m, \infty)$, regardless of whether the winding sectors $e \ne (0,0)$ decouple to $+\infty$.
3. *(Untwisted continuum identification)* If the untwisted centered pairings $G_k^{(0)}$ satisfy $|G_k^{(1)}(\mathcal{O}_1, \mathcal{O}_2; \tau) - G_k^{(0)}(\mathcal{O}_1, \mathcal{O}_2; \tau)| \to 0$ for all $\mathcal{O}_1, \mathcal{O}_2 \in \mathcal{D}$ and $\tau \ge 0$, then $(\mathcal{H}_\infty^{(1),\perp}, H_\infty^{(1)})$ and $(\mathcal{H}_\infty^{(0),\perp}, H_\infty^{(0)})$ are unitarily equivalent.

### Proof of Theorem 4

**Part 1.** Since each $\mathcal{O} \in \mathcal{D}$ has fixed physical diameter $R(\mathcal{O})$ while $L_k = a_k N_k \to \infty$, its lattice diameter $r_k(\mathcal{O}) = \lceil R(\mathcal{O})/a_k \rceil$ satisfies $r_k(\mathcal{O}) < N_k - 1$ for all $k \ge k_0(\mathcal{O})$, so $\psi_k(\mathcal{O}) \in \mathcal{H}_k^{(0,0)} \cap \Omega_k^\perp$ by Theorem 2(1). For every finite linear combination $\sum_j c_j \mathcal{O}_j$ and every $\tau \ge 0$, $\sum_{i,j} \overline{c_i} c_j G_k^{(1)}(\mathcal{O}_i, \mathcal{O}_j; \tau) = \langle \sum_j c_j \psi_k(\mathcal{O}_j), \widehat{T}_k^{\lfloor \tau/a_k \rfloor} \sum_j c_j \psi_k(\mathcal{O}_j) \rangle \ge 0$ since $\widehat{T}_k \ge 0$. Passing to $k \to \infty$ gives a positive semidefinite sesquilinear form at $\tau = 0$; quotienting by its null space and completing produces $\mathcal{H}_\infty^\perp$. For each $\tau \ge 0$, by the spectral theorem for $0 \le \widehat{T}_k \le I$ and Cauchy–Schwarz, $G_\infty(\cdot, \cdot; \tau)$ defines a unique symmetric contraction $S(\tau)$ ($0 \le S(\tau) \le I$) on $\mathcal{H}_\infty^\perp$ satisfying $S(0) = I$. Moreover, since $\lfloor (\tau_1+\tau_2)/a_k \rfloor - (\lfloor \tau_1/a_k \rfloor + \lfloor \tau_2/a_k \rfloor) \in \{0, 1\}$, we obtain the semigroup property $S(\tau_1) S(\tau_2) = S(\tau_1 + \tau_2)$ (using right-continuity at $0^+$ to pass the at-most-one-step discrepancy to zero as $a_k \to 0$). By strong continuity at $\tau = 0^+$ (since $\|S(\tau)\Psi - \Psi\|^2 = \langle \Psi, (I - 2S(\tau) + S(2\tau))\Psi \rangle \to 0$) and the Hille–Yosida / spectral theorem for self-adjoint contraction semigroups, $S(\tau) = e^{-\tau H_\infty}$ for a unique self-adjoint $H_\infty \ge 0$.

**Part 2.** The "if and only if" is `YM-A7` applied to $(H_\infty, D)$: if $E_{[0, m-\varepsilon]}$ is the spectral projection of $H_\infty$ onto $[0, m-\varepsilon]$ ($\varepsilon > 0$), then $G_\infty(\mathcal{O}, \mathcal{O}; \tau) \ge e^{-(m-\varepsilon)\tau} \|E_{[0, m-\varepsilon]} \Psi(\mathcal{O})\|^2$, so $G_\infty(\mathcal{O}, \mathcal{O}; \tau) \le C_{\mathcal{O}} e^{-m\tau}$ forces $E_{[0, m-\varepsilon]} \Psi(\mathcal{O}) = 0$ for all $\mathcal{O} \in \mathcal{D}$, hence $E_{[0, m-\varepsilon]} = 0$ by density of $D$; letting $\varepsilon \downarrow 0$ gives $\sigma(H_\infty) \subset [m, \infty)$. Finally, if $\liminf_{k\to\infty} m_{\mathrm{neutral}}^{\mathrm{phys}}(a_k, N_k, b_k) \ge m > 0$, then for every $\varepsilon \in (0, m)$ and all sufficiently large $k$, $\|\widehat{T}_k|_{\mathcal{H}_k^{(0,0)}\cap\Omega_k^\perp}\| \le e^{-a_k(m-\varepsilon)}$. Using $\lfloor \tau/a_k \rfloor a_k > \tau - a_k$ (verified in Suite 4),
$$G_k^{(1)}(\mathcal{O}, \mathcal{O}; \tau) \le \|\psi_k(\mathcal{O})\|^2 e^{-(m-\varepsilon)(\tau - a_k)} \xrightarrow{k \to \infty} G_\infty(\mathcal{O}, \mathcal{O}; 0) e^{-(m-\varepsilon)\tau},$$
so $\sigma(H_\infty) \subset [m - \varepsilon, \infty)$ for every $\varepsilon > 0$, hence $\sigma(H_\infty) \subset [m, \infty)$.

**Part 3.** Under $|G_k^{(1)} - G_k^{(0)}| \to 0$, $G_\infty^{(1)} = G_\infty^{(0)}$ identically on $\mathcal{D} \times \mathcal{D} \times [0, \infty)$. The map $U(\Psi^{(1)}(\mathcal{O})) := \Psi^{(0)}(\mathcal{O})$ extends uniquely to a unitary operator $U: \mathcal{H}_\infty^{(1),\perp} \to \mathcal{H}_\infty^{(0),\perp}$ intertwining $e^{-\tau H_\infty^{(1)}}$ and $e^{-\tau H_\infty^{(0)}}$ for all $\tau \ge 0$, hence $U H_\infty^{(1)} U^{-1} = H_\infty^{(0)}$. $\square$

---

## 6. Exact Reproducibility

Run the standalone pure-Python standard-library verifier (zero external dependencies, assertions enforced):

```bash
python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-r15/verify_certificate.py
```

Expected output: `ALL_CHECKS_PASSED` (exit code `0`, runtime $< 0.1$s), covering Suites 1–4 plus 6 independent negative controls (Suite 5). Running with `-O` is explicitly rejected with exit code `2`.
