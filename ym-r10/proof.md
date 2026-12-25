# PC-141 Block YM-R10: Structural Obstructions, Exact Dissipation Identities, Lattice Foster–Lyapunov Bounds, and Transverse Conditional Nonexplosion for 3D Pure Stochastic Yang–Mills

## 0. Scope, Block Context, and Honest Boundary Statement

This document advances Physics Commons PC-141 block **YM-R10** (*Nonexplosion in the 3D pure stochastic equation*):

> For $G = SU(2)$ and zero Higgs space on $\mathbb{T}^3$, prove $\mathbb{P}_x(\zeta = \infty) = 1$ for every deterministic initial orbit $x$ in the orbit space of YM-R4 (Chandra–Chevyrev–Hairer–Shen [CCHS24], Definition 2.49), where $\mathbb{P}_x$ is the orbit law of [CCHS24, Theorem 7.5(ii)] and $\zeta$ is the lifetime of the canonical renormalized dynamic.

**Honest scope statement.** Unconditional global nonexplosion $\mathbb{P}_x(\zeta = \infty) = 1$ for the full renormalized 3D pure Yang–Mills SPDE in the distributional orbit space $\mathfrak{O}$ of [CCHS24] **remains open**. What we prove here are **five exact, self-contained, exact-rational-certified structural and quantitative theorems** that:
1. Classify the exact algebraic obstructions separating 3D pure stochastic Yang–Mills from $\Phi^4_3$ (Mourrat–Weber 2017, Moinat–Weber 2020) and massive/Higgs-regularized models (Sevostyanov 2026);
2. Prove an exact Hodge–DeTurck $L^2$-dissipation factorization with a sharp constant $\frac{1}{8}$ and construct an explicit closed-form divergence-free invariant submanifold on which **every** bare $L^{2p}$ norm ($1 \le p \le \infty$) grows strictly;
3. Establish the exact 3D Weitzenböck–Bochner magnetic-stretching equation (identical for pure YM gradient flow and DeTurck–Yang–Mills) with a sharp rational Hadamard bound and exact $L^2$ cancellation;
4. Prove unconditional global nonexplosion and a stopping-level-uniform Doob maximal bound for the gauge-invariant 3D $SU(N)$ lattice Wilson-Langevin diffusion, together with the exact $36 L^3 a^{-5}$ physical-time UV-divergence law in the continuum limit $a \to 0$;
5. Derive a sharp **transverse-eigenvalue** conditional nonexplosion criterion for forced/mollified 3D DeTurck–Yang–Mills driven solely by the second-largest Gram eigenvalue $\lambda_2(A)$ (immune to unbounded Abelian-cone drift $\lambda_1$).

Every algebraic identity, sharp constant, witness, and negative control is independently certified in pure Python 3 exact rational arithmetic (`verify_certificate.py`, `fractions.Fraction`, zero floats, zero `math.*`, refusing `-O` with exit code 2).

---

## 1. Conventions and Notation

- Spatial domain: flat 3-torus $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ (or $\mathbb{T}_L^3 = (\mathbb{R}/L\mathbb{Z})^3$ in Theorem 4).
- Structure group: $G = SU(2)$ (with general $SU(N)$, $N \ge 2$, where stated). Its Lie algebra $\mathfrak{su}(2)$ is spanned by the anti-Hermitian basis $T_a = -\frac{i}{2}\sigma_a$ ($a = 1, 2, 3$), satisfying
  $$[T_a, T_b] = \varepsilon_{abc} T_c, \qquad \operatorname{Tr}(T_a T_b) = -\frac{1}{2}\delta_{ab}, \qquad \sum_{a=1}^3 T_a^2 = -\frac{3}{4} I_2.$$
- $\operatorname{Ad}$-invariant inner product: $\langle X, Y\rangle := -2\operatorname{Tr}(XY)$, so $\langle T_a, T_b\rangle = \delta_{ab}$ and $\langle X, [Y, Z]\rangle = -\langle [Y, X], Z\rangle$.
- Connection $1$-form $A = (A_1, A_2, A_3) : \mathbb{T}^3 \to \mathfrak{su}(2)^3$; curvature $2$-form $F_{ij}(A) := \partial_i A_j - \partial_j A_i + [A_i, A_j]$; covariant derivative $D_k X := \partial_k X + [A_k, X]$; codifferential $d^* A := -\sum_{i=1}^3 \partial_i A_i$; covariant codifferential $(d_A^* F)_j := -\sum_{i=1}^3 D_i F_{ij}$.
- Yang–Mills action: $S_{\mathrm{YM}}(A) := \frac{1}{4}\sum_{i,j=1}^3 \int_{\mathbb{T}^3} |F_{ij}(A)|^2\,dx$ (with coupling $\frac{1}{4g_0^2}$ restored in Theorem 4).
- Deterministic DeTurck–Yang–Mills operator ([CCHS24, eq. (1.1)–(1.2)]):
  $$\mathcal{D}_j(A) := -(d_A^* F_A)_j - (d_A(d^* A))_j = \Delta A_j + \sum_{i=1}^3 [A_i, 2\partial_i A_j - \partial_j A_i] + \sum_{i=1}^3 [A_i, [A_i, A_j]].$$

---

## 2. Theorem 1 ($\Phi^4_3$ Coercivity Obstruction & Gram-Matrix Spectral Classification)

**Theorem 1.** *Let $G = SU(2)$ in $d = 3$. For any $A = (A_1, A_2, A_3) \in \mathfrak{su}(2)^3$, define the cubic DeTurck–Yang–Mills drift $\mathcal{C}_j(A) := \sum_{i=1}^3 [A_i, [A_i, A_j]]$, the quartic damping functional*
$$\mathcal{Q}_4(A) := -\sum_{j=1}^3 \langle A_j, \mathcal{C}_j(A)\rangle = \sum_{i,j=1}^3 |[A_i, A_j]|^2,$$
*and the $3 \times 3$ positive semidefinite spatial Gram matrix $G_{ij}(A) := \langle A_i, A_j\rangle$ with eigenvalues $\lambda_1 \ge \lambda_2 \ge \lambda_3 \ge 0$ (so $|A|^2 = \operatorname{Tr} G = \lambda_1 + \lambda_2 + \lambda_3$). Then:*
1. *(Exact Gram identity)* $\mathcal{Q}_4(A) = (\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2) = 2(\lambda_1\lambda_2 + \lambda_2\lambda_3 + \lambda_3\lambda_1)$.
2. *(Sharp two-sided envelope)* $0 \le \mathcal{Q}_4(A) \le \frac{2}{3}|A|^4$, where:
   - *the upper bound $\frac{2}{3}|A|^4$ is attained if and only if $G(A) = \frac{|A|^2}{3} I_3$ (isotropic orthonormal frame $A_i^a = c R_{ia}$, $R \in O(3)$);*
   - *the lower bound $0$ is attained if and only if $A$ lies in the **Abelian null cone** $\mathcal{N}_{\mathrm{ab}} := \{A \in \mathbb{R}^{3\times 3} : \operatorname{rank}(A) \le 1\}$, a $5$-dimensional conical subvariety of codimension $4$ in $\mathbb{R}^9$.*
3. *(Sharp transverse-eigenvalue bound)* $\mathcal{Q}_4(A) \le 4\lambda_2(A)\,|A|^2$, with sharp constant $4$ approached as $\lambda_1 \to \infty$ at fixed $\lambda_2 = \lambda_3 > 0$.

**Proof.**
1. By $\operatorname{Ad}$-invariance, $-\sum_{i,j}\langle A_j, [A_i, [A_i, A_j]]\rangle = \sum_{i,j}\langle [A_i, A_j], [A_i, A_j]\rangle = \sum_{i,j}|[A_i, A_j]|^2$. Identifying $A_i \in \mathfrak{su}(2) \cong \mathbb{R}^3$ with the cross product, Lagrange's identity gives $|A_i \times A_j|^2 = |A_i|^2|A_j|^2 - \langle A_i, A_j\rangle^2 = G_{ii} G_{jj} - G_{ij}^2$. Summing over $i,j \in \{1,2,3\}$ yields
   $$\mathcal{Q}_4(A) = \left(\sum_i G_{ii}\right)^2 - \sum_{i,j} G_{ij}^2 = (\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2) = 2(\lambda_1\lambda_2 + \lambda_2\lambda_3 + \lambda_3\lambda_1).$$
2. Since $\lambda_1, \lambda_2, \lambda_3 \ge 0$, $\mathcal{Q}_4(A) \ge 0$ with equality iff $\lambda_2 = \lambda_3 = 0$, i.e. $\operatorname{rank}(G) = \operatorname{rank}(A) \le 1$. Nonzero rank-$1$ matrices $u \otimes v \in \mathbb{R}^{3\times 3}$ ($u, v \in \mathbb{R}^3\setminus\{0\}$ modulo $(u,v) \sim (\mu u, \mu^{-1}v)$) form a $5$-dimensional cone of codimension $9 - 5 = 4$. For the upper bound,
   $$\frac{2}{3}|A|^4 - \mathcal{Q}_4(A) = \frac{1}{3}\Big((\lambda_1 - \lambda_2)^2 + (\lambda_2 - \lambda_3)^2 + (\lambda_3 - \lambda_1)^2\Big) \ge 0,$$
   with equality iff $\lambda_1 = \lambda_2 = \lambda_3$.
3. For $\lambda_1 \ge \lambda_2 \ge \lambda_3 \ge 0$, exact polynomial algebra gives
   $$4\lambda_2(\lambda_1 + \lambda_2 + \lambda_3) - 2(\lambda_1\lambda_2 + \lambda_2\lambda_3 + \lambda_3\lambda_1) = 2\lambda_1(\lambda_2 - \lambda_3) + 4\lambda_2^2 + 2\lambda_2\lambda_3 \ge 0.$$
   Setting $\lambda_2 = \lambda_3 = 1$ gives $\frac{\mathcal{Q}_4}{\lambda_2 |A|^2} = \frac{4\lambda_1 + 2}{\lambda_1 + 2} \to 4$ as $\lambda_1 \to \infty$. $\square$

**Implication for YM-R10.** In $\Phi^4_3$ ($\partial_t \phi = \Delta \phi - \phi^3 + \xi$), testing against $|\phi|^{2p-2}\phi$ produces $-\int |\phi|^{2p+2} \le 0$ with uniform coercivity constant $1$, which is the engine of Moinat–Weber's coming-down-from-infinity theorem. In 3D pure Yang–Mills, testing $\mathcal{C}(A)$ against $|A|^{2p-2}A$ yields $-\int |A|^{2p-2}\mathcal{Q}_4(A)$, which vanishes identically on the entire $5$-dimensional Abelian cone $\mathcal{N}_{\mathrm{ab}}$ (including all constant Cartan modes $A \equiv (c_1, c_2, c_3) T_3$). Adding a bare mass $-m^2 A$ (as in Sevostyanov 2026) artificially damps $\mathcal{N}_{\mathrm{ab}}$ at the cost of breaking gauge covariance in law by Chevyrev–Shen (YM-R5, [CS26, Theorem 1.6]).

---

## 3. Theorem 2 (Hodge–DeTurck $L^2$-Dissipation Factorization & Positive-$L^{2p}$-Growth Invariant Submanifold)

**Theorem 2.** *Let $G$ be any compact Lie group with $\operatorname{Ad}$-invariant inner product, and let $A \in C^\infty(\mathbb{T}^3; \mathfrak{g}^3)$. Set $u_{ij} := \partial_i A_j - \partial_j A_i$ and $v_{ij} := [A_i, A_j]$ (so $F_{ij} = u_{ij} + v_{ij}$).*
1. *(Exact Hodge–DeTurck factorization)*
   $$\langle A, \mathcal{D}(A)\rangle_{L^2(\mathbb{T}^3)} = -\|d^* A\|_{L^2}^2 - \frac{1}{2}\sum_{i,j=1}^3 \int_{\mathbb{T}^3} \langle u_{ij} + v_{ij},\, u_{ij} + 2 v_{ij}\rangle\,dx$$
   $$= -\|d^* A\|_{L^2}^2 - \frac{1}{2}\sum_{i,j=1}^3 \left\|F_{ij} + \frac{1}{2}[A_i, A_j]\right\|_{L^2}^2 + \frac{1}{8}\int_{\mathbb{T}^3} \mathcal{Q}_4(A)\,dx.$$
   *In particular, the quadratic form $\frac{1}{2}|u|^2 + \frac{3}{2}\langle u, v\rangle + |v|^2$ has strictly positive discriminant $\Delta = (\frac{3}{2})^2 - 4(\frac{1}{2})(1) = \frac{1}{4} > 0$, and the universal upper bound*
   $$\langle A, \mathcal{D}(A)\rangle_{L^2(\mathbb{T}^3)} \le \frac{1}{8}\int_{\mathbb{T}^3} \mathcal{Q}_4(A)\,dx$$
   *holds with **sharp** constant $\frac{1}{8}$.*
2. *(Exact closed-form invariant submanifold for $G = SU(2)$)* *For every integer $k \ge 1$, the divergence-free ($d^* A \equiv 0$) helical ansatz*
   $$A_1(t,x) = a(t)\big(\cos(k x_3)\,T_1 + \sin(k x_3)\,T_2\big), \qquad A_2(t,x) \equiv 0, \qquad A_3(t,x) = b(t)\,T_3$$
   *is an **exact invariant submanifold** of the full 3D deterministic DeTurck–Yang–Mills PDE $\partial_t A = \mathcal{D}(A)$, reducing it exactly to the 2D ODE system*
   $$\dot{a} = -(k + b)^2 a, \qquad \dot{b} = -a^2(k + b),$$
   *which admits the exact conserved first integral $I(a, b) := (k + b)^2 - a^2 = \mathrm{const}$.*
3. *(Exact $L^{2p}$-Lyapunov failure for all $p \in [1, \infty]$ & sharpness of $\frac{1}{8}$)* *Along this invariant submanifold, $|A(t,x)|^2 \equiv a(t)^2 + b(t)^2$ is spatially constant on $\mathbb{T}^3$, so for every $p \ge 1$:*
   $$\frac{1}{2p}\frac{d}{dt}\left(\fint_{\mathbb{T}^3} |A(t,x)|^{2p}\,dx\right) = -(a^2 + b^2)^{p-1}\,a^2\,(k + b)(k + 2b).$$
   - *For every $b \in (-k, -k/2)$ and $a \neq 0$, this derivative is **strictly positive** (peaking at $b = -\frac{3}{4}k$ with exact growth rate $+\frac{1}{8} k^2 a^2 (a^2 + \frac{9}{16}k^2)^{p-1} > 0$), while the gauge-invariant Yang–Mills energy $S_{\mathrm{YM}}(A)/(2\pi)^3 = \frac{1}{2}a^2(k+b)^2$ is strictly decreasing.*
   - *At $b = -\frac{2}{3}k$, the defect $F_{ij} + \frac{1}{2}[A_i, A_j]$ vanishes identically everywhere on $\mathbb{T}^3$, attaining exact equality $\langle A, \mathcal{D}(A)\rangle_{L^2} = \frac{1}{8}\int \mathcal{Q}_4(A)\,dx = \frac{1}{9} k^2 a^2 (2\pi)^3$.*

**Proof.**
1. Expanding $\langle A, \mathcal{D}(A)\rangle_{L^2}$:
   - $\sum_j \int \langle A_j, \Delta A_j\rangle = -\int |\nabla A|^2 = -\|d^* A\|_{L^2}^2 - \frac{1}{2}\sum_{i,j}\int |u_{ij}|^2$ by the Hodge–Gaffney identity on the boundaryless torus $\mathbb{T}^3$ (integrating $\int \langle \partial_i A_j, \partial_j A_i\rangle = \int \langle \partial_j A_j, \partial_i A_i\rangle$ by parts twice).
   - $\sum_j \int \langle A_j, \mathcal{C}_j(A)\rangle = -\sum_{i,j}\int |v_{ij}|^2$.
   - For the quadratic term $\mathcal{B}_j(A) = \sum_i [A_i, 2\partial_i A_j - \partial_j A_i]$: by $\operatorname{Ad}$-invariance and index antisymmetry $v_{ji} = -v_{ij}$,
     $$2\sum_{i,j}\langle A_j, [A_i, \partial_i A_j]\rangle = -2\sum_{i,j}\langle v_{ij}, \partial_i A_j\rangle, \qquad -\sum_{i,j}\langle A_j, [A_i, \partial_j A_i]\rangle = +\sum_{i,j}\langle v_{ij}, \partial_j A_i\rangle = -\sum_{i,j}\langle v_{ij}, \partial_i A_j\rangle.$$
     Summing both pieces gives $-3\sum_{i,j}\langle v_{ij}, \partial_i A_j\rangle = -\frac{3}{2}\sum_{i,j}\langle v_{ij}, u_{ij}\rangle$.
   Combining all three terms and completing the square in $u_{ij}$ and $F_{ij} = u_{ij} + v_{ij}$:
   $$\frac{1}{2}|u|^2 + \frac{3}{2}\langle u, v\rangle + |v|^2 = \frac{1}{2}\langle u+v, u+2v\rangle = \frac{1}{2}\left|u + \frac{3}{2}v\right|^2 - \frac{1}{8}|v|^2 = \frac{1}{2}\left|F + \frac{1}{2}v\right|^2 - \frac{1}{8}|v|^2.$$
2. Direct pointwise computation for $A_1 = a(\cos(kx_3)T_1 + \sin(kx_3)T_2)$, $A_2 = 0$, $A_3 = b T_3$: $d^* A = 0$, $\Delta A_1 = -k^2 A_1$, $\partial_3 A_1 = ka(-\sin(kx_3)T_1 + \cos(kx_3)T_2)$, $[A_3, \partial_3 A_1] = -kb A_1$, $[A_3, A_1] = \frac{b}{k}\partial_3 A_1$, $[A_3, [A_3, A_1]] = -b^2 A_1$, so $\mathcal{D}_1(A) = -(k+b)^2 A_1$; $\mathcal{D}_2(A) = 0$; and $[A_1, -\partial_3 A_1 + [A_1, A_3]] = -a^2(k+b) T_3$, so $\mathcal{D}_3(A) = -a^2(k+b) T_3$. Thus $\dot{I} = 2(k+b)(-a^2(k+b)) - 2a(-(k+b)^2 a) = 0$.
3. Immediate from $|A(t,x)|^2 \equiv a^2 + b^2$ and $\frac{1}{2}\frac{d}{dt}(a^2+b^2) = -a^2(k+b)^2 - a^2 b(k+b) = -a^2(k+b)(k+2b)$. At $b = -\frac{2}{3}k$, $u_{31} + \frac{3}{2}v_{31} = (1 + \frac{3b}{2k}) u_{31} = 0$, giving exact equality $\frac{1}{8}\mathcal{Q}_4(A) = \frac{1}{9} k^2 a^2$. $\square$

**Geometric explanation.** The flat equilibrium $A_{\mathrm{flat}} = (0, 0, -k T_3)$ is pure gauge via $g(x) = \exp(k x_3 T_3)$ (a smooth $2\pi$-periodic $SU(2)$ gauge transformation for every even $k \in 2\mathbb{Z}$, and an $SO(3) = SU(2)/\mathbb{Z}_2$ center-twisted gauge transformation for odd $k$). Starting at $b \in (-k, -k/2)$, the deterministic Yang–Mills gradient flow relaxes toward the nonzero flat gauge copy $b = -k$, increasing every bare $L^{2p}$ norm of $A$ even in exact Coulomb gauge $d^* A = 0$. Thus **no bare $L^{2p}$ norm of $A$ can be a Lyapunov functional for 3D DeTurck–Yang–Mills**.

---

## 4. Theorem 3 (3D Weitzenböck–Bochner Curvature Identity & Magnetic-Stretching Obstruction)

**Theorem 3.** *Let $G = SU(2)$ on flat $\mathbb{T}^3$ and let $A(t)$ be any smooth solution of either the 3D pure Yang–Mills gradient flow $\partial_t A = -d_A^* F_A$ or the 3D DeTurck–Yang–Mills flow $\partial_t A = -d_A^* F_A - d_A(d^* A)$. Define the magnetic vector field $B_1 := F_{23}$, $B_2 := F_{31}$, $B_3 := F_{12}$ (as a $3\times 3$ matrix $B_{ka} = B_k^a$, so $|B|^2 = \frac{1}{2}\sum_{i,j}|F_{ij}|^2$).*
1. *(Exact 3D Weitzenböck identity)*
   $$-(d_A d_A^* F)_{ij} = \sum_{k=1}^3 D_k D_k F_{ij} + 2\sum_{k=1}^3 [F_{ik}, F_{kj}].$$
2. *(Exact magnetic-stretching equation)* *The gauge-invariant curvature density $|B|^2$ satisfies the **identical** parabolic equation under both pure Yang–Mills gradient flow and DeTurck–Yang–Mills:*
   $$\frac{1}{2}\partial_t |B|^2 = \frac{1}{2}\Delta(|B|^2) - |D_A B|^2 - 6\det(B).$$
3. *(Sharp rational Hadamard bound & global $L^2$ cancellation)* *Pointwise on $\mathbb{T}^3$,*
   $$\big(-6\det(B)\big)^2 \le \frac{4}{3}|B|^6,$$
   *with exact equality and **positive curvature stretching** $-6\det(B) = +6 c^3 > 0$ at the isotropic negative-orientation witness $B = -c I_3$ ($c > 0$). Globally in $L^2(\mathbb{T}^3)$, the indefinite cubic stretching term cancels into the nonnegative Yang–Mills dissipation:*
   $$\int_{\mathbb{T}^3} \big(|D_A B|^2 + 6\det(B)\big)\,dx = \int_{\mathbb{T}^3} |d_A^* F|^2\,dx \ge 0.$$

**Proof.**
1. By the Bianchi identity $D_k F_{ij} = -D_i F_{jk} - D_j F_{ki}$, applying $D_k$ and using $[D_k, D_i] X = [F_{ki}, X]$ gives
   $$D_k D_k F_{ij} = -D_i(D_k F_{jk}) - D_j(D_k F_{ki}) - [F_{ki}, F_{jk}] - [F_{kj}, F_{ki}] = -(d_A d_A^* F)_{ij} - 2[F_{ik}, F_{kj}],$$
   using $-[F_{ki}, F_{jk}] = -[F_{ik}, F_{kj}]$ and $-[F_{kj}, F_{ki}] = -[F_{ik}, F_{kj}]$.
2. For DeTurck–Yang–Mills, $\partial_t F = d_A(\partial_t A) = -d_A d_A^* F - d_A^2(d^* A) = -d_A d_A^* F - [F, d^* A]$. Pairing with $\frac{1}{2} F_{ij}$ and summing over $i,j$: the gauge-transport term $-\frac{1}{2}\sum_{i,j}\langle F_{ij}, [F_{ij}, d^* A]\rangle$ vanishes identically by $\operatorname{Ad}$-invariance; $\frac{1}{2}\sum_{i,j}\langle F_{ij}, \Delta_A F_{ij}\rangle = \frac{1}{2}\Delta(|B|^2) - |D_A B|^2$; and for each of the $6$ permutations $(i,j,k)$ of $(1,2,3)$, $F_{12} = B_3$, $F_{13} = -B_2$, $F_{32} = -B_1$ gives $\langle F_{12}, [F_{13}, F_{32}]\rangle = -\langle B_3, [B_1, B_2]\rangle = -\det(B)$, so $\sum_{i,j,k}\langle F_{ij}, [F_{ik}, F_{kj}]\rangle = -6\det(B)$.
3. By Hadamard's inequality and AM–GM on the singular values $s_1, s_2, s_3 \ge 0$ of $B$, $(\det B)^2 = s_1^2 s_2^2 s_3^2 \le \left(\frac{s_1^2+s_2^2+s_3^2}{3}\right)^3 = \frac{1}{27}|B|^6$, so $(-6\det B)^2 \le \frac{36}{27}|B|^6 = \frac{4}{3}|B|^6$, attained at $B = -c I_3$. Integrating part 2 over $\mathbb{T}^3$ and equating with $\frac{1}{2}\frac{d}{dt}\|B\|_{L^2}^2 = \frac{1}{2}\sum_{i,j}\int \langle F_{ij}, -(d_A d_A^* F)_{ij}\rangle = -\|d_A^* F\|_{L^2}^2$ yields $\int(|D_A B|^2 + 6\det B) = \|d_A^* F\|_{L^2}^2$. $\square$

**Implication for YM-R10.** While $p = 1$ ($\|B\|_{L^2}^2$) cancels $-6\det(B)$ globally (Råde's deterministic global existence mechanism), any $L^{2p}$ ($p > 1$) or pointwise curvature test leaves the uncanceled indefinite stretching term $-6\int |B|^{2p-2}\det(B)\,dx$ — the exact 3D gauge-theoretic analogue of Navier–Stokes vortex stretching — preventing a naive maximum principle or Moinat–Weber localization in $|F|$.

---

## 5. Theorem 4 (3D Lattice $SU(N)$ Wilson-Langevin Foster–Lyapunov Bound & Exact $36 L^3 a^{-5}$ UV-Divergence Law)

**Theorem 4.** *Let $\Lambda_N = (\mathbb{Z}/N\mathbb{Z})^3$ ($N \ge 3$) be the 3D periodic cubic lattice of spacing $a = L/N$, with $|E| = 3N^3$ oriented links and $|P(\Lambda_N)| = 3N^3$ unoriented plaquettes. For $G = SU(n)$ ($n \ge 2$) with generators normalized by $\operatorname{Tr}(T_a T_b) = -\frac{1}{2}\delta_{ab}$, Wilson action $S_W(U) := \sum_{p \in P(\Lambda_N)}\left(1 - \frac{1}{n}\operatorname{Re}\operatorname{Tr}(U_p)\right)$, and gauge-invariant lattice Langevin generator*
$$\mathcal{L}_{\beta, N} f(U) := \sum_{e \in E(\Lambda_N)}\Big(\Delta_{SU(n), e} f(U) - \beta \langle \nabla_e S_W(U), \nabla_e f(U)\rangle\Big):$$
1. *(Exact Casimir Foster–Lyapunov identity)* *With fundamental Casimir $C_2(\mathrm{fund}) = \frac{n^2 - 1}{2n}$ ($\frac{3}{4}$ for $SU(2)$, $\frac{4}{3}$ for $SU(3)$) and exact contraction rate $\kappa_n := 4 C_2(\mathrm{fund}) = \frac{2(n^2 - 1)}{n}$ ($3$ for $SU(2)$, $\frac{16}{3}$ for $SU(3)$),*
   $$\mathcal{L}_{\beta, N} S_W(U) = -\beta\|\nabla S_W(U)\|^2 - \kappa_n S_W(U) + \kappa_n |P(\Lambda_N)|.$$
2. *(Unconditional lattice nonexplosion & stopping-level-uniform Doob maximal bound for $G = SU(2)$)* *For every $\beta > 0$, $N \ge 3$, every deterministic initial configuration $U_0 \in SU(2)^{|E|}$, every $T > 0$, and every stopping level $R > 0$ with $\tau_R := \inf\{t \ge 0 : S_W(U_t) \ge R\}$, we have $\mathbb{P}_{U_0}(\zeta_{\beta, N} = \infty) = 1$,*
   $$\mathbb{E}_{U_0}[S_W(U_t)] \le e^{-3t} S_W(U_0) + (1 - e^{-3t})|P(\Lambda_N)|,$$
   *and the exact rational stopping-level-uniform maximal bound*
   $$\mathbb{E}_{U_0}\!\left[\sup_{0 \le s \le T} S_W(U_{s \wedge \tau_R})\right] \le \left(1 + \frac{2}{\beta}\right)\Big(S_W(U_0) + 3|P(\Lambda_N)|\,T\Big) + 1.$$
3. *(Exact continuum scaling & $O(a^{-5})$ UV-divergence law for $G = SU(2)$)* *Under $U_e = \exp(a A_e)$, Baker–Campbell–Hausdorff gives $1 - \frac{1}{2}\operatorname{Tr}(U_p) = \frac{a^4}{8}|F_{ij}|^2 + O(a^6)$, so $\beta = \frac{4}{g_0^2 a}$ matches $\widetilde{S}_a(U) := \beta S_W(U) = \frac{1}{4g_0^2}\int_{\mathbb{T}_L^3} |F|^2\,dx + O(a^2)$. In physical continuum time (generator $\mathcal{L}_{\mathrm{phys}, a} = \frac{g_0^2}{a}\mathcal{L}_{\beta, N}$ matching $\partial_t A = -g_0^2 \frac{\delta S_{\mathrm{YM}}}{\delta A} + g_0 \xi$),*
   $$\mathcal{L}_{\mathrm{phys}, a}\,\widetilde{S}_a(U) = -\frac{g_0^2}{a}\beta^2\|\nabla S_W(U)\|^2 - \frac{3 g_0^2}{a}\widetilde{S}_a(U) + 36 L^3 a^{-5},$$
   *where the $g_0^2$-independent UV drift $36 L^3 a^{-5}$ has exact physical dimension $L^{-2} = [\mathrm{time}^{-1}]$ (and in lattice time, $\mathcal{L}_{\beta, N}\widetilde{S}_a$ has UV drift $\frac{36 L^3}{g_0^2} a^{-4}$).*

**Proof.**
1. On $SU(n)$, $\sum_{a=1}^{n^2-1} T_a^2 = -C_2(\mathrm{fund}) I_n$ with $C_2(\mathrm{fund}) = \frac{n^2-1}{2n}$. Since $N \ge 3$, every plaquette $p \in P(\Lambda_N)$ traverses $4$ distinct links $e \in \partial p$, and for each $e \in \partial p$, $\Delta_{SU(n), e}(\frac{1}{n}\operatorname{Re}\operatorname{Tr} U_p) = -C_2(\mathrm{fund})\frac{1}{n}\operatorname{Re}\operatorname{Tr}(U_p)$. Summing over the $4$ links of $p$ gives $\sum_{e \in E}\Delta_{SU(n), e}(1 - \frac{1}{n}\operatorname{Re}\operatorname{Tr} U_p) = 4 C_2(\mathrm{fund})\big(1 - (1 - \frac{1}{n}\operatorname{Re}\operatorname{Tr} U_p)\big)$. Summing over $p \in P(\Lambda_N)$ yields $\mathcal{L}_{\beta, N} S_W = -\beta\|\nabla S_W\|^2 - \kappa_n S_W + \kappa_n |P(\Lambda_N)|$.
2. Nonexplosion is immediate from compactness of $SU(2)^{|E|}$ (or the Foster–Lyapunov drift). Applying Dynkin's formula to $e^{3t} S_W(U_t)$ gives $\mathbb{E}[S_W(U_t)] \le e^{-3t} S_W(U_0) + (1 - e^{-3t})|P|$. For the stopped maximal bound, $M_t := S_W(U_t) - S_W(U_0) - \int_0^t \mathcal{L}_{\beta, N} S_W(U_s)\,ds$ is a continuous martingale with Carré du Champ $\Gamma(S_W, S_W) = \|\nabla S_W\|^2$ and quadratic variation $\langle M\rangle_t = 2\int_0^t \|\nabla S_W(U_s)\|^2\,ds$. Since $\mathcal{L}_{\beta, N} S_W \le 3|P|$, $S_W(U_{s\wedge\tau_R}) \le S_W(U_0) + 3|P|s + M_{s\wedge\tau_R}$. By Cauchy–Schwarz and Doob's $L^2$ maximal inequality,
   $$\mathbb{E}\!\left[\sup_{0\le s\le T} |M_{s\wedge\tau_R}|\right] \le \left(4\,\mathbb{E}[\langle M\rangle_{T\wedge\tau_R}]\right)^{1/2} = \sqrt{8 X}, \qquad X := \mathbb{E}\!\left[\int_0^{T\wedge\tau_R}\|\nabla S_W(U_s)\|^2\,ds\right].$$
   By Dynkin's formula and $S_W \ge 0$, $\beta X \le S_W(U_0) + 3|P|T$. Using the exact rational identity $(1 + 2X)^2 - 8X = (1 - 2X)^2 \ge 0$ (so $\sqrt{8X} \le 1 + 2X$) yields the stated bound.
3. For $U_p = \exp(a^2 F_{ij} + O(a^3)) = I_2 + a^2 F_{ij} + \frac{a^4}{2} F_{ij}^2 + O(a^5)$, $\operatorname{Tr}(F_{ij}^2) = -\frac{1}{2}|F_{ij}|^2$ gives $1 - \frac{1}{2}\operatorname{Tr}(U_p) = \frac{a^4}{8}|F_{ij}|^2 + O(a^6)$. Summing over $|P| = 3N^3 = 3L^3 a^{-3}$ unoriented plaquettes gives $S_W(U) = \frac{a}{16}\sum_x a^3 \sum_{i,j}|F_{ij}|^2 + O(a^3)$, matching $\beta S_W = S_{\mathrm{YM}} + O(a^2)$ iff $\beta = \frac{4}{g_0^2 a}$. Substituting into $\mathcal{L}_{\mathrm{phys}, a} = \frac{g_0^2}{a}\mathcal{L}_{\beta, N}$ yields $3\frac{g_0^2}{a}\beta |P| = 3\frac{g_0^2}{a}\cdot\frac{4}{g_0^2 a}\cdot 3 L^3 a^{-3} = 36 L^3 a^{-5}$. $\square$

---

## 6. Theorem 5 (Transverse-Eigenvalue Conditional Nonexplosion Criterion)

**Theorem 5.** *Let $G = SU(2)$ on $\mathbb{T}^3$, and let $A \in C^1([0, T^*); C^\infty(\mathbb{T}^3; \mathfrak{su}(2)^3))$ be a smooth solution of the forced/renormalized 3D DeTurck–Yang–Mills equation*
$$\partial_t A = \mathcal{D}(A) + C A + f(t),$$
*where $C \in \mathbb{R}$ is any scalar mass shift (e.g., the gauge-covariant counterterm $C_\varepsilon$ of [CCHS24, CS26]) and $f \in L^2([0, T]; L^2(\mathbb{T}^3))$ is a smooth forcing (e.g., mollified noise $\xi_\varepsilon$). Let $\lambda_1(A) \ge \lambda_2(A) \ge \lambda_3(A) \ge 0$ be the pointwise eigenvalues of $G_{ij}(A) = \langle A_i, A_j\rangle$. Then:*
1. *(Exact transverse energy inequality)*
   $$\frac{d}{dt}\|A(t)\|_{L^2}^2 \le \Big(\|\lambda_2(A(t))\|_{L^\infty} + 2C + 1\Big)\|A(t)\|_{L^2}^2 + \|f(t)\|_{L^2}^2,$$
   *and simultaneously $\frac{d}{dt}\|A(t)\|_{L^2}^2 \le \big(\frac{1}{6}\|A(t)\|_{L^\infty}^2 + 2C + 1\big)\|A(t)\|_{L^2}^2 + \|f(t)\|_{L^2}^2$.*
2. *(Transverse conditional $L^2$-nonexplosion)* *Consequently, for every $t \in [0, T] \cap [0, T^*)$,*
   $$\|A(t)\|_{L^2}^2 \le \exp\!\left(\int_0^t \big(\|\lambda_2(A(s))\|_{L^\infty} + 2C + 1\big)\,ds\right)\!\left(\|A(0)\|_{L^2}^2 + \int_0^t \|f(s)\|_{L^2}^2\,ds\right).$$
   *In particular, finite-time $L^2$-explosion requires $\int_0^{T^*} \|\lambda_2(A(s))\|_{L^\infty}\,ds = +\infty$: unbounded growth along the largest (Abelian/Cartan) eigenvalue $\lambda_1(A)$ alone cannot drive $L^2$-explosion.*

**Proof.** Testing $\partial_t A = \mathcal{D}(A) + C A + f$ against $2A$ and applying Theorem 2(1) ($2\langle A, \mathcal{D}(A)\rangle \le \frac{1}{4}\int \mathcal{Q}_4(A)\,dx$), Theorem 1(3) ($\frac{1}{4}\mathcal{Q}_4(A) \le \lambda_2(A)|A|^2$), Theorem 1(2) ($\frac{1}{4}\mathcal{Q}_4(A) \le \frac{1}{6}|A|^4$), and Cauchy–Schwarz/Young ($2\langle A, f\rangle \le \|A\|_{L^2}^2 + \|f\|_{L^2}^2$) gives part 1; Grönwall's lemma gives part 2. $\square$

---

## 7. Verification Summary & Remaining Open Target

All 5 theorems and 8 genuine hypothesis-perturbation negative controls are verified in `verify_certificate.py` (`ALL_CHECKS_PASSED` in `67 ms`, pure `fractions.Fraction`, zero floats, zero `math.*`, `python3 -O` exits with code `2`).

**What remains open for full YM-R10.** Proving unconditional $\mathbb{P}_x(\zeta = \infty) = 1$ for the renormalized continuum 3D pure Yang–Mills orbit process of [CCHS24, Theorem 7.5(ii)] requires a **UV-renormalized, gauge-invariant** coming-down-from-infinity or stopped maximal bound in the distributional orbit space $\mathfrak{O}$ that simultaneously (i) survives the $O(a^{-5})$ bare-action divergence quantified in Theorem 4, (ii) avoids the Abelian-cone degeneracy of Theorem 1 and the bare-$L^{2p}$ growth channel of Theorem 2, and (iii) controls the indefinite 3D magnetic-stretching term $-6\det(B)$ of Theorem 3.
