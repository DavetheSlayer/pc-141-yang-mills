# A Tighter Rigorous Two-Sided Enclosure for the 4D $U(N)$ Wilson Plaquette at $\beta = 10$

**Partial result for Physics Commons PC-141, Block YM-C10 ("One weak-coupling Wilson planar limit in 4D").**

---

## 1. Model, Normalization, and Main Theorem

On the four-dimensional periodic hypercube $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^4$ with $L \ge 5$ (odd or even), assign to each oriented nearest-neighbor edge $e$ a unitary matrix $U_e \in U(N)$ with $U_{-e} = U_e^*$. Equip $U(N)^{|E(\Lambda_L)|}$ with the product Haar measure and the defining-representation Wilson probability density proportional to
$$
\exp\!\left(N \beta \mathcal{A}\right), \qquad \mathcal{A} = \sum_p \operatorname{Re}\operatorname{Tr} P_p, \qquad \beta = 10,
$$
where the sum runs once over every unoriented elementary square (plaquette) $p$ of $\Lambda_L$, $P_p$ is the ordered product of its four link matrices around $\partial p$, and $\operatorname{Tr}$ is the ordinary matrix trace. Write $\operatorname{tr} = N^{-1}\operatorname{Tr}$.

For a fixed oriented plaquette $P$, set
$$
C = \operatorname{Re} P = \frac{P + P^*}{2}, \qquad S = \operatorname{Im} P = \frac{P - P^*}{2i}, \qquad x = \operatorname{tr} C, \qquad y = \operatorname{tr} S, \qquad u_{N,L} = \mathbb{E}_{N,L}[x].
$$
By lattice translation, rotation, and orientation-reversal symmetry, $u_{N,L}$ is independent of the chosen plaquette and $\mathbb{E}_{N,L}[y] = 0$. Let $S_N$ denote the set of accumulation points of $(u_{N,L})_{L \ge 5}$ as $L \to \infty$ at fixed $N$.

### Theorem 1 (Main Result)
At $\beta = 10$:

1. **(Unconditional finite-$N$, finite-$L$ upper bound; self-contained.)** For every $N \ge 1$ and every periodic hypercube side length $L \ge 10$ (odd or even),
   $$
   u_{N,L} \le \frac{12191}{12500} = 0.97528.
   $$
   In particular, $\sup S_N \le 0.97528$ for every $N \ge 1$. This bound requires no external input and no large-$N$ or large-$L$ limit.

2. **(Large-$N$ two-sided enclosure.)** Assuming the spectral and trace concentration input of Huai-Ming Yu (PC-141 #4702, §§1–7) stated in §1.1 below (with no planar factorization and no numerical simulation assumed), every subsequential limit $u$ of $u_{N,L}$ as $L, N \to \infty$ in any joint order (including taking $L \to \infty$ first at each $N$ and then $N \to \infty$) satisfies
   $$
   u \in \left[\frac{9691}{10000},\; \frac{24381}{25000}\right] = [0.9691,\; 0.97524].
   $$
   Equivalently,
   $$
   \limsup_{N \to \infty} \sup_{z \in S_N} \left|z - 0.97217\right| \le 0.00307.
   $$
   The interval width is $307/50000 = 0.00614$, reducing the width of #4702 ($[0.9662, 0.9757]$, width $0.0095$) by $35.37\%$ and the width of #6761 ($[0.9685, 0.9755]$, width $0.0070$) by $12.29\%$, while strictly tightening both endpoints.

### 1.1 External Input (used only in Part 2)
For Part 2 (and only Part 2), we use the same starting control from Yu (#4702, §§1–7) as #6761: on any fixed finite collection of elementary plaquettes, as $N \to \infty$ uniformly over periodic hypercubes $L \ge 5$ (odd or even), with probability tending to $1$,
$$
l := 0.949 \le x \le m := 0.9757, \qquad C \ge z_0 I \quad (z_0 := 0.73), \qquad y \xrightarrow{\mathbb{P}} 0.
$$
Uniqueness of the planar limit (diameter zero) and the continuum mass gap remain open.

---

## 2. Exact Expectation-Level Transported-Derivative Bounds

Let $\{H_a\}_{a=1}^{N^2}$ be an orthonormal basis of $N \times N$ Hermitian matrices with respect to the ordinary Hilbert–Schmidt inner product $\operatorname{Tr}(H_a H_b) = \delta_{ab}$, so that the completeness identity
$$
\sum_{a=1}^{N^2} H_a M H_a = (\operatorname{Tr} M) I
$$
holds for every $N \times N$ matrix $M$ and every $N \ge 1$.

### 2.1 Ordered Stencils and Exact Finite-$N$ Integration by Parts
Let $\gamma = (e_0, \dots, e_{n-1})$ be a simple closed lattice loop based at the origin $0 \in \mathbb{Z}^4$. An **ordered transported-derivative stencil** for $\gamma$ is a finite list of distinct oriented edges $(e_i, F_i)_{i=0}^{M-1}$ together with real weights $c_0, \dots, c_{M-1}$ such that:
1. The first $n$ entries are the edges of $\gamma$ in loop order, with $F_i$ the prefix of $\gamma$ from $0$ to the tail of $e_i$, and $\sum_{i=0}^{n-1} c_i = 1$.
2. For every $0 \le i < M$, the frame path $F_i$ from $0$ to the tail of $e_i$ traverses only unselected edges or edges with index strictly less than $i$.
3. The union of all vertices of all frames $F_i$, all selected edges $e_i$, and all elementary squares incident to any $e_i$ embeds injectively into $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^4$.

For each $i$, define the left-invariant vector field $D_i^a$ varying only $U_{e_i}$ via
$$
U_{e_i} \longmapsto F_i^* e^{is H_a} F_i U_{e_i}, \qquad \left.\frac{d}{ds}\right|_{s=0}.
$$
Since $F_i$ does not contain $e_i$, $D_i^a$ preserves Haar measure on $U_{e_i}$ and hence has zero Haar divergence. Define the Hermitian transported force $V_i$ by $\operatorname{Tr}(H_a V_i) = -D_i^a \mathcal{A}$, and set $V = \sum_{i=0}^{M-1} c_i V_i$.

**Lemma 2.1 (Exact finite-$N$ force second moment).** For every $N \ge 1$ and every $L$ for which the stencil embeds injectively into $\Lambda_L$,
$$
\beta \mathbb{E}[\operatorname{tr}(V_i V_j)] = -\frac{1}{N^2} \sum_{a=1}^{N^2} \mathbb{E}\!\left[D_j^a D_i^a \mathcal{A}\right] \qquad (0 \le i \le j < M).
$$
*Proof.* Integrating by parts with respect to $D_j^a$ against $\exp(N \beta \mathcal{A})$ gives $N \beta \mathbb{E}[f \operatorname{Tr}(H_a V_j)] = \mathbb{E}[D_j^a f]$. Taking $f = \operatorname{Tr}(H_a V_i) = -D_i^a \mathcal{A}$, summing over $a$, and dividing by $N^2$ yields the identity. Because $j \ge i$ and $F_i$ uses only unselected edges or edges with index $< i$, $D_j^a$ never differentiates $F_i$. $\square$

Expanding $-N^{-2} \sum_a D_j^a D_i^a \mathcal{A}$ via completeness:
- **Diagonal ($i = j$):** Each of the $6$ elementary plaquettes incident to $e_i$ gives $\operatorname{Re}\operatorname{tr}(P_p)$, so $\beta \mathbb{E}[\operatorname{tr}(V_i^2)] = 6 u_{N,L}$ identically for all $N \ge 1$.
- **Off-diagonal ($i < j$):** Only plaquettes containing both $e_i$ and $e_j$ contribute. On each such common plaquette, transporting both insertions to the origin yields $\operatorname{sg}_{ij} \cdot \operatorname{Re}\big((\operatorname{tr} W_1)(\operatorname{tr} W_2)\big)$, where $\operatorname{sg}_{ij} \in \{+1, -1\}$ is the product of the relative orientations of $e_i$ and $e_j$ on the plaquette, and $W_1, W_2$ are the two closed holonomy arcs formed by the plaquette segments closed by $F_i, F_j$.

### 2.2 Exact Expectation-Level Trace-Product Bounds
Suppose $W_1$ and $W_2$ can be tiled by $a_1$ and $a_2$ conjugated elementary plaquettes respectively (verified by elementary plaquette-commutation BFS in `verify_certificate.py`), with $a_1 \le a_2$. Write $z_k = \operatorname{tr} W_k$.

**Lemma 2.2 (Finite-$N$ and large-$N$ trace-product bounds).** For every $N \ge 1$ and $L$ as above:
1. $|\operatorname{Re}(z_1 z_2)| \le 1$.
2. If $(a_1, a_2) = (0, 1)$, then $W_1 = I$ and $W_2$ is conjugate to a single plaquette, so $\mathbb{E}[\operatorname{Re}(z_1 z_2)] = u_{N,L}$ identically.
3. For any $a_1, a_2 \ge 0$,
   $$
   \mathbb{E}[\operatorname{Re}(z_1 z_2)] \ge 1 - (a_1 + a_2)^2 (1 - u_{N,L}).
   $$
4. In the $N \to \infty$ limit under the input $y \xrightarrow{\mathbb{P}} 0$, if $a_1 = 1$, then
   $$
   \liminf \mathbb{E}[\operatorname{Re}(z_1 z_2)] \ge 1 - (1 + a_2^2)(1 - u).
   $$

*Proof.* (1) and (2) are immediate. For (3), let $\|M\|_2 = (\operatorname{tr}(M^* M))^{1/2}$. By unitary invariance of $\|\cdot\|_2$, if $W_k = \tilde{P}_1 \cdots \tilde{P}_{a_k}$ is a product of $a_k$ conjugated plaquettes, then
$$
2(1 - \operatorname{Re} z_k) = \|I - W_k\|_2^2 \le \left(\sum_{r=1}^{a_k} \|I - \tilde{P}_r\|_2\right)^2 \le a_k \sum_{r=1}^{a_k} \|I - \tilde{P}_r\|_2^2 = 2 a_k \sum_{r=1}^{a_k} (1 - \operatorname{Re}\operatorname{tr} \tilde{P}_r),
$$
so taking expectations gives $\mathbb{E}[1 - \operatorname{Re} z_k] \le a_k^2 (1 - u_{N,L})$. If $a_1 = 0$, then $z_1 = 1$ and the claim follows. If $a_1, a_2 \ge 1$, Cauchy–Schwarz on $\operatorname{tr}$ gives $|1 - z_k|^2 = |\operatorname{tr}(I - W_k)|^2 \le \|I - W_k\|_2^2 = 2(1 - \operatorname{Re} z_k)$. Writing $1 - \operatorname{Re}(z_1 z_2) = (1 - \operatorname{Re} z_1) + (1 - \operatorname{Re} z_2) - \operatorname{Re}((1 - z_1)(1 - z_2))$ and applying AM-GM with $\lambda = a_2/a_1$,
$$
|\operatorname{Re}((1-z_1)(1-z_2))| \le \frac{\lambda}{2}|1-z_1|^2 + \frac{1}{2\lambda}|1-z_2|^2 \le \lambda(1 - \operatorname{Re} z_1) + \lambda^{-1}(1 - \operatorname{Re} z_2),
$$
whence $\mathbb{E}[1 - \operatorname{Re}(z_1 z_2)] \le (1 + \lambda) a_1^2 (1 - u_{N,L}) + (1 + \lambda^{-1}) a_2^2 (1 - u_{N,L}) = (a_1 + a_2)^2 (1 - u_{N,L})$.

For (4), if $a_1 = 1$ then $z_1 = x_1 + i y_1$ with $y_1 \to 0$ in probability and $|y_1| \le 1$, so $\mathbb{E}[|y_1 \operatorname{Im} z_2|] \to 0$. Since $x_1, \operatorname{Re} z_2 \le 1$, $(1 - x_1)(1 - \operatorname{Re} z_2) \ge 0$ pointwise, giving $x_1 \operatorname{Re} z_2 = 1 - (1 - x_1) - (1 - \operatorname{Re} z_2) + (1 - x_1)(1 - \operatorname{Re} z_2) \ge 1 - (1 - x_1) - (1 - \operatorname{Re} z_2)$, and taking expectations yields $1 - (1 + a_2^2)(1 - u)$. $\square$

Combining Lemmas 2.1 and 2.2 with fixed rational weights $c_i \in \mathbb{Q}$ produces an explicit affine upper bound
$$
\beta \mathbb{E}[\operatorname{tr}(V^2)] \le \alpha_0(c) + \alpha_1(c) u_{N,L}, \qquad B(u) := \beta(\alpha_0(c) + \alpha_1(c) u),
$$
which is certified in exact rational arithmetic by `verify_certificate.py`.

---

## 3. Proof of Theorem 1, Part 1 (Unconditional Finite-$N$ Upper Bound) and the Large-$N$ Upper Bound

Let $W$ be the holonomy of a simple closed loop $\gamma$ (either a single elementary plaquette $P$, or one of the 6- or 8-link loops in §4), with $C_W = \operatorname{Re} W$, $S_W = \operatorname{Im} W$, $x_W = \operatorname{tr} C_W$, $y_W = \operatorname{tr} S_W$, and $z = \mathbb{E}[x_W]$. Let $V$ be the transported force of an ordered stencil for $\gamma$ with $\sum_{i=0}^{n-1} c_i = 1$.

Because external edges $i \ge n$ do not appear in $W$, $D_i^a W = 0$ for $i \ge n$, while $D_i^a W = i H_a W$ for $0 \le i < n$. Hence $\sum_i c_i D_i^a W = i H_a W$. Integrating by parts on $W$ and $W^2$ (using $S_W C_W = \operatorname{Im}(W^2)/2$) gives the exact finite-$N$ identities
$$
\mathbb{E}[\beta \operatorname{tr}(V S_W)] = z, \qquad \mathbb{E}[\beta \operatorname{tr}(V S_W C_W)] = \mathbb{E}[\operatorname{tr} C_W^2] - \frac{1}{2} + \frac{1}{2}\mathbb{E}[x_W^2] - \frac{1}{2}\mathbb{E}[y_W^2].
$$
Set $\sigma^2 = \mathbb{E}[\operatorname{tr}(C_W - z I)^2] = \mathbb{E}[\operatorname{tr} C_W^2] - z^2 \ge 0$ and $h(z) = 1 - z^2$. Since $\operatorname{Var}(x_W) = \mathbb{E}[x_W^2] - z^2 \in [0, \sigma^2]$ and $\mathbb{E}[y_W^2] \ge 0$, for any $p > 0$ the centered test $J = S_W(I - p(C_W - z I))$ satisfies
$$
\mathbb{E}[\beta \operatorname{tr}(V J)] = z + \frac{p}{2} h(z) - p \sigma^2 - \frac{p}{2}\operatorname{Var}(x_W) + \frac{p}{2}\mathbb{E}[y_W^2] \ge J_0(z) - \frac{3}{2} p \sigma^2, \qquad J_0(z) := z + \frac{p}{2} h(z).
$$

**Lemma 3.1 (Exact quartic identity for $\mathbb{E}[\operatorname{tr} J^2]$).** For any $z \in [0, 1]$ and $p \in (0, 1)$,
$$
\mathbb{E}[\operatorname{tr} J^2] \le h(z) - (1 - 2 p(1 + z)) \sigma^2 \le h(z) - (1 - 4 p) \sigma^2.
$$
*Proof.* Let $t = C_W - z I$, whose eigenvalues lie in $[-1 - z, 1 - z]$ and satisfy $\mathbb{E}[\operatorname{tr} t] = 0$, $\mathbb{E}[\operatorname{tr} t^2] = \sigma^2$. Set $g(t) = (1 - (z + t)^2)(1 - p t)^2 - h(z) - (-2z - 2p h(z)) t$. Expanding directly gives
$$
-\frac{g(t)}{t^2} = \big[1 - 4 p z - p^2 h(z)\big] - 2 p (1 - p z) t + p^2 t^2.
$$
This is a convex parabola in $t$ whose vertex $t^* = p^{-1} - z$ satisfies $t^* > 1 - z$ for $p \in (0, 1)$. Hence its exact minimum on $[-1 - z, 1 - z]$ is attained at the right endpoint $t = 1 - z$, where the $p^2$ terms cancel identically:
$$
-\frac{g(1 - z)}{(1 - z)^2} = 1 - 2 p (1 + z) \ge 1 - 4 p.
$$
Taking $\mathbb{E}[\operatorname{tr}(\cdot)]$ yields the claim. $\square$

**Proposition 3.2 (Upper-bound elimination criterion).** Suppose $\beta^2 \mathbb{E}[\operatorname{tr} V^2] \le B$, $p \in (0, 1/4)$, and $z \in [b, 1]$ satisfies $B(1 - 4p) > 3p$ and $J_0(z)^2 > B h(z)$. Then $z$ is impossible.
*Proof.* Since $\sigma^2 \le 1 - z^2 < 1$ and $J_0(z) > z > 0$, for $p < 1/4$ we have $J_0(z) - \frac{3}{2} p \sigma^2 > 0$. By Cauchy–Schwarz for the inner product $\langle A, B \rangle = \mathbb{E}[\operatorname{tr}(AB)]$,
$$
J_0(z)^2 - 3 p J_0(z) \sigma^2 \le \left(J_0(z) - \tfrac{3}{2} p \sigma^2\right)^2 \le \big(\mathbb{E}[\beta \operatorname{tr}(VJ)]\big)^2 \le B \big(h(z) - (1 - 4p)\sigma^2\big).
$$
Since $J_0(z) \le 1$ (for $p \le 1$) and $B(1 - 4p) > 3p \ge 3p J_0(z)$, this forces $J_0(z)^2 \le B h(z)$, contradiction. $\square$

### Instantiation on the 704-edge Radius-3 Plaquette Stencil
For the elementary plaquette $\gamma = (1, 2, -1, -2)$, taking all edges with BFS distance $\le 3$ from the plaquette vertices produces an ordered stencil of $M = 704$ edges and $4434$ face pairs, whose vertices, frames, and incident faces have coordinate span $(10, 10, 9, 9)$ and therefore embed injectively in $\Lambda_L$ for every $L \ge 10$ (odd or even).

- **Part 1 (Finite-$N$, ZERO #4702):** Using Lemma 2.2(1)–(3) only (without $y \to 0$) and $p = 6/25 = 0.24$, `verify_certificate.py` certifies in exact rational arithmetic that at $b_{\text{fin}} = 12191/12500 = 0.97528$:
  $$
  \alpha_1 > 0, \quad B(b_{\text{fin}}) \approx 19.707212, \quad B(b_{\text{fin}})(1 - 4p) - 3p \approx +0.068288 > 0, \quad J_0(b_{\text{fin}})^2 - B(b_{\text{fin}}) h(b_{\text{fin}}) \approx +0.000353 > 0,
  $$
  and $2 b_{\text{fin}} (\alpha_0 + \alpha_1 b_{\text{fin}}) - \alpha_1 h(b_{\text{fin}}) \approx +3.765173 > 0$, which proves that $J_0(u)^2 - B(u) h(u)$ is strictly increasing on $[b_{\text{fin}}, 1]$ (since $J_0'(u) = 1 - pu > 0$ and $\frac{d}{du}[B(u)h(u)] = 10[\alpha_1(1-u^2) - 2u(\alpha_0 + \alpha_1 u)] < 0$). Moreover $B(u) \ge B(b_{\text{fin}})$ on $[b_{\text{fin}}, 1]$. Thus $u_{N,L} \le 0.97528$ for every $N \ge 1$ and $L \ge 10$.

- **Part 2 Upper Bound (Large-$N$):** Using Lemma 2.2(4) ($y \to 0$ from #4702) on the same 704-edge stencil with $p = 6/25$, `verify_certificate.py` certifies at $b := 24381/25000 = 0.97524$:
  $$
  B_{\infty}(b) \approx 19.672262, \quad B_{\infty}(b)(1 - 4p) - 3p \approx +0.066890 > 0, \quad J_0(b)^2 - B_{\infty}(b) h(b) \approx +0.000464 > 0,
  $$
  with the same strict monotonicity on $[b, 1]$. Thus every subsequential limit as $L, N \to \infty$ satisfies $u \le 0.97524$.

---

## 4. Proof of Theorem 1, Part 2 (Lower Bound $u \ge 0.9691$)

Fix a subsequential limit $u \in [l, b] = [0.949, 0.97524]$ as $L, N \to \infty$, and assume for contradiction that $u \le U := 9691/10000 = 0.9691$. Note carefully that while the mean satisfies $u \le b = 0.97524$ by §3, the random trace $x = \operatorname{tr} C$ is only controlled on the full #4702 range $[l, m] = [0.949, 0.9757]$ with probability tending to $1$; both the bivariate Bernstein grid in §4.1 and the chord bound for $\mathbb{E}[x^2]$ in §4.2 therefore use the full upper endpoint $m = 9757/10000 = 0.9757$.

### 4.1 Quadratic Spectral Test and Bivariate Bernstein Certificate for $q = u - \beta \mathbb{E}[\operatorname{tr} S^2]$
On the 704-edge plaquette stencil, `verify_certificate.py` certifies a weight vector $c_{\text{low}}$ with $\alpha_1 > 0$ such that for all $u \in [l, U]$,
$$
\beta^2 \mathbb{E}[\operatorname{tr} V^2] \le B_{\text{low}}(u) \le B_{\text{low}}(U) =: B_0 \approx 19.568687.
$$
Consider the quadratic centered matrix test
$$
J = S\big(I + c_1 (C - x I) + c_2 (C - x I)^2\big),
$$
where $x = \operatorname{tr} C$ is treated as a scalar multiplier after evaluating the Schwinger–Dyson pairings of $V$ with $S$, $SC = \operatorname{Im}(P^2)/2$, and $S C^2 = (\operatorname{Im}(P^3) + S)/4$. By completeness,
$$
\frac{1}{N^2}\sum_{a=1}^{N^2} D_i^a \operatorname{Tr}(H_a \operatorname{Im}(P^3)) = \operatorname{Re}\!\left(\operatorname{tr}(P^3) + 2(\operatorname{tr} P)(\operatorname{tr} P^2)\right).
$$
Since the Schwinger–Dyson residuals $R_i(S), R_i(SC), R_i(SC^2)$ have $L^2$ norm $O(N^{-1})$ (as in #6761, `upper.md` §A), multiplying by bounded powers of $x$ and taking $N \to \infty$ with $y \xrightarrow{\mathbb{P}} 0$ yields the exact limiting expectation
$$
\lim \mathbb{E}[\beta \operatorname{tr}(V J)] = \mathbb{E}\!\left[x + c_1\left(v - \frac{1 - x^2}{2}\right) + c_2\left(2 x v + m_3\right)\right],
$$
where $v = \operatorname{tr}((C - xI)^2)$ and $m_3 = \operatorname{tr}((C - xI)^3)$.

By Cauchy–Schwarz and AM-GM, for every $\gamma \in \mathbb{R}$,
$$
2\gamma \mathbb{E}[\beta \operatorname{tr}(V J)] \le \gamma^2 + \big(\mathbb{E}[\beta \operatorname{tr}(V J)]\big)^2 \le \gamma^2 + B_0 \mathbb{E}[\operatorname{tr} J^2],
$$
so for any $\kappa > 0$,
$$
\mathbb{E}[\operatorname{tr} S^2] \ge \mathbb{E}\!\left[\operatorname{tr} S^2 - \kappa\big(B_0 \operatorname{tr} J^2 - 2\gamma \beta \operatorname{tr}(V J) + \gamma^2\big)\right].
$$
For any quadratic polynomial $a(x)$, $\operatorname{tr}(a(x)(C - xI)) = 0$ identically. Writing $t = c - x$, define the bivariate polynomial
$$
\Phi(x, c) := (1 - c^2) - \kappa\Big(B_0 (1 - c^2)(1 + c_1 t + c_2 t^2)^2 - 2\gamma\big(x + c_1(t^2 - \tfrac{1-x^2}{2}) + c_2(2 x t^2 + t^3)\big) + \gamma^2\Big) - a(x) t - L_1 x.
$$
By #4702 §§1–7, with probability tending to $1$, $x \in [l, m] = [0.949, 0.9757]$ and every eigenvalue $c_j$ of $C$ lies in $[z_0, 1] = [0.73, 1]$. Therefore, if $\Phi(x, c) \ge L_0$ for all $(x, c) \in [l, m] \times [z_0, 1]$, averaging over the eigenvalues of $C$ and taking expectations gives
$$
\mathbb{E}[\operatorname{tr} S^2] \ge L_0 + L_1 u \implies q := u - \beta \mathbb{E}[\operatorname{tr} S^2] \le Q(u) := (1 - 10 L_1) u - 10 L_0.
$$
In `verify_certificate.py`, we fix exact rational parameters $(c_1, c_2, \kappa, \gamma, a_0', a_1', a_2', L_1) = (\frac{8217}{5000}, -\frac{64817}{10000}, \frac{3717}{500000}, \frac{3589}{4000}, -\frac{143}{100000}, \frac{277}{5000}, -\frac{103}{250}, -\frac{1609}{1000})$ and subdivide the full #4702 rectangle $[l, m] \times [z_0, 1] = [0.949, 0.9757] \times [0.73, 1]$ into an $8 \times 16$ grid of $128$ sub-rectangles. On each sub-rectangle, we convert $\Phi(x, c)$ exactly into the bivariate Bernstein basis over $\mathbb{Q}$ and take the minimum of all Bernstein coefficients, certifying a rigorous rational lower bound $L_0$ and hence an exact affine bound $q \le Q(u)$ with positive slope $S_Q = 1 - 10 L_1 = 1709/100 = 17.09 > 0$ and
$
Q(U) \approx 0.387693.
$

### 4.2 Transported-Derivative Loop Bounds for the Bond Cut Cost $D_0$
From Yu (#4702, §8) and Titov (#6761, `lower.md` §§A–C) — which use only transfer-matrix positivity, reflection at a common time slice, two time-dependent integration identities without any decay assumption, and the polynomial commutator at a single marked temporal bond — any subsequential limit $(u, q, r)$ (with $r = \beta \mathbb{E}\operatorname{tr}(B_0 S_0)$) satisfies
$$
0 \le r \le q, \qquad r^2 \le (4u - 2r)(q - r), \qquad (4u - r)^2 \le q(r + D_0),
$$
where $D_0$ is the sum over differentiated spatial plaquette words:
$$
D_0 = 4\!\left[2\,\mathbb{E}[\operatorname{Re} Z_{8,\text{same}}] + 2\,\mathbb{E}[\operatorname{Re}(Z_1 Z_6)] + \frac{1}{5}\big(3\,\mathbb{E}[\operatorname{Re} Z_6] + 3\,\mathbb{E}[\operatorname{Re}(Z_1 Z_1')]\big) + \frac{4}{25} u + \frac{1}{125}\right] + 12\,\mathbb{E}[\operatorname{Re} Z_{8,\text{diff}}].
$$
Here $Z_1, Z_1'$ are single temporal plaquette traces (with $\mathbb{E}[\operatorname{Re} Z_1] = u$, $x \in [l, m]$, $y \to 0$), $Z_6$ is the 6-link corner loop $(2, 1, 4, -1, -2, -4)$, $Z_{8,\text{same}}$ is the 8-link same-detour loop $(2, 1, -2, 4, 2, -1, -2, -4)$, and $Z_{8,\text{diff}}$ is the 8-link distinct-detour loop $(2, 1, -2, 4, 3, -1, -3, -4)$.

We tighten every term of $D_0$ rigorously:
1. **Radius-2 transported-derivative stencils on the three loops:** Using BFS radius $2$ around each simple loop (301, 392, and 380 edges respectively; all embed injectively in $\Lambda_L$ for $L \ge 10$), `verify_certificate.py` certifies exact rational bounds $B_6(U) \approx 12.5610$, $B_{8,\text{same}}(U) \approx 10.5552$, and $B_{8,\text{diff}}(U) \approx 9.4471$ (with positive slopes $\alpha_1 > 0$, hence valid for all $u \in [l, U]$).
2. **Centered $p_0$ single-run bounds (Proposition 3.2):** Applying Proposition 3.2 with $p_l = 23/100$ gives
   $$
   \mathbb{E}[\operatorname{Re} Z_6] \le \frac{96179}{100000}, \qquad \mathbb{E}[\operatorname{Re} Z_{8,\text{same}}] \le \frac{95487}{100000}, \qquad \mathbb{E}[\operatorname{Re} Z_{8,\text{diff}}] \le \frac{47493}{50000} = 0.94986.
   $$
3. **RMS and chord bounds for product runs:** For the 6-link RMS bound, the complex-trace test $F = x_6 \operatorname{Im} W_6 - y_6 \operatorname{Re} W_6$ (#6761, `lower.md` §C) with $B_6(U)$ yields $\sqrt{\mathbb{E}|Z_6|^2} \le \sqrt{B_6(U)/(B_6(U)+1)} < 96243/100000$. For single temporal plaquettes with $x \in [l, m] = [0.949, 0.9757]$, $y \to 0$, and mean $u \le U$, the chord bound gives $\mathbb{E}|Z_1|^2 = \mathbb{E}[x^2] \le (l + m) U - l m = 93928747/10^8 < (96917/100000)^2$.

Substituting these into $D_0$ yields, for all $u \in [l, U]$,
$$
D_0 \le D(U) = \frac{39642695241}{1250000000} \approx 31.714156 \qquad (\text{vs. } 32.005 \text{ in \#6761}).
$$

### 4.3 Site and Bond Elimination on $[l, U]$
Set $R := 7003/20000 = 0.35015$. For any $u \in [l, U]$, we have $q \le Q(u) \le Q(U) \approx 0.387693$ and $4l - 2Q(U) > 3 > 0$.
- **Site elimination:** If $r \ge R$, then $r \le q \le Q(U)$ implies
  $$
  R^2 \le r^2 \le (4u - 2r)(q - r) \le (4U - 2R)(Q(U) - R),
  $$
  contradicting the exact rational check $R^2 - (4U - 2R)(Q(U) - R) \approx +0.003366 > 0$. Hence $r < R$.
- **Bond elimination:** Since $r < R < 4l \le 4u$ and $D_0 \le D(U)$, the bond inequality implies $f(u) := (4u - R)^2 - Q(u)(D(U) + R) \le 0$. Its derivative satisfies
  $$
  f'(u) = 8(4u - R) - S_Q (D(U) + R) \le 8(4U - R) - S_Q (D(U) + R) \approx -519.77 < 0
  $$
  on $[l, U]$. Therefore $f(u) \ge f(U) \approx +0.003343 > 0$ for all $u \in [l, U]$, contradiction.

This proves $u \ge 9691/10000 = 0.9691$ for every subsequential limit as $L, N \to \infty$. Finally, choosing $L_k \ge N_k$ approximating any $z_k \in S_{N_k}$ within $1/N_k$ yields the stated assertion for $S_N$. $\square$

---

## 5. Independent Verification

Every geometric, algebraic, Bernstein, and rational inequality in §§2–4 is independently verified from scratch in exact integer and `fractions.Fraction` arithmetic by the standalone zero-dependency Python 3 script `verify_certificate.py`:

```bash
python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c10/verify_certificate.py
```

The script refuses to run under `-O`/`-OO` (exiting with status `2`), uses zero floating-point operations, checks injective torus embedding for $L \ge 10$ (odd and even), verifies all frame-ordering invariants and plaquette tilings, evaluates all $6$ stencils and $128$ bivariate Bernstein sub-rectangles on the full #4702 rectangle $[0.949, 0.9757] \times [0.73, 1]$ in exact rational arithmetic, and passes $5$ explicit negative controls in ~4.3 seconds.
