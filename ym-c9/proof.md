# Sharpened Weak-Coupling Central Plaquette Enclosures for 4D $SU(3)$ Wilson Lattice Gauge Theory (PC-141 · YM-C9)

This manuscript establishes an unconditional, self-contained partial result for [YM-C9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C9/) (*Weak-coupling thermodynamic uniqueness for one observable*) within [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), strictly sharpening both the asymptotic free-vs-periodic comparison window and the periodic volume/coupling error exponents of [#6570](https://github.com/OpenRSI-Foundation/physics-commons/issues/6570) (and providing unconditional fixed-aspect-ratio free-cube bounds independent of pressure differentiability, complementing [#4434](https://github.com/OpenRSI-Foundation/physics-commons/issues/4434)).

Every rational bound and combinatorial/algebraic certificate in this paper is verified in exact rational arithmetic (`fractions.Fraction`) by the standalone zero-dependency script `verify_certificate.py` (`ALL_CHECKS_PASSED` in $< 1\,\text{s}$).

---

## 1. Setting and Notation

Work on the 4D unit hypercubic lattice $\mathbb{Z}^4$ with defining $SU(3)$ link matrices $U_e \in SU(3)$ on positively oriented edges $e = (x, x + e_\mu)$ ($\mu \in \{0, 1, 2, 3\}$, corresponding to axes $1, 2, 3, 4$), inverse matrices $U_{-e} = U_e^\dagger$ on reversed edges, and product normalized Haar reference measure $\prod_e dU_e$. For each unoriented elementary plaquette $p$, let $U_p$ denote its oriented holonomy and $P_p = \tfrac{1}{3}\operatorname{Re}\operatorname{Tr} U_p$. The isotropic pure $SU(3)$ Wilson probability measure at coupling $b \ge 1$ ($\beta_W = 3b$ in trace-normalized conventions) has density proportional to
$$
\exp\!\left(b \sum_p \operatorname{Re}\operatorname{Tr} U_p\right),
$$
summed once per unoriented elementary plaquette contained in the finite box:
- **Origin-centered odd-side free cube** $\Lambda_L = [-L, L]^4$ ($L \ge 1$), retaining all complete elementary plaquettes in $[-L, L]^4$. Its symmetry group is the hyperoctahedral group $B_4$ ($|B_4| = 384$) of all signed coordinate permutations fixing the origin $0$.
- **Even-side free cube** $\Lambda_L^+ = [-L, L+1]^4$ ($L \ge 1$), centered at $(\tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{2})$.
- **Periodic hypercube (torus)** $\mathbb{T}_M = (\mathbb{Z}/M\mathbb{Z})^4$ ($M \ge 5$).

Let $p_0 = (0; 01)$ be the central spatial plaquette based at the origin in directions $(0, 1)$ (axes $1, 2$), and denote
$$
f_L = \mathbb{E}_{\Lambda_L}[P_{p_0}], \qquad f_L^+ = \mathbb{E}_{\Lambda_L^+}[P_{p_0}], \qquad p_M = \mathbb{E}_{\mathbb{T}_M}[P_{p_0}].
$$
Following [#6570], define the traceless Hermitian imaginary part and scaled field
$$
J(U) = \left(\frac{U - U^\dagger}{2i}\right)_0, \qquad F(U) = \sqrt{b}\,J(U), \qquad (A, B) = \frac{1}{8}\mathbb{E}\operatorname{Tr}(AB),
$$
where the subscript $0$ removes the trace, and let $\{B_a\}_{a=1}^8$ be a real trace-orthonormal basis of traceless Hermitian $3\times 3$ matrices ($\operatorname{Tr}(B_a B_c) = \delta_{ac}$, $\sum_{a=1}^8 B_a^2 = \tfrac{8}{3}I$). Write $v = (F_{p_0}, F_{p_0})$ and $\mu = \mathbb{E}[P_{p_0}]$. All constants $C, C'$ below are absolute and uniform in $L, M, b$.

---

## 2. Main Results and Comparison with Prior Work

### Theorem 1 (Sharpened Free-Cube Enclosures)
There exists an absolute constant $C > 0$ such that for all $b \ge 1$ and all $L \ge 1$:

1. **Universal lower bound (both $[-L, L]^4$ and $[-L, L+1]^4$):**
   $$
   v \ge \frac{7442}{15275} - \frac{C}{\sqrt{b}}, \qquad
   b(1 - f_L),\; b(1 - f_L^+) \ge \frac{29768}{45825} - \frac{C}{\sqrt{b}} \approx 0.649602 - \frac{C}{\sqrt{b}}.
   $$
2. **Sharp upper bound on origin-centered free cubes $[-L, L]^4$:**
   There is an exact rational $U_3 \in (0.528840, 52885/100000)$ (certified by 31 diagonal-reflection vectors, 8 site-reflection vectors, and 54 exact rational multipliers) such that
   $$
   v \le U_3 + \frac{C}{\sqrt{b}} < \frac{52885}{100000} + \frac{C}{\sqrt{b}}, \qquad
   b(1 - f_L) \le \frac{4}{3} U_3 + \frac{C}{\sqrt{b}} < \frac{1763}{2500} + \frac{C}{\sqrt{b}} = 0.7052 + \frac{C}{\sqrt{b}}.
   $$
3. **Universal upper bound on both $[-L, L]^4$ and $[-L, L+1]^4$:**
   $$
   v \le \frac{17}{24} + \frac{C}{\sqrt{b}}, \qquad
   b(1 - f_L),\; b(1 - f_L^+) \le \frac{17}{18} + \frac{C}{\sqrt{b}} \approx 0.944444 + \frac{C}{\sqrt{b}}.
   $$

### Theorem 2 (Sharpened Periodic Asymptotics — Both Parities)
There exists an absolute constant $C > 0$ such that for all $M \ge 5$ (even or odd) and all $b \ge 1$,
$$
\left|v_{\mathbb{T}_M} - \frac{1}{2}\right| \le C\!\left(M^{-1/2} + b^{-1/10}\right), \qquad
\left|b(1 - p_M) - \frac{2}{3}\right| \le C\!\left(M^{-1/2} + b^{-1/10}\right).
$$

### Theorem 3 (Sharpened Free-vs-Periodic Comparison)
Combining Theorems 1 and 2, for all $L \ge 1$, $M \ge 5$, and $b \ge 1$, with $E_{M,b} = C'\bigl(M^{-1/2} + b^{-1/10}\bigr)$:
- **Origin-centered free cubes $[-L, L]^4$:**
  $$
  -\frac{1154}{30000} - E_{M,b} < \left(\frac{2}{3} - \frac{4}{3}U_3\right) - E_{M,b} \le b(f_L - p_M) \le \frac{782}{45825} + E_{M,b},
  $$
  numerically $b(f_L - p_M) \in [-0.038454,\; +0.017065] \pm E_{M,b}$ (total leading window width $0.055519$, **7.04× tighter** than [#6570]'s width $0.391014$).
- **Even-side free cubes $[-L, L+1]^4$:**
  $$
  -\frac{5}{18} - E_{M,b} \le b(f_L^+ - p_M) \le \frac{782}{45825} + E_{M,b},
  $$
  numerically $b(f_L^+ - p_M) \in [-0.277778,\; +0.017065] \pm E_{M,b}$.

The same bounds with $M^{-1/2}$ omitted apply simultaneously to **every** pair of subsequential thermodynamic limits of $f_L$ (or $f_L^+$) and $p_M$ at fixed $b$, with no pressure-differentiability assumption.

### Theorem 4 (Sharpened Explicit Finite-$b$ Common Enclosure)
For every $b \ge 1$ and every geometry ($\Lambda_L$, $\Lambda_L^+$, or $\mathbb{T}_M$), with $D = |I - U_{p_0}|_F$ and $L_b = \max(0, 1 - 3/b)$,
$$
\mathbb{E}[D^4] \le \frac{1140}{b^2}, \qquad
\frac{4v}{3b} \le 1 - \mu \le \frac{4v}{3b} + \frac{190}{3b^2},
$$
improving [#6570]'s explicit remainder constant $320/3$ to $190/3$ (**40.6% tighter** for all $b \ge 1$). In particular, for all $b \ge 1$,
$$
\max\!\left(L_b,\; 1 - \frac{4}{3b} - \frac{190}{3b^2}\right) \le \mu \le 1 - \frac{16 L_b^2}{27b}.
$$

### Quantitative Comparison Table

| Quantity | #4434 (needs-changes) | #6570 (needs-review) | **This work** | Improvement over #6570 |
|---|---|---|---|---|
| Free cube lower bound on $b(1-f_L)$ | Hierarchical boxes only (diff. pts of $p$) | $16/27 \approx 0.592593$ | **$29768/45825 \approx 0.649602$** | **4.34×** closer to $2/3$ |
| Free cube upper bound on $b(1-f_L)$, $[-L,L]^4$ | Conditional on deficit decay | $60/61 \approx 0.983607$ | **$\frac{4}{3}U_3 \approx 0.705121 < 1763/2500$** | **8.24×** closer to $2/3$ |
| Free cube upper bound on $b(1-f_L^+)$, $[-L,L+1]^4$ | — | $60/61 \approx 0.983607$ | **$17/18 \approx 0.944444$** | **1.14×** closer to $2/3$ |
| Free-vs-periodic window width on $[-L,L]^4$ | — | $0.391014$ ($[-58/183, 2/27]$) | **$0.055519$** ($[-0.038454, +0.017065]$) | **7.04×** tighter |
| Periodic volume & coupling error | Diff. pts of $p$ only | $O(M^{-1/3} + b^{-1/14})$ | **$O(M^{-1/2} + b^{-1/10})$** | Both exponents strictly improved |
| Explicit finite-$b$ remainder in $1-\mu$ | — | $320 / (3b^2)$ | **$190 / (3b^2)$** | **40.6%** tighter for all $b \ge 1$ |

---

## 3. Reflection Coverage of $[-1, 1]^4$ and Sub-Gaussian Moments (Proof of Theorem 4)

### Lemma 3.1 (Complete Reflection Coverage of $[-1, 1]^4$)
Every elementary plaquette $p = (x; i, j)$ contained in $[-1, 1]^4$ ($216$ plaquettes in total) is crossed by a reflection symmetry hyperplane of $\Lambda_L = [-L, L]^4$ (for all $L \ge 1$) and also by a reflection symmetry hyperplane of $\Lambda_L^+ = [-L, L+1]^4$ (for all $L \ge 1$). Consequently, for every $p \subset [-1, 1]^4$ in either geometry and every $u \in \mathbb{C}^{3\times 3} \cong \mathbb{R}^{18}$,
$$
\mathbb{E}\exp\!\bigl(u \cdot (X_p - Y_p)\bigr) \le \exp\!\left(\frac{|u|^2}{2b}\right),
$$
where $U_p = X_p Y_p^\dagger$ in the corresponding crossing decomposition, and for every fixed finite $q \ge 1$,
$$
\|I - U_p\|_{L^q} \le C_q b^{-1/2}, \qquad \|F_p\|_{L^q} \le C_q.
$$

*Proof.* A plaquette $p = (x; i, j) \subset [-1, 1]^4$ has $(x_i, x_j) \in \{-1, 0\}^2$:
1. In $\Lambda_L = [-L, L]^4$: if $x_i = x_j \in \{-1, 0\}$, then $p$ crosses the diagonal hyperplane $x_i = x_j$. If $x_i + x_j = -1$ (i.e., $(x_i, x_j) \in \{(0, -1), (-1, 0)\}$), then $p$ has two vertices on the anti-diagonal hyperplane $x_i + x_j = 0$ and one vertex strictly on each side ($x_i + x_j = \pm 1$), so $p$ crosses the anti-diagonal symmetry hyperplane $x_i = -x_j$.
2. In $\Lambda_L^+ = [-L, L+1]^4$: if $x_i = x_j$, $p$ crosses the diagonal symmetry hyperplane $x_i = x_j$. If $x_i = 0$ (resp. $x_j = 0$), $p$ spans $[0, 1]$ in coordinate $i$ (resp. $j$) and crosses the bond-reflection symmetry hyperplane $x_i = \tfrac{1}{2}$ (resp. $x_j = \tfrac{1}{2}$). Gauge-fixing the crossing links along $x_i = \tfrac{1}{2}$ to $I$ (an exact gauge transformation on any free box) yields the exact same Gaussian feature kernel $K(X, Y) = e^{3b} \langle \phi_X, \phi_Y \rangle_{L^2(\mathbb{R}^{18})}$ as the diagonal cut.

In each case, deleting the selected crossing factor leaves a positive reflection form, and the shifted Gaussian inner product $\langle \phi_X, \phi_{Y + u/b}\rangle$ with Cauchy–Schwarz yields $\mathbb{E} e^{u \cdot (X_p - Y_p)} \le e^{|u|^2/(2b)}$, giving all $L^q$ bounds. $\square$

### Proof of Theorem 4 (Sharpened Sub-Gaussian 4th Moment)
Let $Z$ be any 1D unit-direction projection of $X - Y \in \mathbb{R}^{18}$, so $\mathbb{E}[e^{tZ}] \le e^{t^2/(2b)}$ for all $t \in \mathbb{R}$. By symmetry of $t \mapsto -t$,
$$
\frac{t^4}{24}\mathbb{E}[Z^4] \le \mathbb{E}[\cosh(tZ) - 1] \le e^{t^2/(2b)} - 1.
$$
Setting $t^2 = 2bs$ with $s = \tfrac{3}{2}$ gives
$$
\mathbb{E}[Z^4] \le \frac{6(e^s - 1)}{s^2 b^2} = \frac{8(e^{3/2} - 1)}{3b^2} < \frac{19}{2b^2},
$$
where the strict inequality $\frac{8}{3}(e^{3/2} - 1) < \frac{19}{2}$ is certified in exact rational arithmetic via the 15-term Taylor upper bound for $e^{3/2}$ in `verify_certificate.py`. Averaging $Z^4$ over the unit sphere $S^{17} \subset \mathbb{R}^{18}$ yields $\frac{3}{18 \cdot 20}\mathbb{E}[D^4] = \mathbb{E}[Z^4]$, hence
$$
\mathbb{E}[D^4] \le \frac{18 \cdot 20}{3} \cdot \frac{19}{2b^2} = \frac{1140}{b^2}.
$$
Using the exact $SU(3)$ spectral identity $0 \le D^2 - |J(U)|^2 = \tfrac{1}{4}\sum_j d_j^4 + \tfrac{1}{12}d_1^2 d_2^2 d_3^2 \le \tfrac{1}{3}D^4$ together with $\mathbb{E}[D^2] = 6(1-\mu)$ and $\mathbb{E}[|J(U)|^2] = \tfrac{8}{b}v$ gives
$$
\frac{4v}{3b} \le 1 - \mu \le \frac{4v}{3b} + \frac{\mathbb{E}[D^4]}{18} \le \frac{4v}{3b} + \frac{190}{3b^2}.
$$
Combining with $0 \le v \le \mu \le 1$, $\mu \ge L_b$, and the 4-link lower bound $v \ge \tfrac{4}{9}\mu^2$ proves Theorem 4. $\square$

---

## 4. Proof of Theorem 1(1): 1-Cochain Haar Variation on $[-1, 1]^4$

Let $Q = [-1, 1]^4$ ($81$ vertices, $216$ edges). Fix a spanning tree $T$ of $Q$ rooted at $0$ (specifically, ordered coordinate paths from $0$ to each $x \in Q$, moving along axis $0$, then $1$, then $2$, then $3$). For each $x \in Q$, let $g_x$ be the ordered product of link variables along the unique path in $T$ from $0$ to $x$ (so $g_0 = I$).

Let $c: E(Q) \to \mathbb{R}$ be any real 1-cochain supported on the $216$ edges of $Q$. Orient each tree edge $e = (x, y) \in T$ away from $0$ ($x$ closer to $0$ than $y$), and each non-tree edge $e = (x, y) \in E(Q) \setminus T$ in the positive coordinate direction. For a fixed generator $B = B_a$, define the vector field $V_c$ on $SU(3)^{E(\Lambda)}$ acting on $E(Q)$ by
$$
V_c U_e = i c_e (g_x^\dagger B g_x) U_e \quad (e = (x, y) \in E(Q)), \qquad V_c U_e = 0 \quad (e \notin E(Q)).
$$

### Lemma 4.1 (Exact Divergence-Free and Flow-Invariance Properties)
1. $\operatorname{div} V_c \equiv 0$ identically on $SU(3)^{E(\Lambda)}$.
2. For every vertex $x \in Q$, $V_c g_x = i \Phi(x) B g_x$ where $\Phi(x)$ is the signed sum of $c_{e'}$ along $\operatorname{path}_T(0 \to x)$; consequently,
   $$
   V_c(g_x^\dagger B g_x) \equiv 0 \qquad \text{identically for every } x \in Q.
   $$

*Proof.* (1) For every $e = (x, y) \in E(Q)$, the path in $T$ from $0$ to $x$ never traverses $e$, so the left-invariant coefficient $g_x^\dagger B g_x$ is independent of $U_e$. Hence the partial Haar divergence with respect to $U_e$ vanishes for every $e$.
(2) We induct on the tree depth of $x$. For $x = 0$, $g_0 = I$ and $V_c g_0 = 0$. If $y$ is a child of $x$ along $e = (x, y) \in T$, then $g_y = g_x U_e$ and
$$
V_c g_y = (V_c g_x) U_e + g_x (V_c U_e) = i\Phi(x) B g_x U_e + g_x (i c_e g_x^\dagger B g_x U_e) = i(\Phi(x) + c_e) B g_y.
$$
Therefore $V_c(g_x^\dagger B g_x) = (-i\Phi(x) g_x^\dagger B) B g_x + g_x^\dagger B (i\Phi(x) B g_x) = 0$. $\square$

### Proof of Theorem 1(1)
Set $D_c = -\sqrt{b}\,V_c S$. Since $\operatorname{div} V_c = 0$, Haar integration by parts gives
$$
\mathbb{E}[D_c^2] = -\mathbb{E}[V_c^2 S] = \sum_{q \text{ touching } E(Q)} (-\mathbb{E}[V_c^2 \operatorname{Re}\operatorname{Tr} U_q]).
$$
The $648$ plaquettes touching $E(Q)$ partition into $216$ interior plaquettes ($q \subset Q$) and $432$ exterior plaquettes ($q \not\subset Q$):
- **Exterior plaquettes ($432$):** Since $Q$ is a coordinate box, every exterior plaquette $q \not\subset Q$ shares **at most one** (and hence exactly one) edge $e = (x, y)$ with $E(Q)$. By Lemma 4.1(2), $V_c(g_x^\dagger B g_x) = 0$, so
  $$
  -V_c^2 \operatorname{Re}\operatorname{Tr} U_q = c_e^2 \operatorname{Re}\operatorname{Tr}(g_x^\dagger B^2 g_x U_q) \le c_e^2 \operatorname{Tr}(B^2) = c_e^2 = (dc)_q^2
  $$
  **pointwise and unconditionally** (using $|\operatorname{Tr}(B^2 W)| \le \|B\|_F \|BW\|_F = \operatorname{Tr}(B^2) = 1$ for every unitary $W$).
- **Interior plaquettes ($216$):** By Lemma 3.1, every $p \subset Q$ satisfies $\|I - U_p\|_{L^q} \le C_q b^{-1/2}$. By sorting any edge $e = (x, y) \in E(Q)$ into the spanning tree $T$ via at most $O(1)$ elementary face swaps inside $Q$, every tree-transported link $\widetilde{U}_{xy} = g_x U_{xy} g_y^\dagger$ satisfies $\|I - \widetilde{U}_{xy}\|_{L^q} \le C'_q b^{-1/2}$. Conjugating $U_q$ to the origin and differentiating twice with Lemma 4.1(2) yields
  $$
  -\mathbb{E}[V_c^2 \operatorname{Re}\operatorname{Tr} U_q] = (dc)_q^2 \operatorname{Tr}(B^2) + O\!\left(b^{-1/2} \Bigl(\sum_{e \in \partial q} |c_e|\Bigr)^2\right) = (dc)_q^2 + O_c(b^{-1/2}).
  $$
Summing over all $648$ plaquettes gives $\mathbb{E}[D_c^2] \le \|dc\|_2^2 + O_c(b^{-1/2})$. Similarly, integration by parts against $\operatorname{Tr}(B F_{p_0})$ gives
$$
\mathbb{E}[D_c \operatorname{Tr}(B F_{p_0})] = \frac{1}{\sqrt{b}}\mathbb{E}[V_c \operatorname{Tr}(B F_{p_0})] = (dc)_{p_0} \operatorname{Tr}(B^2) + O_c(b^{-1/2}) = (dc)_{p_0} + O_c(b^{-1/2}).
$$
Applying Cauchy–Schwarz and averaging over $a = 1, \dots, 8$ gives
$$
v \ge \frac{(dc)_{p_0}^2}{\|dc\|_2^2} - O_c(b^{-1/2}).
$$
Evaluating this exact rational quotient on the explicit 216-entry integer 1-cochain `CERT1_C_INT` in `verify_certificate.py` yields
$$
\frac{(dc)_{p_0}^2}{\|dc\|_2^2} = \frac{7442}{15275} \approx 0.4872013093,
$$
and hence $b(1 - f_L), b(1 - f_L^+) \ge \frac{4}{3} \cdot \frac{7442}{15275} - O(b^{-1/2}) = \frac{29768}{45825} - O(b^{-1/2})$. $\square$

---

## 5. Proof of Theorem 1(2)–(3): 4D Reflection-Positivity and Schwinger–Dyson Dual Certificates

### 5.1. Universal $[0, 1]^4$ Certificate (Theorem 1(3), Both $[-L, L]^4$ and $[-L, L+1]^4$)
Consider the $24$ oriented faces of the central unit 4-cube $[0, 1]^4$, transported to the origin via ordered coordinate paths in $[0, 1]^4$. Both $\Lambda_L$ and $\Lambda_L^+$ are invariant under the coordinate permutation group $S_4$ ($|S_4| = 24$), which partitions all inner products $(F_p, F_q)$ into $18$ nonzero orbits (plus $72$ symmetry-zero pairs).

1. **8 3-cell curl identities:** On each of the $8$ boundary 3-cells of $[0, 1]^4$, linearization via Lemma 3.1 gives $dF = O_{L^2}(b^{-1/2})$, yielding $8$ linearly independent homogeneous equations $A_{01} x = O(b^{-1/2})$ on the $18$ orbit variables $x$.
2. **$15 \times 15$ diagonal reflection Gram matrix $M_{\text{diag}}^{[0,1]^4} \succeq 0$:** Under $\theta = (0 \leftrightarrow 1)$ (first side $x_0 \ge x_1$), $[0, 1]^4$ has $4$ crossing $01$-faces ($X, X_2, X_3, X_{23}$) and $11$ first-side faces. Every crossing face has its base vertex on the fixed plane $x_0 = x_1 = 0$ and is transported to $0$ within $x_0 = x_1 = 0$. The normalized reflection Gram matrix of the $4$ differentiated crossing vectors $W_p$ and $11$ first-side insertions $[A]$ satisfies
   $$
   \langle W_p, W_q \rangle = \delta_{pq}\mu_p - (F_p, F_q), \qquad
   \langle W_p, [A] \rangle = (F_p, A), \qquad
   \langle [A], [D] \rangle = (A, \theta D),
   $$
   so $M_{\text{diag}}^{[0,1]^4}(x) = M_0 + \sum_{k=0}^{17} x_k M_k \succeq -O(b^{-1/2}) I$ (since $1 - \mu_p = O(b^{-1})$).
3. **Exact rational dual certificate (`CERT2_DATA`):** We exhibit $10$ explicit integer vectors $u_r \in \mathbb{Z}^{15}$ with strictly positive rational weights $w_r > 0$ and rational curl multipliers $\lambda \in \mathbb{Q}^8$ satisfying the exact identity
   $$
   \sum_{r=1}^{10} w_r (u_r^T M_k u_r) + (A_{01}^T \lambda)_k = -\delta_{k, v} \qquad (0 \le k \le 17),
   $$
   with $\sum_{r=1}^{10} w_r (u_r^T M_0 u_r) = \tfrac{17}{24}$. Pairing with $x$ yields
   $$
   0 \le \sum_{r=1}^{10} w_r\, u_r^T M_{\text{diag}}^{[0,1]^4}(x) u_r = \frac{17}{24} - v + O(b^{-1/2}),
   $$
   proving $v \le \tfrac{17}{24} + O(b^{-1/2})$ and $b(1-f_L), b(1-f_L^+) \le \tfrac{17}{18} + O(b^{-1/2})$. $\square$

### 5.2. Sharp $[-1, 1]^4$ Certificate on Origin-Centered Free Cubes $[-L, L]^4$ (Theorem 1(2))
Now restrict to $\Lambda_L = [-L, L]^4$ ($L \ge 1$), whose full symmetry group is $B_4$ ($|B_4| = 384$). The $216$ oriented faces of $[-1, 1]^4$ form $3$ face orbits and $93$ nonzero inner-product orbits $x \in \mathbb{R}^{93}$ under $B_4$.

1. **96 3-cell curl identities:** Every 3-cell of $[-1, 1]^4$ satisfies $dF = O_{L^2}(b^{-1/2})$ by Lemma 3.1.
2. **Origin-edge Schwinger–Dyson equations:** For the positive origin edge $e_0 = (0, e_0)$, all $6$ incident plaquettes—$(0; 0j)$ and $(-e_j; 0j)$ for $j \in \{1, 2, 3\}$—lie completely inside $[-1, 1]^4$. By Haar integration by parts for the single-edge variation $V_{e_0}^a U_{e_0} = i B_a U_{e_0}$ (with $g_0 = I$, $\operatorname{div} V_{e_0}^a = 0$), every plaquette $p \subset [-1, 1]^4$ satisfies
   $$
   (F_p, d^* F(e_0)) = D_{p, e_0} + O(b^{-1/2}).
   $$
   Together, the origin-edge Schwinger–Dyson equations and 96 3-cell curls give $54$ linearly independent integer equations $A_{\text{int}} x = b_{\text{int}} + O(b^{-1/2})$.
   *(Remark: Even the single $p = p_0$ equation alone reads $v - s + 4a = 1 + O(b^{-1/2})$, where $-s = (F_{01}(0), R_1 F_{01}(0)) \ge 0$ by site reflection $R_1: x_1 \mapsto -x_1$, immediately strengthening [#6570]'s $v + 2a \le 1$ to $v + 4a \le 1 + O(b^{-1/2})$.)*
3. **$123 \times 123$ diagonal reflection Gram matrix $M_{\text{diag}}(x) \succeq 0$:** Under $\theta = (0 \leftrightarrow 1)$ (first side $x_0 \ge x_1$), $[-1, 1]^4$ contains $18$ crossing $01$-faces ($9$ with $x_0 = x_1 = 0$ and $9$ with $x_0 = x_1 = -1$) and $105$ first-side faces. Crucially, every crossing face with $x_0 = x_1 = -1$ has its top-right vertex $(0, 0, x_2, x_3)$ on the fixed plane $x_0 = x_1 = 0$; rooting its holonomy $X^\dagger Y$ at $(0, 0, x_2, x_3)$ and transporting to $0$ strictly inside the fixed plane $x_0 = x_1 = 0$ places all $18$ crossing vectors $W_p$ and all $105$ first-side insertions $[A]$ in the same normalized reflection space, with $M_{\text{diag}}(x) = M_0 + \sum_{k=0}^{92} x_k M_k^{\text{diag}} \succeq -O(b^{-1/2}) I$.
4. **$126 \times 126$ site reflection Gram matrix $M_{\text{site}}(x) \succeq 0$:** Under site reflection $R_0: x_0 \mapsto -x_0$ (first side $x_0 \ge 0$, fixed hyperplane $x_0 = 0$), $[-1, 1]^4$ has $126$ first-side faces, all transportable to $0$ inside $x_0 \ge 0$. Osterwalder–Seiler site reflection positivity gives
   $$
   M_{\text{site}}(x)_{pq} = (F_p, R_0 F_q) \succeq -O(b^{-1/2}) I,
   $$
   where $R_0 F_q$ reverses orientation on plaquettes extending in direction $0$ and preserves plaquettes lying in $x_0 = 0$.
5. **Exact rational dual certificate (`CERT3_DATA`):** We exhibit $31$ explicit integer vectors $u_r \in \mathbb{Z}^{123}$ with $w_r > 0$, $8$ explicit integer vectors $v_s \in \mathbb{Z}^{126}$ with $z_s > 0$, and $54$ exact rational multipliers $\lambda \in \mathbb{Q}^{54}$ satisfying
   $$
   \sum_{r=1}^{31} w_r (u_r^T M_k^{\text{diag}} u_r) + \sum_{s=1}^{8} z_s (v_s^T M_k^{\text{site}} v_s) + (A_{\text{int}}^T \lambda)_k = -\delta_{k, v} \qquad (0 \le k \le 92),
   $$
   with exact rational objective
   $$
   U_3 := \sum_{r=1}^{31} w_r (u_r^T M_0 u_r) - b_{\text{int}}^T \lambda \approx 0.5288404833 < \frac{52885}{100000}.
   $$
   Pairing with $x$ proves $v \le U_3 + O(b^{-1/2})$ and $b(1 - f_L) \le \frac{4}{3} U_3 + O(b^{-1/2}) < \frac{1763}{2500} + O(b^{-1/2})$. $\square$

---

## 6. Proof of Theorem 2: Periodic $O(M^{-1/2} + b^{-1/10})$ via Second-Difference Cancellation

Work on $\mathbb{T}_M = (\mathbb{Z}/M\mathbb{Z})^4$ ($M \ge 5$) and let $T$ be an even integer with $16(T + 2) \le M$, $\epsilon = b^{-1/2}$. Retain the lazy random-walk kernel $R = I - \mathcal{L}/16$, $p_t = R^t \delta_0$, $G_T = \frac{1}{16}\sum_{t=0}^{T-1} R^t$, and the lifted correlation functions $C(y) = (F_p, F_{12}(y))$, $H(y) = \sum_z p_T(z-y) C(z)$, $K(y) = [dd^* G_T]_{(y,12), p}$ from [#6570, Section 3].

As proved there:
1. $C(y) = K(y) + H(y) + O(T^2 \epsilon)$ for $|y|_\infty \le T/2$, with $K(0) = \tfrac{1}{2}(1 - p_T(0))$, $p_T(0) \le C_0 T^{-2}$, and $|K(\pm n e_1)| \le C_0 n^{-2}$.
2. $H(0) \ge -O(T^2 \epsilon)$ by half-walk positivity.
3. For every odd $n = 2s + 1 \le T/2$, site reflection at $x_1 = -s$ gives $C(-n e_1) \le 0$.

**New step (symmetric second-difference cancellation):** By translation invariance on $\mathbb{T}_M$ (shifting by $-n e_1$, which maps the straight axis-1 transport from $0$ to $+n e_1$ to the straight axis-1 transport from $-n e_1$ to $0$) and symmetry of the inner product,
$$
C(+n e_1) = (F_{12}(0), F_{12}(+n e_1)) = (F_{12}(-n e_1), F_{12}(0)) = C(-n e_1) \le 0.
$$
Therefore, averaging the identity $C(y) = K(y) + H(y) + O(T^2 \epsilon)$ at $y = +n e_1$ and $y = -n e_1$ yields
$$
0 \ge \frac{1}{2}\bigl(C(+n e_1) + C(-n e_1)\bigr) = \frac{1}{2}\bigl(K(+n e_1) + K(-n e_1)\bigr) + \frac{1}{2}\bigl(H(+n e_1) + H(-n e_1)\bigr) + O(T^2 \epsilon),
$$
and hence
$$
H(0) \le \left|H(0) - \frac{1}{2}\bigl(H(+n e_1) + H(-n e_1)\bigr)\right| + C_0 n^{-2} + O(T^2 \epsilon).
$$
Since $|C(z)| \le 1$, the first term is bounded by the $\ell^1$ norm of the discrete second difference of $p_T$:
$$
\Delta_2(T, n) := \sum_{z \in \mathbb{Z}^4} \left|p_T(z) - \frac{1}{2} p_T(z - n e_1) - \frac{1}{2} p_T(z + n e_1)\right|.
$$

### Lemma 6.1 (Elementary Second-Difference Heat-Kernel Bound)
There is an absolute constant $C_2 > 0$ such that for all $T \ge 1$ and $n \ge 1$,
$$
\Delta_2(T, n) \le C_2 \frac{n^2}{T}.
$$

*Proof.* At each step of the lazy walk, choose one of the 4 axes uniformly, then stay with probability $1/2$ or step $\pm 1$ with probability $1/4$ each. Conditional on the number $j \sim \operatorname{Bin}(T, 1/4)$ of first-axis steps, the first-axis displacement has the centered binomial law $q_j(k) = 2^{-2j}\binom{2j}{j+k}$ ($|k| \le j$). For any $j \ge 1$, a direct algebraic check gives
$$
q_j(k) - \frac{1}{2} q_j(k-1) - \frac{1}{2} q_j(k+1) = -\frac{1}{2} q_j(k) \frac{4k^2 - 2j - 2}{(j+k+1)(j-k+1)}.
$$
On $k \ge 0$, the sign changes **at most once** (at $k_* = \lfloor \sqrt{(j+1)/2} \rfloor$), so the $\ell^1$ sum telescopes to $2(q_j(k_*) - q_j(k_*+1)) \le \frac{C}{j+1}$ (indeed $\le \frac{9/8}{j+1}$ for all $j \ge 1$, since $q_j(k_*) - q_j(k_*+1) = q_j(k_*)\frac{2k_* + 1}{j + k_* + 1}$ with $q_j(k_*) \le q_j(0) \le \frac{1}{\sqrt{\pi j}}$ and $k_* \le \sqrt{(j+1)/2}$).

Next, for any $n \ge 1$ and any $f: \mathbb{Z} \to \mathbb{R}$, the exact triangular-kernel telescoping identity
$$
f(k) - \frac{1}{2} f(k-n) - \frac{1}{2} f(k+n) = \sum_{r=-(n-1)}^{n-1} (n - |r|)\left[f(k+r) - \frac{1}{2} f(k+r-1) - \frac{1}{2} f(k+r+1)\right]
$$
has nonnegative weights summing to $\sum_{r=-(n-1)}^{n-1} (n - |r|) = n^2$. By the triangle inequality,
$$
\sum_{k \in \mathbb{Z}} \left|q_j(k) - \frac{1}{2} q_j(k-n) - \frac{1}{2} q_j(k+n)\right| \le n^2 \sum_{k \in \mathbb{Z}} \left|q_j(k) - \frac{1}{2} q_j(k-1) - \frac{1}{2} q_j(k+1)\right| \le \frac{C n^2}{j + 1}.
$$
Averaging over $j \sim \operatorname{Bin}(T, 1/4)$ by splitting at $j < T/8$ (where $\mathbb{P}(j < T/8) \le \frac{\operatorname{Var}(j)}{(T/8)^2} = \frac{12}{T}$ by Chebyshev, and the trivial $\ell^1$ bound is $2$) gives $\Delta_2(T, n) \le C_2 n^2 / T$. $\square$

**Balancing parameters:** Choosing an odd integer $n \asymp T^{1/4}$ (for $T \ge 16$) gives $n^{-2} + n^2/T \asymp T^{-1/2}$, hence
$$
\left|v_{\mathbb{T}_M} - \frac{1}{2}\right| \le C_1\!\left(T^{-1/2} + T^2 b^{-1/2}\right).
$$
Finally, choosing an even integer $T \asymp \min(M/32,\; b^{1/5})$ gives $T^{-1/2} \lesssim M^{-1/2} + b^{-1/10}$ and $T^2 b^{-1/2} \le b^{2/5 - 1/2} = b^{-1/10}$. Substituting into $1 - p_M = \frac{4v}{3b} + O(b^{-2})$ proves Theorem 2. $\square$

---

## 7. Reproducibility and Verification

Run the standalone zero-dependency exact verifier:
```bash
python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c9/verify_certificate.py
```
- Uses only Python 3 standard library (`fractions.Fraction`, `math`, `itertools`).
- Rejects `-O` (exits with code 2).
- Independently constructs the $[-1, 1]^4$ and $[0, 1]^4$ lattices, $B_4$ and $S_4$ orbits, curl and Schwinger–Dyson equations, and reflection Gram matrices from scratch; verifies all three exact rational certificates, the periodic binomial/triangular identities, the finite-$b$ sub-Gaussian 4th moment bound, and 5 explicit negative controls; finishes with `ALL_CHECKS_PASSED` in $< 1\,\text{s}$.

---

## 8. Scope and Open Questions

This is an honest partial result on YM-C9. No fixed-$b$ thermodynamic uniqueness, absence of phase transitions/kinks at exceptional couplings, mass gap, or continuum construction is claimed. What remains open for full YM-C9 is closing the remaining $O(1/b)$ gap between the free-cube central plaquette and the periodic plaquette (and establishing convergence of $f_L$ at each fixed large $b$).