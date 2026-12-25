# Certified Full-Link Poincare Inequalities for 4D SU(2) Wilson Lattice Gauge Theory through |beta_W| <= 0.715

## 1. Setup, Normalization, and Main Theorem

Let $\Lambda = \prod_{\mu=1}^4 (\mathbb{Z} / L_\mu \mathbb{Z})$ be any four-dimensional periodic rectangular torus with **even** side lengths $L_\mu \ge 4$ ($\mu = 1, 2, 3, 4$). Let $E$ be its set of unoriented nearest-neighbor links and $P$ its set of unoriented elementary plaquettes. Each link $e \in E$ carries a spin $U_e \in SU(2)$.

We identify $SU(2)$ with the unit sphere $S^3 \subset \mathbb{R}^4$ via
$$U = x_0 I + i(x_1 \sigma_1 + x_2 \sigma_2 + x_3 \sigma_3), \qquad x = (x_0, x_1, x_2, x_3) \in S^3,$$
where $\sigma_1, \sigma_2, \sigma_3$ are the Pauli matrices. For tangent vectors $X = dU, Y = dV \in T_U SU(2)$, the unnormalized Hilbert-Schmidt inner product satisfies
$$g_{\mathrm{HS}}(X, Y) = \operatorname{Re}\operatorname{Tr}(X^* Y) = 2\,(dx \cdot dy) = 2\,g_{\mathrm{round}}(X, Y),$$
where $g_{\mathrm{round}}$ is the standard round metric of sectional curvature $+1$ (and Ricci curvature $\operatorname{Ric} = 2$) on $S^3$. Consequently, for any smooth real-valued function $f$ on $SU(2)^E$ and any link $e \in E$,
$$|\nabla_e^{\mathrm{HS}} f|^2 = \frac{1}{2}\,|\nabla_e^{\mathrm{round}} f|^2.$$

For an arbitrary real plaquette coupling array $a = (a_p)_{p \in P}$ with $|a_p| \le a$, define the Wilson lattice gauge measure on $SU(2)^E$ by
$$d\mu_a(U) = \frac{1}{Z_a}\exp\!\left(S_a(U)\right) d\sigma(U), \qquad S_a(U) = \sum_{p \in P} \frac{a_p}{2}\,\operatorname{Re}\operatorname{Tr}(U_p),$$
where $d\sigma$ is normalized product Haar measure and $U_p$ is the ordered product of the four link variables around plaquette $p$. In the constant-coupling convention of YM-C1, $S = 2\beta \sum_p \operatorname{Re}\operatorname{Tr}(U_p)$ corresponds to $a_p \equiv \beta_W = 4\beta$, so $|a_p| \le a$ covers all $\beta \in [-a/4, a/4]$ (and arbitrary inhomogeneous signed couplings of magnitude $\le a$).

**Theorem 1 (Uniform Full-Link Poincare Inequality through $|\beta_W| \le 143/200 = 0.715$).**
*For every row $(a, C, L_{\min})$ in Table 1 below, every 4D periodic rectangular torus $\Lambda$ with even side lengths $L_\mu \ge L_{\min}$, every signed plaquette coupling array $(a_p)_{p \in P}$ with $|a_p| \le a$, and every smooth function $f : SU(2)^E \to \mathbb{R}$,*
$$\operatorname{Var}_{\mu_a}(f) \le C \sum_{e \in E} \mu_a\!\left(|\nabla_e^{\mathrm{HS}} f|^2\right).$$

| Cap $a$ ($|\beta_W| \le a$) | $\beta = a/4$ | Min even side $L_{\min}$ | Certified $C$ | Fiber $(v, y)$ | Marginal $t$ | Prior #6106 $C$ |
|---|---:|---:|---:|---|---:|---:|
| $1/2 = 0.500$ | $0.12500$ | $4$ | $22/5 = 4.4$ | $(0.137, 0.714)$ | $0.1243$ | $9/2 = 4.5$ |
| $3/5 = 0.600$ | $0.15000$ | $4$ | $9$ | $(0.218, 0.847)$ | $0.1492$ | $10$ |
| $7/10 = 0.700$ | $0.17500$ | $4$ | $130$ | $(0.307, 0.980)$ | $0.1760$ | $250$ |
| $0.705$ | $0.17625$ | $4$ | $245$ | $(0.311, 0.9865)$ | $0.1775$ | $900$ |
| $1/\sqrt{2} \approx 0.7071$ | $0.17678$ | $4$ | $350$ | $(0.313, 0.9893)$ | $0.1781$ | $2500$ |
| **$0.710$** | **$0.17750$** | **$4$** | **$770$** | $(0.315, 0.9932)$ | $0.1791$ | *not reached* |
| **$0.712$** | **$0.17800$** | **$4$** | **$1800$** | $(0.317, 0.9959)$ | $0.1797$ | *not reached* |
| **$0.714$** | **$0.17850$** | **$4$** | **$11000$** | $(0.3185, 0.9985)$ | $0.1804$ | *not reached* |
| **$143/200 = 0.715$** | **$0.17875$** | **$4$** | **$150000$** | $(0.3185, 0.9997)$ | $0.1807$ | *not reached* |
| **$143/200 = 0.715$** | **$0.17875$** | **$6$** | **$5600$** | $(0.3185, 0.9997)$ | $0.1792$ | *not reached* |

In particular, setting $a_p \equiv \beta_W = 4\beta$ covers the full YM-C1 target range $\beta \in [0, 1/8]$ with uniform constant $C = 22/5 = 4.4$, tightens the constant at the prior frontier $a = 1/\sqrt{2}$ by more than a factor of $7$ ($350$ vs. $2500$), and extends the certified isotropic mixing range to $|\beta_W| \le 143/200 = 0.715$ on all even 4D tori $L_\mu \ge 4$ (with $C = 5600$ on $L_\mu \ge 6$).

All numerical inequalities in the proof are verified in exact rational arithmetic by the standalone, zero-dependency script `verify_certificate.py` (`python3 -I -B verify_certificate.py`).

---

## 2. Bipartite Fiber-Base Decomposition

Following [Zhang, #4230 Sec. 2] and [Titov, #6106 Sec. 1], partition the four coordinate axes into two pairs $G_0 = \{1, 2\}$ and $G_1 = \{3, 4\}$. Because every period $L_\mu$ is even, each site $x \in \Lambda$ has well-defined group parities
$$p_0(x) = x_1 + x_2 \pmod 2, \qquad p_1(x) = x_3 + x_4 \pmod 2.$$
At each site $x$, select one outgoing link in $G_0$ (along axis $1$ if $p_1(x) = 0$, axis $2$ if $p_1(x) = 1$) and one outgoing link in $G_1$ (along axis $3$ if $p_0(x) = 0$, axis $4$ if $p_0(x) = 1$). Let $F \subset E$ be the set of selected (*fiber*) links and $B = E \setminus F$ the complementary (*base*) links.

This splitting has three exact combinatorial properties:
1. Every plaquette $p \in P$ contains **two** links in $F$ and **two** links in $B$. Conditioned on the base configuration $Y = (U_e)_{e \in B}$, the action $S_a$ is a nearest-neighbor bilinear $O(4)$ spin model on the $6$-regular bipartite graph $G = (F, P)$ whose vertices are fiber links and whose edges are plaquettes:
   $$S_a(X, Y) = \sum_{i \sim j} a_{ij} \, \langle x_i, O_{ij}(Y) x_j \rangle,$$
   where $O_{ij}(Y) \in O(4)$ is an orthogonal matrix determined by the two base links of plaquette $p = (i, j)$, and $|a_{ij}| \le a$.
2. Because $L_\mu$ is even, $G$ is bipartite into two color classes $F = F_0 \sqcup F_1$, so conditioned on $Y$ and one color class $z$, the spins in the other color class are conditionally independent tilted $S^3$ variables.
3. Shifting the axis-selection rule by one unit in each group swaps $F$ and $B$ while preserving the measure $\mu_a$ and the uniform coupling cap $|a_p| \le a$.

---

## 3. Single-Spin Bessel Ratios and Anisotropic Weighted-Ball Estimate

For $d \in \{4, 6, 8\}$ and $r \ge 0$, let $\nu_h$ be the tilted measure on $S^3$ with density $\propto e^{h \cdot x}$ ($|h| = r$) and $\bar\nu_h$ the corresponding tilted measure on the unit $4$-ball $B^4$ with density $\propto e^{h \cdot x}$. Define
$$m_4(r) = \frac{I_2(r)}{I_1(r)}, \qquad q_4(r) = \frac{m_4(r)}{r} = \frac{I_2(r)}{r I_1(r)}, \qquad q_6(r) = \frac{I_3(r)}{r I_2(r)}, \qquad q_8(r) = \frac{I_4(r)}{r I_3(r)}.$$
Writing $X = r^2$, each $q_d(\sqrt{X})$ is smooth and strictly decreasing on $[0, \infty)$ with $q_d(0) = 1/d$, satisfying the exact Bessel recurrence
$$\frac{1}{q_d(\sqrt{X})} = d + X\,q_{d+2}(\sqrt{X}), \qquad d \in \{4, 6, 8, \dots\}.$$
Truncating this continued fraction at depth $6$ gives exact, alternating rational lower and upper envelopes $q_d^{\mathrm{lo}}(X) \le q_d(\sqrt{X}) \le q_d^{\mathrm{hi}}(X)$ for all $X \ge 0$.

Let $T(h) := \operatorname{Cov}_{\nu_h}(x)$ be the $4 \times 4$ covariance matrix of $x \sim \nu_h$. By $SO(3)$ symmetry around $\hat h = h/r$:
$$T(h) = q_4(r)\,I_4 - r^2 q_4(r)\big(q_4(r) - q_6(r)\big)\,\hat h \hat h^\top,$$
with transverse eigenvalue $q_4(r)$ (multiplicity $3$) and longitudinal eigenvalue
$$m_4'(r) = q_4(r)\,\eta(r), \qquad \eta(r) := 1 - r^2\big(q_4(r) - q_6(r)\big).$$

### Lemma 3.1 (Anisotropic Weighted-Ball Derivative Bound)
*For every $h \in \mathbb{R}^4$ with $|h| = r$, every vector $v = (v_1, v_\perp) \in \mathbb{R}\hat h \oplus \hat h^\perp$, and every smooth extension $f : B^4 \to \mathbb{R}$,*
$$\big|D_v \nu_h(f)\big|^2 \le q_4(r)^2 \Big[|v_\perp|^2 + v_1^2\,V_{\mathrm{long}}(r)\Big]\,\bar\nu_h\!\left(|\nabla^{\mathbb{R}^4} f|^2\right),$$
*where the longitudinal factor satisfies the singularity-free bound*
$$V_{\mathrm{long}}(r) \le \eta(r) - \frac{3}{25}\,r^2 q_4(r)\,\eta(r)^2.$$

**Proof.** In [Zhang, #4230 Sec. 3, Proposition `prop:flow`], the radial-transport field $V^{(v)}$ on $B^4$ satisfies $D_v \nu_h(f) = q_4(r)\,\bar\nu_h(V^{(v)} \cdot \nabla f)$ with
$$\bar\nu_h(|V^{(v)}|^2) = |v_\perp|^2 + v_1^2\,V_{\mathrm{long}}(r), \qquad V_{\mathrm{long}}(r) = \frac{\langle u^2 \rangle + \langle u \rangle}{2} - \frac{D}{10},$$
where $s = 1 - |x|^2$, $t = x \cdot \hat h$, $0 \le u \le 1$ with $\langle u \rangle = m_4'(r)/q_4(r) = \eta(r)$, and [Zhang, #4230 eq. `(eq:square)`] gives $D + 2r\langle t u^2 \rangle \ge (2 b r - 5 b^2)\langle s u^2 \rangle$ for any $b \in \mathbb{R}$. Setting $b = 2r/5$ yields $D + 2r\langle t u^2 \rangle \ge \frac{6}{25}r^2 \langle s u^2 \rangle$. Combining with $\langle u^2 \rangle \le \langle u \rangle = \eta(r)$ and the Cauchy-Schwarz inequality $\langle s u^2 \rangle \ge \langle u \rangle^2 / \langle s^{-1} \rangle = 3 q_4(r) \eta(r)^2$ (since $\langle s^{-1} \rangle = 1/(3 q_4(r))$ by the beta integral on $B^4$) gives
$$V_{\mathrm{long}}(r) \le \eta(r) - \frac{3}{25}\,r^2 q_4(r)\,\eta(r)^2. \qquad \square$$

Defining the analytic, singularity-free anisotropic coefficient
$$\widetilde{\psi}(X) := 16\,q_4(\sqrt{X})^2\left[q_4(\sqrt{X}) - q_6(\sqrt{X}) + \frac{3}{25}\,q_4(\sqrt{X})\,\eta(\sqrt{X})^2\right],$$
we obtain for every unit vector $v \in S^3$ and every field $h \in \mathbb{R}^4$ ($X = |h|^2$):
$$16\,q_4(|h|)^2\Big(|v_\perp|^2 + v_1^2 V_{\mathrm{long}}(|h|)\Big) \le 16\,q_4(|h|)^2 - \widetilde{\psi}(|h|^2)\,(v \cdot h)^2.$$
On $[0, 19]$, exact rational interval arithmetic (`verify_certificate.py`, 1900 subintervals) certifies the affine lower bound
$$\widetilde{\psi}(X) \ge c_0 - c_1 X, \qquad c_0 = \frac{804}{10000}, \quad c_1 = \frac{61}{10000}, \qquad \forall X \in [0, 19].$$

---

## 4. Anisotropic Vector-Path Two-Moment Fiber Contraction

Fix a base configuration $Y$ and write $s := a^2 \le 19/36$ (so every site field satisfies $|h_i|^2 \le 36 s \le 19$). Let $T$ be the bipartite block-refresh operator on the fiber measure $\nu_Y$.

### 4.1 Vector-Tracked Derivative Iteration
For a smooth function $f$ on $(S^3)^F$ and an output site $i$, let $\Pi_i(z)$ replace site $i$ by the tilted $4$-ball $\bar\nu_{h_i(z)}$ and keep all other output sites on their tilted spheres $\nu_{h_k(z)}$. Differentiating $Tf(z)$ in direction $v \in S^3$ at a neighbor $j \sim i$ and applying Lemma 3.1 gives
$$\big|D_{j, v}(Tf)(z)\big|^2 \le \sum_{i \sim j} a_{ij}^2\,\widetilde{Q}_i(z, v)^2\,\Pi_i(z)\!\left(|\nabla_i^{\mathbb{R}^4} f|^2\right),$$
where $\widetilde{Q}_i(z, v)^2 := 16\,q_4(|h_i(z)|)^2 - \widetilde{\psi}(|h_i(z)|^2)\,(v' \cdot h_i(z))^2$ with $v' = O_{ij}(Y) v \in S^3$. Along any deterministic path $i_0 \sim i_1 \sim \dots \sim i_n$, the unit vector $e_l \in S^3$ entering site $i_l$ is chosen as the normalized transport vector $V^{(v_l)}(x_{i_{l-1}}) / |V^{(v_l)}(x_{i_{l-1}})|$: it depends **only** on $(z_{l-1}, x_{i_{l-1}})$ and is independent of the other $5$ spins of the input color class adjacent to $i_l$. Thus the exact two-moment weighted-path induction of [Titov, #6106 Secs. 3-4] applies with $Q_i(z)^2$ replaced by $\widetilde{Q}_i(z, v)^2$.

### 4.2 Exact Tilted-Ball Variance, Oblique Moments, and Case Split
Fix a site $i$ with $6$ neighbors $j \in N(i)$, of which $\ell \in N(i)$ is the ball site ($Z_\ell \sim \bar\nu_{h_\ell}$) and the other $5$ sites are independent tilted spheres ($Z_j \sim \nu_{h_j}$). Set $M := \sum_j \mathbb{E}[a_{ij} O_{ij} Z_j]$, $X := |h_i|^2$, $Y := (v' \cdot h_i)^2$, $V := \sum_j a_{ij}^2 \operatorname{tr} T_j$, and $U := \mathbb{E}[X] = |M|^2 + V$.

We establish five exact sharpenings (all verified in `verify_certificate.py`):
1. **Isotropic curvature $k_{\mathrm{iso}} = 51/50$:** Certified without singularity on $[0, 19]$ via $8(k_{\mathrm{iso}} - 1) + 12 q_6 - 16 q_8 + (k_{\mathrm{iso}} - 1) X q_6 > 0$ (improving #6106's $17/16$).
2. **Exact tilted-ball radial variance:** $\operatorname{Var}_{\bar\nu_h}(|Z_\ell|^2) = 4 q_6(|h|)(2 q_8(|h|) - q_6(|h|)) \le 1/17$ on $[0, 19]$ (improving #6106's $1/4$). Combined with $4\sum_{j<l}\operatorname{tr}(T_j T_l) \le \frac{8}{3} s V_5$, this tightens $\operatorname{Var}(X) \le s(4 U + \frac{16}{3} s - \frac{7}{3} V)$.
3. **Pointwise ball-site response bound:** $16 q_4(\sqrt{X})^2 m_4(\sqrt{X})^2 = 16 X q_4(\sqrt{X})^4 \le 191/1000$ on $[0, 19]$.
4. **Oblique third and fourth single-spin moments:** In $\mathbb{E}[\widetilde{\psi}(X) Y] \ge c_0 \mathbb{E}[Y] - c_1 \mathbb{E}[X Y]$, the third-order oblique cumulant (Term 5) is certified $\le 17/40$ via exact rational Bernstein positivity on $[0, 19]$, and the fourth-order oblique cumulant (Term 6) is certified $\le 6/5$ via exact endpoint convexity.
5. **Case split at $|M|^2 = M_{\mathrm{cut}} s$ ($M_{\mathrm{cut}} = 3/2$):**
   - For $|M|^2 \ge M_{\mathrm{cut}} s$: drop $\widetilde{\psi}(X) Y \ge 0$ and certify on $64$ subintervals of $V/s \in [5/2, 17/3]$ (via a $16$-step exact Riemann lower bound on $\partial_U \mathrm{iso}(U, V)$) that $\mathrm{iso}(V + M_{\mathrm{cut}} s, V) - \mathrm{iso}(V, V)$ strictly exceeds the maximum anisotropic bonus.
   - For $|M|^2 < M_{\mathrm{cut}} s$: use $|M| < \frac{49}{40}\sqrt{s}$ and verify both strict monotonicity in $|M|^2 \in [0, M_{\mathrm{cut}} s]$ and positivity of the $a_0^2$ coefficient, reducing the worst case to $|M|^2 = 0$.

Summing the contracted series yields the uniform fiber Poincare inequality in the round metric:
$$\operatorname{Var}_{\nu_Y}(f) \le C_F \sum_{e \in F} \nu_Y\!\left(|\nabla_e^{\mathrm{round}} f|^2\right), \qquad C_F = \frac{1}{3(1 - y)}.$$

---

## 5. Sharper Marginal Cluster Expansion and Length-18 Walk Counts

For $Z(Y) = \int e^{S_a(X, Y)} d\sigma_F(X)$, we sharpen [Zhang, #4230 Sec. 5] and [Titov, #6106 Sec. 5] in three exact ways.

### Lemma 5.1 (Laguerre/Bessel Auxiliary Color Bound $p_{\max} < 109/200$)
*In the auxiliary $N$-color polymer expansion of [Zhang, #4230 eq. `(eq:lag)`], where $\prod_{j=1}^N (1 + p_{j, N} z) = \sum_{k=0}^N \binom{N}{k} \frac{(2z/N)^k}{(k+1)!}$, there exists $N_0$ such that for all $N \ge N_0$, $\max_{1 \le j \le N} p_{j, N} < 109/200 = 0.545$. Consequently, conditional on color distinctness within a polymer of $k \ge 1$ visits at a vertex, the probability that a specified visit receives any given color is at most $\max(\max_j p_{j, N}, 1/2) < 109/200$ for all $N \ge N_0$.*

**Proof.** Let $Q_N(x) := \sum_{k=0}^N \binom{N}{k} \frac{(-2x/N)^k}{(k+1)!}$, whose roots are $r_{j, N} = 1/p_{j, N} > 0$. As $N \to \infty$, $Q_N(x)$ converges uniformly on compact intervals to $Q_\infty(x) = \sum_{k=0}^\infty \frac{(-2x)^k}{k!(k+1)!} = J_1(2\sqrt{2x})/\sqrt{2x}$. At $x_0 = 200/109$, exact rational alternating-series bounds (`verify_bessel_pmax`) certify $Q_\infty'(x) < 0$ on $[0, x_0]$ and $Q_\infty(x_0) > S_9(x_0) > 8.427 \times 10^{-5} > 0$. Hence $Q_N(x) > 0$ on $[0, x_0]$ for all $N \ge N_0$, giving $p_{j, N} = 1/r_{j, N} < 1/x_0 = 109/200$. For $k \ge 2$ visits, exchangeability gives $1/k \le 1/2 < 109/200$. Since the formal logarithm coefficients converge as $N \to \infty$ at each fixed degree, the bound passes verbatim to the polymer expansion. $\square$

### Lemma 5.2 (Vertex/Edge-Separated Rooted-Tree Constant $K_{\mathrm{eff}}$)
*Let $R_0 := \frac{a}{4 m_4(a)} = \frac{1}{4 q_4(a)}$. Whenever $(2 R_0 / 3)^2 < 1/2$ and $1 + (2 R_0/3)^2 - 2 p_{\max} > 0$, the rooted-tree expansion holds with effective kernel constant*
$$K_{\mathrm{eff}} := \frac{p_{\max} + 1 + (2 R_0 / 3)^2}{3} \qquad \left(p_{\max} = \frac{109}{200}\right).$$

**Proof.** For two loops $\omega, \eta$, let $M(\omega, \eta)$ count common vertex-slot pairs and $M_{\mathrm{edge}}(\omega, \eta)$ count common undirected-edge-slot pairs. The combined external + internal tree-edge weight is at most $p_{\max} M(\omega, \eta)$ when $M_{\mathrm{edge}} = 0$, and at most $1 + (2 R_0/3)^2$ when $M_{\mathrm{edge}} \ge 1$. Since sharing an edge implies sharing both endpoints ($M \ge 2$),
$$E_{\mathrm{tot}}(\omega, \eta) \le p_{\max} M(\omega, \eta) + \big(1 + (2 R_0/3)^2 - 2 p_{\max}\big) M_{\mathrm{edge}}(\omega, \eta).$$
Each fiber vertex has $6$ outgoing darts while each undirected fiber edge has $2$ directed darts ($e^+, e^-$), so summing over $\eta$ at a fixed slot gives at most $(p_{\max} + \frac{1}{3}(1 + (2 R_0/3)^2 - 2 p_{\max})) A_{\max} = K_{\mathrm{eff}} A_{\max}$. $\square$

### 5.3 Dart-Weighted Sums and Exact $\mathbb{Z}^4$-Cover Walks to Length $m = 18$
Every fiber vertex has $2$ parallel and $4$ crossing outgoing darts; every base link labels $6$ plaquettes consisting of $2$ parallel and $4$ crossing fiber edges ($4$ parallel and $8$ crossing directed darts). Both therefore have the exact $1:2$ parallel-to-crossing weight:
$$P_{\mathrm{avg}}(t) = \sum_{l=4, 6, \dots, 18} \big(4\,d_l^{\mathrm{par}} + 8\,d_l^{\mathrm{cross}}\big)\,t^l,$$
while $P_{\max}(t) = 12\sum_{l=4,6,\dots,18} \max(d_l^{\mathrm{par}}, d_l^{\mathrm{cross}}) t^l$ is used inside $\exp(K_{\mathrm{eff}} A_{\max})$ and $(1 - K_{\mathrm{eff}} B_{\max})^{-1}$. Propagating the exact integer non-backtracking walk recurrence on the $\mathbb{Z}^4$-cover to $m = 18$ (cross-checking $l = 4 \dots 16$ verbatim against #6106) gives:
- $L_\mu \ge 4$: $d_{18}^{\mathrm{par}} = 2{,}525{,}306{,}664$, $d_{18}^{\mathrm{cross}} = 2{,}527{,}229{,}592$, $M_{18} = 2{,}554{,}690{,}993$;
- $L_\mu \ge 6$: $d_{18}^{\mathrm{par}} = 820{,}121{,}553$, $d_{18}^{\mathrm{cross}} = 848{,}550{,}656$, $M_{18} = 931{,}311{,}304$.

Whenever $c e^{K_{\mathrm{eff}} A_{\max}} \le t < 1/5$ and $K_{\mathrm{eff}} B_{\max} < 1$, the single-base-link oscillation of $\log Z$ is at most $4 A_{\mathrm{avg}}$, the base Hessian norm is at most $H := 4 B_{\mathrm{avg}} / (1 - K_{\mathrm{eff}} B_{\max})$, and the integrated Bochner identity on $S^3$ gives base spectral gap at least
$$G := 2 + e^{-4 A_{\mathrm{avg}}} - H > 0.$$

---

## 6. Complementary Splitting and Conversion to Hilbert-Schmidt Metric

Along any unit-speed base geodesic, $\operatorname{Var}_{\nu_Y}(S') = (\log Z)'' - \nu_Y(S'') \le H + 12 a m_4(6a) = H + 72 s q_4(\sqrt{36 s}) =: J$. Writing $E_F, E_B$ for the mean round-metric Dirichlet energies on $F$ and $B$,
$$\operatorname{Var}_{\mu_a}(f) \le C_F E_F + G^{-1}\!\left(\sqrt{E_B} + \sqrt{J C_F E_F}\right)^2.$$
Swapping $F \leftrightarrow B$, averaging the two inequalities, and applying $2\sqrt{E_F E_B} \le E_F + E_B$ gives
$$\operatorname{Var}_{\mu_a}(f) \le \frac{1}{2}\!\left[C_F + \frac{(1 + \sqrt{J C_F})^2}{G}\right](E_F + E_B).$$
Since $g_{\mathrm{HS}} = 2 g_{\mathrm{round}}$, we have $E_F + E_B = 2\sum_{e \in E} \mu_a(|\nabla_e^{\mathrm{HS}} f|^2)$. The factors of $1/2$ and $2$ cancel identically, yielding Theorem 1 whenever $C \ge C_F + (1 + \sqrt{J C_F})^2 / G$, certified in exact rational arithmetic via $(C - C_F)G - 1 - J C_F > 0$ and $((C - C_F)G - 1 - J C_F)^2 > 4 J C_F$. $\blacksquare$
