# YM-B18: Quantitative String-Tension Bounds, Wilson-vs-Villain Comparisons, Saddle-Point Bottleneck Diagnosis, and All-Coupling Non-Submodularity for 3D $U(1)$ Wilson Lattice Gauge Theory

**Block:** Physics Commons PC-141 **YM-B18** (*3D $U(1)$ Wilson-action confinement at every coupling*)  
**Prior baseline:** Issue `#4338` (independent Lean 4.35.0-rc3 + `nanoda` kernel check of T. S. Tomar's existential `U1.Main.thm_1_2 : U1.AreaLaw`, commit `9f8ec8a`) and Tomar (arXiv:2611.38488v1 / Zenodo v4 `doi:10.5281/zenodo.23749879`).  
**Verification:** Every numerical, rational, series, and interval claim below is independently verified over exact rationals (`fractions.Fraction`, zero floats, zero `math.*` calls, 8/8 negative controls) by `verify_certificate.py`.

---

## 1. Setup and Notation

Let $\Lambda \subset \mathbb{Z}^3$ be a finite rectangular box with free boundary conditions (bond set $E(\Lambda)$, plaquette set $P(\Lambda)$, cube set $C_3(\Lambda)$). At inverse coupling $b > 0$, the 3D $U(1)$ Wilson lattice gauge measure on $(\mathbb{R}/2\pi\mathbb{Z})^{E(\Lambda)}$ is
$$d\mu_{\Lambda, b}^W(\theta) = \frac{1}{Z_\Lambda(b)} \prod_{p \in P(\Lambda)} e^{b\cos\theta_p} \prod_{e \in E(\Lambda)} \frac{d\theta_e}{2\pi}, \qquad \theta_p = \sum_{e \in \partial p} [p:e]\,\theta_e.$$
For a coordinate rectangle $C_{R,T} = \partial \Xi \subset \Lambda$ of integer side lengths $R, T \ge 1$ bounding a flat rectangle $\Xi$ of $RT$ plaquettes, the Wilson loop expectation is $\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, b}$. The modified Bessel functions of the first kind are
$$I_n(b) = \sum_{j=0}^{\infty} \frac{(b/2)^{|n|+2j}}{j!\,(|n|+j)!} > 0 \qquad (n \in \mathbb{Z},\; b > 0),$$
with normalized Fourier (character) coefficients and total nonzero character weight
$$u_n(b) := \frac{I_{|n|}(b)}{I_0(b)} \in (0, 1) \quad (n \neq 0), \qquad S(b) := \sum_{n \in \mathbb{Z} \setminus \{0\}} u_n(b) = \frac{e^b}{I_0(b)} - 1.$$

By the Jacobi–Anger expansion $e^{b\cos\theta} = \sum_{n \in \mathbb{Z}} I_n(b) e^{in\theta}$ and termwise Haar integration over $E(\Lambda)$, every link integral enforces the 2-chain boundary constraint $\partial n = 0$ (denominator) or $\partial n = C_{R,T}$ (numerator):
$$\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, b} = \frac{\sum_{n \in C_2(\Lambda; \mathbb{Z}),\, \partial n = C_{R,T}} w_b(n)}{\sum_{m \in C_2(\Lambda; \mathbb{Z}),\, \partial m = 0} w_b(m)}, \qquad w_b(n) := \prod_{p \in \operatorname{supp}(n)} u_{n_p}(b) > 0. \tag{1}$$
Because $U(1)$ is abelian and $I_n(b) > 0$ for all $n \in \mathbb{Z}$ and $b > 0$, every term in (1) is strictly positive.

---

## 2. Theorem 1: Non-Asymptotic Strong-Coupling Area Law ($c = 0$, $R_1 = 1$, Uniform in Free Finite Boxes)

**Theorem 1.** *Set $\alpha_9 := \frac{9^9}{8^8} = \frac{387420489}{16777216} \approx 23.09206$ and $z_c := \alpha_9^{-1} = \frac{8^8}{9^9} \approx 0.043305$. For every $b > 0$ such that $S(b) < z_c$ (in particular, for every $0 < b \le b_{\mathrm{sc}} := \frac{424}{10000}$), every coordinate rectangle $C_{R,T}$ with $R, T \ge 1$, and every free finite box $\Lambda \subset \mathbb{Z}^3$ containing $C_{R,T}$:*
$$\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, b} \le \frac{729}{1024}\,\big(\alpha_9 S(b)\big)^{RT} < \exp\!\big(-\sigma_{\mathrm{sc}}(b)\, RT\big), \qquad \sigma_{\mathrm{sc}}(b) := -\ln\big(\alpha_9 S(b)\big) > 0.$$
*Hence the YM-B18 area law holds with **zero perimeter constant** ($c = 0$) and **minimal threshold scale** ($R_1(b) = 1$), uniformly in $\Lambda$. Moreover, $z_c = 8^8/9^9$ exceeds the standard degree-$12$ Kotecký–Preiss cluster threshold $1/(13e)$ by more than $53\%$ and the naive degree-$12$ Fuss–Catalan threshold $11^{11}/12^{12}$ by more than $35\%$.*

### Proof

**Step 1 (Connected-2-chain dominance).** Let $G_P(\mathbb{Z}^3)$ be the plaquette-edge adjacency graph (two plaquettes are adjacent iff they share a lattice bond). For any $n \in C_2(\Lambda; \mathbb{Z})$ with $\partial n = C_{R,T}$, decompose $\operatorname{supp}(n)$ into connected components in $G_P(\Lambda)$ and write $n = \sum_i n^{(i)}$. Distinct components share no bonds, so the 1-cycles $\partial n^{(i)}$ have pairwise disjoint bond supports and sum to $C_{R,T}$. Because $C_{R,T}$ is a connected simple closed curve with coefficients $\pm 1$, no nonempty proper subset of $E(C_{R,T})$ supports a nonzero 1-cycle. Thus exactly one component $n_C$ satisfies $\partial n_C = C_{R,T}$, while the remainder $n_{\mathrm{vac}} := n - n_C$ satisfies $\partial n_{\mathrm{vac}} = 0$ and $\operatorname{supp}(n_{\mathrm{vac}}) \cap \operatorname{supp}(n_C) = \emptyset$. Factoring $w_b(n) = w_b(n_C) w_b(n_{\mathrm{vac}})$ and using positivity $w_b(m) > 0$ to drop the disjointness constraint in the sum over $n_{\mathrm{vac}}$:
$$\sum_{\partial n = C_{R,T}} w_b(n) \le \left(\sum_{\substack{n_C \text{ edge-conn.} \\ \partial n_C = C_{R,T}}} w_b(n_C)\right)\left(\sum_{\partial m = 0} w_b(m)\right).$$
Dividing by $\sum_{\partial m = 0} w_b(m) > 0$ gives, uniformly in $\Lambda$:
$$\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, b} \le \sum_{\substack{n_C \text{ edge-conn. in } \mathbb{Z}^3 \\ \partial n_C = C_{R,T}}} \prod_{p \in \operatorname{supp}(n_C)} u_{n_p}(b). \tag{2}$$

**Step 2 (Exact minimal-area bound).** Let $\pi : \mathbb{Z}^3 \to \mathbb{Z}^2$ be the orthogonal projection onto the coordinate plane of $C_{R,T}$. The induced cellular chain map $\pi_* : C_*(\mathbb{Z}^3; \mathbb{Z}) \to C_*(\mathbb{Z}^2; \mathbb{Z})$ commutes with $\partial$, so $\partial(\pi_* n_C) = \pi_*(\partial n_C) = C_{R,T} = \partial \Xi$. Since $\pi_* n_C - \Xi$ is a finitely supported 2-cycle in $\mathbb{Z}^2$ and $H_2^{\mathrm{fin}}(\mathbb{Z}^2; \mathbb{Z}) = 0$, we have $\pi_* n_C = \Xi$. Hence every plaquette $p_0 \in \Xi$ has at least one preimage $p \in \operatorname{supp}(n_C)$ parallel to $\Xi$; these $RT$ plaquettes are pairwise distinct, so $|\operatorname{supp}(n_C)| \ge RT$.

**Step 3 ($K_4$-clique BFS lattice-animal bound).** Fix a boundary bond $e_0 \in E(C_{R,T})$. Because $\partial n_C = C_{R,T}$, the connected support $A = \operatorname{supp}(n_C)$ contains at least one of the $4$ plaquettes in $\mathbb{Z}^3$ incident to $e_0$. Fix such a root $p_0 \in A$ and run a deterministic breadth-first search (BFS) on $G_P[A]$ starting at $p_0$. In $G_P(\mathbb{Z}^3)$, the neighborhood of any plaquette $p$ is the disjoint union of four $K_4$-cliques (one per bond of $p$, each containing $3$ other plaquettes), giving degree $12$. At the root $p_0$, BFS tests all $12$ neighbors. Every subsequent vertex $p \in A$ popped from the queue was discovered from its parent $p_{\mathrm{par}}$ across a shared bond $e$; because $p_{\mathrm{par}}$ already queried all $3$ other plaquettes on $e$ (and enqueued whichever belonged to $A$), none of those $3$ plaquettes can be newly discovered from $p$. Thus each non-root vertex $p$ has at most $3 \times 3 = 9$ candidate new neighbors.

Consequently, the BFS tree injects into the set of rooted ordered trees in which the root has $12$ labeled child slots and every non-root vertex has $9$ labeled child slots. The ordinary generating function $R_9(z) = \sum_{m=1}^{\infty} r_m z^m$ of such trees satisfies
$$T_9(z) = z\big(1 + T_9(z)\big)^9, \qquad R_9(z) = z\big(1 + T_9(z)\big)^{12},$$
with non-negative integer coefficients $t_m = \frac{1}{8m+1}\binom{9m}{m}$ and $r_m = \frac{12}{9(m-1)+12}\binom{9(m-1)+12}{m-1}$ (Lagrange inversion).

**Step 4 (Exact generating-function evaluation at $z_c = 8^8/9^9$).** Define the monotone iteration $x_0 = 0$, $x_{k+1} = z_c(1 + x_k)^9$. By induction, $x_k \le 1/8$ implies $x_{k+1} \le z_c(9/8)^9 = (8^8/9^9)(9^9/8^9) = 1/8$. Since the $k$-th iterate polynomial $T_9^{(k)}(z)$ has non-negative coefficients increasing monotonically to $t_m$, monotone convergence gives $T_9(z_c) = \lim_{k \to \infty} x_k \le 1/8$, and therefore
$$R_9(z_c) = z_c\big(1 + T_9(z_c)\big)^{12} \le \frac{8^8}{9^9} \cdot \frac{9^{12}}{8^{12}} = \frac{9^3}{8^4} = \frac{729}{4096}.$$

**Step 5 (Summing over all multiplicities and sizes $m \ge RT$).** Summing $u_{n_p}(b)$ over all $n_p \in \mathbb{Z} \setminus \{0\}$ for each $p \in A$ contributes $S(b)^{|A|}$. For $0 < S(b) < z_c = \alpha_9^{-1}$, every $m \ge RT$ satisfies $S(b)^m = (S(b)/z_c)^m z_c^m \le (\alpha_9 S(b))^{RT} z_c^m$. Summing over the $4$ choices of root plaquette touching $e_0$ and all $m \ge RT$:
$$\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, b} \le 4 \sum_{m = RT}^{\infty} r_m\, S(b)^m \le 4\big(\alpha_9 S(b)\big)^{RT} \sum_{m = RT}^{\infty} r_m z_c^m \le 4 R_9(z_c)\big(\alpha_9 S(b)\big)^{RT} = \frac{729}{1024}\big(\alpha_9 S(b)\big)^{RT}.$$
Since $729/1024 < 1$, this yields $\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, b} < \exp(-\sigma_{\mathrm{sc}}(b) RT)$ with $c = 0$ and $R_1 = 1$. Exact-rational verification in `verify_certificate.py` certifies $\alpha_9 S(b) < 1$ up to $b_{\mathrm{sc}} = 424/10000$ (e.g., $\sigma_{\mathrm{sc}}(1/100) > 5/4$ and $\sigma_{\mathrm{sc}}(1/1000) > 15/4$), as well as $z_c > 1.53/(13e)$ and $z_c > 1.35 \cdot (11^{11}/12^{12})$. $\square$

---

## 3. Theorem 2: All-Coupling Upper Bound on $\sigma_{3D}^W(b)$, Exact 3D Unit-Cube Enhancement, and Wilson-vs-Villain Character Crossover

**Theorem 2.** *For every $b > 0$, every free finite box $\Lambda \subset \mathbb{Z}^3$, and every $n \ge 1$:*
1. *(Exact Bessel-ratio & log-concavity bounds):* $\frac{I_k(b)}{I_{k-1}(b)} < \frac{b}{2k}$ for all $k \ge 1$, hence $u_n(b) < \frac{(b/2)^n}{n!}$; and by Turán log-concavity $I_n(b)^2 > I_{n-1}(b) I_{n+1}(b)$, $u_n(b) \le u_1(b)^n$.
2. *(Universal 2D-slice upper bound on 3D string tension):* For every coordinate rectangle $C_{R,T} \subset \Lambda$,
   $$\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, b} \ge \left(\frac{I_1(b)}{I_0(b)}\right)^{RT} \implies \sigma_{3D}^W(b) := \liminf_{R,T \to \infty} \frac{-\ln\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, b}}{RT} \le -\ln\frac{I_1(b)}{I_0(b)}.$$
3. *(Exact 3D unit-cube strict enhancement):* For every box $\Lambda$ containing a unit cube $Q \supset C_{1,1}$,
   $$\langle \cos\theta_{C_{1,1}} \rangle_{\Lambda, b} \ge \langle \cos\theta_{C_{1,1}} \rangle_{Q, b} = \frac{\sum_{k \in \mathbb{Z}} I_{k+1}(b)\, I_k(b)^5}{\sum_{k \in \mathbb{Z}} I_k(b)^6} > \frac{I_1(b)}{I_0(b)}.$$
4. *(Wilson-vs-Villain character-ratio crossover):* Comparing $u_n^W(b) = I_n(b)/I_0(b)$ with the Villain weight $u_n^V(b) = e^{-n^2/(2b)}$ at equal coupling $b$, the difference $u_n^W(b) - u_n^V(b)$ changes sign from positive (strong coupling) to negative (weak coupling) at a crossover coupling $b_{\mathrm{cross}}(n)$ with exact rational brackets:
   $$b_{\mathrm{cross}}(1) \in \left[\frac{2308}{10000}, \frac{2309}{10000}\right], \quad b_{\mathrm{cross}}(2) \in \left[\frac{6905}{10000}, \frac{6906}{10000}\right], \quad b_{\mathrm{cross}}(3) \in \left[\frac{14657}{10000}, \frac{14658}{10000}\right].$$

### Proof
1. Comparing the power series $I_k(b) = \sum_{j \ge 0} \frac{(b/2)^{k+2j}}{j!(k+j)!}$ and $\frac{b}{2k} I_{k-1}(b) = \sum_{j \ge 0} \frac{(b/2)^{k+2j}}{j!\, k(k-1+j)!}$, every $j \ge 0$ satisfies $k(k-1+j)! \le (k+j)!$ with strict inequality for $j \ge 1$, giving $I_k(b)/I_{k-1}(b) < b/(2k)$ and inductively $u_n(b) < (b/2)^n/n!$. Turán log-concavity $I_n(b)^2 > I_{n-1}(b) I_{n+1}(b)$ (Amos 1974 / Joshi–Bissu 1991) gives $I_k/I_{k-1} \le I_1/I_0$ for all $k \ge 1$, hence $u_n(b) \le u_1(b)^n$.
2. By Ginibre's second inequality (ferromagnetic $U(1)$ plaquette interactions $\cos\theta_p$), $\langle \cos\theta_{C_{R,T}} \rangle_{\Lambda, \{b_p\}}$ is non-decreasing in each plaquette coupling $b_p \ge 0$. Setting $b_p = 0$ for all $p \notin \Xi$ reduces the system to $RT$ independent plaquettes in axial gauge on $\Xi$, whose exact expectation is $(I_1(b)/I_0(b))^{RT}$.
3. Setting $b_p = 0$ for all $p \notin P(Q)$ reduces to the single unit cube $Q$ ($6$ plaquettes, $1$ 3-cell). The closed 2-chains on $Q$ are the constant multiples $k\,\partial Q$ ($k \in \mathbb{Z}$), and the 2-chains with boundary $C_{1,1} = \partial p_0$ are $p_0 + k\,\partial Q$. Substituting into (1) gives the exact closed form $\langle \cos\theta_{C_{1,1}} \rangle_{Q,b} = \frac{\sum_{k \in \mathbb{Z}} I_{k+1}(b) I_k(b)^5}{\sum_{k \in \mathbb{Z}} I_k(b)^6}$. Strict positivity of the excess over $I_1(b)/I_0(b)$ follows from pairing $k$ with $-k-1$ and is certified over exact rationals at $b \in \{1/2, 1, 2\}$.
4. Exact-rational enclosures of $I_n(b)/I_0(b)$ and $e^{-n^2/(2b)}$ at the endpoints of each bracket certify $u_n^W(b_{\mathrm{lo}}) > u_n^V(b_{\mathrm{lo}})$ and $u_n^W(b_{\mathrm{hi}}) < u_n^V(b_{\mathrm{hi}})$; existence of a crossover follows by continuity. $\square$

---

## 4. Theorem 3: Exact-Rational Certification and Bottleneck Diagnosis of Tomar's Saddle-Point Threshold $K_* = 377.38$

In Tomar's explicit weak-coupling theorem (`U1.AreaLawExplicit`), the Wilson-to-diluted-Villain reduction sets $K(t) = \frac{e^t}{2t}$ ($t = \ln(2a_*) > 1$), $F_{\mathrm{sp}}(t) = \frac{t(t-2)}{4} + t e^{-t}$, and $G_{\mathrm{sp}}(t) = F_{\mathrm{sp}}(t) - \frac{t}{2e^{2t}}$, requiring $G_{\mathrm{sp}}(t_*(K)) > 6\pi^2 v_{\mathrm{Cb}}(0) \approx 14.96613$, where $v_{\mathrm{Cb}}(0) = \frac{1}{6}\sum_{n=0}^{\infty} p_{2n}$ is the 3D lattice Coulomb self-energy (Watson's integral).

**Theorem 3.** *Over exact rationals:*
1. *(Independent certification of Tomar's root and margin):* The unique root $K_*^{\mathrm{root}} > e/2$ of $F_{\mathrm{sp}}(t_*(K)) = 14.9662$ satisfies $K_*^{\mathrm{root}} \in [377.36345, 377.36355]$, and at $K_* = 377.38$ the corrected saddle exponent satisfies $G_{\mathrm{sp}}(t_*(377.38)) > 14.9663$. (Moreover, rounding the Coulomb bound up from $2.49436$ to $2.4944$ raises the threshold to $14.9664$, which fails at $K_* = 377.38$.)
2. *(Bessel-bound optimality / bottleneck localization):* At $a_* \ge 3320$, the $O(a_*^{-3})$ discrepancy between Tomar's Stirling-corrected exponent $G_{\mathrm{sp}}$ and Olver's exact uniform Debye asymptotic for $I_{ab}(b)$ is bounded by $\frac{1}{16 a_*^3} < 10^{-11}$. Consequently, no sharpening of the Bessel estimate in Tomar's Lemma 2.4(iv) can lower $K_*$ below $377.36$; the exponential factor $K_* \approx 377.38$ is $100\%$ driven by the combinatorial multiplier $m = 6$ in the Section 5 Peierls/min-cut threshold $M_m = m \cdot \pi^2 v_{\mathrm{Cb}}(0)$.
3. *(Exact Peierls-multiplier sensitivity):* Let $K_*(m)$ solve $F_{\mathrm{sp}}(t_*(K)) = m \cdot \frac{24943551}{10000000}$ ($m \in \{1, 2, 3, 4, 5, 6\}$). Then:
   - $m = 6$: $K_*(6) \in (377.34, 377.39)$ (Tomar baseline, exponent $-941.32\, b$),
   - $m = 5$: $K_*(5) \in (209.29, 209.32)$ ($1.80\times$ sharper exponent),
   - $m = 4$: $K_*(4) \in (110.02, 110.04)$ ($3.43\times$ sharper exponent),
   - $m = 3$: $K_*(3) \in (53.75, 53.77)$ ($7.02\times$ sharper exponent),
   - $m = 2$: $K_*(2) \in (23.52, 23.54)$ ($16.0\times$ sharper exponent),
   - $m = 1$: $K_*(1) \in (8.42, 8.43)$ ($44.8\times$ sharper exponent).

### Proof
Since $K'(t) = \frac{e^t(t-1)}{2t^2} > 0$ and $F_{\mathrm{sp}}'(t) = (t-1)(\frac{1}{2} - e^{-t}) > 0$ on $(1, \infty)$, both $K(t)$ and $F_{\mathrm{sp}}(t)$ are strictly increasing bijections. Bracketing $t$ by rational endpoints $t_{\mathrm{lo}} < t_{\mathrm{hi}}$ with $F_{\mathrm{sp}}(t_{\mathrm{lo}}) < M < F_{\mathrm{sp}}(t_{\mathrm{hi}})$ implies $K(t_{\mathrm{lo}}) < K_*(M) < K(t_{\mathrm{hi}})$. All endpoint inequalities, the first $13$ exact rational random-walk return probabilities $p_{2n}$ of $v_{\mathrm{Cb}}(0)$, Machin's $\pi^2$ enclosure, and the Debye residual bound are certified in `verify_certificate.py`. $\square$

---

## 5. Theorem 4: All-Coupling ($\tau > 0$) Non-Submodularity of the Frozen Villain Expectation on the Unit Cube (Upgrading Tomar's Proposition E.12)

On the unit cube $Q$ with distinguished face $p_0$ and frozen subset $D \subset P(Q) \setminus \{p_0\}$ of size $k = |D| \in \{0, 1, 2\}$ (so $m = 6 - k \in \{6, 5, 4\}$ faces remain unfrozen at Villain coupling $\tau > 0$), the frozen expectation is
$$g_\tau(D) = g(m; \tau) := \frac{\sum_{n \in \mathbb{Z}} e^{-((n+1)^2 + (m-1)n^2)/(2\tau)}}{\sum_{n \in \mathbb{Z}} e^{-m n^2/(2\tau)}} = \frac{N_m(q)}{D_m(q)}, \qquad q := e^{-1/(2\tau)} \in (0, 1),$$
where $N_m(q) = \sum_{n \in \mathbb{Z}} q^{m n^2 + 2n + 1}$ and $D_m(q) = \sum_{n \in \mathbb{Z}} q^{m n^2}$. Tomar's Proposition E.12 (unaudited in `#4338`) proves strict supermodularity $g_\tau(\{p,p'\}) g_\tau(\emptyset) > g_\tau(\{p\}) g_\tau(\{p'\})$ only for $\tau \ge 3$.

**Theorem 4.** *For **every** $\tau > 0$ and every pair of distinct faces $p, p' \in P(Q) \setminus \{p_0\}$,*
$$g_\tau(\{p, p'\})\, g_\tau(\emptyset) > g_\tau(\{p\})\, g_\tau(\{p'\}).$$
*Hence $D \mapsto \ln g_\tau(D)$ is strictly non-submodular and the naive product bound $g_\tau(D)/g_\tau(\emptyset) \le \prod_{q \in D} g_\tau(\{q\})/g_\tau(\emptyset)$ fails at **every** coupling $\tau > 0$.*

### Proof
We partition $(0, \infty)$ into two overlapping regimes at $\tau = 2$ (where $q = e^{-1/4} < 4/5$ is certified over exact rationals).

**Regime 1 ($0 < \tau \le 2$, i.e., $q \in (0, 4/5]$).** It suffices to prove $P(q) := (N_4/q)(N_6/q) D_5^2 - (N_5/q)^2 D_4 D_6 > 0$.
- *Subregime 1a ($q \in (0, 1/4]$):* Expanding the exact polynomial $P_{\le 16}(q) = \sum_{k=0}^{16} c_k q^k$ gives $c_0 = c_1 = 0$, $c_2 = 1$, $c_3 = -2$, so $P(q)/q^2 = 1 - 2q + \sum_{k=4}^{16} c_k q^{k-2} + \text{tail}$. Dropping all non-negative terms of degree $> 16$ in $(N_4/q)(N_6/q) D_5^2$ and bounding the $> 16$ tail of $(N_5/q)^2 D_4 D_6$ by its exact value at $q_0 = 1/4$ yields $P(q)/q^2 > 1/3 > 0$ for all $q \in (0, 1/4]$.
- *Subregime 1b ($q \in [1/4, 4/5]$):* Every series $N_m(q)/q$ and $D_m(q)$ has non-negative coefficients and is strictly increasing in $q$. Covering $[1/4, 4/5]$ by $478$ exact rational subintervals $[a_i, b_i]$, on each subinterval `verify_certificate.py` certifies $N_4^{\mathrm{lo}}(a_i) N_6^{\mathrm{lo}}(a_i) D_5^{\mathrm{lo}}(a_i)^2 > N_5^{\mathrm{hi}}(b_i)^2 D_4^{\mathrm{hi}}(b_i) D_6^{\mathrm{hi}}(b_i)$, proving $P(q) > 0$ on all of $[1/4, 4/5]$.

**Regime 2 ($\tau \ge 2$).** Completing the square $m n^2 + 2n + 1 = m(n + 1/m)^2 + (1 - 1/m)$ and applying Poisson summation yields
$$g(m; \tau) = \exp\!\left(-\frac{1 - 1/m}{2\tau}\right) R_m(\tau), \qquad R_m(\tau) := \frac{1 + 2\sum_{\ell=1}^{\infty} r_m^{\ell^2} \cos(2\pi\ell/m)}{1 + 2\sum_{\ell=1}^{\infty} r_m^{\ell^2}}, \qquad r_m := e^{-2\pi^2\tau/m}.$$
Therefore
$$\ln\frac{g(4; \tau)\,g(6; \tau)}{g(5; \tau)^2} = \frac{1}{2\tau}\left(\frac{1}{4} - \frac{2}{5} + \frac{1}{6}\right) + \ln\frac{R_4(\tau)\, R_6(\tau)}{R_5(\tau)^2} = \frac{1}{120\tau} + \ln\frac{R_4(\tau)\, R_6(\tau)}{R_5(\tau)^2}.$$
Since $\cos(2\pi\ell/5) \le 1$, we have $R_5(\tau) \le 1$ and $-\ln(R_5(\tau)^2) \ge 0$. For $m = 6$ ($1 - \cos(\pi/3) = 1/2$) and $m = 4$ ($1 - \cos(\pi/2) = 1$), the denominator $1 + 2\sum r_m^{\ell^2} > 1$ and $1 - \cos \le 2$ give
$$1 - R_6(\tau) \le r_6 + \frac{4 r_6^4}{1 - r_6} =: x_6(\tau), \qquad 1 - R_4(\tau) \le 2 r_4 + \frac{4 r_4^4}{1 - r_4} =: x_4(\tau).$$
Using $-\ln(1 - x) \le x/(1 - x)$ on $(0, 1)$, and noting that $\tau \mapsto \tau r_m(\tau) = \tau e^{-2\pi^2\tau/m}$ is strictly decreasing on $[2, \infty)$ (since $2 > 3/\pi^2$), we obtain for all $\tau \ge 2$:
$$\tau\big(-\ln R_6(\tau) - \ln R_4(\tau)\big) \le 2\left(\frac{x_6(2)}{1 - x_6(2)} + \frac{x_4(2)}{1 - x_4(2)}\right) < \frac{31}{10000} < \frac{1}{120}.$$
Hence $\ln\frac{g(4;\tau) g(6;\tau)}{g(5;\tau)^2} > 0$ for all $\tau \ge 2$. Combining Regimes 1 and 2 completes the proof for all $\tau > 0$. $\square$

---

## 6. Honest Scope and What Remains Open

- **Proved and exact-rational certified here:** (i) Non-asymptotic $c = 0$, $R_1 = 1$, uniform-in-$\Lambda$ strong-coupling area law up to $b_{\mathrm{sc}} = 424/10000$ via $K_4$-clique BFS lattice animals (Theorem 1); (ii) universal all-$b$ upper bound $\sigma_{3D}^W(b) \le -\ln(I_1(b)/I_0(b))$, exact 3D unit-cube enhancement, and Wilson-vs-Villain crossover brackets (Theorem 2); (iii) independent exact-rational certification and Peierls-factor bottleneck diagnosis of Tomar's $K_* = 377.38$ (Theorem 3); and (iv) all-$\tau > 0$ strict non-submodularity on the unit cube, upgrading Tomar's unaudited Proposition E.12 from $\tau \ge 3$ to all $\tau > 0$ (Theorem 4).
- **What remains open:** Bridging the intermediate-coupling gap $b \in (0.0424, b_0(K))$ with a sharper explicit quantitative bound than monotonicity from $b_0(K)$, and reducing the Section 5 Peierls combinatorial factor $m = 6$ inside Tomar's weak-coupling multiscale cluster expansion to lower $K_*$ below $377.38$ (Theorem 3 quantifies the exact payoff: $m = 3 \implies K_* \approx 53.76$, $m = 1 \implies K_* \approx 8.42$).
