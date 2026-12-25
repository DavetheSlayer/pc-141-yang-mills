# PC-141 · Track D · Block YM-D5: Sharp Octahedral Inverse Singular-Value Bounds, Optimal Diagonal Spin-Two Readouts, Sharp Local Probe Constants, and Non-Asymptotic Mass-Window Certificates

**Roadmap Target:** [PC-141](https://openrsi.foundation/openrsi-physics/#yang-mills) · Track D (Continuum limit and identification) · Block **YM-D5** (*3D $SU(2)$ mixed scalar and tensor moments*)  
**Baselines Improved:** Accepted Physics Commons submissions [#4794](https://github.com/OpenRSI-Foundation/physics-commons/issues/4794) (H.-M. Yu, Dec 21, 2026) and [#6872](https://github.com/OpenRSI-Foundation/physics-commons/issues/6872) (D. Titov, Dec 24, 2026)  
**Scope & Claim Status:** **Partial result.** Every theorem below is proved rigorously under the stated finite-lattice Wilson hypotheses (Theorem 1) or the stated continuum covariance/spectral/ultraviolet hypotheses of `#6872` (Theorems 2–4). We do **not** claim an unconditional continuum mass gap, construction of a common YM-D4/YM-D5 Wilson limit, identification of the physical translation-normalized stress tensor, or removal of all retained complex gauge-transfer hypotheses of YM3 II.

---

## Summary of Main Results

1. **Theorem 1 (Sharp octahedral inverse singular-value tail and mixed-moment integrability — strictly sharpening `#4794` Lemma 2 & Theorem 1).** By introducing a deterministic fundamental-cut restriction on the largest edge variable $v_{e_1}$ inside the two-tree Young convolution bound and taking the exact minimax geometric mean ($\theta = 1/2$) with the one-tree bound, we improve the uniform joint inverse singular-value moment threshold on the 3D $SU(2)$ Wilson octahedron from $p < 58/27 \approx 2.1481$ to **$p < 11/4 = 2.75$** (a $+65/108$ gain), mixed-moment integrability of separated scalar translation-contact insertions $J_{p_\ell, j_\ell}$ from $L^{21/20}$ to **every $L^r$ with $1 \le r < 11/8 = 1.375$** (e.g. $L^{4/3}$), and the regularized contact error from $O(\delta^2)$ to **$O(\delta^p)$ for every $p < 11/4$**.
2. **Theorem 2 (Global-minimum-variance diagonal spin-two readout, arithmetic lattice obstruction, sharp cubic-lattice directions, and exact 13-direction degree-7 finite-mesh cubature — strictly sharpening `#6872` §2).** Along the smooth continuum curve $\mathcal{C}_{3/5} = \{n \in S^2 : n_1^4 + n_2^4 + n_3^4 = 3/5\}$, the exact timelike spin-two projection collapses to the symmetric equal-weight formula $[Q]_{f,h} = 10(A_1 + A_2 + A_3) - \frac{7}{2}G$, achieving the exact Cauchy–Schwarz global minimum variance norm $1249/4 = 312.25$ (vs `#6872`'s $13841/36 \approx 384.47$) and max channel weight $10$ (vs $50/3$). We prove an **exact arithmetic obstruction**: $\mathcal{C}_{3/5}$ contains no rational-node direction (and hence no $\mathbb{Z}^3$ lattice direction), via 2-adic and 5-adic infinite descent on $u^2 + uv + v^2 = 10 q_1^2$. On $\mathbb{Z}^3$, we exhibit sharp lattice directions $(0,2,3)/\sqrt{13}$ and $(0,3,5)/\sqrt{34}$ (bringing the $A_i$-variance down from $3350/9 \approx 372.22$ to $121962241/405000 \approx 301.14$, within $0.38\%$ of the continuum minimum $300$). We also replace `#6872`'s 7-direction 4th-moment finite-mesh control (which fails at degree 6: $7/45 \ne 1/7$) by an exact **13-direction degree-7 octahedral cubature** with positive rational weights $(2/7, 16/35, 9/35)$ integrating all degree $\le 6$ spherical moments exactly.
3. **Theorem 3 (Exact sharp local fourth-derivative probe constant — strictly sharpening `#6872` §4).** Exploiting the algebraic identity $\operatorname{tr}(L(D) H) \equiv 0$, we prove $\sum_{i,j} \mathsf{m}_{ij} (L(D) H)_{ij} \equiv -2 L(D) H$ and compute the exact symbolic $\ell^1$ differential-coefficient norms: **`14`** for $L(D)H$ (vs `#6872`'s `54`) and **`28`** for $\sum_{i,j} \mathsf{m}_{ij} (L(D)H)_{ij}$ (vs `#6872`'s `486` — a **$17.36\times$ reduction per $X_K$ insertion**). We construct an explicit symmetric polynomial witness $H^*$ with $M_4(H^*) = 1$ attaining $|(-2 L(D) H^*)_{00}(0)| = 28$, proving `28` is sharp.
4. **Theorem 4 (Sharp Pell–Lucas Chebyshev norm, Jensen convexity lower bound, power-law Tauberian rate, and non-asymptotic 3-scale exact-rational mass-window certificates — strictly sharpening `#6872` §3).** We prove the exact identity $\|T_k(2t - 1)\|_{\ell^1} = T_k(3) < 6^k$ (vs `#6872`'s $7^k$), improve the one-sided smeared-to-pointwise spin-two lower bound via Jensen convexity of completely monotone $Q_j$ from $O(\epsilon^{1/7})$ to $O(\epsilon^{1/4})$, upgrade the mass-window rate under power-law UV error $e(d) = O(d^\beta)$ from $O(1/\log\log M)$ to $O(1/\log M)$, and construct explicit **non-asymptotic 3-scale exact-rational mass-window certificates** $Q_{a,b,d}(t) = c_{a,b,d} t^d(t-a)(b-t)$ verified via exact Bernstein positivity over $\mathbb{Q}$.

---

## 1. Theorem 1: Sharp Octahedral Inverse Singular-Value Tail ($p < 11/4$)

### 1.1 Setting (following `#4794` §§1–4)
Consider the 3D pure defining $SU(2)$ Wilson measure $\mu$ on a periodic cubic lattice $\Lambda$ in the YM-D4 scaling regime ($a \to 0$, $a\beta$ bounded above and away from zero). At each vertex $x \in \Lambda$, the 6 incident outward links $U_i$ ($i \in \{\pm 1, \pm 2, \pm 3\}$) and 12 incident plaquettes form the octahedral graph $K_{2,2,2}$ (6 vertices, 12 edges, opposite pairs $(0,1),(2,3),(4,5)$). The plaquette-energy derivative matrix $D(w) \in \mathbb{R}^{12 \times 18}$ has entries $(D(w) X)_e = w_e \cdot (X_u - X_v)$ for $e = (u,v)$, with smallest row singular value $\sigma(w) = \inf_{|y|=1} |D(w)^t y|$. For separated vertex stars $x_1, \dots, x_k$ with pairwise distances $> 8a$, let $J_{p_\ell, j_\ell}$ be the corner-averaged exact scalar translation-contact insertions of `#4794` Eq. (13), and $J_{p_\ell, j_\ell}^{(\delta)}$ their Lipschitz-cutoff regularizations at threshold $\delta \in (0, 1/2)$.

### 1.2 Statement of Theorem 1
**Theorem 1.** *In the 3D $SU(2)$ Wilson regime of `#4794` Theorem 1 and Lemma 2:*
1. *(Joint inverse singular-value moments.) For every $0 < p < \frac{11}{4}$ and every $k \ge 1$ separated vertex stars,*
   $$\mathbb{E}_\mu \prod_{\ell=1}^k \min\big(1, \sigma(w_\ell)\big)^{-p} \le C_{p,k} < \infty,$$
   *uniformly in the lattice spacing $a$ and volume $|\Lambda|$.*
2. *(Uniform mixed-moment integrability.) For every $1 \le r < \frac{11}{8}$, every fixed-degree polynomial $P$ in rescaled plaquette energies, and every separated tuple $(p_1, j_1), \dots, (p_k, j_k)$,*
   $$\sup_{\Lambda, a} \left\| P \prod_{\ell=1}^k J_{p_\ell, j_\ell} \right\|_{L^r(\mu)} \le C_{P,k,r} < \infty.$$
3. *(Sharper cutoff contact rate.) For any bounded-degree polynomial $F$ in finitely many plaquette energies and $k$ separated insertions at pairwise distance $> 8a$, for every $0 < p < \frac{11}{4}$,*
   $$\left| \mu\!\left(F \prod_{\ell=1}^k J_{p_\ell, j_\ell}^{(\delta)}\right) - \mu\!\left(\prod_{\ell=1}^k c_{p_\ell, j_\ell}\,\partial_{\phi_{p_1}}\cdots\partial_{\phi_{p_k}} F\right) \right| \le C_{F,k,p}\,\delta^p.$$

### 1.3 Proof of Theorem 1
We establish the sharpened reference estimate on $K_{2,2,2}$ for independent edge vectors $v_e \in B(0,1) \subset \mathbb{R}^3$ drawn either from the pushforward of $SU(2)$ Haar measure ($f(v) = \frac{1}{2\pi^2}(1 - |v|^2)^{-1/2}\mathbf{1}_{|v|<1}$) or from the uniform distribution on $B(0,1)$ ($f(v) = \frac{3}{4\pi}\mathbf{1}_{|v|<1}$). Both densities satisfy:
- (H1) $f \in L^{p_0}(\mathbb{R}^3)$ for every $p_0 \in (1, 2)$;
- (H2) $f(v) \le M_0 < \infty$ on the inner ball $\{|v| \le 1/2\}$ ($M_0 = (\pi^2\sqrt{3})^{-1}$ for Haar, $\frac{3}{4\pi}$ for uniform);
- (H3) $\Pr(v \in B(z, d)) \le C d^{5/2}$ for every $z \in \mathbb{R}^3$ and $d \in (0, 1]$.

Fix $\epsilon = 2^{-m}$ ($m \ge 1$). As in `#4794` §3, on $\{\sigma(v) \le \epsilon\}$, normalize a witnessing vector $y \in \mathbb{R}^{12}$ so $|y_{e_1}| = 1$, round all other entries to an $\epsilon$-grid, sort $1 = b_1 \ge b_2 \ge \dots \ge b_{12} \ge \epsilon$ with $b_e = \max(\epsilon, |y_e|)$, and set $\mathcal{E} = \{\max_u |(D(v)^t y)_u| \le C_1 \epsilon\}$.

**Step 1 (One-tree bound, `#4794` Eq. (9)).** Taking a greedy maximum-weight spanning tree $T$ of $K_{2,2,2}$ and summing vertex residuals on one side of each fundamental cut of $T$ yields, by (H3),
$$\Pr(\mathcal{E}) \le C \prod_{e \in T} \left(\frac{\epsilon}{b_e}\right)^{5/2}. \tag{1.1}$$

**Step 2 (Restricted two-tree bound — new).** By exhaustive verification over all $\binom{12}{2} = 66$ omitted pairs $\{e_{11}, e_{12}\}$ (verified in `verify_certificate.py`, giving 28, 34, or 36 unordered decompositions in 36, 24, and 6 cases respectively), $E_{10} = \{e_1, \dots, e_{10}\}$ partitions into two edge-disjoint spanning trees $T_1 \sqcup T_2 = E_{10}$, each with reduced $5 \times 5$ incidence determinant $\pm 1$. Relabeling if necessary, $e_1 \in T_1$.

Delete $e_1$ from $T_1$, partitioning the 6 vertices into two nonempty components $A, B$ ($1 \le |A| \le 5$). Summing $(D(v)^t y)_u$ over $u \in A$ cancels every edge of $T_1 \setminus \{e_1\}$ identically, leaving
$$\pm y_{e_1} v_{e_1} + \sum_{e \in E(A,B) \setminus \{e_1\}} (\pm y_e v_e) = \sum_{u \in A} (D(v)^t y)_u.$$
By exhaustive check over all $62$ nontrivial bipartitions of $K_{2,2,2}$, the maximum cut size is $|E(A,B)| \le 8$, so $|E(A,B) \setminus \{e_1\}| \le 7$. Since $|y_{e_1}| = b_1 = 1$, $|y_e| \le b_e \le b_2$ for all $e \ne e_1$, $|v_e| \le 1$, and $\epsilon \le b_2$, the triangle inequality gives the **deterministic restriction**
$$|v_{e_1}| \le 5 C_1 \epsilon + 7 b_2 \le C_0 \frac{b_2}{b_1}, \qquad C_0 := 5 C_1 + 7. \tag{1.2}$$

Replacing any $y_e$ ($e \in E_{10}$) with $|y_e| < \epsilon$ by $\tilde{y}_e = b_e = \epsilon$ perturbs $(D(v)^t y)_u$ by at most $10\epsilon$, so $\mathcal{E} \subseteq \{|D(v)^t \tilde{y}| \le C_2 \epsilon\} \cap \{|v_{e_1}| \le r\}$, where $C_2 = C_1 + 10$ and $r := \min(1, C_0 b_2 / b_1)$.

Condition on $v_{e_{11}}, v_{e_{12}}$, delete one vertex to work in $\mathbb{R}^{15}$, and write $Z_j = \sum_{e \in T_j} \tilde{y}_e v_e \partial e \in \mathbb{R}^{15}$ ($j=1,2$). Fix any $p_0 \in (1, 2)$ and set $\alpha := 3(1 - 1/p_0) \in (0, 3/2)$.
- Because $T_1$ has reduced incidence determinant $\pm 1$, the sub-probability density $h_1$ of $Z_1$ restricted to $\{|v_{e_1}| \le r\}$ is the unimodular pushforward of $g_{e_1}(x_{e_1}) \prod_{e \in T_1 \setminus \{e_1\}} f_e(x_e)$, where $f_e(x) = b_e^{-3} f(x/b_e)$ and $g_{e_1}(x) = b_1^{-3} f(x/b_1)\mathbf{1}_{|x| \le b_1 r}$.
- For $e \ne e_1$, $\|f_e\|_{L^{p_0}} = b_e^{-\alpha} \|f\|_{L^{p_0}}$.
- For $e_1$: if $r \le 1/2$, (H2) gives $\|g_{e_1}\|_{L^{p_0}}^{p_0} = b_1^{3 - 3p_0} \int_{|v| \le r} f(v)^{p_0}\,dv \le b_1^{3 - 3p_0} M_0^{p_0} \frac{4\pi}{3} r^3$, so $\|g_{e_1}\|_{L^{p_0}} \le C'_{p_0} b_1^{-\alpha} r^{3/p_0} = C'_{p_0} b_1^{-\alpha} (C_0 b_2 / b_1)^{3 - \alpha}$. If $r > 1/2$, then $b_2/b_1 > (2 C_0)^{-1}$, so $\|g_{e_1}\|_{L^{p_0}} \le \|f_{e_1}\|_{L^{p_0}} \le C''_{p_0} b_1^{-\alpha} (b_2/b_1)^{3-\alpha}$ holds unconditionally.
- By Young's convolution inequality on $\mathbb{R}^{15}$ with $1/q = 2/p_0 - 1 \in (0, 1)$, $\|h_1 * h_2\|_{L^q} \le \|h_1\|_{L^{p_0}} \|h_2\|_{L^{p_0}} \le C'''_{p_0} (b_2/b_1)^{3-\alpha} \prod_{j=1}^{10} b_j^{-\alpha}$.
- Integrating over the ball of radius $C_2 \epsilon$ in $\mathbb{R}^{15}$ by Hölder's inequality with $1/q' = 1 - 1/q = 2(1 - 1/p_0) = \frac{2}{3}\alpha$ ($15/q' = 10\alpha$) yields
$$\Pr(\mathcal{E}) \le K_{p_0} \left(\frac{b_2}{b_1}\right)^{3 - \alpha} \prod_{j=1}^{10} \left(\frac{\epsilon}{b_j}\right)^{\alpha}. \tag{1.3}$$

**Step 3 (Dyadic level decomposition and exact minimax interpolation).** Round $b_j / \epsilon$ up to $2^{l_j}$ ($m = l_1 \ge l_2 \ge \dots \ge l_{12} \ge 0$) and let $k_s = \#\{j : l_j \ge s\} \in \{1, \dots, 12\}$. The net cost is at most $C \prod_{s=1}^m 2^{k_s - 1}$. In (1.1), the greedy tree has $\ge r_{k_s}$ edges at level $s$, where $(r_1, \dots, r_{12}) = (1,2,2,3,3,4,4,4,5,5,5,5)$. In (1.3), $(b_2/b_1)^{3-\alpha} \prod_{j=1}^{10} (\epsilon/b_j)^\alpha \asymp \prod_{s=1}^m 2^{-\phi_\alpha(k_s)}$ with $\phi_\alpha(1) = 3$ and $\phi_\alpha(k) = \alpha\min(k, 10)$ for $k \ge 2$.

Taking the geometric mean of (1.1) and (1.3) at $\theta = \frac{1}{2}$ gives net saving at level $s$ of
$$S_k\!\left(\tfrac{1}{2}, \alpha\right) = \frac{5}{4} r_k + \frac{1}{2} \phi_\alpha(k) - k + 1.$$
With $\alpha = \frac{3}{2} - \eta$ ($\eta > 0$), $S_1 = \frac{11}{4}$, $S_3 = \frac{11}{4} - \frac{3}{2}\eta$, $S_{12} = \frac{11}{4} - 5\eta$, and all other $S_k \ge 3 - \eta$. For any $0 < p < \frac{11}{4}$, choosing $\eta = \frac{1}{10}(\frac{11}{4} - p)$ gives $S_k \ge \frac{1}{2}(p + \frac{11}{4}) > p$ for all $k$.

**Step 4 (Passage to Wilson stars, mixed moments, and cutoff rate).** Passing to $k$ separated Wilson stars follows `#4794` §3 verbatim: with $M = 1 + \sum_\ell m_\ell$ and $R = C_k\sqrt{M}$, the truncation tail $C_k 2^{-3M}$ remains strictly smaller than $2^{-pM}$ since $p < 11/4 < 3$, and both $\beta \le 4R^2$ (Haar) and $\beta > 4R^2$ (uniform ball) satisfy (H1)–(H3). Dyadic summation proves (1). For (2), $|J_{x,p,j}| \le C(1 + \phi_{p+ae_j} + \phi_{p-ae_j}) s^{-2}$ (`#4794` Eq. (15)); pick $q \in (2r, 11/4)$ and apply Hölder. For (3), the missing-cutoff probability is $O(\delta^{p'})$ for $p' \in (p, 11/4)$, and Hölder gives $O(\delta^p)$. $\square$

---

## 2. Theorem 2: Minimum-Variance Diagonal Spin-Two Readout, Arithmetic Obstruction, and Degree-7 Cubature

### 2.1 Setting (following `#6872` §§1–2)
Under the separated $O(3)$-covariant conserved spectral hypotheses of `#6872` Part 1, let $A_i = \sigma(f e_i e_i^t, h e_i e_i^t)$ ($i=1,2,3$) and $G = \sigma(fI, hI)$ for disjoint radial tests $f, h$ separated along $n = (n_1, n_2, n_3) \in S^2$ with $s_i = n_i^2$ ($\sum s_i = 1$). Then $[Q]_{f,h} = 30\sum_{i=1}^3 w_i A_i - \frac{7}{2}G$ holds whenever
$$\sum_{i=1}^3 w_i = 1, \qquad \sum_{i=1}^3 w_i s_i = \frac{1}{3}, \qquad \sum_{i=1}^3 w_i s_i^2 = \frac{1}{5}. \tag{2.1}$$

### 2.2 Statement of Theorem 2
**Theorem 2.**
1. *(Global minimum variance & symmetric readout.) Over all $n \in S^2$ solving (2.1), $\sum_{i=1}^3 (30 w_i)^2 + (7/2)^2$ and $\max_i |30 w_i|$ are simultaneously globally minimized at $w_1 = w_2 = w_3 = \frac{1}{3}$, achieving $\sum (30w_i)^2 = 300$, $\sum c_k^2 = \frac{1249}{4} = 312.25$, and $\max_i |30w_i| = 10$ (vs `#6872`: $\frac{3350}{9} \approx 372.22$, $\frac{13841}{36} \approx 384.47$, $\frac{50}{3} \approx 16.67$). Equality holds iff $n \in \mathcal{C}_{3/5} := \{n \in S^2 : n_1^4 + n_2^4 + n_3^4 = \frac{3}{5}\}$, where*
   $$[Q]_{f,h} = 10\big(A_1 + A_2 + A_3\big) - \frac{7}{2} G. \tag{2.2}$$
2. *(Exact arithmetic lattice obstruction.) $\mathcal{C}_{3/5}$ contains no point with rational squared coordinates $(s_1, s_2, s_3) \in \mathbb{Q}^3$, hence no integer cubic-lattice direction $n \in (\mathbb{Z}^3 \setminus \{0\}) / \|\cdot\|$.*
3. *(Sharp cubic-lattice directions.) On $\mathbb{Z}^3$, the positive-weight lattice directions give:*
   - $n = (0,2,3)/\sqrt{13}$: $30w = (\frac{101}{9}, \frac{39}{5}, \frac{494}{45})$, $\sum (30w_i)^2 = \frac{622262}{2025} \approx 307.29$, $\sum c_k^2 = \frac{2588273}{8100} \approx 319.54$, $\max |30w_i| = \frac{101}{9} \approx 11.22$;
   - $n = (0,3,5)/\sqrt{34}$: $30w = (\frac{2126}{225}, \frac{391}{36}, \frac{969}{100})$, $\sum (30w_i)^2 = \frac{121962241}{405000} \approx 301.14$ (within $0.38\%$ of $300$), $\sum c_k^2 = \frac{126923491}{405000} \approx 313.39$, $\max |30w_i| = \frac{391}{36} \approx 10.86$.
4. *(Exact 13-direction degree-7 octahedral finite-mesh control.) Averaging the 3 axes, 6 face diagonals, and 4 body diagonals with orbit weights $(\frac{2}{7}, \frac{16}{35}, \frac{9}{35})$ gives*
   $$[Q]_{\mathrm{13\text{-}dir}} = \frac{20}{7}\sum_{a \in \mathrm{axes}} A(a) + \frac{16}{7}\sum_{f \in \mathrm{face}} A(f) + \frac{27}{14}\sum_{b \in \mathrm{body}} A(b) - \frac{7}{2} G_{f,h},$$
   *which integrates all spherical polynomials of degree $\le 7$ (all 20 even monomials of degree $\le 6$) exactly, fixing `#6872`'s 6th-moment error ($7/45$ vs $1/7$, discrepancy $4/315$).*

### 2.3 Proof of Theorem 2
(1) By Cauchy–Schwarz, $\sum w_i^2 \ge \frac{1}{3}$ and $\max |w_i| \ge \frac{1}{3}$ with equality iff $w_i = \frac{1}{3}$, which solves (2.1) iff $\sum s_i^2 = \frac{3}{5}$.
(2) Suppose $a + b + c = q$ and $5(a^2 + b^2 + c^2) = 3q^2$ in integers with $q > 0$. Mod $5$ gives $5 \mid q$; put $q = 5 q_1$, so $a^2+b^2+c^2 = 15q_1^2$ and $2(ab+bc+ca) = 10q_1^2$. With $u = a-b$ and $v = b-c$, $2(u^2+uv+v^2) = (a-b)^2+(b-c)^2+(c-a)^2 = 20q_1^2$, so $u^2+uv+v^2 = 10q_1^2$. Exhaustive check over $(\mathbb{Z}/p\mathbb{Z})^2$ for $p \in \{2, 5\}$ shows $p \mid (u^2+uv+v^2) \implies p \mid u, p \mid v$, so $v_5(u^2+uv+v^2)$ (and $v_2$) is even for $(u,v) \ne (0,0)$, contradicting $v_5(10q_1^2) = 1 + 2v_5(q_1)$ odd.
(3)–(4) Verified in exact rational arithmetic over all 20 even degree-$\le 6$ monomials in `verify_certificate.py`. $\square$

---

## 3. Theorem 3: Exact Sharp Local Fourth-Derivative Probe Constant (`28` vs `#6872`'s `486`)

**Theorem 3.** *For every smooth compactly supported symmetric $3 \times 3$ matrix test $H$, with $D_{ij}(p) = q\delta_{ij} - p_ip_j$, $L(D)_{ab,kl} = \frac{1}{2}(D_{ak}D_{bl}+D_{al}D_{bk}-D_{ab}D_{kl})$, $\mathsf{m}_{ij} = \delta_{ij}I - e_ie_j^t - e_je_i^t$, $\mathsf{M}(H) = \sum_{i,j} \mathsf{m}_{ij}(L(D)H)_{ij}$, and $M_4(H) = \max_{a \le b, |\alpha|=4} \|\partial^\alpha H_{ab}\|_\infty$:*
1. $\operatorname{tr}(L(D)H) \equiv 0$, $p_a(L(D)H)_{ab} \equiv 0$, $L(D)^2 H \equiv q^2 L(D)H$, and $\mathsf{M}(H) \equiv -2 L(D)H$.
2. $|(L(D)H)_{ab}(x)| \le 14 M_4(H)$ ($a=b$), $\le 12 M_4(H)$ ($a \ne b$); hence $|\mathsf{M}(H)_{ab}(x)| \le 28 M_4(H)$ ($a=b$), $\le 24 M_4(H)$ ($a \ne b$). Under the `#6872` §4 / YM3 II (E5)(i) cumulant hypothesis, the mixed-cumulant bound tightens from $486$ to **$28$** per $X_K$ insertion ($17.36\times$ per insertion):
   $$60^n C_n(d; R) b_K^{-n} \prod_X 28\,M_4(H) \prod_{S,E} \|f\|_\infty.$$
3. The constant `28` is sharp: an explicit symmetric polynomial test $H^*$ with $M_4(H^*) = 1$ attains $|\mathsf{M}(H^*)_{00}(0)| = 28$.

*Proof.* Since $D^2 = qD$ and $\operatorname{tr}(D) = 2q$, $\operatorname{tr}(L(D)H) = 0$ identically, so $\mathsf{M}(H) = I\operatorname{tr}(L(D)H) - 2L(D)H = -2L(D)H$. Exact symbolic expansion of $(L(D)H)_{ab}$ in the 6 independent symmetric entries $H_{kl}$ ($k \le l$) and degree-4 monomials over $\mathbb{Q}$ (`verify_certificate.py`) gives $\ell^1$ norms $14$ (diagonal) and $12$ (off-diagonal), hence $28$ and $24$ for $-2L(D)H$. Setting $H^*_{kl}(x) = \sum_{|\alpha|=4} \operatorname{sgn}(c_{\alpha, kl}) x^\alpha/\alpha!$ gives $M_4(H^*) = 1$ at $0$ and $\mathsf{M}(H^*)_{00}(0) = \sum |c_{\alpha, kl}| = 28$. $\square$

---

## 4. Theorem 4: Sharp Chebyshev Norms, Jensen Lower Bound, Power-Law Rate, and 3-Scale Exact-Rational Mass-Window Certificates

**Theorem 4.** *Under the spectral hypotheses of `#6872` §§1–3:*
1. *(Exact Pell–Lucas Chebyshev norm.)* $\|T_k(2t - 1)\|_{\ell^1} = T_k(3) = \frac{(3+2\sqrt{2})^k + (3-2\sqrt{2})^k}{2} < 6^k$ for all $k \ge 1$ (vs `#6872`'s $7^k$).
2. *(Jensen convexity one-sided spin-two detection.)* Since $Q_j''(r) \ge 0$, applying Jensen's inequality to two identical radial bumps of radius $\delta R$ at separation $R$ gives a one-sided lower bound with error $O(\delta^2 + \delta^{-6}\epsilon(R)) = O(\epsilon(R)^{1/4})$ at $\delta = \epsilon(R)^{1/8}$ (vs `#6872`'s $O(\epsilon(R)^{1/7})$).
3. *(Power-law Tauberian window rate.)* If $e(d) = O(d^\beta)$ ($\beta > 0$), choosing $N = \lfloor \eta \log M \rfloor$ with $0 < 2\eta\log(3+2\sqrt{2}) < \beta/7$ improves the normalized count error from `#6872`'s $O(1/\log\log M)$ to **$O(1/\log M)$**, certifying both channels in every window of relative width $w \to 0$ with $w \log M \to \infty$.
4. *(Non-asymptotic 3-scale exact-rational mass-window certificates.)* For any $0 < a < b < 1$ and integer $d \ge 0$, let $c_{a,b,d} = \frac{4}{b^{d+1}(b-a)^2}$. Then for EVERY positive measure $\rho_j$ on $(0, \infty)$ and every $M > 0$,
   $$M^{-5} \rho_j\!\Big(\big[M\ln(1/b),\, M\ln(1/a)\big]\Big) \ge c_{a,b,d}\Big(-ab\,\hat{L}_{d+1} + (a+b)\,\hat{L}_{d+2} - \hat{L}_{d+3}\Big),$$
   where $\hat{L}_k = M^{-5} L_j(k/M) = 4\pi k M^{-6} Q_j(k/M)$. Under relative error $|\hat{L}_k - A_j k^{-5}| \le \varepsilon A_j k^{-5}$ at $k \in \{d+1, d+2, d+3\}$, $\rho_j([M\ln(1/b), M\ln(1/a)]) > 0$ whenever $\varepsilon < \varepsilon_{\max}(a,b,d)$, with exact certified thresholds:
   - $(a,b,d) = (\frac{1}{4}, \frac{3}{4}, 4)$: $\varepsilon_{\max} = \frac{3717269}{101326481} \approx 3.669\% > \frac{1}{28}$;
   - $(a,b,d) = (\frac{1}{10}, \frac{1}{2}, 2)$: $\varepsilon_{\max} = \frac{46793}{864457} \approx 5.413\% > \frac{1}{19}$;
   - $(a,b,d) = (\frac{1}{3}, \frac{2}{3}, 6)$: $\varepsilon_{\max} = \frac{11723071}{1973150015} \approx 0.594\% > \frac{1}{170}$.

*Proof.* (1) All roots of $T_k(2t-1)$ lie in $(0,1)$, so its coefficients alternate in sign and $\|T_k(2t-1)\|_{\ell^1} = |T_k(-3)| = T_k(3) < 6^k$. (2) Complete monotonicity gives $Q_j''(r) \ge 0$; odd-symmetry cancellation gives $\mathbb{E}|x-y| = R + O(\delta^2 R)$ and free average $c_j R^{-6}(1 + O(\delta^2))$, so balancing $\delta^2 = \delta^{-6}\epsilon(R)$ yields $O(\epsilon^{1/4})$. (3) Follows from $O(N^{-1} + T_{2N}(3) M^{-\beta/7})$ at $N = \lfloor \eta\log M\rfloor$. (4) $Q_{a,b,d}(t) = c_{a,b,d} t^d(t-a)(b-t) \le 0$ outside $[a,b]$ and $t Q_{a,b,d}(t) \le 1$ on $[a,b]$ (also certified via exact nonnegative Bernstein coefficients of $1 - t Q_{a,b,d}(t)$ on $[a,b]$ in `verify_certificate.py`); integrating against $\mu_M$ gives the bound. $\square$

---

## 5. Scope & What Remains Open on YM-D5
- **Verification:** `python3 -I -B verify_certificate.py` passes all 5 suites (including 8 genuine hypothesis-perturbation negative controls) in pure Python 3 stdlib `fractions.Fraction` with zero floats and zero `math.*` calls, and refuses `-O` with exit code `2`.
- **Open problems remaining on YM-D5:** Constructing a common YM-D4/YM-D5 continuum Wilson limit satisfying the separated covariance, conservation, and smeared UV hypotheses; matching the lattice scalar contact insertions to a single renormalized physical stress tensor with Ward identities on all operator words; and removing the retained complex gauge-transfer hypotheses of YM3 II.
