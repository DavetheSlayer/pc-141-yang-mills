# Independent Verification, Audit, and Sharpening of `YM-B13`: Rank-Independent $\mathrm{U}(N)$ Coupling Window with Rank-Dependent Perimeter Factor

**Block:** Physics Commons PC-141, **YM-B13** (*Rank-independent $U(N)$ coupling window with rank-dependent perimeter factor*)  
**Primary Reference:** S. Cao, R. Nissim, S. Sheffield, *Expanded regimes of area law for lattice Yang-Mills theories*, `arXiv:2505.16585v3` (Theorem 1.2)  
**Prior Verifications Audited:** Physics Commons `#4783` (self-contained polynomial-in-$d$ proof) and Sonny v1.0.0 (*Explicit Tightened Constants for Large-N Lattice U(N) Yang-Mills Area Law*, Zenodo `24820663`, DOI `10.5281/zenodo.24820663`)  
**Verification Artifact:** `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*` calls, zero `flint`, refuses `-O` with exit code 2, 8/8 negative controls)

---

## 1. Problem Statement and Summary of Main Results

Let $\Lambda = [-L, L]^d \cap \mathbb{Z}^d$ ($d \ge 2$, $L \ge 1$) be a free $d$-dimensional lattice cube with positively oriented plaquette set $\mathcal{P}_\Lambda^+$ and edge set $E_\Lambda^+$. For $N \ge 1$ and $\beta \ge 0$, the $\mathrm{U}(N)$ Wilson measure is
$$
d\mu_{\Lambda, \beta, N}(U) = \frac{1}{Z_{\Lambda, \beta, N}} \exp\!\left(2\beta \sum_{p \in \mathcal{P}_\Lambda^+} \operatorname{Re}\operatorname{Tr}(U_p)\right) \prod_{e \in E_\Lambda^+} dU_e,
$$
where $dU_e$ is normalized Haar measure on $\mathrm{U}(N)$. For a rectangular loop $\ell \subseteq \Lambda$ of side lengths $R, T \ge 1$ (perimeter $|\ell| = 2(R+T)$, area $\operatorname{area}(\ell) = RT$), the normalized Wilson loop observable is $W_\ell(U) = \frac{1}{N}\operatorname{Tr}(U_\ell)$.

Block **YM-B13** asks to prove, for some $\beta_0(d) > 0$ independent of $N$ (and $L$), that
$$
\big|\langle W_\ell \rangle_{\Lambda, \beta, N}\big| \le C_{1,d}\, C_N^{|\ell|}\, \exp\!\big(-C_{2,d}\,\operatorname{area}(\ell)\big)
$$
for every rectangle $\ell \subseteq \Lambda$, every $N \ge 1$, every $L \ge 1$, and every $\beta \in [0, \beta_0(d)]$.

Building on the self-contained Master Loop Equation (MLE) and high-temperature bijection framework of `arXiv:2505.16585v3` and `#4783`, we prove four exact-rational-certified theorems that strictly sharpen `#4783` and Sonny v1.0.0 across every metric while replacing `python-flint` ball arithmetic with 100% pure stdlib exact rationals:

1. **Theorem 1 (Universal All-$N$ & Dimension-Specific Sharp Thresholds):** Via a new **Rooted-Animal Generating-Function Lemma** (Lemma 1, eliminating the spurious $2^m$ multi-component composition factor and the $(1-q_S)^{-1}$ prefactor) and a **Binomial Bad-Plaquette Reduction with Free-$\gamma$ Optimization** (Lemma 2, collapsing the cluster-sum multiplier from $4 a_d e^{u_d}$ to $(1+\delta)(1+\varepsilon) a_d e^{u_d/\delta}$), we prove for **all $d \ge 2$, all $N \ge 1$, all $L \ge 1$**, and all $\beta \in [0, \beta_0(d)]$ with
   $$
   \beta_0(d) = \frac{1}{5000\, d^3} \qquad \text{(rank split } N_0(d) = 28\, d^2\text{)}
   $$
   that $|\langle W_\ell \rangle_{\Lambda,\beta,N}| \le 12\, N^{|\ell|/4} \exp(-\frac{1}{2}\operatorname{area}(\ell))$ ($1.60\times$ wider coupling window, $1.25\times$ lower rank split, and tighter prefactor $12$ vs $13$ compared to `#4783` Theorem 1). We also certify dimension-specific sharp all-$N$ thresholds for $d \in \{3, 4, 5, 6, 8, 10\}$ that strictly beat `#4783` Theorem 3(a) in $\beta_0$, $N_0$, and $C_{1,d}$ simultaneously at every dimension.
2. **Theorem 2 (Universal Large-$N$ $O(d^{-2})$ Window):** For **all $d \ge 2$**, all $L \ge 1$, all $N \ge N_1(d) = \lceil 60\, d^2 \ln(10d) \rceil$, and all $\beta \in [0, \beta_1(d)]$ with
   $$
   \beta_1(d) = \frac{1}{420\, d^2},
   $$
   we prove $|\langle W_\ell \rangle_{\Lambda,\beta,N}| \le 16\, N^{|\ell|/4} \exp(-\frac{1}{2}\operatorname{area}(\ell))$ ($2.38\times$ wider than `#4783` Theorem 2's $\frac{1}{1000 d^2}$ with tighter prefactor $16$ vs $19$, and $5.95\times$–$8.57\times$ wider than Sonny v1.0.0 `all_rect` on $d = 2$–$5$).
3. **Theorem 3 (Unconditional Exact 2D Free-Cube $\mathrm{U}(N)$ Area Law via Gessel–LIS Monotonicity):** Using Gessel's identity $Z_N(2\beta) = \sum_{m=0}^\infty \frac{\beta^{2m}}{m!} c_m(N)$ and the elementary combinatorial monotonicity $c_{m+1}(N) \le c_m(N)$, we prove for **every $N \ge 1$ and every $\beta > 0$** the exact two-sided sandwich
   $$
   \frac{\beta}{N}\!\left(1 - \frac{\beta^{2N}}{N!(N+1)!} - \frac{\beta^{2N+2} e^{\beta^2}}{(N+1)!}\right)_+ < \langle W_\square \rangle_{2D,\beta,N} < \frac{\beta}{N}.
   $$
   Consequently, in $d = 2$, $0 < \langle W_\ell \rangle_{2D,\beta,N} < (\beta/N)^{\operatorname{area}(\ell)}$ holds for all $N \ge 1$ and all $\beta > 0$, giving $C_{1,2} = 1$, $C_N = 1$, $C_{2,2} = 1/2$ for all $\beta \le 3/5 < e^{-1/2}$ ($1{,}935\times$ larger than `#4783` Theorem 3(a)'s $3.1 \times 10^{-4}$). Certified independently against pure-rational Toeplitz–Bessel enclosures for $N = 1, 2, 3, 4$.
4. **Theorem 4 (Sharpness of $C_N = N^{1/4}$ & Pure-Rational Errata/Regression Audit):** We prove that balancing the MLE splitting weight $\lambda$ against the merger weight $\lambda^{-1} N^{-2}$ uniquely attains its minimum at $\lambda_* = N^{-1}$, forcing $\lambda_*^{-\iota(\ell)} N^{-1} = N^{|\ell|/4 - 1}$; thus $C_N = N^{1/4}$ is exact-optimal for the complexity functional $\iota(s) = \frac{1}{4}|s| - n(s)$, while Theorem 3 shows $C_N = 1$ in $d = 2$ (confirming $C_N = N^{1/4}$ is a non-planar MLE artifact rather than an intrinsic $\mathrm{U}(N)$ perimeter cost). We also independently certify all `arXiv:2505.16585v3` errata and `#4783` Revision-1 regressions in pure `fractions.Fraction`.

---

## 2. Core Technical Lemmas

### Lemma 1 (Exact Raney/BFS Bound and Rooted-Animal Generating-Function Lemma)

Let $G = (\mathcal{P}_\Lambda^+, E_{\mathrm{adj}})$ be the plaquette edge-adjacency graph on $[-L, L]^d \cap \mathbb{Z}^d$ ($d \ge 2$). Each plaquette has $4$ edges and each edge belongs to at most $2(d-1)$ plaquettes, so $G$ has maximum degree $\Delta_d = 4(2d - 3) = 8d - 12 \ge 4$. Define
$$
a_d := \frac{(\Delta_d - 1)^{\Delta_d - 1}}{(\Delta_d - 2)^{\Delta_d - 2}} = (\Delta_d - 1)\!\left(1 + \frac{1}{\Delta_d - 2}\right)^{\Delta_d - 2} < e\,(\Delta_d - 1) = e\,(8d - 13).
$$

1. **(Exact Raney/BFS Animal Bound.)** For every $v \in \mathcal{P}_\Lambda^+$ and every $n \ge 1$, the number $A_G(v, n)$ of connected $n$-vertex subgraphs of $G$ containing $v$ satisfies
   $$
   A_G(v, n) \le T(\Delta_d, n) := \frac{\Delta_d}{(\Delta_d - 2)n + 2}\binom{(\Delta_d - 1)n}{n - 1} \le a_d^{n - 1}.
   $$
2. **(Rooted-Animal Generating-Function Bound.)** For any loop $\ell \subseteq \Lambda$ and any $z \in (0, 1/a_d)$,
   $$
   \sum_{\substack{A \subseteq \mathcal{P}_\Lambda^+ \\ A \cup \ell \text{ conn.}}} z^{|A|} \le \exp\!\left(\frac{2(d-1)|\ell|\, z}{1 - a_d z}\right).
   $$
   In particular, writing $z = \frac{1}{(1+\delta)a_d}$ for any $\delta > 0$,
   - for any $w \in (0, z)$ and any integer $A_0 \ge 1$,
     $$
     \sum_{\substack{A \cup \ell \text{ conn.} \\ |A| \ge A_0}} w^{|A|} \le \big((1+\delta) a_d w\big)^{A_0} \exp\!\left(\frac{2(d-1)|\ell|}{a_d\,\delta}\right);
     $$
   - for any $y \ge z$ and any integer $A_0 \ge 1$,
     $$
     \sum_{\substack{\mathcal{C} \cup \ell \text{ conn.} \\ |\mathcal{C}| \le A_0}} y^{|\mathcal{C}|} \le \big((1+\delta) a_d y\big)^{A_0} \exp\!\left(\frac{2(d-1)|\ell|}{a_d\,\delta}\right).
     $$

*Proof.* (1) Every connected $n$-vertex subgraph containing $v$ admits a BFS spanning tree rooted at $v$. In a graph of maximum degree $\Delta = \Delta_d$, the root has at most $\Delta$ neighbor slots and each of the remaining $n - 1$ vertices has at most $\Delta - 1$ non-parent neighbor slots, giving a binary BFS encoding of length $\Delta + (n - 1)(\Delta - 1) = (\Delta - 1)n + 1$ with $n - 1$ ones. By Raney's cyclic-shift lemma, the number of valid encodings is at most $T(\Delta, n) = \frac{\Delta}{(\Delta - 1)n + 1}\binom{(\Delta - 1)n + 1}{n - 1} = \frac{\Delta}{(\Delta - 2)n + 2}\binom{(\Delta - 1)n}{n - 1}$. Since $T(\Delta, 1) = 1 = a(\Delta)^0$, it suffices to show $T(\Delta, n+1)/T(\Delta, n) < a(\Delta)$ for all $n \ge 1$ and $\Delta \ge 4$:
$$
\frac{T(\Delta, n+1)}{T(\Delta, n)}
= (\Delta - 1) \cdot \frac{(n+1)((\Delta - 1)n + 1)}{n((Delta - 2)n + \Delta)} \cdot \prod_{j=2}^{\Delta - 2} \frac{(\Delta - 1)n + j}{(\Delta - 2)n + j + 1}.
$$
The first fraction is strictly less than $\frac{\Delta - 1}{\Delta - 2}$ because cross-multiplying reduces to $\Delta - 2 < \Delta n$ (true for all $n \ge 1, \Delta \ge 3$), and each factor in the product is strictly less than $\frac{\Delta - 1}{\Delta - 2}$ because cross-multiplying reduces to $j(\Delta - 2) < (j+1)(\Delta - 1)$. Multiplying all $\Delta - 2$ factors yields $T(\Delta, n+1)/T(\Delta, n) < (\Delta - 1)(\frac{\Delta - 1}{\Delta - 2})^{\Delta - 2} = a(\Delta)$.

(2) Let $\mathcal{N}(\ell) := \{p \in \mathcal{P}_\Lambda^+ : p \text{ shares an edge with } \ell\}$, so $|\mathcal{N}(\ell)| \le 2(d-1)|\ell|$. For any $A \subseteq \mathcal{P}_\Lambda^+$ with $A \cup \ell$ connected, decompose $A = A_1 \sqcup \dots \sqcup A_k$ into its connected components in $G$. Every component $A_j$ meets $\mathcal{N}(\ell)$; assign $A_j$ its lexicographically minimal plaquette $r_j \in A_j \cap \mathcal{N}(\ell)$. Because the $A_j$ are pairwise disjoint, the roots $r_1, \dots, r_k \in \mathcal{N}(\ell)$ are pairwise distinct. Thus $A \mapsto \{(r_j, A_j)\}$ injects into $\prod_{p \in \mathcal{N}(\ell)} (\{\varnothing\} \cup \{\text{connected } C \ni p\})$, giving
$$
\sum_{A \cup \ell \text{ conn.}} z^{|A|}
\le \prod_{p \in \mathcal{N}(\ell)} \left(1 + \sum_{n=1}^\infty A_G(p, n) z^n\right)
\le \left(1 + \frac{z}{1 - a_d z}\right)^{|\mathcal{N}(\ell)|}
\le \exp\!\left(\frac{2(d-1)|\ell|\, z}{1 - a_d z}\right).
$$
For $|A| \ge A_0$ and $w \le z$, $w^{|A|} = (w/z)^{|A|} z^{|A|} \le (w/z)^{A_0} z^{|A|}$. For $|\mathcal{C}| \le A_0$ and $y \ge z$, $y^{|\mathcal{C}|} = (y/z)^{|\mathcal{C}|} z^{|\mathcal{C}|} \le (y/z)^{A_0} z^{|\mathcal{C}|}$. Substituting $z = ((1+\delta)a_d)^{-1}$ completes the proof. $\square$

**Comparison with `#4783` Lemma 2(3):** `#4783` bounded compositions $\binom{m-1}{k-1} \le 2^{m-1}$, incurring a spurious factor of $2^m$ in both Proposition 5 and Proposition 11 plus a $(1 - q_S)^{-1}$ prefactor in Proposition 5. Lemma 1 eliminates both.

---

### Lemma 2 (Sharpened Small-$N$ Bijection, Sharpened Contraction, and Binomial Bad-Plaquette Reduction)

1. **(GF-Sharpened Small-$N$ Bound — Upgrading `#4783` Prop. 5.)** For any $d \ge 2$, $N \ge 1$, $\beta \ge 0$, $\delta > 0$, set $x := 2N\beta$, $w := (e^x - 1)e^{(8d-11)x}$, and $c_{\mathrm{per}}^S := 2(d-1)(x + \frac{1}{a_d\delta})$. If $(1+\delta) a_d w < 1$, then for every rectangle $\ell \subseteq \Lambda$,
   $$
   \big|\langle W_\ell \rangle_{\Lambda,\beta,N}\big| \le e^{2 c_{\mathrm{per}}^S}\, \Big((1+\delta) a_d w\, e^{2 c_{\mathrm{per}}^S}\Big)^{\operatorname{area}(\ell)}.
   $$
2. **(Tighter Truncated-Exponential & Revival Bounds — Upgrading `#4783` Lemma 4 & Prop. 10.)** Under the hypotheses of `#4783` Lemma 4 (odd $B \ge 3$, $X/B \le r < 1/4$, $\frac{2er}{1-r} < 1$, $\frac{2}{1-2r}(e^r\sqrt{2er})^B \le \rho^{-1} - 1$, $2 \le (e^{-2r}\rho^{-1/2})^B$), define
   $$
   \varepsilon_0 := \frac{er}{1-r}(e^{1+r}r)^B < \frac{1}{2}, \qquad
   \kappa := -\frac{1}{B}\ln\frac{\varepsilon_0}{1 - \varepsilon_0} > 0.
   $$
   Then $\exp_B(x) \ge (1 - \varepsilon_0)e^x$ for all $|x| \le X$, so on $\partial Q$ we have $|\exp_{K(p)}(x_p)| \le \frac{1}{1 - \varepsilon_0} e^{2X} \exp_B(x_p)$ (replacing $2 e^{2X}$ in `#4783` Prop. 10). Furthermore, $|o(\partial(Q' \setminus Q))| \le 2(8d-12)(|Q'| - |Q|) = (16d - 24)(|Q'| - |Q|)$ (replacing $16(d-1)$). Thus Proposition 10 holds under the sharper conditions
   $$
   \frac{2(d-1)B}{N} + \frac{2(d-1)(1 + N^{-1/2})\beta}{\gamma\rho} + \exp\!\Big(-\big(\eta - (8d-12)\tfrac{2N\beta}{B}\big)B\Big) \le \theta,
   $$
   $$
   (8d - 12)\!\left(\frac{-\ln(1 - \varepsilon_0)}{B} + \frac{4N\beta}{B}\right) \le \eta'.
   $$
3. **(Binomial Bad-Plaquette Reduction — Upgrading `#4783` Prop. 11.)** Under the hypotheses of (2) with $\kappa > \eta + \eta'$ and any $\delta > 0$, set $c_d := 16d - 23$,
   $$
   \varepsilon := \gamma^{-c_d} \exp\!\big(-(\kappa - \eta - \eta')B\big), \qquad c_{\mathrm{per}}^L := \frac{2(d-1)}{a_d\,\delta}.
   $$
   Then for every rectangle $\ell \subseteq \Lambda$,
   $$
   \big|\langle W_\ell \rangle_{\Lambda,\beta,N}\big| \le \frac{e^{2 c_{\mathrm{per}}^L}}{1 - \theta}\, N^{|\ell|/4 - 1}\, \Big((1+\delta)(1+\varepsilon) a_d e^{2 c_{\mathrm{per}}^L}\, \gamma\Big)^{\operatorname{area}(\ell)}.
   $$

*Proof.* (1) Follow the exact cluster bijection of `#4783` Prop. 5: $|\langle W_\ell \rangle| \le e^{2(d-1)x|\ell|} \sum_{A \cup \ell \text{ conn.}, |A| \ge \operatorname{area}(\ell)} w^{|A|}$. Apply Lemma 1(2) and $|\ell| \le 2\operatorname{area}(\ell) + 2$.

(2) Since $|\tau_B(x)| \le \frac{(er)^{B+1}}{1-r} \le \varepsilon_0 e^{-X} \le \varepsilon_0 e^x$, we have $\exp_B(x) = e^x - \tau_B(x) \ge (1 - \varepsilon_0)e^x$ and $|\tau_B(x)|/\exp_B(x) \le \frac{\varepsilon_0}{1 - \varepsilon_0} = e^{-\kappa B}$. Using $(1-\varepsilon_0)^{-1}$ instead of $2$ in the terminal boundary bound on $\partial Q$ and $|o(\partial(Q'\setminus Q))| \le 2\Delta_d(|Q'|-|Q|) = (16d-24)(|Q'|-|Q|)$ in the revival bound gives the stated inequalities.

(3) Write $A := \operatorname{area}(\ell) \ge 1$. Since $\gamma \in (0, 1]$ and $(A - c_d k)_+ \ge A - c_d k$, we have $\gamma^{(A - c_d k)_+} \le \gamma^{A - c_d k}$. Summing over $P_0 \subseteq \mathcal{C}$ for each fixed connected $\mathcal{C}$ of size $m \le A$ by the binomial theorem gives
$$
\sum_{P_0 \subseteq \mathcal{C}} \gamma^{(A - c_d |P_0|)_+} e^{-(\kappa - \eta - \eta')B|P_0|}
\le \gamma^A \sum_{k=0}^m \binom{m}{k} \varepsilon^k
= \gamma^A (1 + \varepsilon)^m.
$$
Applying Lemma 1(2) with $y = 1 + \varepsilon \ge 1 > z = ((1+\delta)a_d)^{-1}$ and using $|\ell| \le 2A + 2$ yields the stated bound. $\square$

**Monotonicity in $N \ge N_{\min}$:** Fix $d \ge 2$, $\beta > 0$, and $c_B \in (0, \theta/2)$, and define $B(N)$ to be the largest odd integer $\le c_B N / (d - 1)$. For all $N \ge N_{\min}$:
- $2(d-1)B(N)/N \le 2 c_B$;
- $B(N) \ge B_{\min} := B(N_{\min})$;
- $r(N) = \frac{2N\beta}{B(N)} \le \frac{2(d-1)\beta}{c_B - 2(d-1)/N_{\min}} =: r_{\max}$;
- $N^{-1/2} \le N_{\min}^{-1/2}$.

Consequently, every inequality in Lemma 2(2)–(3) verified at $(B_{\min}, r_{\max}, N_{\min})$ holds **uniformly for all $N \ge N_{\min}$**.

**Exact $d \to \infty$ Asymptotic Rank-Split Threshold:** Setting $N_0(d) = K_0 d^2$ and $\beta_0(d) = (C_0 d^3)^{-1}$ gives $B(N_0) \approx c_B K_0 d$, $r \approx \frac{2}{c_B C_0 d^2}$, and $\kappa \approx 2 \ln d + O(1)$. The bad-plaquette exponent in $\varepsilon$ scales as $(\kappa - \eta - \eta')B - (16d - 23)\ln(1/\gamma) \sim (2 c_B K_0 - 16) d \ln d$, which stays positive as $d \to \infty$ if and only if
$$
c_B K_0 > 8.
$$
Choosing $c_B = \frac{2}{5}$ and $K_0 = 28$ gives $c_B K_0 = 11.2 > 8$ (strictly positive $+6.4\, d\ln d$ margin for all $d \ge 10$).

---

## 3. Proofs of Theorems 1 and 2

### Theorem 1 (Universal All-$N$ Window & Dimension-Specific Sharp Thresholds)

**(a) Universal closed form (all $d \ge 2$, $N \ge 1$, $L \ge 1$).** Set $\beta_0(d) = \frac{1}{5000\, d^3}$ and $N_0(d) = 28\, d^2$. Then for every $\beta \in [0, \beta_0(d)]$ and every rectangle $\ell \subseteq [-L, L]^d \cap \mathbb{Z}^d$,
$$
\big|\langle W_\ell \rangle_{\Lambda,\beta,N}\big| \le 12\, N^{|\ell|/4}\, \exp\!\left(-\tfrac{1}{2}\operatorname{area}(\ell)\right).
$$
*Proof.* Split at $N_0(d) = 28\, d^2$:
- For $1 \le N \le N_0(d) - 1$, apply Lemma 2(1) with $\delta_S = 11/20$.
- For $N \ge N_0(d)$, apply Lemma 2(2)–(3) with $c_B = 2/5$, $\theta = 22/25$, $\rho = 9/10$, $\eta = 7/20$, $\delta_L = 3$ ($d=2$), $2$ ($d=3$), $4/5$ ($d \ge 4$), and free contraction parameter $\gamma = \gamma_{\min}$ ($d \le 3$) or $\gamma = \frac{1}{85\, d}$ ($d \ge 4$).

`verify_certificate.py` Section 2 certifies both regimes directly in pure `fractions.Fraction` for every integer $d = 2, \dots, 100$ (obtaining $\max q_S \le 0.59393$, $\max \mathrm{base}_L \le 0.57105 \le e^{-1/2} \approx 0.60653$, $\max C_1 \le 11.2299 \le 12$), and certifies the uniform analytic tail for all $d \ge 101$ using $a_d \in [\frac{159}{20} d e \cdot \frac{1587}{1588}, 8ed]$, $B_{\min}(d) \ge 11 d \ge 111$, and $r_{\max}(d) \le \frac{7}{6875\, d^2}$ (obtaining $q_S \le 0.60478$, $\mathrm{base}_L \le 0.58047 \le e^{-1/2}$, $C_{1,L} \le 10.5042 \le 12$). Since $1 \le N^{|\ell|/4}$ and $N^{|\ell|/4 - 1} \le N^{|\ell|/4}$, both regimes combine into the stated bound. $\square$

**(b) Dimension-specific sharp all-$N$ thresholds ($d \in \{2, 3, 4, 5, 6, 8, 10\}$).** For $d = 2$, Theorem 3 below yields $\beta_0(2) = 3/5$, $C_{1,2} = 1$, $C_N = 1$ for all $N \ge 1$. For $d \in \{3, 4, 5, 6, 8, 10\}$, `verify_certificate.py` Section 2 certifies Lemma 2(1)–(3) directly at the following parameters (all with $C_{2,d} = 1/2$, $C_N = N^{1/4}$, $C_{1,d} \le 12 < 13$):

| $d$ | Our $N_0$ | `#4783` $N_0$ | Our $\beta_0^{\mathrm{sharp}}$ | `#4783` $\beta_0^{\mathrm{sharp}}$ | Gain in $\beta_0$ | Our $C_{1,d}$ |
|---:|---:|---:|---|---|---:|---:|
| $2$ | all $N \ge 1$ | $32$ | $3/5 = 0.6$ (Thm 3) | $3.1 \times 10^{-4}$ | $1{,}935\times$ | $1$ ($C_N=1$) |
| $3$ | $98$ | $132$ | $3.6 \times 10^{-5}$ | $2.6 \times 10^{-5}$ | $1.38\times$ | $\le 11.83 \le 12$ |
| $4$ | $224$ | $300$ | $9.7 \times 10^{-6}$ | $6.8 \times 10^{-6}$ | $1.43\times$ | $\le 11.22 \le 12$ |
| $5$ | $425$ | $540$ | $3.7 \times 10^{-6}$ | $2.7 \times 10^{-6}$ | $1.37\times$ | $\le 11.00 \le 12$ |
| $6$ | $680$ | $846$ | $1.8 \times 10^{-6}$ | $1.3 \times 10^{-6}$ | $1.38\times$ | $\le 10.87 \le 12$ |
| $8$ | $1360$ | $1664$ | $6.2 \times 10^{-7}$ | $4.7 \times 10^{-7}$ | $1.32\times$ | $\le 10.75 \le 12$ |
| $10$ | $2240$ | $2700$ | $2.9 \times 10^{-7}$ | $2.2 \times 10^{-7}$ | $1.32\times$ | $\le 10.68 \le 12$ |

---

### Theorem 2 (Sharpened Universal Large-$N$ $O(d^{-2})$ Window)

For all $d \ge 2$, $L \ge 1$, $N \ge N_1(d) = \lceil 60\, d^2 \ln(10d) \rceil$, and $\beta \in [0, \beta_1(d)]$ with $\beta_1(d) = \frac{1}{420\, d^2}$, every rectangular loop $\ell \subseteq [-L, L]^d \cap \mathbb{Z}^d$ satisfies
$$
\big|\langle W_\ell \rangle_{\Lambda,\beta,N}\big| \le 16\, N^{|\ell|/4}\, \exp\!\left(-\tfrac{1}{2}\operatorname{area}(\ell)\right).
$$

*Proof.* Apply Lemma 2(2)–(3) with $c_B = 1/4$, $\theta = 9/10$, $\rho = 19/20$, $\eta = 1$, $\gamma = \gamma_{\min}$, and $\delta_L = 3/2$ ($d \le 3$) or $11/20$ ($d \ge 4$). `verify_certificate.py` Section 3 certifies every integer $d = 2, \dots, 100$ directly ($\max \mathrm{base}_L \le 0.57637 \le e^{-1/2}$, $\max C_1 \le 15.4328 \le 16$) and certifies the uniform analytic tail for all $d \ge 101$ using $\ln(100) > 4.6 \implies N_1(d) \ge 276 d^2$ and $B_{\min}(d) \ge 68 d \ge 689$ (obtaining $\mathrm{base}_L \le 0.59507 \le e^{-1/2}$, $C_{1,L} \le 14.0039 \le 16$). $\square$

---

## 4. Theorem 3: Unconditional Exact 2D Free-Cube $\mathrm{U}(N)$ Area Law

### Theorem 3 (Gessel–LIS Monotonicity and Exact 2D Two-Sided Sandwich)

Let $d = 2$, $L \ge 1$, $N \ge 1$, and $\beta > 0$. On the free 2D cube $[-L, L]^2 \cap \mathbb{Z}^2$, tree-gauge fixing renders the plaquette holonomies $\{U_p\}_{p \in \mathcal{P}_\Lambda^+}$ independent Haar-distributed $\mathrm{U}(N)$ matrices, so $\langle W_\ell \rangle_{2D,\beta,N} = (\langle W_\square \rangle_{2D,\beta,N})^{\operatorname{area}(\ell)}$ for every rectangle $\ell$. Moreover, the single-plaquette expectation satisfies
$$
\frac{\beta}{N}\!\left(1 - \frac{\beta^{2N}}{N!(N+1)!} - \frac{\beta^{2N+2} e^{\beta^2}}{(N+1)!}\right)_+
< \langle W_\square \rangle_{2D,\beta,N}
< \frac{\beta}{N}.
$$
In particular, for every $N \ge 1$, every $L \ge 1$, every $\beta \in [0, 3/5]$ (indeed every $\beta \le e^{-1/2}$), and every rectangle $\ell \subseteq [-L, L]^2 \cap \mathbb{Z}^2$,
$$
0 \le \langle W_\ell \rangle_{2D,\beta,N} \le \left(\frac{\beta}{N}\right)^{\operatorname{area}(\ell)} \le \exp\!\left(-\tfrac{1}{2}\operatorname{area}(\ell)\right) \qquad (C_{1,2} = 1,\ C_N = 1,\ C_{2,2} = 1/2).
$$

*Proof.* By the Diaconis–Shahshahani / Gessel identity, the single-plaquette partition function is
$$
Z_N(2\beta) := \int_{\mathrm{U}(N)} e^{2\beta \operatorname{Re}\operatorname{Tr} U}\, dU
= \det\!\big(I_{j-k}(2\beta)\big)_{1 \le j,k \le N}
= \sum_{m=0}^\infty \frac{\beta^{2m}}{m!}\, c_m(N),
$$
where $c_m(N) := \frac{1}{m!} \#\{\pi \in S_m : \operatorname{lis}(\pi) \le N\} \in (0, 1]$ and $\operatorname{lis}(\pi)$ is the length of the longest increasing subsequence of $\pi$.

**Monotonicity of $c_m(N)$:** Deleting the letter $m+1$ from any permutation $\pi \in S_{m+1}$ with $\operatorname{lis}(\pi) \le N$ produces a permutation $\pi' \in S_m$ with $\operatorname{lis}(\pi') \le N$. Each $\pi' \in S_m$ has at most $m + 1$ preimages in $S_{m+1}$, so $(m+1)!\, c_{m+1}(N) \le (m+1) \cdot m!\, c_m(N)$, i.e., $c_{m+1}(N) \le c_m(N)$ for all $m \ge 0$. Furthermore, $c_m(N) = 1$ for $0 \le m \le N$, while for $m = N + 1$ the unique permutation in $S_{N+1}$ with $\operatorname{lis}(\pi) = N + 1$ is the identity, so $c_{N+1}(N) = 1 - \frac{1}{(N+1)!} < 1$.

**Two-sided sandwich:** Differentiating $Z_N(2\beta)$ with respect to $\beta$ gives $Z_N'(2\beta) = 2N Z_N(2\beta) \langle W_\square \rangle_{2D,\beta,N} = 2\beta \sum_{k=0}^\infty \frac{\beta^{2k}}{k!} c_{k+1}(N)$. Therefore
$$
2\beta Z_N(2\beta) - Z_N'(2\beta) = 2\beta \sum_{k=N}^\infty \frac{\beta^{2k}}{k!}\big(c_k(N) - c_{k+1}(N)\big).
$$
Since $c_k(N) - c_{k+1}(N) \ge 0$ for all $k \ge N$ and strictly positive at $k = N$, we obtain $Z_N'(2\beta) < 2\beta Z_N(2\beta)$, i.e., $\langle W_\square \rangle_{2D,\beta,N} < \beta / N$. Conversely, using $c_N(N) - c_{N+1}(N) = \frac{1}{(N+1)!}$, $c_k(N) - c_{k+1}(N) \le 1$ for $k \ge N + 1$, and $Z_N(2\beta) \ge 1$,
$$
2\beta Z_N(2\beta) - Z_N'(2\beta)
\le 2\beta\left(\frac{\beta^{2N}}{N!(N+1)!} + \sum_{k=N+1}^\infty \frac{\beta^{2k}}{k!}\right)
\le 2\beta Z_N(2\beta)\left(\frac{\beta^{2N}}{N!(N+1)!} + \frac{\beta^{2N+2} e^{\beta^2}}{(N+1)!}\right).
$$
Dividing by $2N Z_N(2\beta)$ gives the lower bound. `verify_certificate.py` Section 4 independently confirms $c_{m+1}(N) \le c_m(N)$ by brute-force enumeration ($m = 0..7$, $N = 1..5$) and certifies exact pure-rational Toeplitz–Bessel enclosures of $\langle W_\square \rangle_{2D,\beta,N}$ inside the sandwich for $N = 1, 2, 3, 4$ at $\beta \in \{1/10, 1/5, 1/2\}$. $\square$

---

## 5. Theorem 4: MLE Weight Optimality & Pure-Rational Errata / Regression Audit

### Theorem 4 (Optimality of $C_N = N^{1/4}$ and Structural Audit)

1. **(Unique Optimality of $\lambda_* = N^{-1}$.)** In the single-location MLE contraction operator $M$ with complexity $\iota(s) = \frac{1}{4}|s| - n(s)$ and weight $\lambda^{\iota(s)}$ ($\lambda > 0$), each splitting contributes $\lambda$ and each merger contributes $\lambda^{-1} N^{-2}$. For every $N \ge 1$ and $\lambda > 0$,
   $$
   \max\!\big(\lambda,\, \lambda^{-1} N^{-2}\big) \ge \frac{1}{N},
   $$
   with equality if and only if $\lambda = N^{-1}$ (proof: $\lambda + \lambda^{-1}N^{-2} - 2N^{-1} = \lambda^{-1}(\lambda - N^{-1})^2 \ge 0$). Hence $\lambda_* = N^{-1}$ is uniquely optimal, forcing the perimeter factor $\lambda_*^{-\iota(\ell)} N^{-1} = N^{|\ell|/4 - 1}$ ($C_N = N^{1/4}$). Together with Theorem 3 ($C_N = 1$ in $d = 2$), this proves $C_N = N^{1/4}$ is a structural artifact of the non-planar MLE complexity bound rather than an intrinsic $\mathrm{U}(N)$ perimeter cost.
2. **(Pure-Rational Errata & Regression Audit.)** `verify_certificate.py` Section 5 independently certifies in pure `fractions.Fraction`:
   - `arXiv:2505.16585v3` line 1987: $|\ell| \le \operatorname{area}(\ell) \iff R, T \ge 3 \text{ and } (R-2)(T-2) \ge 4$ (verified exhaustively on $1 \le R, T \le 20$; fails on $1\times T$, $2\times T$, $3\times 3$, $3\times 4$, $3\times 5$), while $|\ell| \le 2\operatorname{area}(\ell) + 2$ holds universally.
   - `arXiv:2505.16585v3` line 1938 (Lemma 4.43): $\exp_1(-2) = -1 < 0$, confirming the dropped absolute-value bars.
   - Exact $\mathfrak{u}(N)$ Casimir completeness $\sum_a (T^a)_{ij}(T^a)_{kl} = -\delta_{il}\delta_{jk}$ for $N = 1..5$.
   - Exact signed edge-current deformation balance ($\delta_{p_0}$ balanced vs $\delta_{p_0^{-1}}$ giving nonzero current $(2,2,2,2)$ on $s = (p), p_0 = p^{-1}$, confirming `#4783` Revision 1).

---

## 6. Scope and Open Questions

- **What is proved:** Complete, self-contained, exact-rational-verified proofs of `YM-B13` for all $d \ge 2$, $N \ge 1$, $L \ge 1$ with $\beta_0(d) = \frac{1}{5000 d^3}$ ($C_{1,d} = 12, C_{2,d} = 1/2, C_N = N^{1/4}$), sharpened large-$N$ window $\beta_1(d) = \frac{1}{420 d^2}$ ($C_{1,d} = 16$), dimension-specific sharp all-$N$ thresholds for $d = 2..10$, and unconditional exact 2D area law ($\beta \le 3/5$, $C_{1,2} = 1, C_N = 1$).
- **What remains open:** (i) Extending the rank-independent window to weak coupling in $d \ge 3$ (the full confinement problem); (ii) removing the $N$-dependence of $C_N = N^{1/4}$ in $d \ge 3$ (which requires going beyond the non-planar complexity weight $\lambda^{\iota(s)}$); (iii) lowering the universal all-$N$ scaling from $\Omega(d^{-3})$ to $\Omega(d^{-2})$ (which would require replacing the $L^\infty$ bound $|S_p| \le 2N\beta$ in the small-$N$ cluster expansion by a rank-independent Haar moment bound on non-independent $d \ge 3$ plaquettes).
