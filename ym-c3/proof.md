# Sharper Unconditional Wilson-Rectangle Exponents, Improved Four-Ratio Center-Vortex Area Criterion, and Explicit Scale Obstruction for 4D $SU(3)$ Lattice Yang–Mills

**PC-141 · Block YM-C3 (4D $SU(3)$ fundamental area law at weak coupling) · Partial result**

---

## 1. Setting, Conventions, and Scope

Work on the unit-spacing four-dimensional hypercubic lattice $\mathbb{Z}^4$ with pure isotropic defining $SU(3)$ Wilson lattice gauge theory. On any finite box $\Lambda$ with free ($F$) or periodic ($P$) boundary conditions along each coordinate axis, the probability measure against independent normalized Haar measure $\prod_e dU_e$ on positive links is
$$
d\mu_{b,\Lambda}(U) = Z_{b,\Lambda}^{-1}\exp\!\left(b\sum_{p \subset \Lambda} \operatorname{Re}\operatorname{Tr} U_p\right)\prod_e dU_e, \qquad b > 0 \quad (\beta_W = 3b),
$$
where the sum runs once over unoriented elementary plaquettes $p$ with full weight, $U_{-e} = U_e^*$, and $\operatorname{Tr}$ is the ordinary (unnormalized) matrix trace on $M_3(\mathbb{C})$. For a rectangular loop $\partial(R, T)$ of integer side lengths $R, T \ge 1$ in a coordinate plane, the normalized defining Wilson loop observable is
$$
W(R, T) := \frac{1}{3}\operatorname{Re}\operatorname{Tr} U_{\partial(R, T)} \in [-1, 1].
$$
A *free-box subsequential thermodynamic limit* $\mu$ is any local weak subsequential limit of $\mu_{b,\Lambda_n}$ along rectangular free-boundary boxes $\Lambda_n$ whose eight faces recede to infinity. Every such $\mu$ is an infinite-volume Wilson Gibbs state.

Let $G$ denote the Green function of the positive unscaled nearest-neighbor graph Laplacian $-\Delta$ on $\mathbb{Z}^3$ (so $(-\Delta G)(x) = \delta_{x,0}$, with $G(0) - G(e_1) = 1/6$), and define the 3D lattice Coulomb coefficient
$$
a_D := \frac{8}{3}\big(G(0) - G(D e_1)\big), \qquad D \ge 1.
$$
We write $\|A\|_F = (\operatorname{Tr} A^* A)^{1/2}$ for the Frobenius (Hilbert–Schmidt) norm on $M_3(\mathbb{C})$ and $\|A\|_{\mathrm{op}}$ for the operator norm.

### Scope Disclaimer
This is a **partial result** for **YM-C3**, strictly advancing beyond accepted submission [#6744](https://github.com/OpenRSI-Foundation/physics-commons/issues/6744).
- **Theorem 1** is unconditional for every Wilson Gibbs state at all $b \ge 1$, improving the perimeter error exponents from $T^{-1/8} + b^{-1/32}$ to $T^{-1/6} + b^{-1/24}$; it saturates at a perimeter law at fixed $b$.
- **Theorem 2** is conditional on four finite mixed-boundary partition-function ratios $p(s; \Sigma) \le \rho$; it widens the admissible threshold by $+19.6\%$ and increases the certified area-law string tension by $2.79\times$ to $16\times$ across $(0, 1/100]$. Those four ratios are **not** proved at weak coupling.
- **Theorem 3** converts the scale obstruction for the four-ratio test into an explicit all-coupling lower bound $s = \Omega(b)$ for all $b \ge 233{,}334$ with zero unspecified constants.
- No unconditional weak-coupling 4D $SU(3)$ area law, continuum static force, or mass gap is claimed. **YM-C3 remains open.**

---

## 2. Main Theorems

### Theorem 1 (Sharpened Unconditional All-Gibbs-State Wilson Rectangle Upper Bound)
There exists an absolute constant $C > 0$ such that for every 4D isotropic defining $SU(3)$ Wilson Gibbs state $\mu$ (in particular every free-box subsequential thermodynamic limit), every coupling $b \ge 1$ ($\beta_W = 3b$), and all integers $T \ge R \ge 1$,
$$
|\mu W(R, T)| \le \exp\!\left\{ \frac{-T a_R - R a_T + C(T + R)\big(T^{-1/6} + b^{-1/24}\big)}{b} \right\}. \tag{1}
$$
For $R > T$, interchange $R$ and $T$.

*Improvement over #6744 Part I:* Both error exponents improve by $+33.3\%$: $T^{-1/8} \to T^{-1/6}$ and $b^{-1/32} \to b^{-1/24}$.

---

### Theorem 2 (Sharpened Conditional Four-Ratio Center-Vortex Area-Law Criterion)
For a 3D section $\Sigma$ with side lengths $(d_1, d_2, d_3)$ and boundary types in $\{F, P\}^3$, let $Z_A(t; \Sigma)$ denote the partition function extending $\Sigma$ by $t$ edges in the fourth direction with boundary type $A \in \{F, P\}$, and define
$$
1 + p(t; \Sigma) := \frac{Z_F(t; \Sigma)\, Z_P(t; \Sigma)}{Z_F(2t; \Sigma)}.
$$
Set
$$
g(x) := \big[(1 + x)(1 + x^2)\big]^2 - 1, \qquad q(\rho) := \frac{g(g(g(\rho)))^2}{\rho}, \qquad c_0(\rho) := \frac{q(\rho)}{\rho} \ge 64, \qquad \rho_{\max} := \frac{299}{25000} = 0.01196.
$$
Suppose at a given coupling $b > 0$ there exist an integer $s \ge 3$ and a real number $0 < \rho \le \rho_{\max}$ such that
$$
p(s; \Sigma) \le \rho \qquad \text{for } \Sigma = (2s, 2s, 2s) \text{ of all four types } FFF,\; FFP,\; FPP,\; PPP. \tag{2}
$$
Then $q(\rho) < 1$, every free-box subsequential thermodynamic limit coincides with the unique periodic-cube thermodynamic limit $\mu$, and for **every** dyadic integer $k = 2^m \ge 1$ satisfying $4\,q(\rho)^k < 1$, all positive integers $R, T \ge 1$ obey
$$
0 \le \mu W(R, T) \le \exp\!\left( -\sigma_k(\rho, s)\, R T \right), \qquad \sigma_k(\rho, s) := \frac{\log\big(1 / (4\,q(\rho)^k)\big)}{4 k^2 s^2} > 0. \tag{3}
$$
Consequently,
$$
0 \le \mu W(R, T) \le \exp\!\left( -\sigma_*(\rho, s)\, R T \right), \qquad \sigma_*(\rho, s) := \max_{\substack{k = 2^m \ge 1 \\ 4 q(\rho)^k < 1}} \frac{\log\big(1 / (4\,q(\rho)^k)\big)}{4 k^2 s^2} > 0. \tag{4}
$$

*Improvements over #6744 Part III:*
1. Admissible threshold widens from $0 < \rho \le 1/100 = 0.01000$ to $0 < \rho \le 299/25000 = 0.01196$ ($+19.6\%$).
2. Base decay sharpens from $80\rho$ to $q(\rho) < 80\rho$ on $(0, 1/100]$, approaching $64\rho$ as $\rho \to 0^+$.
3. Recurrence prefactor drops from $16$ to $4$ ($4\times$ tighter) via the $\mathbb{Z}_3$ charge-conjugation $1/8$ doubling factor and $\gamma = 2$ height split ($M = 16/3$ vs. $8$).
4. Optimizing dyadic $k = 2^m \ge 1$ instead of hardcoding $k = 16$ increases $\sigma_*(\rho, s)$ by $2.79\times$ at $\rho = 1/100$, $9.12\times$ at $\rho = 1/1000$, and $16\times$ asymptotically as $\rho \to 0^+$.

---

### Theorem 3 (Explicit All-Coupling Necessary Scale Obstruction)
In every direct periodic-cube weak limit $\mu_{\mathrm{per}}$ of 4D defining $SU(3)$ Wilson theory, the square Wilson loop defect $D(m, m) := 6(1 - \mu_{\mathrm{per}} W(m, m))$ obeys
$$
D(m, m) \le \frac{700{,}000\, m}{b} \qquad (\forall m \ge 1,\; b \ge 21). \tag{5}
$$
Consequently, for **every** $b \ge 233{,}334$ (so $m_b := \lfloor 3b / 700{,}000 \rfloor \ge 1$), we have $\mu_{\mathrm{per}} W(m_b, m_b) \ge 1/2$. Therefore:
1. If the four-ratio hypothesis (2) holds at coupling $b \ge 233{,}334$ with $s \ge 3$ and $0 < \rho \le \rho_{\max}$, then
   $$
   s \ge \left\lfloor \frac{3 b}{700{,}000} \right\rfloor \sqrt{\frac{s^2\, \sigma_*(\rho, s)}{\log 2}}. \tag{6}
   $$
   In particular, for every $0 < \rho \le 1/100$, since $s^2 \sigma_*(\rho, s) \ge s^2 \sigma_{16}(1/100, s) > 0.002175$,
   $$
   s \ge \frac{1}{18} \left\lfloor \frac{3 b}{700{,}000} \right\rfloor \qquad (\forall b \ge 233{,}334). \tag{7}
   $$
2. Independently of (2), any unit-prefactor area bound $\mu_{\mathrm{per}} W(m, m) \le e^{-d(b) m^2}$ ($\forall m \ge 1$) satisfies the explicit $O(b^{-2})$ ceiling
   $$
   d(b) \le \frac{\log 2}{\lfloor 3 b / 700{,}000 \rfloor^2} \qquad (\forall b \ge 233{,}334). \tag{8}
   $$

---

## 3. Proof of Theorem 1 (Sharpened 3D Green-Function Column Domination)

We follow the conditional Dirichlet-network framework of #6744 Parts 1–3 (4D multiscale box filling and local energy bound with buffer $B_{2R^2}$, giving $\mathbb{E}[\exp(\lambda E(B_R)) \mid \text{outside } B_{2R^2}] \le \exp\{C\lambda(1 + R^4/b)\}$ for $0 \le \lambda \le c b$, where $E(B_R) = \sum_{p \subset B_R}(3 - \operatorname{Re}\operatorname{Tr} U_p)$). We sharpen the single-layer conditional step and re-optimize the scale $k$.

### Lemma 3.1 (Sharp 3D Dirichlet Column $\ell^2$ Bound)
On the 3D transverse cube $[-k, k]^3 \subset \mathbb{Z}^3$ ($k \ge 1$), let $D = (-\Delta_{\mathrm{Dir}})^{-1}$ be the inverse of the positive unscaled graph Laplacian on the strict interior $(-k, k)^3$ with zero boundary conditions. Then there is an absolute constant $C_G > 0$ such that for every $y \in (-k, k)^3$,
$$
\|D_{\cdot, y}\|_2^2 = (D^2)_{yy} = \sum_{x \in (-k, k)^3} D(x, y)^2 \le C_G^2 (1 + 48 k). \tag{9}
$$

*Proof.* By the random-walk representation of the Green function on $\mathbb{Z}^3$, $D(x, y)$ is the expected number of visits to $y$ starting from $x$ before exiting $(-k, k)^3$, while $G(x - y)$ is the total expected number of visits on all of $\mathbb{Z}^3$. Since every path staying inside $(-k, k)^3$ is a path in $\mathbb{Z}^3$, we have the pointwise domination $0 \le D(x, y) \le G(x - y)$. Using the standard 3D Green-function decay $G(z) \le C_G / (1 + |z|_\infty)$ (proved in #6744 Part 3 via the rate-one heat kernel) and observing that $x, y \in (-k, k)^3$ implies $|x - y|_\infty \le 2k - 2 < 2k$,
$$
\sum_{x \in (-k, k)^3} D(x, y)^2 \le \sum_{|z|_\infty \le 2k} G(z)^2 \le C_G^2 \left(1 + \sum_{r=1}^{2k} \frac{(2r+1)^3 - (2r-1)^3}{(1 + r)^2}\right) = C_G^2 \left(1 + \sum_{r=1}^{2k} \frac{24 r^2 + 2}{(1 + r)^2}\right).
$$
For every integer $r \ge 1$, $24 r^2 + 2 < 24(r^2 + 2r + 1) = 24(1 + r)^2$, so each summand is strictly less than $24$. Summing over $1 \le r \le 2k$ yields $(D^2)_{yy} \le C_G^2 (1 + 48 k)$. (Check 1 of `verify_certificate.py` certifies the exact inequality for all $r \ge 1$.) $\square$

### Sharpened Conditional Step and Scale Optimization
In one transverse layer of radius $k$, let $V_i$ be the free forward links at strict interior sites, with $\delta$ the maximum plaquette chord $\|I - U_p\|_F$ among bottom and inter-layer plaquettes in the cube, and $\mathbb{E}_*$ the conditional expectation given the frozen exterior links. By #6744 Part 3, the real score $S$ along a trace-orthonormal basis $\{i T_a\}_{a=1}^8$ of $\mathfrak{su}(3)$ obeys
$$
\mathbb{E}_* S S^t \preceq b\,(D^{-1} + m I) \otimes I_8, \qquad m = C_1 k\,\mathbb{E}_*\delta.
$$
Testing $U = V_0 \otimes \overline{V_r}$ (for $R \le k/2$) or $U = V_0$ (for $R > k/2$) on a unit vector $v$ with $w = \mathbb{E}_* U v$, $P = D \otimes I_8$, and mean-derivative matrix $J$, the variance identity gives
$$
1 - \|w\|^2 \ge b^{-1}\big\{\operatorname{Tr}(J P J^*) - m \operatorname{Tr}(J P^2 J^*)\big\}.
$$
The leading trace satisfies $\operatorname{Tr}(J P J^*) \ge \frac{8}{3}\mathcal{R}\|w\|^2$ (with $\mathcal{R} = d^t D d$ for a pair or $D_{00}$ for a single link). For the error trace, **applying Lemma 3.1** in place of #6744's spectral-gap bound $(D^2)_{yy} \le \|D\|_{\mathrm{op}} D_{yy} = O(k^2)$ gives
$$
\operatorname{Tr}(J P^2 J^*) \le C_2 k\,\|w\|^2,
$$
saving a full factor of $k$. Consequently, $m\operatorname{Tr}(J P^2 J^*) \le C_3 k^2 (\mathbb{E}_*\delta)\|w\|^2$, and the single-layer operator norm bound improves from #6744 Eq. (6) to
$$
\|\mathbb{E}_* U\|_{\mathrm{op}} \le \exp\!\left\{ -\frac{4}{3 b}\mathcal{R} + \frac{C}{b^2} + \frac{C k^2\,\mathbb{E}_*\delta}{b} \right\}. \tag{10}
$$

Now set
$$
L := \lfloor \min(T, b^{1/4}) \rfloor, \qquad k := \lfloor L^{1/6} \rfloor.
$$
(Bounded $k < 20$ or bounded $b$ is absorbed into $C$ in (1).) Collecting tests along the rectangle sides identically to #6744 Part 3:
- **Deterministic errors:** Each main term matches $-a_R/b$ (paired case $R \le k/2$) or $-\frac{4}{3}G(0)/b$ (single-link case $R > k/2$) up to $O(1/(bk))$ from $|D(x,y) - G(x-y)| = O(1/k)$ and $G(z) = O(1/|z|)$. Since $k = \lfloor L^{1/6} \rfloor \le T^{1/6}$, we have $k^2 \le T^{1/3} \le T$, so the omitted corner margins of length $O(k)$ on sides of length $T$ contribute at most $C k / (b T) \le C / (b k)$ per unit length, i.e., $O((T+R)/(bk))$ total.
- **Random chord errors:** Grouping tests into chunks of length $L$ on each side, each chunk lies in a radius-$3L$ box $B$ and satisfies $\sum_{\text{chunk}} \delta \le C\sqrt{L\,E(B)} \le C\sqrt{L}(1 + E(B))$. Coloring chunks by side and index modulo $100 L$ ($N \le 400 L$ colors) makes the radius-$18L^2$ buffers disjoint within each color. Applying Hölder over the $N$ colors multiplies the exponent by $N$, yielding energy coefficient
  $$
  \lambda = \frac{C N k^2 \sqrt{L}}{b} \le \frac{C' L^{3/2} L^{1/3}}{b} = \frac{C' L^{11/6}}{b} \le C' b^{11/24 - 1} = C' b^{-13/24} \le c b
  $$
  for sufficiently large $b$. Applying the conditional local energy bound successively within each color with $1 + L^4/b \le 2$, dividing by $N$ from the Hölder root, and summing over $O((T+R)/L)$ chunks yields total logarithmic error
  $$
  C \frac{T + R}{L} \cdot \frac{k^2 \sqrt{L}}{b} = C \frac{(T + R)\, k^2}{b\sqrt{L}} \le C \frac{T + R}{b k},
  $$
  because $k^3 \le L^{1/2}$. Finally, $k^{-1} \le C(L^{-1/6}) \le C(T^{-1/6} + b^{-1/24})$, proving (1). $\square$

---

## 4. Proof of Theorem 2 (Sharpened Four-Ratio Center-Vortex Recurrence)

### 4.1. Exact Doubling, Widening, and Sharp Base Decay $q(\rho)$
Fix a section $\Sigma$ and let $K$ be the positive self-adjoint trace-class physical transfer operator in the fourth direction with simple leading eigenvalue $\lambda > 0$, strictly positive normalized vacuum $\Omega$, nonleading normalized eigenvalues $r_i \in [0, 1)$ with unit eigenvectors $v_i$, and open-boundary vector $u_0 = a / \langle a, \Omega \rangle$. Then
$$
Z_P(t) = \lambda^t(1 + R_t), \qquad Z_F(t) = \lambda^t \langle a, \Omega \rangle^2 (1 + B_t), \qquad R_t = \sum_i r_i^t, \qquad B_t = \sum_i |\langle u_0, v_i \rangle|^2 r_i^t.
$$
By definition $1 + p(t) = (1 + B_t)(1 + R_t)/(1 + B_{2t}) \ge 1 + R_t$, so $R_t \le p(t)$. Moreover $R_{2t} \le R_t^2$ and $B_{2t} \le B_t R_t$.

**Lemma 4.1 (Exact Squaring Bound).** *Whenever $p := p(t; \Sigma) \le 1/\sqrt{3}$, we have $p(2t; \Sigma) \le p^2$.*

*Proof.* Dropping subscripts on $R = R_t, B = B_t$, the inequality $(1 + B)(1 + R) \le (1 + p)(1 + B_{2t}) \le (1 + p)(1 + BR)$ rearranges to $R + B \le p(1 + BR)$, i.e., $B(1 - pR) \le p - R$. Since $0 \le R \le p < 1$, we have $B \le (p - R)/(1 - pR)$. Using $1 + B_{4t} \ge 1$,
$$
p(2t) \le (1 + B_{2t})(1 + R_{2t}) - 1 \le (1 + BR)(1 + R^2) - 1 = R^2 + BR(1 + R^2).
$$
Substituting $B \le (p - R)/(1 - pR)$ gives
$$
p(2t) - p^2 \le \frac{p - R}{1 - pR}\Big[-(p + R)(1 - pR) + R(1 + R^2)\Big] = \frac{p - R}{1 - pR}\big(-p + p^2 R + p R^2 + R^3\big) \le \frac{p - R}{1 - pR}\,p(3p^2 - 1) \le 0,
$$
since $0 \le R \le p \le 1/\sqrt{3}$. $\square$

**Lemma 4.2 (Widening Bound).** *If $p(t; \Sigma) \le x < 1$ for all boundary types on lengths $(2t, d_2, d_3)$ and their permutations, then for any integer $v \ge 1$ (or rational $v \ge 1$ with $2vt \in \mathbb{Z}$),*
$$
p(t; 2vt, d_2, d_3) \le F_v(x) := \big[(1 + x)(1 + x^2)\big]^v - 1.
$$
*Proof.* Reading $L_A(2vt) := \log Z_A(2vt)$ in the extended direction gives $L_A(2vt) = L_A(2t) + (v - 1) L_P(2t) - E_A$, where $E_A = \log\frac{1 + S_A(2t)}{1 + S_A(2vt)} + (v - 1)\log(1 + R_{2t}) \ge 0$ ($S_F = B, S_P = R$). In $\log(1 + p(t; 2vt, d_2, d_3)) = L_F(t; 2vt) + L_P(t; 2vt) - L_F(2t; 2vt)$, the two numerator errors enter negatively and only the denominator error $E_3$ enters positively. On the rotated denominator section (which has an $F$-axis of length $2t$), both $S_A(2t)$ and $R_{2t}$ are bounded by $x^2$, so $E_3 \le v\log(1 + x^2)$, giving $\log(1 + p) \le v\log(1 + x) + v\log(1 + x^2)$. $\square$

**Proposition 4.3 (Exact Dyadic Propagation on $(0, 299/25000]$).** *Assume (2) with $0 < \rho \le \rho_{\max} = 299/25000$. Then $g(g(g(\rho)))^2 < 1/3$ and $q(\rho) < 1$ (with $q(\rho) < 80\rho$ on $(0, 1/100]$ and $c_0(\rho) = q(\rho)/\rho \ge 64$ on all of $(0, \rho_{\max}]$). Moreover, at every dyadic multiple $t = 2^j s$ ($j \ge 0$),*
$$
p(t; \Sigma) \le \frac{q(\rho)^{t/s}}{c_0(\rho)} \le \frac{q(\rho)^{t/s}}{64} \tag{11}
$$
*for all boundary types and all three section lengths independently in $[2s, 2t]$.*

*Proof.* Set $H(x) := g(g(g(x)))$. Because $g(x) = 2x + 3x^2 + 4x^3 + 3x^4 + 2x^5 + x^6$ has strictly positive coefficients and vanishes at $0$, $H(x)$ is a polynomial with nonnegative coefficients, $H(0) = 0$, and $H(x) \ge 8x$ for all $x \ge 0$. Hence $c_0(\rho) = H(\rho)^2 / \rho^2 \ge 64$, and the rational function $x \mapsto H(x)^2 / x$ is strictly increasing on $(0, \infty)$. Exact rational arithmetic (Check 2 of `verify_certificate.py`) certifies:
- $3 H(\rho_{\max})^2 < 1$ (so $H(\rho) < 1/\sqrt{3}$ for all $\rho \in (0, \rho_{\max}]$),
- $q(\rho_{\max}) = H(\rho_{\max})^2 / \rho_{\max} \approx 0.998947 < 1$ (so $q(\rho) < 1$ on $(0, \rho_{\max}]$),
- $q(1/100) \approx 0.797850 < 4/5 = 80 \cdot (1/100)$ (and since $q(\rho)/\rho = H(\rho)^2/\rho^2$ is strictly increasing on $(0, \infty)$, $q(\rho) < 80\rho$ on the entire interval $(0, 1/100]$!).

We now prove (11) by induction on $j \ge 0$. At $j = 0$ ($t = s$), $q(\rho)/c_0(\rho) = \rho$, which is (2). Assuming (11) holds at $t = 2^j s$ with bound $x_j := q(\rho)^{2^j} / c_0(\rho) \le \rho$, enlarging the three section lengths one by one from $[2s, 2t]$ to $[2s, 4t]$ via Lemma 4.2 (with $v \le 2$) gives $p(t; \Sigma) \le H(x_j)$ for all lengths in $[2s, 4t]$. Because $H(x)/x$ is increasing on $(0, \infty)$ and $x_j \le \rho$, we have $H(x_j) \le \frac{H(\rho)}{\rho} x_j$ and $H(x_j) \le H(\rho) < 1/\sqrt{3}$. Applying Lemma 4.1 to double $t \to 2t$ yields
$$
p(2t; \Sigma) \le H(x_j)^2 \le \frac{H(\rho)^2}{\rho^2} x_j^2 = c_0(\rho) \left(\frac{q(\rho)^{2^j}}{c_0(\rho)}\right)^2 = \frac{q(\rho)^{2^{j+1}}}{c_0(\rho)} = x_{j+1}.
$$
This completes the induction. $\square$

Just as in #6744 Part 5 (using only (11) and $q(\rho) < 1$), sending $t \to \infty$ gives $r_i \le q(\rho)^{1/s}$ on any section with sides $\ge 2s$, and successively trimming the eight free faces and replacing each centered free axis by a periodic axis identifies **every** free-box subsequential thermodynamic limit with the unique periodic-cube limit $\mu$.

---

### 4.2. Sharpened Center-Vortex Recurrence: Charge-Conjugation $1/8$ Factor and $\gamma = 2$ Height Split
On a periodic torus $(n, n, h, h)$, twist every $xy$-plaquette with base coordinates $(x, y) = (0, 0)$ (for all $z, w$) by $\omega = e^{2\pi i / 3}$. Let $Z$ and $Z_*$ denote the ordinary and twisted partition functions. Transfer in $x$ inserts the unitary center transformation $C$ ($C^3 = I$) commuting with the positive semidefinite physical transfer operator $K$, splitting the physical Hilbert space into three orthogonal eigenspaces $\mathcal{H}_0 \oplus \mathcal{H}_1 \oplus \mathcal{H}_2$ with traces $Z_0, Z_1, Z_2 \ge 0$. By charge conjugation (entrywise complex conjugation $U_e \mapsto \overline{U_e}$), $Z_1 = Z_2$, so $Z = Z_0 + 2 Z_1$ and $Z_* = Z_0 + (\omega + \omega^2) Z_1 = Z_0 - Z_1$. Hence the total nontrivial center-sector fraction is
$$
z_* := \frac{Z_1 + Z_2}{Z} = \frac{2 Z_1}{Z} = \frac{2}{3}\left(1 - \frac{Z_*}{Z}\right) \in [0, 2/3).
$$

Fix any dyadic integer $k = 2^m \ge 1$ such that
$$
a_* := q(\rho)^k < \frac{1}{4}.
$$
For $u = 2^j$ ($j = 0, 1, 2, \dots$), set
$$
n := 2 k s u, \qquad h := 2 n u = 4 k s u^2, \qquad t_0 := \frac{h}{4} = k s u^2.
$$
Notice that both $n = 2^{m+j+1} s$ and $t_0 = 2^{m+2j} s$ are exact dyadic multiples of $s$. Write $z_u$ for the center fraction $z_*$ on the torus $(n, n, h, h)$.

**Step 1 (Initial bound at $u = 1$).** At $u = 1$, $n = 2 k s$ and $h = 2 n$, so the section $(n, h, h) = (n, 2n, 2n)$ has all three side lengths in $[2s, 2n]$ — requiring **no** widening extension. Since the vacuum $\Omega \in \mathcal{H}_0$ is center-invariant, $Z_1 + Z_2 \le \lambda^n R_n$, hence by (11) at $t = n$,
$$
z_1 \le R_n(n, 2n, 2n) \le \frac{q(\rho)^{n/s}}{64} = \frac{a_*^2}{64} < \frac{a_*}{256} < \frac{4 a_*}{320}. \tag{12}
$$

**Step 2 (Sharpened $\gamma = 2$ height quadrupling: $M = 16/3$).** On any periodic torus of height $h = 4 t_0$ in the $z$- or $w$-direction, the twisted partition function $Z_*(h)$ is a positive transfer trace with leading eigenvalue $\lambda_* \le \lambda$ (where $\lambda$ is the ordinary leading eigenvalue). Splitting $h = 3 t_0 + t_0$ and using $Z_*(t_0) \le Z(t_0) = \lambda^{t_0}(1 + r)$ (where $r := R_{t_0}$ is the ordinary tail at time $t_0$):
$$
Z_*(h) \le \lambda_*^{3 t_0} Z_*(t_0) \le \lambda_*^{3 t_0} \lambda^{t_0} (1 + r).
$$
Since $Z(h) \ge \lambda^h = \lambda^{4 t_0}$, we have $(\lambda_* / \lambda)^{3 t_0} \ge \frac{Z_*(h)}{Z(h)(1 + r)} = \frac{1 - \frac{3}{2} z_*}{1 + r}$. Raising to the power $16/3$ gives $(\lambda_* / \lambda)^{4 h} = (\lambda_* / \lambda)^{16 t_0} \ge \frac{(1 - \frac{3}{2} z_*)^{16/3}}{(1 + r)^{16/3}}$, and since $Z(4h) = \lambda^{4h}(1 + R_{4h}) \le \lambda^{4h}(1 + r^{16})$ (as $R_{4h} = R_{16 t_0} \le R_{t_0}^{16} = r^{16}$), retaining the leading term of $Z_*(4h)$ yields
$$
\frac{Z_*(4h)}{Z(4h)} \ge \frac{\big(1 - \frac{3}{2} z_*\big)^{16/3}}{(1 + r)^{16/3}(1 + r^{16})}.
$$
By convexity of $t \mapsto (1 - t)^{16/3}$ on $[0, 1]$ and $t \mapsto (1 + t)^{-16/3}$ on $[0, \infty)$, Bernoulli's inequality gives $(1 - \frac{3}{2} z_*)^{16/3} \ge 1 - 8 z_*$ and $(1 + r)^{-16/3} \ge 1 - \frac{16}{3} r$, while $(1 + r^{16})^{-1} \ge 1 - r^{16}$. Whenever $8 z_* \le 1$ (which holds throughout our induction, as $z_* < 1/16$), all three factors lie in $[0, 1]$, so multiplying yields $Z_*(4h)/Z(4h) \ge 1 - 8 z_* - (\frac{16}{3} + r^{15}) r$, and therefore the new fraction $z_*' = \frac{2}{3}(1 - Z_*(4h)/Z(4h))$ satisfies
$$
z_*' \le \frac{16}{3}\, z_* + \frac{2}{3}\left(\frac{16}{3} + r^{15}\right) r. \tag{13}
$$

Applying (13) to the two heights $h \to 4h$ in turn at scale $u \ge 1$, set $x_u := a_*^{u^2} / 64 < 1/256$:
- *First height:* Section is $(n, n, h) = (2ksu, 2ksu, 4ksu^2)$. Since $n \le 2 t_0 = 2 k s u^2$ and $h = 2(2t_0)$, Lemma 4.2 gives $r_1 \le F_2(x_u)$.
- *Second height:* Section is $(n, n, 4h) = (2ksu, 2ksu, 16ksu^2)$. Since $n \le 2 t_0$ and $4h = 8(2t_0)$, Lemma 4.2 gives $r_2 \le F_8(x_u)$.

Since $x_u < 1/256$, exact rational arithmetic (Check 3 of `verify_certificate.py`) certifies $r_1 \le F_2(1/256) \cdot (x_u / (1/256))$, $r_2 \le F_8(1/256) \cdot (x_u / (1/256))$, $r_2^{15} < 1/1000$, and combining both height steps yields
$$
z_*'' \le \frac{256}{9}\, z_u + c_{\mathrm{tail}}\, a_*^{u^2}, \qquad c_{\mathrm{tail}} := \frac{1}{a_{\max}} \cdot \frac{2}{3}\left(\frac{16}{3} + \frac{1}{1000}\right)\left(\frac{16}{3} F_2\!\left(\frac{1}{256}\right) + F_8\!\left(\frac{1}{256}\right)\right) < \frac{21}{20}, \tag{14}
$$
where $a_{\max} = 1/4$ (by convexity/increasing slope of $F_v(x)/x$ on $(0, \infty)$).

**Step 3 (Exact $\mathbb{Z}_3$ charge-conjugation $1/8$ factor in width doubling).** Let $H := 4h = 8 n u$. Now double $x$ from $n$ to $2n$ on $(n, n, H, H)$: because the transfer operator restricted to $\mathcal{H}_1$ is positive semidefinite with nonnegative eigenvalues $\{\mu_{1,i}\}$,
$$
Z_1(2n) = \sum_i \mu_{1,i}^{2n} \le \left(\sum_i \mu_{1,i}^n\right)^2 = Z_1(n)^2.
$$
By charge conjugation $Z_1 = Z_2 = \frac{1}{2} z_*'' Z$, hence
$$
Z_1(2n) + Z_2(2n) = 2 Z_1(2n) \le 2 Z_1(n)^2 = \frac{1}{2}\big(Z_1(n) + Z_2(n)\big)^2 = \frac{1}{2} (z_*'')^2 Z(n, n, H, H)^2,
$$
so the center fraction on $(2n, n, H, H)$ obeys $z(2n, n, H, H) \le \frac{1}{2}(z_*'')^2 \frac{Z(n,n,H,H)^2}{Z(2n,n,H,H)}$. Repeating the identical argument when doubling $y$ from $n$ to $2n$ yields an **exact factor of $1/8$**:
$$
z_{2u} \le \frac{1}{2}\left(\frac{1}{2}(z_*'')^2 \frac{Z(n,n,H,H)^2}{Z(2n,n,H,H)}\right)^2 \frac{Z(2n,n,H,H)^2}{Z(2n,2n,H,H)} = \frac{1}{8}\,(z_*'')^4\,\frac{Z(n,n,H,H)^4}{Z(2n,2n,H,H)}. \tag{15}
$$

**Step 4 (Uniform volume-ratio bound $C_{\mathrm{vol}} = 10/9$ and induction).** Canceling leading eigenvalues in each doubling gives
$$
\log \frac{Z(n,n,H,H)^4}{Z(2n,2n,H,H)} \le 4 R_n(n, H, H) + 2 R_n(2n, H, H).
$$
At dyadic time $n = 2 k s u$, the base bound on $[2s, 2n]^3$ is $y_u := a_*^{2u}/64 < 16^{-u}/64$. Since $H = 8 n u = (4u)(2n)$, extending both $H$-sides by $F_{4u}$ gives $R_n(n, H, H), R_n(2n, H, H) \le F_{4u}(F_{4u}(y_u))$.
- For $u = 1$: exact rational arithmetic (Check 3) certifies $6 F_4(F_4(1/1024)) < 1/10$.
- For all $u \ge 2$: whenever $0 \le x \le 1/64$ and $v x \le 1/4$, $\log(1 + F_v(x)) \le v(x + x^2) \le \frac{65}{64} v x \le \frac{65}{256} < \frac{1}{3}$, so $F_v(x) \le \frac{t}{1-t} \le \frac{3}{2} v x$. Applying this twice with $v = 4u$ and $y_u < 16^{-u}/64$ gives $4u\,y_u \le 1/2048 < 1/4$, $F_{4u}(y_u) \le 6 u y_u$, and $4u(6u y_u) = \frac{3 u^2}{8 \cdot 16^u} \le \frac{3}{512} < 1/4$ (since $u^2 / 16^u$ is strictly decreasing for $u \ge 2$), whence $6 F_{4u}(F_{4u}(y_u)) \le 6 \cdot \frac{3}{2} \cdot \frac{3}{512} = \frac{27}{512} < \frac{1}{10}$.

Using $e^t \le 1/(1 - t)$ for $0 \le t < 1$, we obtain $\frac{Z(n,n,H,H)^4}{Z(2n,2n,H,H)} \le \frac{10}{9}$ for **all** $u = 2^j \ge 1$.

We now prove inductively that
$$
z_u \le \frac{(4 a_*)^{u^2}}{320} \qquad (\forall u = 2^j \ge 1). \tag{16}
$$
The base case $u = 1$ is (12). Assuming (16) at $u$, substituting (14) and $C_{\mathrm{vol}} = 10/9$ into (15) and dividing by $(4 a_*)^{4 u^2}$ gives
$$
\frac{z_{2u}}{(4 a_*)^{4 u^2}} \le \frac{10/9}{8}\left(\frac{256/9}{320} + \frac{c_{\mathrm{tail}}}{4^{u^2}}\right)^4 \le \frac{5}{36}\left(\frac{4}{45} + \frac{21/20}{4}\right)^4 < \frac{1}{320},
$$
certified in exact rational arithmetic in Check 3 of `verify_certificate.py` (exact value $\approx 0.002116 < 0.003125 = 1/320$). This proves (16) for all $u = 2^j \ge 1$.

### 4.3. From $z_u$ to Rectangular Wilson Loops
Identically to #6744 Part 5, on the $(n, n, h, h)$ torus with $y$ as time, temporal-gauge transfer and trace Hölder give $0 \le \mathbb{E}_{(n,n,h,h)} W(R, T) \le (9\,\mathbb{E}(p_0 \overline{p_R}))^{T/n}$ for $1 \le T < n$, and reading the two Polyakov-loop insertions $p_0, \overline{p_R}$ in $x$ via cyclic center-sector shifts and Hölder gives $0 \le \mathbb{E}_{(n,n,h,h)} W(R, T) \le 27^{T/n} z_u^{R T / n^2}$ for $R \le n/2$. Substituting (16) with $n = 2 k s u$ yields
$$
0 \le \mathbb{E}_{(n,n,h,h)} W(R, T) \le 27^{T/(2 k s u)}\left(\frac{1}{320}\right)^{RT/(4k^2 s^2 u^2)} (4 a_*)^{R T / (4 k^2 s^2)}.
$$
Reducing the two heights $h = 2 n u$ back to $n$ in turn changes the expectation by at most $4 R_n(n, n, 2nu) + 4 R_n(n, n, n) \le 4 F_u(a_*^{2u}/64) + 4 a_*^{2u}/64 \to 0$ as $u \to \infty$. Sending $u = 2^j \to \infty$ at fixed $R, T$ (so $R \le n/2$ and $T < n$ hold eventually) and invoking the identification of every free-box limit with the periodic-cube limit proves (3), and maximizing over all admissible dyadic $k = 2^m \ge 1$ proves (4). $\square$

---

## 5. Proof of Theorem 3 (Explicit All-Coupling Necessary Scale Obstruction)

To make (5)–(8) completely self-contained with zero unspecified constants, we summarize the exact-rational periodic-cube square defect bound on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^4$ ($L$ even) and certify every intermediate constant in Check 5 of `verify_certificate.py`:

1. **Plaquette defect ($b \ge 1$):** Comparing the free energy $\frac{1}{6 L^4}\log Z_{b,L}$ from above via $b\operatorname{Re}\operatorname{Tr} U_p \le 3b$ and from below via restricting every link to a ball of radius $r = \min(1/4, 1/(4\sqrt{b}))$ in $\mathfrak{su}(3)$ around $I$ (exact Weyl-measure lower bound on the small ball), together with convexity of $b \mapsto \log Z_{b,L}$ and translation invariance on $\Lambda_L$, yields
   $$
   \mathbb{E}_{\mu_{\mathrm{per}}} \|I - U_p\|_F^2 = 2\,\mathbb{E}_{\mu_{\mathrm{per}}}(3 - \operatorname{Re}\operatorname{Tr} U_p) \le \frac{55}{b} \qquad (\forall b \ge 1).
   $$
2. **Gaussian comparison and noisy contraction ($b \ge 21$):** Let $p(A) := 2A(I + A^*A)^{-1}$ on $M_3(\mathbb{C})$, which satisfies $\|Dp(A)[H]\|_F \le 2\|H\|_F$ and $\|D^2 p(A)[H, H]\|_F \le 4\|H\|_F^2$. For $V_e = p(U_e + \xi_e/\sqrt{b})$ ($\xi_e \sim N(0, I_{18})$ independent per edge), unitary equivariance gives $\mathbb{E}_\xi V_e = \alpha_b U_e$ with $1 - \alpha_b \le \frac{12\sqrt{3}}{b} < \frac{21}{b}$, so $\alpha_b \in (0, 1]$ for all $b \ge 21$. For any simple path $P$ of length $l$, $\mathbb{E}_\xi\|V(P) - U(P)\|_F^2 \le \frac{126 l}{b}$ and $\|\mathbb{E}_\xi V(P) - U(P)\|_F \le \frac{36 l}{b}$. For any average $f(X) = \mathbb{E}_\xi G(X + \xi/\sqrt{b})$ of simple paths with link usage probabilities $p_e$, the Gaussian comparison against the positive-semidefinite deleted link-reflection kernel gives $\mathbb{E}\|f(X_0) - f(X_1)\|_F^2 \le \frac{72}{b}\sum_e p_e^2$, and spectral convexity in temporal lag gives $\mathbb{E}\|f(X_0) - f(X_t)\|_F^2 \le t\,\mathbb{E}\|f(X_0) - f(X_1)\|_F^2$.
3. **Two-scale dyadic detours ($b \ge 21$):** Using the $s^2$-path dyadic fan of width $s = 2^r$ ($l_s = 2(s-1)$, $\sum_e p_e^2 \le 10 + m/s^2$, half-fan sorting cost $< 35\sqrt{55/b}\,s$ in $L^2$):
   - *Stage 1* ($s = 2^{\lfloor \log_2(m/4) \rfloor}$ for $m \ge 4$, combined with $D(m, n) \le 55 mn/b$ for $m \le 3$) gives $D(m, n) \le (190{,}000\, m^2 + 3{,}744\, n)/b$ for all $m, n \ge 1, b \ge 21$.
   - *Stage 2* ($s = 2^{\lfloor \log_2(\sqrt{m}/16) \rfloor}$ for $256 \le m \le b$, sliding the middle lane via Stage 1; $m < 256$ covered by $55 mn/b$; $m > b$ covered by $D \le 12 \le 12 m/b$) gives $D(m, n) \le 350{,}000(m + n)/b$ for all $m, n \ge 1, b \ge 21$, hence $D(m, m) \le 700{,}000\, m / b$, proving (5).

Now take any $b \ge 233{,}334$ and set $m_b := \lfloor 3b / 700{,}000 \rfloor \ge 1$. Then $D(m_b, m_b) \le 3$, so
$$
\mu_{\mathrm{per}} W(m_b, m_b) = 1 - \frac{D(m_b, m_b)}{6} \ge \frac{1}{2}.
$$
If (2) holds at $(b, s, \rho)$, Theorem 2 identifies $\mu_{\mathrm{per}}$ with every free limit and gives $\frac{1}{2} \le \mu_{\mathrm{per}} W(m_b, m_b) \le \exp(-\sigma_*(\rho, s)\, m_b^2)$, i.e., $\sigma_*(\rho, s)\, m_b^2 \le \log 2$, which rearranges immediately to (6). For $0 < \rho \le 1/100$, monotonicity of $q(\rho)$ gives $s^2 \sigma_*(\rho, s) \ge s^2 \sigma_{16}(1/100, s) = \frac{1}{1024}\log\frac{1}{4 q(1/100)^{16}} > \frac{\log 2}{324}$ (certified in exact rational arithmetic in Check 5 via $4 q(1/100)^{16} < 2^{-324/1024}$ — i.e., $(4 q(1/100)^{16})^{256} < 2^{-81}$!), yielding $\sqrt{s^2 \sigma_*(\rho, s) / \log 2} > 1/18$ and hence (7). Finally, if $\mu_{\mathrm{per}} W(m, m) \le e^{-d(b) m^2}$ for all $m \ge 1$, evaluating at $m = m_b$ gives $e^{-d(b) m_b^2} \ge 1/2$, proving (8). $\square$

---

## 6. Reproducibility and Exact Verification

All exact-rational inequalities, 3D shell sums, widening/squaring polynomial certificates, uniform volume-ratio bounds, $\mathbb{Z}_3$ center-vortex induction, quantitative comparisons against #6744 across $\rho$, explicit necessary-scale bounds, and 6 negative controls are verified in pure Python 3 standard library (`fractions.Fraction`, zero floats, zero external dependencies) by:

```bash
python3 -I -B verify_certificate.py
```

Running under `python3 -O` is rejected with exit code `2`. Expected stdout is recorded in `check_output.txt`.
