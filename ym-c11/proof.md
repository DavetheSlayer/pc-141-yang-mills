# Certified Two-Sided Plaquette Enclosure for 4D $SU(3)$ Wilson Gauge Theory at $b=2$ (PC-141 / YM-C11)

## Theorem Statement

Consider four-dimensional $SU(3)$ Wilson lattice gauge theory on the periodic hypercube $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^4$ with normalized Haar product measure on the positive directed links (the reversed link carrying the inverse matrix) and Gibbs density proportional to
$$
\exp\!\left(b \sum_p \operatorname{Re}\operatorname{Tr} U_p\right), \qquad b = 2 \;(\beta_W = 6),
$$
where the sum runs over unoriented elementary plaquettes $p$, and $U_p$ is the ordered product around $p$ in the defining $3$-dimensional representation of $SU(3)$. Write $x_p + i y_p = \operatorname{Tr}(U_p)/3$, so the normalized plaquette expectation is $u_L = \mathbb{E}_L[x_p]$ (independent of $p$ by translation and signed coordinate symmetry).

**Theorem 1 (Primary Enclosure, $L \ge 5$).** For every integer side length $L \ge 5$ (both odd and even),
$$
\frac{5691}{12500} = 0.45528 \; < \; u_L \; < \; 0.6762 = \frac{3381}{5000}.
$$
Consequently, for every periodic hypercube subsequential limit $\mu$ as $L \to \infty$,
$$
\mu[x_p] \in \left[\frac{5691}{12500},\, \frac{3381}{5000}\right] = [0.45528,\, 0.6762], \qquad \text{width } u - l = 0.22092.
$$

**Theorem 2 (Bonus Short-Period Lower Bound, $L \ge 3$).** For every integer side length $L \ge 3$ (including $L = 3, 4$),
$$
u_L \; > \; \frac{9103}{20000} = 0.45515.
$$

All inequalities are verified with **zero-trust exact rational arithmetic** (`fractions.Fraction`, Python standard library only, no floating-point solver outputs, no external data files) by the standalone script `verify_certificate.py`.

---

## Comparison with Prior YM-C11 Frontier

| Submission | Valid Range | Lower $l$ | Upper $u$ | Width $u-l$ | Notes |
|---|---|---:|---:|---:|---|
| `#4871` (v1, accepted) | $L \ge 5$ / limits | $0.4500$ | $0.6797$ | $0.2297$ | Accepted baseline |
| `#4871` (v2) / `#5255` | $L \ge 16$ / limits | $0.4519$ | $0.6770$ | $0.2251$ | Two-ended variation |
| `#5256` (in review) | $L \ge 5$ / limits | $0.4541$ | $0.6765$ | $0.2224$ | Modular torus + connector separation |
| `#6371` (in review) | $L \ge 3$ / limits | $0.4550$ | — | — | Joint corner Schur blocks + deg-2 $g$ |
| **This work** | **$L \ge 5$ / limits** | **$0.45528$** | **$0.6762$** | **$0.22092$** | **Strictly beats both `#6371` ($+0.00028$) and `#5256` ($-0.0003$)** |
| **This work (bonus)** | **$L \ge 3$** | **$0.45515$** | — | — | **Strictly beats `#6371` ($+0.00015$) on all $L \ge 3$** |

Note: The full YM-C11 target width $u - l \le 10^{-3}$ remains open; this contribution strictly advances both certified endpoints for all odd and even periodic hypercubes.

---

## Part I: Upper Bound ($u_L < 0.6762$ for all $L \ge 5$)

We build on the finite-torus transported-variation and connector-separation framework of Jinchen He (`#4871`, `#5256`), introducing three rigorous tightenings that preserve all modular incidence and triangularity properties for every $L \ge 5$ (and lifted coordinates for $L \ge 16$):

### 1.1 Exact Degree-5 Score Table (Bernstein Positivity)
For a plaquette $f$ with $k \ge 1$ free links under conditional pins $D_1$, suppose a Haar-preserving transported variation of $f$ has negative expected second derivative of the exterior action bounded by $2C$. For any strictly decreasing polynomial $t(x)$ on $[-1, 1]$ ($t'(x) < 0$) and slope $b > 0$ satisfying
$$
p(x) = (b m - 2C) - (2 + b)x + 2x\, t(x) - \frac{3}{8}(1 - x^2)\bigl(t(x)^2 + t'(x)\bigr) > 0 \qquad \forall x \in [-1, 1],
$$
integration by parts along the transported flow implies the affine conditional operator-norm bound
$$
\|\mathbb{E}[U_f \mid D_1]\|_{\mathrm{op}} \le m + \frac{2(C_{\mathrm{actual}} - C)}{b}.
$$
We upgrade the 8-row degree-3 score table of `#5256` to a **12-row table** using degree-5 polynomials $t(x)$ at $C \in \{5, 5/3, 1.25, 1.65, 1.40, 1.12, 0.96, 0.88, 0.80\}$ (retaining the sharp rows at $2.5, 2.021, 1.026$). Each inequality $t'(x) < 0$ and $p(x) > 0$ on $[-1, 1]$ is certified in exact rational arithmetic by de Casteljau Bernstein subdivision (`prove_positive`). This tightens the base conditional operator-norm bounds to
$$
(M_0, M_1, M_2, M_3, M_4) = (1,\, 0.90160,\, 0.8417,\, 0.79988,\, 0.76870),
$$
and the single-connector adjoint contraction bound to $A = 0.80205$, verified via $A^2(12 M_1 + 6) \ge 12 M_1$. To prevent rational denominator blowup while maintaining 100% soundness, `score(cost)` applies exact outward rounding upward to $10^{-9}$ (`ceil_1e9`).

### 1.2 Hybrid Level-2 Auxiliary Contraction (`aux2`) and Upgraded Opposite-Connector Separation
Let $R_1(f, D_1) = \mathrm{aux}_1(f, D_1)$ denote the one-layer transported-detour conditional operator-norm bound using the base table $M_j$ on direct-detour and outer faces. We define the **Level-2 auxiliary bound** $R_2(f, D_1) = \mathrm{aux}_2(f, D_1)$ by applying the exact same triangular one-layer detour variation around $f$, but bounding each direct-detour face $h$ by $R_1(h, D_1 \cup f)$ and each outer diagonal face $h$ (for a moving link $e \in h$ with frame $\mathrm{frames}[e]$) by $R_1(h, D_1 \cup f \cup \mathrm{frames}[e])$. Since every $R_1(h, \tilde{D})$ is a uniform bound on $\|\mathbb{E}[U_h \mid \tilde{D}]\|_{\mathrm{op}}$ valid for arbitrary fixed values of $\tilde{D}$, conditioning on $\tilde{D}$ and taking expectation preserves rigor identically.

Furthermore, in the **opposite-vertex connector separation** of `#5256` §2 (for distinct free connectors $v, w$ with $w \notin S_v$, setting $D_1 = D_0 \cup S_v \cup f$ and conditioning on $D_1 \setminus \{v\}$), the score covariance bound for the exterior connector $w$ is
$$
s = 2 \sum_{h \ni w} R_{\mathrm{aux}}(h, D_1),
$$
where we replace the crude $M_{|h \setminus D_1|}$ of `#5256` by $R_{\mathrm{aux}}(h, D_1)$ ($R_2$ for $P$'s outer faces and $R_1$ for $q$'s outer faces), yielding the stricter pair contraction $A\sqrt{s/(s+6)}$ (rounded upward via exact integer square root).

In our **Hybrid Level-2** scheme:
- For the central plaquette $P$, we use $R_2$ on all outer faces (coincident, adjacent, and opposite).
- For each neighbor $q$ of $P$ (with $P$ pinned, $k = 3$ free links), we use $R_2$ on all direct-detour faces of $q$ and $R_1$ on all outer faces of $q$.

### 1.3 Modular Torus Verification ($L = 5, \dots, 15$) and Lifted Verification ($L \ge 16$)
The verifier `TorusCertifier` executes every incidence, disjointness, triangular frame ordering, and symmetry-orbit check **separately modulo each $L \in \{5, 6, \dots, 15\}$**, and once in **lifted $\mathbb{Z}^4$ coordinates** for $L \ge 16$, asserting that every generated vertex coordinate satisfies $|v_i| \le 7$. Because $[-7, 7]$ has diameter $14 < 16 - 1$, reduction modulo any $L \ge 16$ is injective on all generated vertices and creates no spurious unit adjacencies. Across all $L \ge 5$ (both odd and even), this certifies:
$$
m_D \le 0.74686, \qquad m_T \le 0.74786, \qquad \eta \le 0.77552.
$$

### 1.4 Outward-Rounded Product Quadrature
By the folded marginal comparison of `#4871` / `#5256`, the exterior log-density curvature lower bound $-2\eta$ implies $u_L < U$ whenever the signed marginal integral on the $SU(3)$ Weyl alcove with curvature $\eta$ and threshold $U$ is strictly negative. Exact integer-interval 16-node Gauss–Legendre product quadrature ($10 \times 6$ panels, scale $10^{24}$, exact Taylor remainders for $\cos$, $\exp$, and $\pi/4 = \arctan(1/2) + \arctan(1/3)$, plus analytic disk quadrature error) at $\eta = 0.77552$ and $U = 0.6762$ yields a strictly negative enclosure, proving $u_L < 0.6762$ for all $L \ge 5$. A control check at $U = 0.6761$ is strictly positive.

---

## Part II: Lower Bound ($u_L > 0.45528$ for all $L \ge 5$; $u_L > 0.45515$ for all $L \ge 3$)

We build on the transfer-matrix cut, joint four-corner Schur decomposition, and adjacent-slice divergence comparison of `#6371` (which holds for **both odd and even $L$**, since $T = W^{1/2} P_g K W^{1/2}$ and $H = W^{1/2} T^{L-1} W^{1/2}$ are positive trace-class for every $L \ge 3$, requiring no reflection positivity). We introduce three rigorous upgrades:

### 2.1 Separate Cost Resolution for $6/\bar{6}$ and $8$ Irreps in the Transfer Cut
In `#6371` §2, all nontrivial $SU(3)$ irreps other than $3, \bar{3}$ were lumped into a single higher-label count $h$ with weight $r$. Diagnosing the binding irreps of the character inequality reveals that while the adjoint $(1,1)$ ($\dim = 8$) is tight, the symmetric $(2,0)/(0,2)$ ($\dim = 6$) has substantial slack ($\approx 0.024$). We therefore refine the local cost operator $D$ to
$$
D = a + t N + r_6 h_6 + r_8 h_8 + r_{\min} h_{\ge 3} + w(9Q - j) + b_0(3F - P),
$$
where $h_6$ counts links carrying $(2,0)$ or $(0,2)$, $h_8$ counts $(1,1)$, $h_{\ge 3}$ counts all irreps with $p+q \ge 3$, and $r_{\min} = \min(r_6, r_8)$. Using the exact common-link Gram-matrix inequalities $\mathbb{E}_\rho(9Q - j) \le 8(s - h_*)$ and $\mathbb{E}_\rho(3F - P) \le 2(s - h_*)$ (valid for all $L \ge 3$), the transfer-cut inequality $2\operatorname{Re}\langle J_0, J_1\rangle \le \mathbb{E}_\rho D + \|J_1\|^2 / c$ yields
$$
2u \le a + \mathbb{E}_\rho[z_R] + C/c,
$$
where $z_{(0,0)} = 0$, $z_{(1,0)} = z_{(0,1)} = \alpha = 4t + 8w + 2b_0$, $z_{(2,0)} = z_{(0,2)} = 4(t + r_6)$, $z_{(1,1)} = 4(t + r_8)$, and $z_R = 4(t + r_{\min})$ for $p+q \ge 3$.

Because every active input $z \in A$ ($D_z < c$) uses only $\{1, 3, \bar{3}\}$ (certified by checking $\mathrm{high\_floor} > c$ using $r_{\min}$), tensoring with $3$ or $\bar{3}$ only ever reaches outputs in $\{1, 3, \bar{3}, 6, \bar{6}, 8\}$. Raising $r_6 \approx 0.572$ relative to $r_8 \approx 0.522$ directly reduces the outer Schur penalty $M_{AE} \Delta_E^{-1} M_{AE}^\top$ on all blocks outputting $6/\bar{6}$, allowing $a$ and $t$ to drop. All 146 active Schur blocks ($113$ of size $1$, $29$ of size $2$, $4$ of size $3$) are certified positive definite by exact rational symmetric elimination (`exact_posdef_min_pivot`), with every pivot $> 5 \times 10^{-5}$.

### 2.2 Coupling Track B's Certified Conditional Neighbor Norms into the Adjacent-Slice Bound
In `#6371` §5, expanding $\mathbb{E}[(x - x' + B_g - B_g')^2]/2 \ge 0$ gives $C = \mathbb{E}[x x'] \le \mathbb{E}[\mathcal{P}(g)]$, where
$$
\mathcal{P}(g) = x^2 - 2\Gamma(g, x) - \Gamma(g, \Delta g) + \tfrac{1}{2}\Delta G_g - 6\Gamma(g, \Gamma(g, x)) + 3\Gamma(x, G_g) + \kappa\, G_g,
$$
and the neighbor/connector coefficient $\kappa$ is
$$
\kappa = \frac{2}{16}\bigl(4 m_D + 16 m_T\bigr) + \frac{m_1}{2}.
$$
In `#6371`, elementary 1-step score bounds gave $m_D, m_T \le 0.81$ and $m_1 \le 0.91$, yielding $\kappa = 2.48$. For every $L \ge 5$, our Track B certificate ALREADY proves the exact conditional operator-norm bounds $m_D \le 0.74686$ (for the 4 coplanar neighbors of $P$ given $P$), $m_T \le 0.74786$ (for the 16 transverse neighbors of $P$ given $P$), and $m_1 \le 0.90160$ (for a single free time connector given all other links). Substituting these directly into $\kappa$ gives
$$
\kappa_{L \ge 5} = \frac{1}{8}(4 \cdot 0.74686 + 16 \cdot 0.74786) + \frac{0.90160}{2} = 2.31995 \le 2.320.
$$

### 2.3 Degree-3 $SU(3)$ Class-Function Trial Polynomial $g(x, y^2)$ and Exact Character Certificate
We upgrade the degree-2 trial function of `#6371` to an optimized **degree-3** $SU(3)$ class-function polynomial (even in $y$):
- For $L \ge 5$ ($\kappa = 2.320$):
  $$g(x, y^2) = 0.2494 x - 0.0996 x^2 + 0.0177 y^2 + 0.0295 x^3 - 0.0101 x y^2,$$
  with $(a, t, r_6, r_8, w, b_0, c) = (0.34331, 0.17677, 0.57217, 0.52153, 0.08372, 0.04551, 0.91697)$ and $\sigma = 8.3914$.
- For $L \ge 3$ ($\kappa = 2.48$):
  $$g(x, y^2) = 0.2412 x - 0.0951 x^2 + 0.0170 y^2 + 0.0282 x^3 - 0.0102 x y^2,$$
  with $(a, t, r_6, r_8, w, b_0, c) = (0.34174, 0.17806, 0.57843, 0.52745, 0.08490, 0.04535, 0.92184)$ and $\sigma = 8.4775$.

Using exact rational bivariate polynomial differentiation for $\Gamma$ and $\Delta$ and exact $SU(3)$ tensor-shift character expansion at order $N = 36$ (with exact geometric tail $T_{36} = \frac{6^{37}}{37!} \cdot \frac{38}{32}$ and exact eigenvalue enclosures $\lambda_3 \in [0.422531, 0.422532]$, $\lambda_6 \ge 0.135961$, $\lambda_8 \ge 0.162259$), every character coefficient $[F_R k_{36}]_R$ is verified $\le 0$ (**exact zero positive mass**), with total tail remainder $< 1.1 \times 10^{-13} < \varepsilon = 10^{-5}$. This proves:
- $u_L > 0.45528$ for all $L \ge 5$ (control at $0.45530$ fails as expected), and
- $u_L > 0.45515$ for all $L \ge 3$ (control at $0.45518$ fails as expected).

---

## Reproducibility

Run the standalone zero-trust verifier with Python 3.10+ (standard library only):
```bash
python3 -I -B verify_certificate.py
```
The full recorded output is saved in `check_output.txt`.
