# A $\beta_W^{-2/9}$ Plaquette Mass Upper Bound and Joint Moving-Window Law for 4D $SU(2)$ Lattice Yang–Mills

**PC-141, Track C, Block YM-C6.** *Partial result.* Unit lattice spacing on $\mathbb{Z}^4$, isotropic pure defining-action $SU(2)$ Wilson measure.

---

## 1. Setting and Main Theorem

On $\mathbb{Z}^4$ with unit spacing, assign a unit quaternion $U_e \in SU(2) \cong S^3$ to each positively oriented nearest-neighbor edge $e = (x, i)$ ($i \in \{0, 1, 2, 3\}$), with $U_{-e} = U_e^{-1}$. For each unoriented elementary plaquette $p = (x, ij)$ ($i < j$), define the normalized defining-representation plaquette observable
$$
P_p := \frac{1}{2}\operatorname{Re}\operatorname{Tr}(U_p) = \operatorname{Re}(U_p) \in [-1, 1],
$$
and the isotropic Wilson Gibbs measure with Haar reference and weight
$$
\exp\!\left(\beta \sum_p P_p\right), \qquad \beta := \beta_W = 2b \ge 1, \qquad r := \beta^{-1/2}.
$$
At each fixed $b$, let $\mu_b$ be any direct subsequential local weak limit of periodic rectangular boxes with all four side lengths tending to infinity, or almost any translation-ergodic component of such a limit under the full $\mathbb{Z}^4$ translation group. All expectations and covariances below are taken in the chosen state $\mu_b$, with all constants uniform over this state class.

Fix the spatial $12$-plaquette $p_0 = (0, 12)$ and its time translate $p_t = (t e_0, 12)$ for $t \in \mathbb{Z}_{\ge 0}$. By reflection positivity in the time direction $e_0$, the connected time covariance admits the spectral representation
$$
C_b(t) := \operatorname{Cov}(P_{p_0}, P_{p_t}) = \int_{[0, 1]} \lambda^t\, d\nu_\beta(\lambda) = \int_{[0, \infty]} e^{-t E}\, d\rho_\beta(E),
$$
where $\rho_\beta$ is the pushforward of $\nu_\beta$ under $E = -\log \lambda$ (with $E = +\infty$ for $\lambda = 0$). Let
$$
D := \frac{3}{2\pi^4}, \qquad N := \lfloor \beta^{2/9} \rfloor.
$$

### Theorem 1 (Joint moving-window law, spectral windows, and $\beta_W^{-2/9}$ mass upper bound)

There exist universal constants $C, B_0 > 0$, uniform over the state class above, such that for all $\beta = \beta_W = 2b \ge B_0$:

1. **Uniform moving-window covariance asymptotic.** For every integer lag $64 \le t \le N = \lfloor \beta^{2/9} \rfloor$,
   $$
   \left| t^8 \beta^2 C_b(t) - D \right| \le C \left[ t^{-2} + \left(\frac{t}{N}\right)^2 \right].
   $$
   In particular, $t^8 \beta^2 C_b(t) \to 3/(2\pi^4)$ along every joint sequence $t \to \infty$ with $t = o(\beta^{2/9})$.

2. **Moving positive-energy spectral windows.** For every fixed $0 \le u < v < \infty$, as $n \to \infty$ through integers with $n = o(\beta^{2/9})$, 
   $$
   n^8 \beta^2 \rho_\beta([u/n, v/n]) \longrightarrow D \frac{v^8 - u^8}{8!}.
   $$
   Moreover, for fixed $0 < u < v < \infty$, the left-hand side is bounded above and below by strictly positive constants whenever $n \ge n_0(u, v)$ and $\beta \ge B(u, v) n^{9/2}$.

3. **Plaquette mass upper bound.** The centered plaquette has strictly positive spectral mass in a finite positive energy interval, and the infinite-time logarithmic decay rate at fixed $b$ satisfies
   $$
   0 \le m_P(b) := -\lim_{t \to \infty} \frac{1}{t} \log C_b(t) \le C \beta_W^{-2/9}.
   $$

4. **One-plaquette expectation.** For every plaquette orientation $p$,
   $$
   \beta \, \mathbb{E}(1 - P_p) = \frac{3}{4} + O(\beta^{-8/9}).
   $$

**Scope and open part.** As in accepted submissions #4594 and #6489, this theorem leaves strict positivity $m_P(b) > 0$ at fixed large $b$ open, does not construct an extremal periodic sequence, and makes no claim regarding the continuum mass gap.

### Comparison with Accepted Submissions (#4594 and #6489)

| Quantity | #4594 (accepted) | #6489 (accepted) | **This work** | Improvement over #6489 |
|---|---|---|---|---|
| Moving-window cutoff $N(\beta)$ | $\lfloor \beta_W^{1/20}/10^6 \rfloor$ | $\lfloor \beta_W^{1/7} \rfloor$ ($0.1429$) | **$\lfloor \beta_W^{2/9} \rfloor$ ($0.2222$)** | $+5/63$ ($14/9\times$ larger exponent) |
| Plaquette mass upper bound $m_P(b)$ | $O(\beta_W^{-1/20})$ | $O(\beta_W^{-1/7})$ | **$O(\beta_W^{-2/9})$** | Strictly sharper decay exponent |
| Joint law $t^8\beta^2 C_b(t) = \frac{3}{2\pi^4} + O(t^{-2} + (t/N)^2)$ | Ordered limit only | $64 \le t \le \lfloor \beta_W^{1/7} \rfloor$ | **$64 \le t \le \lfloor \beta_W^{2/9} \rfloor$** | Strictly wider joint window |
| Spectral-window coupling threshold | $\beta_W \ge 10^{120} n^{20}$ | $\beta_W \ge B(u,v) n^7$ | **$\beta_W \ge B(u,v) n^{9/2}$** | Reduced from $n^7$ to $n^{9/2}$ |
| One-plaquette expectation $\beta\,\mathbb{E}(1-P_p)$ | $3/4 + o(1)$ | $3/4 + O(\beta_W^{-4/7})$ | **$3/4 + O(\beta_W^{-8/9})$** | Remainder improved by $20/63$ |

---

## 2. Preliminaries and Base-Case $\theta_0 = 1/7$ Input

We retain the reflection-positivity, tree-frame, and cubical Hodge framework established in #4594 and #6489. For completeness, we summarize the exact identities used as inputs:

1. **Translated Gaussian feature & thin-strip bound (#6489, §1).** In temporal gauge along any coordinate axis, for any deterministic real vector $u$ on a finite set of spatial link coordinates,
   $$
   \|M_{\exp(u\cdot x)} T M_{\exp(-u\cdot x)}\| \le e^{|u|^2/(2\beta)}, \qquad \mathbb{E} e^{u\cdot(X_0 - X_k)} \le e^{k|u|^2/(2\beta)}. \tag{1}
   $$
   Hence any $1 \times k$ rectangular Wilson loop satisfies
   $$
   \|U_{1\times k} - 1\|_p \le C_p r \sqrt{k} \qquad (1 \le p < \infty). \tag{2}
   $$

2. **Coordinate tree gauge and local score (#6489, §2).** Fix a root $y$ and a coordinate permutation $\pi = (\pi_1, \pi_2, \pi_3, \pi_4)$ of $(0, 1, 2, 3)$. Let $R_x$ be the ordered path product from $y$ to $x$ moving first along $\pi_1$, then $\pi_2$, $\pi_3$, $\pi_4$. Set
   $$
   W_e = R_x U_e R_{x+e_i}^{-1}, \quad Q_p = R_x U_p R_x^{-1}, \quad F_p = r^{-1}\operatorname{Im} Q_p, \quad A_p = \beta(1 - P_p),
   $$
   and $w_x = (1 + |x - y|_1)^{1/2}$. By (2), for every fixed $1 \le p_0 < \infty$,
   $$
   \|F_p\|_{p_0} + \|A_p\|_{p_0} \le C_{p_0}, \qquad \|W_e - 1\|_{p_0} \le C_{p_0} r w_x. \tag{3}
   $$
   With orthonormal imaginary quaternion basis $I_1, I_2, I_3$, define $D_e^a$ as differentiation of $U_e \mapsto \exp(s r R_x^{-1} I_a R_x) U_e$ at $s = 0$, $D_g^a = \sum_e g_e D_e^a$, and $V_g^a = D_g^a S$. Conditional Haar integration by parts gives
   $$
   \mathbb{E}[V_g^a H] = \mathbb{E}[D_g^a H] \tag{4}
   $$
   for every smooth local function $H$. Writing $L_{pe} = R_x \gamma_{pe} R_{u_e}^{-1}$ for the $W$-prefix around $p$ from its base $x$ to the tail $u_e$ of $e$ (where $\gamma_{pe}$ is the raw link prefix of length $\le 3$) and $J_{pe} = \operatorname{Ad}(L_{pe}) I_a$, we have
   $$
   V_g^a = \sum_{p, e \in \partial p} \sigma_{pe} g_e \, J_{pe} \cdot F_p. \tag{5}
   $$

3. **Cubical Hodge decomposition & base-case shell bound (#6489, §2–3).** Let $\mathcal{L} = d d^* + d^* d$ be the positive 4D lattice Laplacian, $G = \mathcal{L}^{-1}$ its fundamental solution ($|\nabla^j G(x)| \le C_j(1+|x|)^{-2-j}$), and $\chi$ a fixed even-in-each-coordinate smooth cutoff with $\chi \equiv 1$ on $[-1, 1]^4$ and $\operatorname{supp}\chi \subset (-2, 2)^4$. For $L \ge 8$, put $k_L(x) = \chi(x/L) G(x)$ and $\phi_L = \delta_0 - \mathcal{L} k_L$ (supported in $L-1 \le |x|_\infty \le 2L+1$, $\|\phi_L\|_\infty \le C L^{-4}$, $\|\phi_L\|_{\ell^1} \le C$). For any two-form $f = dg + d^* l$,
   $$
   F^a(f) = V_g^a + B, \qquad B = B_1 + B_2, \tag{6}
   $$
   where
   $$
   B_1 := \sum_e g_e \big((d^* F^a)_e - D_e^a S\big) = \sum_{p, e \in \partial p} \sigma_{pe} g_e (I_a - J_{pe}) \cdot F_p, \qquad B_2 := \sum_c l_c (d F^a)_c. \tag{7}
   $$
   The $\ell^1$ triangle inequality gives $\|B\|_p \le C_p r \sum_x w_x(|g(x)| + |l(x)|)$, which via odd reflection (#6489, §3) yields the **base-case shell bound** at $\theta_0 = 1/7$: for every fixed even $p \ge 2$ and every $M \ge 8$ with $M \le \beta^{1/7}$,
   $$
   \|H_y^a(M)\|_p \le C_p (M^{-2} + r M^{3/2}) \le C_p M^{-2}, \tag{8}
   $$
   where $H_y^a(M) := F^a(\tau_y \phi_M e^{ij})$ in any coordinate tree rooted at $y$. In particular, setting $M_0 := \lfloor \beta^{1/7} \rfloor$ gives
   $$
   \|B^{(p), c}\|_p + \|H_x^c(M_0)\|_p \le C_p r^{4/7} \tag{9}
   $$
   for the local Hodge decomposition $\delta_p = d g^{(p)} + d^* l^{(p)} + \tau_x \phi_{M_0} e^{ij}$ centered at any face $p$ with base $x$ in any coordinate tree rooted at $x$.

---

## 3. Reverse-Order Local-Tree Second-Stage IBP (Breaking the $\beta^{1/7}$ Barrier)

The bottleneck in #6489 is the $\ell^1$ triangle-inequality estimate $\|B\|_p \lesssim r L^{3/2}$, which forces $r L^{3/2} \le L^{-2} \iff L \le \beta^{1/7}$. We now replace this $\ell^1$ bound by a **Second-Stage Local IBP** that exploits two exact $SU(2)$ algebraic cancellations and an anisotropic 4D strip-decay bound.

### Lemma 1 (Reverse-order local-tree cancellation)

Fix a global coordinate tree $R_x$ rooted at $0$ with axis order $\pi = (\pi_1, \pi_2, \pi_3, \pi_4)$. For a given site $x \in \mathbb{Z}^4$, let $\tilde{R}_z$ be the **local** coordinate tree rooted at $x$ with the **exact reverse** axis order $\pi^{\mathrm{rev}} = (\pi_4, \pi_3, \pi_2, \pi_1)$, and let $\tilde{D}_{e'}^c$ denote the local link derivative at edge $e' = (z, k)$ along $\exp(s r \tilde{R}_z^{-1} I_c \tilde{R}_z)$.

1. For every edge $e' = (z, k)$ lying on the global tree path $R_x$ from $0$ to $x$ (whether traversed forward or backward), writing $P_{z \to x}$ for the suffix of $R_x$ from $z$ to $x$,
   $$
   M_z := P_{z \to x}^{-1} \tilde{R}_z^{-1} = 1 \qquad \text{identically.} \tag{10}
   $$
   Consequently, for every $a, c \in \{1, 2, 3\}$,
   $$
   \Big(\tilde{D}_{e'}^c \big(\operatorname{Ad}(R_x^{-1}) I_a\big)\Big)^c = \pm 2 r \big(I_c \times \operatorname{Ad}(R_x^{-1}) I_a\big) \cdot I_c = 0 \qquad \text{identically.} \tag{11}
   $$

2. For any neighbor $u_e$ with $|u_e - x|_1 \le 2$, raw prefix $\gamma_{pe}$ from $x$ to $u_e$ of length $\le 3$, and any edge $e' = (z, k)$ on $R_{u_e}$ at distance $s = |z - x|_1$ from $x$, the loop $M_z' := \gamma_{pe} (P_{z \to u_e}')^{-1} \tilde{R}_z^{-1}$ is a product of at most two thin strips of width $\le 2$ and length $\le s$. Hence for every $1 \le p_0 < \infty$,
   $$
   \|M_z' - 1\|_{p_0} \le C_{p_0} r (1 + s)^{1/2}, \qquad \Big\| \Big(\tilde{D}_{e'}^c \big(\operatorname{Ad}(\gamma_{pe} R_{u_e}^{-1}) I_a\big)\Big)^c \Big\|_{p_0} \le C_{p_0} r^2 (1 + s)^{1/2}. \tag{12}
   $$

**Proof.** Every suffix $P_{z \to x}$ of $R_x$ moves in order $(\pi_1, \pi_2, \pi_3, \pi_4)$, so its inverse $P_{z \to x}^{-1}$ moves from $x$ to $z$ in the exact reverse order $(\pi_4, \pi_3, \pi_2, \pi_1)$, which coincides edge-for-edge with $\tilde{R}_z$. Thus $M_z = \tilde{R}_z \tilde{R}_z^{-1} = 1$. Differentiating $U_{e'} \mapsto \exp(s r \tilde{R}_z^{-1} I_c \tilde{R}_z) U_{e'}$ in $R_x^{-1} = P_{z\to x}^{-1} P_{0\to z}^{-1}$ inserts $M_z \exp(\mp s r I_c) M_z^{-1} = \exp(\mp s r I_c)$ on the left of $R_x^{-1}$, yielding $\tilde{D}_{e'}^c(\operatorname{Ad}(R_x^{-1}) I_a) = \mp 2 r (I_c \times \operatorname{Ad}(R_x^{-1}) I_a)$, whose $c$-component vanishes identically. For (12), the two paths $\gamma_{pe} (P_{z\to u_e}')^{-1}$ and $\tilde{R}_z$ both move in order $\pi^{\mathrm{rev}}$ starting within distance $\le 2$, so their ratio is a product of at most two thin strips of width $\le 2$ and length $\le s$; (2) gives $\|M_z' - 1\|_{p_0} \le C_{p_0} r(1+s)^{1/2}$, and subtracting the vanishing leading term $(I_c \times v)\cdot I_c = 0$ leaves $O_{L^{p_0}}(r^2 (1+s)^{1/2})$. $\square$

### Lemma 2 (Anisotropic 4D strip-sum bound)

In a coordinate tree rooted at $0$ with axis order $\pi = (\pi_1, \pi_2, \pi_3, \pi_4)$, for every site $y \in \mathbb{Z}^4$ and every edge $e = (y, j)$, every edge $e'$ lying on the strip loop $W_e = R_y U_e R_{y+e_j}^{-1}$ satisfies $1 + |e'|_1 \ge |y_{\pi_1}|$. Consequently,
$$
\sum_{e' \text{ on strip at } y} (1 + |e'|_1)^{-3/2} \le C (1 + |y_{\pi_1}|)^{-1/2}. \tag{13}
$$
Furthermore, for any kernel $g$ satisfying $|g(y)| \le C (1 + |y|)^{-3}$ on $|y|_\infty \le 2L$ (or $|g(y)| \le C L^{-3}$ on $|y| \le 20L$ and $|g(y)| \le C L^3 |y|^{-6}$ on $|y| > 20L$),
$$
\sum_{y \in \mathbb{Z}^4} |g(y)| (1 + |y_{\pi_1}|)^{-1/2} \le C L^{1/2}. \tag{14}
$$

**Proof.** In order $(\pi_1, \pi_2, \pi_3, \pi_4)$, the paths $R_y$ and $R_{y+e_j}$ share the entire $\pi_1$-segment (up to at most one endpoint step when $j = \pi_1$ and $y_{\pi_1} < 0$), so every edge $e'$ after their divergence has $|e'_{\pi_1}| \ge \max(0, |y_{\pi_1}| - 1)$, hence $1 + |e'|_1 \ge |y_{\pi_1}|$. Along each of the at most three coordinate segments of the strip, $|e'|_1$ increases by $1$ per step from at least $|y_{\pi_1}| - 1$, so the 1D sum is bounded by $6 \sum_{s=0}^\infty (1 + |y_{\pi_1}| + s)^{-3/2} \le C (1 + |y_{\pi_1}|)^{-1/2}$. For (14), on each cubical shell $|y|_\infty = m$, $\sum_{|y|_\infty = m} (1 + |y_{\pi_1}|)^{-1/2} \le C (1+m)^{5/2}$: sites with $|y_{\pi_1}| = m$ contribute $O(m^3 \cdot m^{-1/2}) = O(m^{5/2})$, and sites with $|y_{\pi_1}| = j < m$ contribute $O(m^2 \sum_{j=0}^m (1+j)^{-1/2}) = O(m^{5/2})$. Thus $\sum_{m=0}^{2L} (1+m)^{-3}(1+m)^{5/2} \le C L^{1/2}$ (and for the third-difference kernel, $L^{-3} \sum_{m \le 20L} (1+m)^{5/2} + L^3 \sum_{m > 20L} m^{-7/2} \le C L^{1/2}$). $\square$

### Proposition 1 (Sharpened Hodge-error bound)

Let $f = dg + d^* l$ be any of the three two-forms used in Sections 4–5 at scale $8 \le L \le N = \lfloor \beta^{2/9} \rfloor$:
- (i) local replacement $\delta_p - \tau_0 \phi_L e^{12}$ ($|g|, |l| \le C(1+|x|)^{-3}$ on $|x| \le 2L+2$),
- (ii) third difference of $\phi_L e^{12}$ at separation $d_0 = 10L+1$ ($|g|, |l| \le C L^{-3}$ on $|x| \le 20L$ and $C L^3 |x|^{-6}$ on $|x| > 20L$),
- (iii) shell-to-shell kernel $\tau_{y_i}(\phi_L - \phi_N) e^{12}$ ($|g|, |l| \le C(L + |x - y_i|)^{-3}$ on $|x - y_i| \le 2N+2$).

Then for every fixed even integer $p \ge 2$,
$$
\|B\|_p \le C_p \left( r L^{1/4} + r^{11/7} L^{3/2} \right) \le C_p L^{-2} \left(\frac{L}{N}\right)^{9/4}. \tag{15}
$$
(In case (iii), $L$ on the right-hand side is replaced by $N$, giving $\|B\|_p \le C_p N^{-2}$.)

**Proof.** We bound $\|B_1\|_p$ and $\|B_2\|_p$ separately for fixed even $p \ge 2$.

**Part A: Bound on $B_1$.** For each face $p$ based at $x$, write $F_p = \operatorname{Ad}(R_x) \tilde{F}_p$, where $\tilde{F}_p = r^{-1} \operatorname{Im} U_p$ is the raw (local-tree-at-$x$) curvature. Then
$$
B_1 = \sum_{p, c} \tilde{\Phi}_p^c \tilde{F}_p^c, \qquad \tilde{\Phi}_p^c := \sum_{e \in \partial p} \sigma_{pe} g_e \Big(\operatorname{Ad}(R_x^{-1}) I_a - \operatorname{Ad}(\gamma_{pe} R_{u_e}^{-1}) I_a\Big)^c.
$$
Note $\|\tilde{\Phi}_p^c\|_{2p} \le C_p r w_x |g(x)|$. At each $p$, expand $\tilde{F}_p^c$ in the **reverse-order local tree** $\tilde{R}$ rooted at $x$ using the cutoff kernel $k_{M_0}$ at the base-case scale $M_0 = \lfloor \beta^{1/7} \rfloor$:
$$
\tilde{F}_p^c = V_{g^{(p)}}^c + B^{(p), c} + H_x^c(M_0), \qquad |g^{(p)}(z)| + |l^{(p)}(z)| \le C (1 + |z - x|)^{-3}, \quad |(d g^{(p)})_q| \le C (1 + |y - x|)^{-4}.
$$
Substituting this into $\mathbb{E}[B_1^p] = \sum_{p, c} \mathbb{E}[\tilde{\Phi}_p^c \tilde{F}_p^c B_1^{p-1}]$ and applying local IBP (4) to $V_{g^{(p)}}^c$ gives three contributions:

1. *Remainder terms $B^{(p), c} + H_x^c(M_0)$.* By Hölder and (9),
   $$
   \left| \sum_{p, c} \mathbb{E}\big[\tilde{\Phi}_p^c (B^{(p), c} + H_x^c(M_0)) B_1^{p-1}\big] \right| \le C_p \|B_1\|_p^{p-1} \sum_x r w_x |g(x)| \cdot r^{4/7} \le C_p \|B_1\|_p^{p-1} \, r^{11/7} L^{3/2}.
   $$

2. *Self-derivative Piece 1a: $\sum_{p, c} \mathbb{E}[(\tilde{D}_{g^{(p)}}^c \tilde{\Phi}_p^c) B_1^{p-1}]$.* By Lemma 1, the $O(r)$ contribution vanishes identically on $R_x$, and on $\gamma_{pe} R_{u_e}^{-1}$ it is $O_{L^{2p}}(r^2 (1 + s)^{1/2})$ at distance $s = |z - x|_1$. Summing against $|g^{(p)}(z)| \le C(1+s)^{-3}$ along the 1D path gives
   $$
   \|\tilde{D}_{g^{(p)}}^c \tilde{\Phi}_p^c\|_p \le C_p r^2 |g(x)| \sum_{s=0}^{\infty} (1+s)^{-5/2} \le C_p r^2 |g(x)|.
   $$
   Summing over $x$ yields $\le C_p \|B_1\|_p^{p-1} \cdot r^2 L$.

3. *Cross-derivative Piece 1b: $(p-1) \mathbb{E}[B_1^{p-2} \sum_{p, c} \tilde{\Phi}_p^c (\tilde{D}_{g^{(p)}}^c B_1)]$.* By Hölder, this is bounded by $(p-1) \|B_1\|_p^{p-2} \| \sum_{p,c} \tilde{\Phi}_p^c \tilde{D}_{g^{(p)}}^c B_1 \|_{p/2}$. Expanding $B_1 = \sum_{q, b'} \Phi_q^{b'} F_q^{b'}$ (with $y = \operatorname{base}(q)$ and $\|\Phi_q^{b'}\|_{2p} \le C_p r w_y |g(y)|$):
   - *Sub-piece 1b-i ($\tilde{D}_{g^{(p)}}^c$ hits $F_q^{b'}$).* The direct derivative on $U_q$ gives a unit vector times $(dg^{(p)})_q$ plus $O(r \tilde{w}_y (1+|x-y|)^{-3})$, and the frame derivative on $R_y$ gives $O(r \sum_{e \in R_y} |g^{(p)}(e)|)$.
     - Leading 4D Wick sum: $r^2 \sum_{x, y} w_x |g(x)| w_y |g(y)| (1 + |x - y|)^{-4} \le C r^2 \sum_{m=1}^{2L} m^{-2} \log(2+m) \le C r^2$.
     - Local-prefix sum: $O(r^3 L^{1/2})$.
     - Frame-derivative sum: since $\sum_x w_x |g(x)| (1 + |e - x|)^{-3} \le C (1 + |e|)^{-3/2}$ uniformly for all three kernels (splitting at $|x| \le |e|/2$, $|e-x| \le |e|$, $|e-x| > |e|$), summing over $e$ on the 1D path $R_y$ gives $O(1)$, and summing $w_y |g(y)|$ over $y$ gives $O(r^3 L^{3/2})$.
   - *Sub-piece 1b-ii ($\tilde{D}_{g^{(p)}}^c$ hits $\Phi_q^{b'}$).* We have $\|\tilde{D}_{g^{(p)}}^c \Phi_q^{b'}\|_{2p} \le C_p r |g(y)| \sum_{e' \text{ on strip at } y} (1 + |e' - x|)^{-3}$. Summing over $x$ first gives $\sum_x w_x |g(x)| (1+|e'-x|)^{-3} \le C(1+|e'|_1)^{-3/2}$. By Lemma 2, summing over $e'$ on the strip at $y$ gives $C(1 + |y_{\pi_1}|)^{-1/2}$, and summing $|g(y)|(1+|y_{\pi_1}|)^{-1/2}$ over $y$ gives $O(L^{1/2})$. Hence Sub-piece 1b-ii is bounded by $C_p r^2 L^{1/2}$.

Combining Pieces 1–3 into $\|B_1\|_p^p \le C_p \|B_1\|_p^{p-1}(r^{11/7} L^{3/2} + r^2 L) + C_p \|B_1\|_p^{p-2}(r^2 L^{1/2} + r^3 L^{3/2})$ and solving gives
$$
\|B_1\|_p \le C_p (r L^{1/4} + r^{11/7} L^{3/2} + r^{3/2} L^{3/4} + r^2 L) \le C_p (r L^{1/4} + r^{11/7} L^{3/2}).
$$

**Part B: Bound on $B_2$.** For each 3-cube $c$ based at $x$, expanding the exact lattice Bianchi identity $\prod_{m=1}^6 (L_{cm} Q_{f_m}^{\sigma_m} L_{cm}^{-1}) = 1$ in $r^{-1} \operatorname{Im}$ gives
$$
(d F^a)_c = \underbrace{\sum_{m=1}^6 \sigma_m (I_a - \operatorname{Ad}(L_{cm}) I_a) \cdot F_{f_m}}_{(d F^a)_{c,\mathrm{lin}}} - \underbrace{r \sum_{1 \le m < n \le 6} \sigma_m \sigma_n (F_{f_m} \times F_{f_n})^a}_{(d F^a)_{c,\mathrm{quad}}} + \tilde{\mathcal{R}}_c^a,
$$
with $\|\tilde{\mathcal{R}}_c^a\|_p \le C_p r^2 w_x$.
- The cubic remainder contributes $\le C_p r^2 \sum_x w_x |l(x)| \le C_p r^2 L^{3/2} \le C_p r L^{1/4}$.
- The linear part has the exact same structure as $B_1$ (with $|u_{f_m} - x|_1 \le 1$), so Part A bounds it by $C_p(r L^{1/4} + r^{11/7} L^{3/2})$.
- For the quadratic part, write $(F_{f_m} \times F_{f_n})^a = \sum_{b, b', d} \epsilon_{abb'} O_{bd}(u_m) \tilde{F}_{f_m}^d F_{f_n}^{b'}$ where $O(u_m) = \operatorname{Ad}(R_{u_m})$, and apply Second-Stage Local IBP in the reverse-order local tree at $u_m$:
  - Remainder terms $B^{(f_m), d} + H_{u_m}^d(M_0)$: $\le C_p r^{11/7} \sum_x |l(x)| \le C_p r^{11/7} L$.
  - Self-derivative Piece 1a: when $\tilde{D}_{g^{(f_m)}}^d$ hits $O_{bd}(u_m)$, the reverse-order identity gives $0$; when it hits $F_{f_n}^{b'}$, the leading coefficient is $\sum_{b,b',d} \epsilon_{abb'} O_{bd}(u_m) O_{b'd}(u_m) = \sum_{b,b'} \epsilon_{abb'} \delta_{bb'} = 0$ **identically** by orthogonality of $O(u_m)$, leaving $O(r w_x)$ and total cost $C_p r^2 L^{3/2}$.
  - Cross-derivative Piece 1b: $r^2 \sum_{c, c'} |l_c| |l_{c'}| (1+|x-y|)^{-4} = O(r^2)$, giving $O(r)$.

Finally, for $L \le N = \lfloor \beta^{2/9} \rfloor = \lfloor r^{-4/9} \rfloor$, we have $r L^{9/4} \le (L/N)^{9/4}$ and $r^{11/7} L^{7/2} = r^{1/63} (r^{14/9} L^{7/2}) \le r^{1/63} (L/N)^{7/2} \le (L/N)^{9/4}$ (exact margin $\frac{11}{7} - \frac{14}{9} = \frac{1}{63} > 0$). This proves (15). $\square$

---

## 4. Shell Bound and Frame Change at Scale $N = \lfloor \beta^{2/9} \rfloor$

Let $H_0^A(L) := F(\phi_L e^{12})$ in the tree $A$ with coordinate order $(1, 2, 3, 0)$ rooted at $0$, and let $H_0^B(L) := F(\phi_L e^{12})$ in the tree $B$ with coordinate order $(0, 1, 2, 3)$ rooted at $0$.

### Proposition 2 (Sharpened shell bound in both trees)

For every fixed even integer $p \ge 2$ and every $8 \le L \le N = \lfloor \beta^{2/9} \rfloor$,
$$
\|H_0^A(L)\|_p + \|H_0^B(L)\|_p \le C_p L^{-2}, \qquad \|H_0^B(L) - H_0^A(L)\|_p \le C_p (r + r^{11/7} L^{3/2}) \le C_p L^{-2} \left(\frac{L}{N}\right)^{9/4}. \tag{16}
$$

**Proof.**
1. *Bound in tree $A$ (with Second-Stage Local IBP on the reflection frame error):* Apply odd site reflection $\theta_1(x_0, x_1, x_2, x_3) = (x_0, -x_1, x_2, x_3)$ at $x_1 = 0$ to the third difference $Y = F^a(f)$ of four translated shells along $e_1$ at separation $d_0 = 10L+1$ (#6489, §3.2–3.3). By Proposition 1(ii), $\|B\|_p \le C_p L^{-2}$; moreover, in $\mathbb{E}[Y^p] = (p-1)\mathbb{E}[(D_g^a Y) Y^{p-2}] + \mathbb{E}[B Y^{p-1}]$, we have $\langle dg, f \rangle \le C L^{-4}$ and $\|D_g^a Y - \langle dg, f \rangle\|_{p/2} \le C_p r L^{-2} \le C_p L^{-4}$ (since $r L^2 \le 1$ up to $L \le \beta^{1/4}$, exact margin $1 - 4\theta = 1/9 > 0$). Solving the Hölder quadratic gives $\|Y\|_p \le C_p L^{-2}$.

   To pass from $\|Y\|_p \le C_p L^{-2}$ to $\|H_0^A(L)\|_p \le C_p L^{-2}$ up to $L \le N = \lfloor \beta^{2/9} \rfloor$ without incurring the naive $\ell^1$ reflection error $r\sqrt{L}$ (which only closes up to $\beta^{1/5}$), we evaluate the exact reflection frame error and bound it by Second-Stage Local IBP. Since axis $1$ is the first axis of tree $A$, shifting the root along $e_1$ from $0$ to $h e_1$ conjugates the 3-vector $H^{(0)}(L)$ by the orthogonal rotation $\operatorname{Ad}(U_{[0 \to h e_1]}) \in SO(3)$ identically (zero error), so each of the three odd reflections reduces to reflecting a shell $H_c^{A, a}(L)$ centered at $c = c_1 e_1$ ($3L \le c_1 \le C_0 L$, supported in $x_1 > 0$) across $x_1 = 0$. Under $\theta_1$, $\theta_1(R_x^{(0)}) = R_{\theta_1 x}^{(0)}$ and $\theta_1(U_{(x, 12)}) = U_{(\theta_1 x, -e_1)} U_{(y, 12)}^{-1} U_{(\theta_1 x, -e_1)}^{-1}$ where $y := \theta_1 x - e_1$; hence
   $
   \theta_1\big(Q_{(x, 12)}^{(0)}\big) = W_{(y, e_1)}^{-1} \big(Q_{(y, 12)}^{(0)}\big)^{-1} W_{(y, e_1)}, \qquad \theta_1\big(F_{(x, 12)}^A\big) = -\operatorname{Ad}\big(W_{(y, e_1)}^{-1}\big) F_{(y, 12)}^A,
   $
   with $W_{(y, e_1)} = R_y^{(0)} U_{(y, e_1)} (R_{y+e_1}^{(0)})^{-1}$. Summing against $\phi_L(x - c) = \phi_L(y - c')$ (where $c' = (-c_1 - 1) e_1$, by evenness of $\phi_L$ in each coordinate) gives the exact reflection identity
   $
   \theta_1\big(H_c^{A, a}(L)\big) + H_{c'}^{A, a}(L) = \mathcal{E}_{\mathrm{refl}}(c) := \sum_y \phi_L(y - c') \Big(I - \operatorname{Ad}\big(W_{(y, e_1)}^{-1}\big)\Big)_{ab} F_{(y, 12)}^{A, b} = \sum_{y, d} \tilde{\Psi}_y^d \tilde{F}_{(y, 12)}^d,
   $
   where $\tilde{\Psi}_y^d := \phi_L(y - c') \big(\operatorname{Ad}((R_y^{(0)})^{-1}) I_a - \operatorname{Ad}(U_{(y, e_1)} (R_{y+e_1}^{(0)})^{-1}) I_a\big)^d$ satisfies $\|\tilde{\Psi}_y^d\|_{2p} \le C_p L^{-4} \cdot r w_y \le C_p r L^{-7/2}$ (since $|y|_1 \le C L$ on the shell around $c'$). Expanding each $\tilde{F}_{(y, 12)}^d = V_{g^{(y)}}^d + B^{(y), d} + H_y^d(M_0)$ in the reverse-order local tree $\tilde{R}$ rooted at $y$ at scale $M_0 = \lfloor \beta^{1/7} \rfloor$ and applying local IBP (4) in $\mathbb{E}[\mathcal{E}_{\mathrm{refl}}^p]$ yields:
   - *Remainder terms $B^{(y), d} + H_y^d(M_0)$:* $L^4 \cdot (r L^{-7/2}) \cdot r^{4/7} = r^{11/7} L^{1/2}$ (margin $\frac{11}{7} - \frac{4}{9}(\frac{1}{2} + 2) = \frac{29}{63} > 0$).
   - *Self-derivative Piece 1a:* by Lemma 1, $(\tilde{D}_{e'}^d \operatorname{Ad}((R_y^{(0)})^{-1}) I_a)^d = 0$ identically on $R_y^{(0)}$; on the prefix link $U_{(y, e_1)}$ (where $\tilde{R}_y = 1$), $\tilde{D}_{(y, e_1)}^d (\operatorname{Ad}(U_{(y, e_1)} (R_{y+e_1}^{(0)})^{-1}) I_a)^d = 2 r (I_d \times v) \cdot I_d = 0$ identically; and on every edge $e'$ of $R_{y+e_1}^{(0)}$ at distance $s$ from $y$, Lemma 1(2) gives $O_{L^{2p}}(r^2 (1+s)^{1/2})$. Summing against $|g^{(y)}(z)| \le C(1+s)^{-3}$ along the 1D path gives $\|\tilde{D}_{g^{(y)}}^d \tilde{\Psi}_y^d\|_p \le C_p r^2 L^{-4}$, and summing over $O(L^4)$ shell sites gives $O(r^2)$ (margin $2 - \frac{8}{9} = \frac{10}{9} > 0$).
   - *Cross-derivative Piece 1b:* writing $\mathcal{E}_{\mathrm{refl}} = \sum_{z, b} \Psi_z^b F_{(z, 12)}^{A, b}$ with $\|\Psi_z^b\|_{2p} \le C_p r L^{-7/2}$:
     - *Sub-piece 1b-i ($\tilde{D}_{g^{(y)}}^d$ hits $F_{(z, 12)}^{A, b}$):* the direct 4D Wick sum is $L^4 (r L^{-7/2})^2 \log L = r^2 L^{-3} \log L$, the local-prefix sum is $r^3 L^{-3/2}$, and the frame derivative on $R_z^{(0)}$ (length $O(L)$, using $\sum_y r L^{-7/2}(1+|e-y|)^{-3} \le C r L^{-5/2}$ on the shell) gives $L^4 (r L^{-7/2}) \cdot r \cdot L (r L^{-5/2}) = r^3 L^{-1}$.
     - *Sub-piece 1b-ii ($\tilde{D}_{g^{(y)}}^d$ hits $\Psi_z^b$):* differentiating the strip $W_{(z, e_1)}$ (length $O(L)$) and summing over $y$ first gives $L^4 (r L^{-4}) \cdot L (r L^{-5/2}) = r^2 L^{-3/2}$.
     Taking square roots yields $O(r L^{-3/4} + r^{3/2} L^{-1/2})$ (margins $1 - \frac{4}{9}(-\frac{3}{4} + 2) = \frac{4}{9} > 0$ and $\frac{3}{2} - \frac{4}{9}(-\frac{1}{2} + 2) = \frac{5}{6} > 0$).

   Solving the Hölder inequality gives
   $
   \|\mathcal{E}_{\mathrm{refl}}(c)\|_p \le C_p \big(r L^{-3/4} + r^{11/7} L^{1/2} + r^{3/2} L^{-1/2} + r^2\big) \le C_p L^{-2} \left(\frac{L}{N}\right)^{9/4}
   $
   for all $8 \le L \le N = \lfloor \beta^{2/9} \rfloor$. Therefore odd reflection (#6489, §3.2–3.3) yields $\|H_0^A(L)\|_p \le C_p (\|Y\|_p + \|\mathcal{E}_{\mathrm{refl}}\|_p) \le C_p L^{-2}$.
2. *Frame change $\Delta := H_0^{B,a}(L) - H_0^{A,a}(L)$:* At each $x$ in the shell $L-1 \le |x|_\infty \le 2L+1$, $Q_x^B = \Omega_x Q_x^A \Omega_x^{-1}$ with $\Omega_x = R_x^B (R_x^A)^{-1}$, so
   $$
   \Delta = \sum_x \sum_{b=1}^3 \Psi_x^b F_x^{A, b}, \qquad \Psi_x^b := \phi_L(x) (\Omega_x - I)_{ab}.
   $$
   Slicing the $O(L) \times O(L)$ coordinate-swap rectangle into $O(L)$ thin strips of length $O(L)$ gives $\|\Omega_x - I\|_{2p} \le C_p r L^{3/2}$, hence $\|\Psi_x^b\|_{2p} \le C_p r L^{-5/2}$. Applying Second-Stage Local IBP to $F_x^{A, b}$ at scale $M_0 = \lfloor \beta^{1/7} \rfloor$:
   - Remainder terms $B^{(x)} + H_x(M_0)$: $L^4 \cdot (r L^{-5/2}) \cdot r^{4/7} = r^{11/7} L^{3/2}$.
   - Self-derivative Piece 1a: $\|\tilde{D}_{g^{(x)}}^c \tilde{\Psi}_x^c\|_p \le C_p r L^{-4} \sum_{s=0}^{O(L)} (1+s)^{-3} \le C_p r L^{-4}$; summing over $O(L^4)$ shell sites gives $O(r)$.
   - Cross-derivative Piece 1b: 4D Wick sum gives $(r L^{-5/2})^2 L^4 \log L = r^2 L^{-1} \log L$; $\tilde{D}_{g^{(x)}}^c \Psi_y$ gives $L^4 (r L^{-5/2})(r L^{-4}) L^2 = r^2 L^{-1/2}$; taking square roots gives $O(r L^{-1/4})$.
   Hence $\|\Delta\|_p \le C_p(r + r^{11/7} L^{3/2}) \le C_p L^{-2}(L/N)^{9/4}$, and $\|H_0^B(L)\|_p \le \|H_0^A(L)\|_p + \|\Delta\|_p \le C_p L^{-2}$. $\square$

---

## 5. Local Replacement, Joint Covariance, Spectral Windows, and Mass Bound

Work exclusively in the **time-first tree $B$** (coordinate order $(0, 1, 2, 3)$) rooted at $y = 0$. Crucially, for $z = t e_0$ along the time axis, the tree $B$ rooted at $z$ satisfies $R_x^{(y)} = U_{[y \to z]} R_x^{(z)}$ **identically** for all $x \in \mathbb{Z}^4$, so $|H_z^{(y)}(L)|^2 = |H_z^{(z)}(L)|^2$ **with zero frame-change error**.

1. **Local replacement (#6489, §4 with Proposition 1(i) & Proposition 2).** For $p = (y, 12)$ and $8 \le L \le N = \lfloor \beta^{2/9} \rfloor$, let $Z_a = F_p^a - V_g^a$. By Proposition 1(i) and Proposition 2,
   $$
   \|Z_a - H_y^{B,a}(L)\|_4 \le C L^{-2} (L/N)^{9/4}, \qquad \|Z_a\|_4 + \|H_y^{B,a}(L)\|_4 \le C L^{-2}.
   $$
   Applying two same-color differentiations (exact identity #6489 eq. (15) and eq. (9)) together with the exact quaternion action identity $A_p = \frac{1}{2}\sum_a (F_p^a)^2 + \frac{1}{2} r^2 A_p^2$ yields a local proxy $B_y = c_L + \frac{1}{2} |H_y^B(L)|^2 + E_y$ supported in the box of radius $2L+6$ around $y$, agreeing with $A_p$ against all exterior cylinders $J$, with
   $$
   \|E_y\|_2 \le C \left( L^{-4} (L/N)^{9/4} + r^2 \right) \le C L^{-4} (L/N)^{9/4}.
   $$
   For $t \ge 64$ and $L = \lfloor t/8 \rfloor \le N$, the boxes around $y = 0$ and $z = t e_0$ are disjoint ($4L + 12 < t$), giving
   $$
   \operatorname{Cov}(A_{p_0}, A_{p_t}) = \frac{1}{4} \operatorname{Cov}\big(|H_0^B(L)|^2, |H_{t e_0}^B(L)|^2\big) + O\big(L^{-8} (L/N)^{9/4}\big). \tag{17}
   $$

2. **Joint 4-point covariance (#6489, §5 with Proposition 1(iii)).** Let $f_i = \tau_{y_i} \phi_L e^{12}$ ($y_i \in \{0, t e_0\}$) and $X_i = F^{a_i}(f_i)$ in tree $B$ rooted at $0$. Using $h_i = \tau_{y_i}(k_N - k_L) e^{12}$, $g_i = d^* h_i$, $l_i = d h_i$, Proposition 1(iii) and Proposition 2 (evaluated in tree $B$ rooted at $y_i$ and conjugated to root $0$ by exact $U_{[0\to y_i]}$) give
   $$
   X_i = V_{g_i}^{a_i} + \epsilon_i, \qquad \|\epsilon_i\|_4 \le C N^{-2}. \tag{18}
   $$
   For the derivative error (#6489, eq. (19)), since $r \le N^{-9/4} \le N^{-2}$ (exact margin $1 - 4\theta = 1/9 > 0$),
   $$
   \|D_{g_i}^{a_i} X_j - \delta_{a_i a_j} \langle dg_i, f_j \rangle\|_2 \le C r L^{-2} \le C N^{-2} L^{-2}. \tag{19}
   $$
   Applying IBP (4) to two- and four-point products gives Wick factorization up to $O(N^{-2} L^{-6})$, and exact cross-kernel shell invariance ($\Pi \mathcal{L} = d d^*$ with disjoint supports) gives $\langle \Pi f_0, f_t \rangle = K(t) = \frac{1}{\pi^2 t^4} + O(t^{-6})$. Summing over the 3 equal colors ($3 \cdot \frac{1}{4} \cdot 2 = \frac{3}{2}$) yields
   $$
   t^8 \beta^2 C_b(t) = \frac{3}{2\pi^4} + O\left(t^{-2} + \left(\frac{t}{N}\right)^2\right), \qquad 64 \le t \le N = \lfloor \beta^{2/9} \rfloor, \tag{20}
   $$
   proving **Theorem 1(1)**.

3. **Spectral windows, plaquette mass, and one-plaquette expectation (#6489, §6).**
   - Tilting $\rho_\beta$ by $e^{-s E}$ and applying moment convergence on $t = k n$ with $n = o(\beta^{2/9})$ yields $n^8 \beta^2 \rho_\beta([u/n, v/n]) \to D (v^8 - u^8)/8!$, with uniform positive upper and lower bounds for $0 < u < v$, $n \ge n_0(u, v)$, and $\beta \ge B(u, v) n^{9/2}$, proving **Theorem 1(2)**.
   - Taking $t = \lfloor c_0 N \rfloor$ (for sufficiently small fixed $c_0 > 0$) in (20) gives $C_b(2t)/C_b(t) \ge c > 0$, while $C_b(2t)/C_b(t) \le \lambda_*^t$ by the spectral representation; hence $0 \le m_P(b) = -\log \lambda_* \le C / N \le C' \beta_W^{-2/9}$, proving **Theorem 1(3)**. (Equivalently, $\rho_\beta([1/n, 2/n]) > 0$ for $n \asymp \beta^{2/9}$ gives $m_P(b) \le 2/n = O(\beta^{-2/9})$.)
   - Evaluating the deterministic constant in the local proxy $B_y$ at $L = N = \lfloor \beta^{2/9} \rfloor$ gives $\beta \mathbb{E}(1 - P_p) = \frac{3}{2} \|\Pi \delta_p\|_{\ell^2}^2 + O(N^{-4}) = \frac{3}{4} + O(\beta^{-8/9})$, proving **Theorem 1(4)**. $\square$

---

## 6. Exact Rational Verification & Reproducibility

Every exact algebraic, combinatorial, quaternion, odd-reflection, 4D cubical Hodge, anisotropic strip, and rational power-counting certificate in this proof—together with 6 failing negative controls (including explicit rejection of the naive $\ell^1$ reflection error $r\sqrt{L}$ at $\theta = 2/9$) and `-O` assertion rejection—is verified deterministically in pure Python 3 standard library (`fractions.Fraction`, zero external dependencies):

```bash
python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c6/verify_certificate.py
```

Expected final line: `ALL_CHECKS_PASSED in <t>s` (exit code 0; running with `-O` exits with code 2).
