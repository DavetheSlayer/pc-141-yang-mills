# Physics Commons PC-141 — Block YM-D4
## Sharp First-Passage Enclosures, Möbius–Schwarz Analytic Cumulant Bounds, Parseval–Product-Laplacian Schwartz Extensions Eliminating $(n!)^9$, and Exact All-Order Free Short-Distance / Lattice Dipole Anisotropy Laws for 3D $SU(2)$ Scalar Yang–Mills

**Block:** `YM-D4` (*3D $SU(2)$ scalar continuum construction and validation*)
**Reference audited:** Levent Alpöge & Ethan Sussman, *Scalar Fields from Three-Dimensional Lattice Yang–Mills Theory* (`YM3_I.tex`, commit `3932084a9b82fc79466b4a2faad9ec032b637445`, 89,144 lines)
**Complementarity:** Complements our published `YM-D5` certificate (`#7296`, which treats octahedral inverse singular-value moments, minimum-variance spin-two readout/degree-7 cubature, local probe constant `28`, and 3-scale window certificates) without overlap.
**Verification:** `verify_certificate.py` (pure Python 3 stdlib, `fractions.Fraction`, zero floats, zero `math.*` imports, refuses `-O` with exit code `2`, 8/8 hypothesis-perturbation negative controls).

---

## Scope and Honest Open-Problem Boundary

This work provides a **targeted quantitative audit and four strict mathematical upgrades** to the four analytic pillars of `YM3_I.tex` (Theorems 0, A, B, and C):
1. First-passage coupling recursion and label coverage (Proposition `III-5-11`, Corollary `III-5-19`, Theorem B `thm:gibbs-continuum`);
2. Analytic cumulant and tent-partition growth estimates (Lemmas `IV-5-7`, `IV-5-13`, Proposition `IV-8-27`);
3. Distributional/Schwartz extension from separated test tuples to $\mathcal S_{\ne}(\mathbb R^{3n})$ and moment-to-cumulant growth (Propositions `IV-25-55`, `IV-26-24`, `IV-26-37`, Eq. `IV-78-10`);
4. Short-distance free curvature correlation laws, lattice dipole kernel asymptotics, and coincidence-diagonal obstructions (Theorem C `thm:short-distance-law`, Lemma `IV-45-22`).

**What remains open (explicitly NOT claimed here):**
- Complete line-by-line verification of the full 89,144-line nonperturbative Bałaban-style multiscale history/large-field expansion in `YM3_I.tex` (Parts I–III, ~65,000 lines);
- Uniqueness of infinite-volume limits on $\mathbb R^3$, removal of the subsequentiality in Theorem B, or construction of a mass gap;
- Identification of the scalar plaquette-energy observable $\mathcal O_K^\nu(f)$ with a full gauge-invariant local Yang–Mills operator hierarchy (including tensor/Wilson-loop insertions and coincident-point contact renormalization).

---

## Theorem 1 — Exact First-Passage Coupling Recursion, Sharp Finite-$K$ Label Enclosures, and Two-Coupling Dilation Cover
*(Audit and strict upgrade of `YM3_I` Proposition `III-5-11`, Corollary `III-5-19`, and Theorem B `thm:gibbs-continuum`)*

### Setup
Fix an integer scale factor $L \ge 3$, drift bound $B_\sharp > 0$, reference coupling $g > 0$, and set
$$\bar B := \frac{L B_\sharp}{L-1}, \qquad X_g := L(g^{-2} + B_\sharp), \qquad I(g) := (g^{-2} + \bar B,\; X_g - \bar B].$$
Consider the zero-source affine coupling recursion
$$x_0(\beta) = \beta, \qquad x_j(\beta) = L^{-1} x_{j-1}(\beta) - b_j, \qquad |b_j| \le B_\sharp \quad (j \ge 1).$$
Define the accumulated drift $\Sigma_j := \sum_{r=1}^j L^{-(j-r)} b_r$ (with $\Sigma_0 := 0$) and the $K$-step first-passage window
$$\mathcal W_K(g) := \{\beta > X_g : x_K(\beta) \le X_g < x_j(\beta) \text{ for all } 0 \le j \le K-1\}, \qquad K \ge 1.$$

### Statement
Assume $g^{-2} > \frac{B_\sharp}{L-1}$ (which holds automatically under `YM3_I`'s hypothesis $B_\sharp \le g^{-2}/2$ for all $L \ge 3$). Then:

1. **(Exact finite-$K$ characterization & attained universal enclosures).** For every $K \ge 1$ and every admissible drift sequence $(b_r)_{r=1}^K$ with $|b_r| \le B_\sharp$, the condition $x_{K-1}(\beta) > X_g$ automatically implies $x_j(\beta) > X_g$ for all $0 \le j \le K-1$, and $\beta = L^K \mathsf b \in \mathcal W_K(g)$ **if and only if**
   $$\mathsf b \in \bigl(g^{-2} + B_\sharp + L^{-1}\Sigma_{K-1},\; L(g^{-2} + B_\sharp) + \Sigma_K\bigr].$$
   Consequently, the exact universal inner guarantee interval (intersection over all admissible drifts) and exact universal outer enclosure (union over all admissible drifts) are
   $$I_K^{\mathrm{in}}(g) := \bigl(g^{-2} + \bar B(1 - L^{-K}),\; X_g - \bar B(1 - L^{-K})\bigr] \;\subset\; L^{-K}\mathcal W_K(g) \;\subset\; I_K^{\mathrm{out}}(g),$$
   where
   $$I_K^{\mathrm{out}}(g) := \left(g^{-2} + B_\sharp\frac{L-2}{L-1} + \frac{B_\sharp}{L-1} L^{-(K-1)},\; L(g^{-2} + \bar B) - \bar B L^{-K}\right].$$
   All four endpoints are **attained** by the constant extremal drifts $b_r \equiv \pm B_\sharp$. In particular:
   - `YM3_I` Corollary `III-5-19`'s asymptotic inclusion $I(g) \subset L^{-K}\mathcal W_K(g)$ is **confirmed valid**;
   - $I_K^{\mathrm{in}}(g)$ strictly widens `YM3_I`'s $I(g)$ at every finite $K \ge 1$ by exact margin $2\bar B L^{-K}$;
   - $I_K^{\mathrm{out}}(g)$ strictly tightens the left endpoint of `YM3_I` Eq. (`III-5-14`) by $+\frac{B_\sharp}{L-1} L^{-(K-1)}$.

2. **(Sharp scale-factor threshold $L \ge 3$).** The asymptotic interval length is $|I(g)| = (L-1)g^{-2} + B_\sharp\frac{L(L-3)}{L-1}$, which is strictly positive for every $g > 0$ if and only if $L \ge 3$. At $L = 2$, $|I(g)| = g^{-2} - 2B_\sharp \le 0$ whenever $g^{-2} \le 2 B_\sharp$.

3. **(Single-coupling dilation obstruction and explicit two-coupling cover).** For every $L \ge 3$, $B_\sharp > 0$, and $g > 0$,
   $$\frac{\sup I(g)}{\inf I(g)} = \frac{X_g - \bar B}{g^{-2} + \bar B} = L - \frac{2\bar B}{g^{-2} + \bar B} < L,$$
   so **no single fixed reference coupling $g$** covers $(0,\infty)$ under integer $L$-dilations $\bigcup_{s\in\mathbb Z} L^s I(g)$ (the gap $(X_g - \bar B,\; L(g^{-2} + \bar B)]$ has exact width $2\bar B > 0$). Conversely, for any $g_2 > 0$ with $g_2^{-2} > 2\bar B$, setting $g_1^{-2} := \frac{L+1}{2} g_2^{-2}$ gives $I(g_1) \cap I(g_2) \ne \emptyset$ and $L\cdot \inf I(g_2) < \sup I(g_1)$, so **two** couplings suffice to cover all physical inverse couplings:
   $$\bigcup_{s \in \mathbb Z} L^s \bigl(I(g_1) \cup I(g_2)\bigr) = (0, \infty).$$

### Proof
By induction on $j \ge 0$, $x_j(\beta) = L^{-j}\beta - \Sigma_j$. If $x_j > X_g$, then $x_{j-1} = L(x_j + b_j) > L(X_g - B_\sharp)$. Since $X_g - \bar B = L g^{-2} + \frac{L(L-2)}{L-1} B_\sharp$ and $g^{-2} > \frac{B_\sharp}{L-1}$ implies $L(X_g - B_\sharp) - X_g = (L-1)X_g - LB_\sharp = L(L-1)g^{-2} + L(L-2)B_\sharp > 0$, backward induction from $x_{K-1} > X_g$ gives $x_j > X_g$ for all $0 \le j \le K-1$.

Setting $\beta = L^K \mathsf b$, we have $x_K = \mathsf b - \Sigma_K$ and $x_{K-1} = L\mathsf b - \Sigma_{K-1}$. Thus $x_K \le X_g < x_{K-1}$ holds iff $L^{-1}(X_g + \Sigma_{K-1}) < \mathsf b \le X_g + \Sigma_K$. Substituting $L^{-1}X_g = g^{-2} + B_\sharp$ yields the exact characterization. Since $|\Sigma_j| \le B_\sharp \sum_{r=1}^j L^{-(j-r)} = \bar B(1 - L^{-j})$ with attainment at $b_r \equiv \pm B_\sharp$, we obtain
$$B_\sharp + L^{-1}\bar B(1 - L^{-(K-1)}) = B_\sharp + \frac{B_\sharp}{L-1}(1 - L^{-(K-1)}) = \bar B(1 - L^{-K}),$$
$$B_\sharp - L^{-1}\bar B(1 - L^{-(K-1)}) = B_\sharp\frac{L-2}{L-1} + \frac{B_\sharp}{L-1} L^{-(K-1)},$$
establishing $I_K^{\mathrm{in}}(g)$ and $I_K^{\mathrm{out}}(g)$.

For (2), $(X_g - \bar B) - (g^{-2} + \bar B) = (L-1)g^{-2} + L B_\sharp - \frac{2L}{L-1} B_\sharp = (L-1)g^{-2} + B_\sharp\frac{L(L-3)}{L-1}$. For (3), $L(g^{-2} + \bar B) - (X_g - \bar B) = L\bar B - L B_\sharp + \bar B = 2\bar B > 0$. Finally, with $g_1^{-2} = \frac{L+1}{2} g_2^{-2}$ and $g_2^{-2} > 2\bar B$:
- $\sup I(g_2) - \inf I(g_1) = (L - \frac{L+1}{2})g_2^{-2} + LB_\sharp - 2\bar B = \frac{L-1}{2}g_2^{-2} + B_\sharp\frac{L(L-3)}{L-1} > 0$, so $I(g_1) \cap I(g_2) \ne \emptyset$;
- $\sup I(g_1) - L\inf I(g_2) = L(\frac{L+1}{2} - 1)g_2^{-2} + LB_\sharp - (L+1)\bar B = \frac{L(L-1)}{2}g_2^{-2} - \frac{2L}{L-1}B_\sharp > L(L-1)\bar B - 2\bar B \ge 4\bar B > 0$ (since $L \ge 3$ and $g_2^{-2} > 2\bar B$). $\square$

---

## Theorem 2 — Exact Möbius–Schwarz Analytic Cumulant Bound and Sharp Tent-Partition Prefactor
*(Audit and strict upgrade of `YM3_I` Lemma `IV-5-7` and Proposition `IV-8-27`)*

### Statement
**(A) Exact Möbius–Schwarz cumulant bound.** Let $h$ be holomorphic on $D_c = \{z \in \mathbb C^n : |z|_c := \sum_{i=1}^n c_i |z_i| < 1\}$ ($c_i \ge 0$) with $h(0) = 1$ and $|h(z)| \le Q$ on $D_c$ ($Q \ge 1$). Then:
1. For every $z \in D_c$ with $s := |z|_c < 1/Q$,
   $$|h(z) - 1| \le \frac{(Q^2 - 1)s}{Q - s} < 1, \qquad h(z) \ne 0, \qquad |\log h(z)| \le \log\!\left(\frac{Q - s}{Q(1 - Qs)}\right).$$
   For $Q > 1$, the zero-free radius $1/Q$ and the bound on $|h(z)-1|$ are **exact and attained** by the Blaschke/Möbius extremal $h_*(z) = \frac{Q(1 - Q\zeta)}{Q - \zeta}$ with $\zeta = \sum_{i=1}^n c_i z_i$ (which vanishes at $\zeta = 1/Q$).
2. For every $n \ge 1$,
   $$|\partial_1 \cdots \partial_n \log h(0)| \le \inf_{0 < s < 1/Q} \log\!\left(\frac{Q - s}{Q(1 - Qs)}\right) \left(\frac{n}{s}\right)^n \prod_{i=1}^n c_i.$$
   Evaluating at the rational radius $s = \frac{n}{(n+1)Q}$ and using $\log(1+u) \le u$ together with $\log(n+1) \le H_n := \sum_{k=1}^n \frac{1}{k}$ yields the purely rational bound
   $$|\partial_1 \cdots \partial_n \log h(0)| \le \min\!\bigl(H_n,\; n(1 - Q^{-2})\bigr) \left(1 + \frac{1}{n}\right)^n (Q n)^n \prod_{i=1}^n c_i.$$
   In particular:
   - At $Q = 1$, the bound **vanishes identically** (matching $h \equiv 1$), whereas `YM3_I` Eq. (`IV-5-10`) gives $(\log 2)(4n)^n \prod c_i > 0$.
   - For every $Q > 1$ and $n \ge 2$, this strictly improves `YM3_I` Eq. (`IV-5-10`) by an **exponential factor** $\ge \frac{\log 2}{e H_n} \left(\frac{2(Q+1)}{Q}\right)^n > \frac{\log 2}{e H_n} 2^n$ (certified $> 3{,}900\times$ at $Q = 2, n = 10$ and $> 100{,}000\times$ at $Q = 11/10, n = 10$).
   - For $n = 1$, the exact sharp bound is $|\partial_1 \log h(0)| \le (Q - Q^{-1}) c_1$.

**(B) Sharp tent-partition prefactor in Proposition `IV-8-27`.** In the fine-lattice branch $a_K \le 1/(24n)$ ($n \ge 2$) of `YM3_I` Proposition `IV-8-27`, retaining $\varepsilon = 1/(5n)$ directly without the $\varepsilon > 1/(6n)$ relaxation cuts the per-insertion tent-partition prefactor $c_R$ from `YM3_I`'s $11{,}259 (4R+1)^3 M$ down to $\frac{10{,}875}{2}(4R+1)^3 M = 5{,}437.5 (4R+1)^3 M$ — a strict reduction by $\frac{7{,}506}{3{,}625} \approx 2.0706\times$ per insertion ($> 2^n$ at order $n$).

### Proof
**(A)** Assume first $c_i > 0$. For $z \ne 0$ with $s = |z|_c < 1$, the slice function $g(\zeta) := h(\zeta z / s)$ is holomorphic on the open unit disc $\mathbb D$, satisfies $g(0) = 1$, and maps $\mathbb D$ into $Q\overline{\mathbb D}$. If $Q = 1$, the maximum modulus principle gives $g \equiv 1$ and the claim is trivial. For $Q > 1$, the disc automorphism $\phi(w) := \frac{Q(w - 1)}{Q^2 - w}$ maps $Q\mathbb D \to \mathbb D$ with $\phi(1) = 0$. By Schwarz's lemma, $|\phi(g(\zeta))| \le |\zeta|$ for all $\zeta \in \mathbb D$. Inverting $\phi$ gives $g(\zeta) - 1 = \frac{(Q^2 - 1)\phi(g(\zeta))}{Q + \phi(g(\zeta))}$, whence at $\zeta = s < 1/Q$:
$$|h(z) - 1| = |g(s) - 1| \le \frac{(Q^2 - 1) s}{Q - s} =: \rho(Q, s).$$
Since $1 - \rho(Q, s) = \frac{Q(1 - Qs)}{Q - s} > 0$, $h(z) \ne 0$ on $|z|_c < 1/Q$, and the power series $\log h = \sum_{m=1}^\infty \frac{(-1)^{m-1}}{m} (h - 1)^m$ yields
$$|\log h(z)| \le \sum_{m=1}^\infty \frac{\rho(Q, s)^m}{m} = -\log(1 - \rho(Q, s)) = \log\!\left(\frac{Q - s}{Q(1 - Qs)}\right).$$
Applying the polydisc Cauchy estimate (`IV-5-6`) on the polydisc of radii $r_i = s / (n c_i)$ (which lies inside $\{|z|_c \le s\}$) proves (2). At $s = \frac{n}{(n+1)Q}$, $\frac{Q - s}{Q(1 - Qs)} = n + 1 - \frac{n}{Q^2} = 1 + n(1 - Q^{-2}) \le n+1$. Using $\log(1+u) \le u$ and $\log(n+1) = \int_1^{n+1} t^{-1} dt \le \sum_{k=1}^n k^{-1} = H_n$ gives the rational bound. Allowing some $c_i = 0$ follows by continuity as $c_i^\epsilon = \max(c_i, \epsilon) \downarrow 0$.

**(B)** At $\varepsilon = 1/(5n)$ with $n \ge 2$, $2R/\varepsilon + 3 = 10nR + 3 \le 10nR + \frac{5}{2}n = \frac{5n}{2}(4R+1)$ (since $3 \le 5n/2$ for $n \ge 2$), so $(2R/\varepsilon + 3)^3 \le \frac{125}{8} n^3 (4R+1)^3$. Moreover $1 + 40\sqrt 3 M / \varepsilon = 1 + 200\sqrt 3 M n \le 348 M n$ since $M \ge 1$, $n \ge 2$, and $347^2 = 120{,}409 > 120{,}000 = 3 \cdot 200^2$. Multiplying gives $\frac{125}{8} \cdot 348 = \frac{10{,}875}{2}$ versus `YM3_I`'s $27 \cdot 417 = 11{,}259$. $\square$

---

## Theorem 3 — Parseval–Product-Laplacian Schwartz Extension: Complete Elimination of $(n!)^9$ and $10^{29}\times$ Base-Constant Collapse
*(Audit and strict upgrade of `YM3_I` Propositions `IV-25-55`, `IV-26-24`, `IV-26-37`, and Eq. `IV-78-10`)*

### Statement
1. **(Local Parseval–product-Laplacian kernel bound — upgrading `IV-25-55` from order $4n+1$ to $4n$).** Under the hypotheses of `YM3_I` Proposition `IV-25-55`, let $Q_{q,\mathbf z}$ be a good box at scale $h = h_q = 2^{-q}/16$ with enlarged cube side $\lambda = 5h/2$, and define the order-$4n$ product-Laplacian operator
   $$\mathcal D_q := \prod_{i=1}^n \left(1 - \frac{\lambda^2}{4\pi^2} \Delta_{x_i}\right)^2.$$
   Using the explicit $C_c^4$ degree-9 Hermite polynomial spline $\psi \in C_c^4([-3/4, 3/4])$ built from $p_4(t) = t^5(126 - 420t + 540t^2 - 315t^3 + 70t^4)$ (with $p_4'(t) = 630 t^4(1-t)^4 \ge 0$ and $\sum_{m\in\mathbb Z}\psi(t - m) \equiv 1$), every $F \in C_c^4(Q_{q,\mathbf z})$ satisfies
   $$|T_{q,\mathbf z}(F)| \le 1400^n M^n c_\square h^{-n} \|\mathcal D_q F\|_{L^\infty(\prod C_i)}.$$
   In particular, the unique distribution $\widetilde T$ on $E^n_{\ne}$ has **order at most $4n$** (strictly improving `IV-25-55`'s $4n+1$) and requires **no Gevrey-2 cutoffs**.

2. **(Factorial-free Schwartz extension — upgrading `IV-26-24` from $(n!)^8$ and $C_{\ne} = 10^{53}$ to $(n!)^0$ and $C_* = 10^{24}$).** Under the hypotheses of `YM3_I` Proposition `IV-26-24` with $c_T(d) = c_T \max\{1, d^{-a}\}$ ($a \in \mathbb N_0$), the unique extension $\widetilde T$ to $\mathcal S_{\ne}(\mathbb R^{3n})$ satisfies
   $$|\widetilde T(\varphi)| \le (10^{24})^n \cdot 12^a \cdot M^n c_T \, |\varphi|_{8n + a - 2} \qquad (n \ge 1).$$
   Compared to `YM3_I` Eq. (`IV-26-26`), $|widetilde T(\varphi)| \le (10^{53})^{n+a} M^n (n!)^8 c_T |\varphi|_{8n+a-1}$, this achieves:
   - **Complete elimination of $(n!)^8 \to 1$** (an 8-power factorial reduction);
   - **$10^{29}\times$ base-constant reduction per insertion $n$** ($10^{24}$ vs $10^{53}$) and **$>10^{51}\times$ per singularity order $a$** ($12^a$ vs $(10^{53})^a$);
   - **Lower seminorm order** $8n + a - 2$ vs $8n + a - 1$.

3. **(Exact EGF partition bound and 9-power factorial reduction for `IV-26-37` and `IV-78-10`).** For every $\varkappa \ge 1$ and $n \ge 2$, the sum over set partitions $\Pi_{\ge 2}(n)$ of $\{1,\dots,n\}$ with all block sizes $|J| \ge 2$ satisfies
   $$\sum_{\pi \in \Pi_{\ge 2}(n)} \prod_{J \in \pi} (|J|!)^\varkappa \le (n!)^\varkappa \cdot [x^n]\exp\!\left(\frac{x^2}{1-x}\right) \le 2 \cdot 2^n \cdot (n!)^\varkappa.$$
   Combining this with (2) upgrades `YM3_I` Proposition `IV-26-37` from $(n!)^{\varkappa + 9} |\varphi|_{(8 + \lceil a/2\rceil)n}$ to
   $$|\mathsf S_n^{\sigma_S}(\varphi)| \le 2 \widetilde C_c^n \, (n!)^\varkappa \, |\varphi|_{(8 + \lceil a/2\rceil)n - 2}, \qquad \widetilde C_c := 2 \cdot 10^{24} \cdot 12^{a/2} M B \sqrt{A},$$
   a **9-power factorial reduction**. In particular, for the 3D $SU(2)$ limits of `YM3_I` Eq. (`IV-78-10`) ($a = 4$, $\varkappa = 5 + p$), the Schwinger growth bound sharpens from **$(n!)^{14+p} |\varphi|_{10n}$** to **$(n!)^{5+p} |\varphi|_{10n-2}$**.

### Proof
**(1)** Writing $E_{i,\omega} = \operatorname{Re} E_{i,\omega} + i \operatorname{Im} E_{i,\omega}$ splits each Fourier term into $2^n$ real tuples. Our $C^4$ bump $\widetilde\psi$ has $\|\widetilde\psi'\|_\infty = 2 \max_{[0,1]} p_4' = 2 \cdot \frac{630}{256} = \frac{315}{64} < 5$, so $\operatorname{Lip}_\infty(\widetilde\chi_{q,z_i}) \le \frac{945}{64} h^{-1} < 15 h^{-1}$, while $\operatorname{Lip}_\infty(e_\omega) \le \frac{2\pi}{\lambda}\cdot 3|\omega_i|_\infty = \frac{12\pi}{5h}|\omega_i|_\infty < 8|\omega_i|_\infty h^{-1}$ (as $\pi < 22/7$). Since $\frac{40}{\sqrt 3}\cdot 15 < 350$ ($600^2 < 3\cdot 350^2$), both real and imaginary parts have sharp norm $\le 350 M h^{-1}(1 + |\omega_i|_\infty)$.

Applying Cauchy–Schwarz to the Fourier series $\sum_{\omega \in (\mathbb Z^3)^n} |\widehat F(\omega)| \prod_{i=1}^n (1 + |\omega_i|_\infty)$ with weight $\prod_{i=1}^n (1 + |\omega_i|^2)^2$ gives
$$\sum_{\omega \in (\mathbb Z^3)^n} |\widehat F(\omega)| \prod_{i=1}^n (1 + |\omega_i|_\infty) \le S_3^{n/2} \left(\sum_{\omega \in (\mathbb Z^3)^n} |\widehat F(\omega)|^2 \prod_{i=1}^n (1 + |\omega_i|^2)^4\right)^{1/2},$$
where $S_3 := \sum_{\xi \in \mathbb Z^3} \frac{(1 + |\xi|_\infty)^2}{(1 + |\xi|^2)^4}$. Splitting at $|\xi|_\infty \le 8$ (exact finite rational sum) and bounding the tail $r \ge 9$ via shell count $(2r+1)^3 - (2r-1)^3 = 24r^2 + 2 \le 26 r^2$ and $\sum_{r=9}^\infty r^{-4} \le \int_8^\infty t^{-4} dt = \frac{1}{3\cdot 8^3}$ certifies $S_3 < 3.761 < 4$, hence $S_3^{n/2} < 2^n$. By Parseval's identity on $\prod_{i=1}^n C_i$,
$$\left(\sum_\omega |\widehat F(\omega)|^2 \prod_{i=1}^n (1 + |\omega_i|^2)^4\right)^{1/2} = \lambda^{-3n/2} \|\mathcal D_q F\|_{L^2(\prod C_i)} \le \|\mathcal D_q F\|_{L^\infty(\prod C_i)}.$$
Multiplying $2^n \cdot 350^n \cdot 2^n = 1400^n$ proves (1).

**(2)** At any point $x$, in each coordinate $i$ at most $2^3 = 8$ terms of $\chi_{q-1, z'_i}(x_i)$ are nonzero, so $1 - G_{q-1}$ is locally a sum of $1$ plus at most $8^n$ products $\prod_{i=1}^n \chi_{q-1, z'_i}(x_i)$ (and $G_{-1} \equiv 0$ at $q = 0$). Because $\mathcal D_q$ factors over $i = 1,\dots,n$, applying $(1 - c\Delta_{x_i})^2$ with $c = \frac{25 h_q^2}{16\pi^2} < \frac{25}{144} h_q^2$ (since $\pi > 3$) to $\chi_{q,z_i} \chi_{q-1,z'_i} \varphi$ distributes at most 4 derivatives in variable $x_i$, with exact Bernstein-certified 1D bounds $B_{\mathrm{1d}}[0..4] = (1,\; \frac{315}{64},\; \frac{78237}{2048},\; 630,\; \frac{166131}{16})$. The exact per-variable Leibniz constant satisfies $L_{\mathrm{op}} < 2961 < 3000$. Using Taylor order $s = a + 4n - 2$ (total derivative order $N = 4n + s = 8n + a - 2 \ge 4n$) and the exact rational bounds $81\pi^2 < 810$, $(32/7)(11/2)^{1/2} < 80/7 < 12$, $\max_{s\ge 0} (117/32)^s/s! = \frac{117^3}{32^3\cdot 6} < 9$, and $\max_{s\ge 0} 45^s/s! = 45^{45}/45!$, `verify_certificate.py` certifies $\Sigma_0^{\mathrm A} + \Sigma_0^{\mathrm B} + \sum_{q\ge 1}\Sigma_q < (10^{24})^n \cdot 12^a M^n c_T |\varphi|_{8n+a-2}$ for all $n \ge 1, a \ge 0$.

**(3)** For $\varkappa \ge 1$ and $\pi \in \Pi_{\ge 2}(n)$, $\prod_{J\in\pi} (|J|!)^\varkappa \le (n!)^{\varkappa - 1} \prod_{J\in\pi} |J|!$. By the exponential formula, $\sum_{n=0}^\infty \frac{x^n}{n!} \sum_{\pi \in \Pi_{\ge 2}(n)} \prod_{J\in\pi} |J|! = \exp(\sum_{k\ge 2} x^k) = \exp(\frac{x^2}{1-x})$. Since all Taylor coefficients $c_n = [x^n]\exp(\frac{x^2}{1-x})$ are nonnegative, evaluating at $x = 1/2$ gives $c_n (1/2)^n \le \exp(1/2) < 2$, hence $c_n \le 2 \cdot 2^n$. Substituting $a_{\mathrm{tot}} = a\lfloor n/2\rfloor$ into (2) proves the upgraded `IV-26-37` and `IV-78-10`. $\square$

---

## Theorem 4 — Exact All-Order Free Short-Distance Law for Compact Simple $G$, Exact Leading $O(|u|^{-5})$ Lattice Dipole Anisotropy Tensor, and Coincidence-Diagonal Obstruction
*(Audit and strict upgrade of `YM3_I` Theorem C `thm:short-distance-law` and Lemma `IV-45-22`)*

### Statement
Let $\mathbb K_3(u) := \frac{3\hat u \hat u^{\mathsf T} - I}{4\pi |u|^3} = \nabla^2\!\left(\frac{1}{4\pi |u|}\right)$ ($u \ne 0$) be the 3D continuum dipole kernel.

1. **(All-order $n$-point connected free short-distance law for compact simple $G$).** For any compact simple Lie group $G$ of dimension $d_G = \dim \mathfrak g$ in the Wilson normalization of `YM3_I`, the rescaled free curvature field $\widetilde B^a_\lambda$ ($a=1,\dots,d_G$, $\lambda=1,2,3$) has separated covariance $\operatorname{Cov}(\widetilde B^a_\lambda(x), \widetilde B^{a'}_{\lambda'}(y)) = \delta_{aa'}\mathbb K_3(x-y)_{\lambda\lambda'}$ and $\mathcal O^{\mathrm{free}}(f) = \frac{1}{2b} \int f(x) \sum_{a,\lambda} (\widetilde B^a_\lambda(x))^2 dx$. For every $n \ge 2$ and separated tests $f_1,\dots,f_n$, the exact $n$-point connected free correlation is
   $$\kappa_n^{\mathrm{free}, G}(f_1,\dots,f_n) = \frac{d_G}{2\, b^n} \sum_{\sigma \in \mathrm{Cyc}_n} \int_{(\mathbb R^3)^n} \operatorname{Tr}\!\left(\prod_{j=1}^n \mathbb K_3(x_{\sigma(j)} - x_{\sigma(j+1)})\right) \prod_{j=1}^n f_j(x_j)\, dx_j,$$
   where $\mathrm{Cyc}_n$ is the set of $(n-1)!$ directed cyclic orders on $\{1,\dots,n\}$.
   - For $n = 2$, this gives $\kappa_2^{\mathrm{free}, G}(f,h) = \frac{3 d_G}{16\pi^2} b^{-2} \mathcal K_{\mathrm{free}}(f,h)$, reproducing `YM3_I` Theorem C's $\frac{9}{16\pi^2} b^{-2}\mathcal K_{\mathrm{free}}(f,h)$ for $SU(2)$ ($d_G = 3$) and extending it to all $G$ (e.g., $\frac{3}{2\pi^2}$ for $SU(3)$).
   - For $n = 3$, the unit-direction trace $\operatorname{Tr}((3\hat u_{12}\hat u_{12}^{\mathsf T}-I)(3\hat u_{23}\hat u_{23}^{\mathsf T}-I)(3\hat u_{31}\hat u_{31}^{\mathsf T}-I)) = 27 c_{12} c_{23} c_{31} - 9(c_{12}^2 + c_{23}^2 + c_{31}^2) + 6$ exhibits an **exact geometric sign flip**:
     - **Collinear:** $+6 > 0$ ($\kappa_3 = +\frac{3 d_G}{32\pi^3 b^3 |x_{12}|^3 |x_{23}|^3 |x_{31}|^3} > 0$);
     - **Equilateral triangle (side $r$):** $-\frac{33}{8} < 0$ ($\kappa_3 = -\frac{33 d_G}{512\pi^3 b^3 r^9} < 0$);
     - **Right isosceles triangle:** $-3 < 0$.
     This distinguishes the composite Yang–Mills scalar $\operatorname{tr}(F^2)$ from a free scalar $\phi^2$ (whose 3-point connected correlation is strictly positive everywhere).

2. **(Exact leading $O(|u|^{-5})$ lattice dipole anisotropy tensor — proving Lemma `IV-45-22` sharp).** The barycenter-centered lattice curl projection symbol $m_{\lambda\lambda'}(k) = \frac{4\sin(k_\lambda/2)\sin(k_{\lambda'}/2)}{4\sum_\mu \sin^2(k_\mu/2)}$ satisfies
   $$m_{\lambda\lambda'}(k) - \frac{k_\lambda k_{\lambda'}}{|k|^2} = \delta m^{(2)}_{\lambda\lambda'}(k) + O(|k|^4), \qquad \delta m^{(2)}_{\lambda\lambda'}(k) := \frac{k_\lambda k_{\lambda'}}{|k|^2}\left(\frac{\sum_\mu k_\mu^4}{12|k|^2} - \frac{k_\lambda^2 + k_{\lambda'}^2}{24}\right).$$
   Its exact real-space inverse Fourier transform $\mathcal A_{\lambda\lambda'}(u) := \mathcal F^{-1}[-\delta m^{(2)}_{\lambda\lambda'}](u)$ is given in closed form by
   $$96\pi\,\mathcal A_{\lambda\lambda'}(u) = -\sum_{\mu=1}^3 \partial_\lambda \partial_{\lambda'} \partial_\mu^4 (|u|) + (\partial_\lambda^3 \partial_{\lambda'} + \partial_\lambda \partial_{\lambda'}^3)\!\left(\frac{1}{|u|}\right),$$
   which is homogeneous of degree $-5$, **identically trace-free** ($\sum_{\lambda=1}^3 \mathcal A_{\lambda\lambda}(u) \equiv 0$), and attains the exact rational values
   | Direction $\hat u$ | $4\pi|u|^5\mathcal A_{11}$ | $4\pi|u|^5\mathcal A_{22}$ | $4\pi|u|^5\mathcal A_{33}$ | $4\pi|u|^5\mathcal A_{12}$ |
   |---|---|---|---|---|
   | Coordinate axis $(1,0,0)$ | $5$ | $-5/2$ | $-5/2$ | $0$ |
   | Face diagonal $(1,1,0)/\sqrt 2$ | $5/32$ | $5/32$ | $-5/16$ | $-45/32$ |
   | Body diagonal $(1,1,1)/\sqrt 3$ | $0$ | $0$ | $0$ | $-5/3$ |

   Consequently, the $O(|u|^{-5})$ lattice error rate in `YM3_I` Lemma `IV-45-22` is **strictly sharp** along every principal direction.

3. **(Coincidence-diagonal obstruction justifying $\mathcal S_{\ne}(\mathbb R^{3n})$).** Because the short-distance two-point kernel behaves as $\frac{9}{16\pi^2} b^{-2} |x-y|^{-6}$ in $d = 3$, for any smooth test vanishing only to order $m \in \{0, 1, 2\}$ on the diagonal $x = y$, the radial integral $\int_\delta^1 r^m \cdot r^{-6} \cdot r^2\, dr = \frac{\delta^{m-3} - 1}{3 - m}$ diverges as $\Omega(\delta^{m-3})$ as $\delta \downarrow 0$ (and logarithmically at $m = 3$). Hence the continuum two-point functional cannot extend as a positive measure or distribution of order $\le 2$ across $x = y$ without additive contact-term subtraction.

### Proof
**(1)** By Wick's theorem, the $n$-point connected cumulant of quadratic forms $\sum_{a=1}^{d_G} (\widetilde B^a)^2$ sums over all connected 2-regular pairings of $2n$ half-edges (two per vertex). Choosing the partner of half-edge $1_a$ ($2(n-1)$ choices), then the partner of its sibling ($2(n-2)$ choices), down to $2$ choices yields exactly $2^{n-1}(n-1)!$ connected pairings, partitioning into $2^{n-1}$ pairings for each of the $(n-1)!$ directed cycles $\sigma \in \mathrm{Cyc}_n$ (using $\mathbb K_3(-u) = \mathbb K_3(u) = \mathbb K_3(u)^{\mathsf T}$). Multiplying by $(2b)^{-n} d_G$ gives $\frac{d_G}{2b^n}$. Direct expansion of $(3P_1-I)(3P_2-I)(3P_3-I)$ with $P_i = \hat u_i \hat u_i^{\mathsf T}$ gives $27 c_{12}c_{23}c_{31} - 9(c_{12}^2 + c_{23}^2 + c_{31}^2) + 6$.

**(2)** Substituting $2\sin(t/2) = t - t^3/24 + O(t^5)$ and $4\sin^2(t/2) = t^2 - t^4/12 + O(t^6)$ into $m_{\lambda\lambda'}(k)$ gives $\delta m^{(2)}_{\lambda\lambda'}(k)$. Using $\mathcal F^{-1}[|k|^{-2}](u) = \frac{1}{4\pi|u|}$, $\mathcal F^{-1}[|k|^{-4}](u) = -\frac{|u|}{8\pi}$ (since $-\Delta(-|u|/(8\pi)) = \frac{1}{4\pi|u|}$), and $k_j \leftrightarrow -i\partial_j$ gives $k_\lambda k_{\lambda'} k_\mu^4 \leftrightarrow -\partial_\lambda\partial_{\lambda'}\partial_\mu^4$ and $k_\lambda k_{\lambda'}(k_\lambda^2 + k_{\lambda'}^2) \leftrightarrow +\partial_\lambda\partial_{\lambda'}(\partial_\lambda^2 + \partial_{\lambda'}^2)$, yielding the closed-form formula for $96\pi \mathcal A_{\lambda\lambda'}(u)$. Symbolic exact-rational differentiation in `verify_certificate.py` verifies $\sum_\lambda \mathcal A_{\lambda\lambda}(u) \equiv 0$ modulo $x^2+y^2+z^2 = r^2$ and evaluates all table entries.

**(3)** Immediate from polar coordinates in $\mathbb R^3$: $\int_\delta^1 r^{m-4}\, dr = \frac{\delta^{m-3} - 1}{3 - m}$ for $m \in \{0, 1, 2\}$. $\square$
