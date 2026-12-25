# PC-141 Block YM-D2: Quantitative Ultraviolet Stabilization, Truncated-Gauge Defect Dichotomy & BRST Nilpotency, Two-Loop Multiscale Convergence, and Gauge-Invariant Lattice Comparison for 4D $SU(2)$ Yang–Mills with an Infrared Cutoff

**Block:** `YM-D2` (*4D $SU(2)$ ultraviolet construction with an infrared cutoff*)  
**Primary Baseline:** J. Magnen, V. Rivasseau, and R. Sénéor, *Construction of $\mathrm{YM}_4$ with an Infrared Cutoff*, Commun. Math. Phys. **155** (1993), 325–383 (hereafter **[MRS93]**); T. Bałaban, *Large field renormalization. II*, Commun. Math. Phys. **122** (1989), 355–392 (**[Bal89]**).  
**Verification Certificate:** `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero transcendental `math.*` calls, refuses `-O` with exit code `2`, `9/9` negative controls).

---

## 0. Scope, Conventions, and Honest Boundaries

We work on the flat four-dimensional Euclidean torus $\mathbb{T}^4 = \mathbb{R}^4 / \mathbb{Z}^4$ (fixed infrared cutoff, trivial $SU(2)$ principal bundle, zero Fourier mode deleted) in the conventions of **[MRS93 §II]**:
- Lie algebra generators $t^a = i\sigma^a/2$ ($a \in \{1,2,3\}$), $\operatorname{Tr}(t^a t^b) = -\frac{1}{2}\delta^{ab}$, $[t^a, t^b] = -\varepsilon^{abc}t^c$ (identifying $\mathfrak{su}(2) \cong \mathbb{R}^3$ with the cross product $[X, Y]^a = \varepsilon^{abc} X^b Y^c$ as in **[MRS93 (II.1)]**).
- Covariant derivative $D_\mu = \partial_\mu - \lambda [A_\mu, \cdot]$, curvature $F_{\mu\nu} = \partial_\mu A_\nu - \partial_\nu A_\mu - \lambda [A_\mu, A_\nu]$, and pure Yang–Mills action $S_{\mathrm{YM}}(A) = \frac{1}{4}\int_{\mathbb{T}^4} \sum_{\mu,\nu,a} (F_{\mu\nu}^a)^2\,dx$.
- General covariant gauge fixing $\frac{\zeta}{2}\int (\partial_\mu A_\mu)^2$ ($\zeta = 1$ Feynman gauge, $\zeta = \infty$ Landau gauge), giving gluon propagator
  $$C_{\mu\nu}^{ab}(p) = \frac{\delta^{ab}}{p^2}\left(\delta_{\mu\nu} + u\,\frac{p_\mu p_\nu}{p^2}\right), \qquad u := \frac{1}{\zeta} - 1 \in [-1, \infty).$$

### What This Document Proves vs. What Remains Open
- **Proved (and certified in exact rational arithmetic):**
  1. **Theorem 1:** Independent first-principles determinant derivation over $\mathbb{Q}$ verifying **[MRS93 (III.4), (III.6)]** (including $k^\top V_1 k \equiv 0$ proof of $u^3, u^4$ cancellation) plus **new results**: $SU(N)$ Cartan generalization ($\frac{N}{2}, \frac{N+6}{8}$), exact factorization $W(u,\kappa) = \kappa^2(1-\kappa)(P_1(u) - P_{34}(u)\kappa)$ with sharp sign-change curve $\kappa_*(u) \in [\frac{2}{3}, 1)$ and optimal Feynman-gauge plateau $\kappa_{\mathrm{opt}}(0) \in (0.385, 0.386)$, complete **cutoff-stabilization phase diagram** for smooth heat-kernel and Pauli–Villars cutoffs, and a **universal profile-independent non-asymptotic threshold $\eta \le \frac{1}{9}$** ($11^{27} > 2^{91}$) for **[MRS93 §III, Lemma III.1]**.
  2. **Theorem 2:** Sharp Gram-matrix envelope $0 \le V_{\mathrm{YM}}(B) \le \frac{1}{6}|B|^4$ with codimension-$6$ Abelian flat cone in $\mathbb{R}^{12}$, exact axial-gauge pointwise Young stability bound $+\frac{1}{2}\lambda^2 p^2 |A|^2 - \frac{c_4\lambda^4}{24}|A|^4 \le \frac{3}{2 c_4}p^4$, and exact algebraic identification of Lemma III.1 with the quartic derivative of Lemma VI.1's constant-background 1-loop determinant.
  3. **Theorem 3:** Exact **dichotomy** for truncated gauge-transformation action defects $M(A,\gamma) = |F(A')|^2 - |F(A)|^2$ — proving via the exact leading defect formula $-2\lambda^2(\partial_0 A_1 - \partial_1 A_0)\cdot(\partial_0 R_1 - \partial_1 R_0)$ and an exact torus counterexample ($-\pi^2/8$ for `mrs2`, $-\pi^2/4$ for `exp2`) that general spatially varying $(A,\gamma)$ retain an $O(\lambda^2)$ / $\Theta(1)$ defect (confirming **[MRS93 (IV.2)]**), while under the Abelian-flat / zero-derivative restriction $\partial_\mu A_\nu - \partial_\nu A_\mu = 0$ (in particular $\partial A = 0$) the defect drops to $O(\lambda^3)$ / $O(\lambda^{1/2})$ — together with exact Grassmann nilpotency $s^2 = 0$ of the $SU(2)$ BRST differential and exact vanishing of the **tree-level** finite-cutoff BRST defect on external modes $|p_{\mathrm{ext}}| \le \Lambda_0 < M^\rho$.
  4. **Theorem 4:** Exact $\pi$-free 4D $SU(2)$ two-loop RG flow envelopes, uniform $\sum_{i=0}^\infty x_i^2 < \infty$ Cauchy convergence rate vs. $\sum x_i = \infty$ divergence, and a purely rational variant $K\lambda_i^{3\varepsilon/4} \le \frac{1}{2}$ of **[MRS93]**'s explicit Eq. (II.28) smallness condition $\sqrt{K}\,\lambda_i^{3\varepsilon/4} \le 1/e$.
  5. **Theorem 5:** Strict non-asymptotic plaquette sandwich $0 \le S_{\mathrm{YM}}^{\mathrm{cont}} - S_W^{(a)} \le \frac{a^4\lambda^2}{192}\sum_{\mu\ne\nu}|F_{\mu\nu}|^4$ on constant Abelian-curvature $SU(2)$ fields, exact mode-by-mode $\zeta$-independence for all $p \in \mathbb{Z}^4 \setminus \{0\}$ and exact axial-vs-covariant equivalence of tree-level rectangular Wilson loops $W(C_{R,T})$ on $\mathbb{T}^4$ (strict $A_0 = 0$ on the $p_0 \ne 0$ sector; exact $p_0 = 0$ Polyakov-mode treatment via the torus-admissible periodic axial gauge $\partial_0 A_0 = 0$), and exact infrared propagator discrepancy bound $\le a^2 p^2 / 11$ for $a|p| \le 1$.
- **Explicitly open (not claimed here):** Full non-perturbative multi-scale UV convergence for all $n$-point Schwinger functions (**[MRS93 §§V–VIII]**), loop-level finite-cutoff Slavnov/BRST insertions and the full non-perturbative Slavnov limit $E_\rho \to 0$, Osterwalder–Schrader reflection positivity and remaining OS axioms, and removal of the infrared cutoff (infinite-volume limit and 4D mass gap).

---

## 1. Theorem 1: One-Loop $A^4$ & $A^2$ Counterterm Algebra, Universal Cutoff-Stabilization Phase Diagram, and Profile-Independent $\eta$-Threshold

### Attribution to [MRS93] vs. New Results
**[MRS93 §III]** already computes the $SU(2)$ one-loop graphs $G_1$–$G_4$ and $G'_1$–$G'_3$, writes the $\kappa$-weighted $A^4$ polynomial in **Eq. (III.4)**, and evaluates the $h = \frac{1}{2}$ plateau polynomial $\frac{9}{8}(1 + \frac{u}{2} + \frac{5}{12}u^2)$ in **Eq. (III.6)** with the lower bound $\frac{17}{20}$ on the bracket (matching the minimum $\frac{9}{8}\cdot\frac{17}{20} = \frac{153}{160}$ attained at $u = -\frac{3}{5}, \zeta = \frac{5}{2}$). **New in Theorem 1** are: (i) the first-principles determinant derivation over $\mathbb{Q}$ with the structural $k^\top V_1 k \equiv 0$ proof of $u^3, u^4$ cancellation and the $SU(N)$ Cartan generalization ($\frac{N}{2}, \frac{N+6}{8}$); (ii) the exact factorization $W(u,\kappa) = \kappa^2(1-\kappa)(P_1 - P_{34}\kappa)$, sharp sign-change curve $\kappa_*(u) \in [\frac{2}{3}, 1)$, and optimal Feynman-gauge plateau $\kappa_{\mathrm{opt}}(0) \in (0.385, 0.386)$ (+23% stronger than $h = \frac{1}{2}$); (iii) the complete **cutoff-stabilization phase diagram** for smooth heat-kernel and Pauli–Villars cutoffs; and (iv) the **universal profile-independent non-asymptotic threshold $\eta \le \frac{1}{9}$** ($11^{27} > 2^{91}$) replacing **[MRS93]**'s qualitative "$\eta$ small enough depending on $\tau$".

### Statement
Let $u = \frac{1}{\zeta} - 1 \in [-1, \infty)$ denote the covariant gauge parameter and let $\kappa(p) \in [0, 1]$ be a radial ultraviolet momentum cutoff with $\kappa(0) = 1$, $\kappa(\infty) = 0$.

**(a) First-principles determinant derivation & $SU(N)$ generalization.** For a constant Abelian background $B_\mu^a = \phi\,\delta_{\mu 0}\delta^{a 1}$ in pure $SU(2)$, the quadratic fluctuation operator on each charged color sector $q \in \{+1, -1\}$ is $M_{\mu\nu}(k,\phi) = M_{0,\mu\nu}(k) + \phi q V_{1,\mu\nu}(k) + \phi^2 q^2 V_{2,\mu\nu}$ with
$$V_{1,\mu\nu}(k) = 2 k_0 \delta_{\mu\nu} - \delta_{\mu 0} k_\nu - k_\mu \delta_{\nu 0}, \qquad V_{2,\mu\nu} = \delta_{\mu\nu} - \delta_{\mu 0}\delta_{\nu 0},$$
and ghost operator $M_{\mathrm{gh}}(k,\phi) = k^2 + \phi q k_0$. The exact identity $k_\mu k_\nu V_1^{\mu\nu}(k) \equiv 0$ annihilates all $O(u^3)$ and $O(u^4)$ terms. Averaging over $S^3 \subset \mathbb{R}^4$ reproduces the **[MRS93 §III, Eq. (III.4)]** one-loop graph polynomials over $\mathbb{Q}$ (in units of $\int \frac{d^4 k}{k^2}$ for $A^2/2$ and $\int \frac{d^4 k}{k^4}$ for $A^4/24$):
- **$A^2/2$:** $G'_1(\kappa^1) = -6 - \frac{3}{2}u$, $G'_2(\kappa^2) = \frac{9}{2} + \frac{3}{2}u$, $G'_3(\kappa^2,\text{ghost}) = -\frac{1}{2}$, with exact $\zeta$-independent sum $G'_1 + G'_2 + G'_3 = -2$ at $\kappa \equiv 1$.
- **$A^4/24$:**
  $$P_1(u) = 36 + 18u + \frac{15}{2}u^2, \quad P_2(u) = -\left(90 + 45u + 15u^2\right), \quad P_3(u) = \frac{111}{2} + 27u + \frac{15}{2}u^2, \quad P_4(u) = -\frac{3}{2},$$
  with $P_{34}(u) := P_3(u) + P_4(u) = 54 + 27u + \frac{15}{2}u^2$ and exact Ward cancellation $P_1(u) + P_2(u) + P_{34}(u) \equiv 0$.
- For general $SU(N)$ ($N \ge 2$) along the Cartan direction $H = \operatorname{diag}(i/2, -i/2, 0, \dots, 0)$, the root-weight sums are $\sum_\alpha \alpha(H)^2 = N$ and $\sum_\alpha \alpha(H)^4 = \frac{N+6}{4}$, scaling the $A^2$ coefficient by $\frac{N}{2}$ and the $A^4$ coefficient by $\frac{N+6}{8}$.

**(b) Exact factorization, sign-change threshold, plateau verification, and optimal plateau.** The $\kappa$-weighted $A^4/24$ integrand of **[MRS93 (III.4)]** factors identically as
$$W(u, \kappa) := P_1(u)\kappa^2 + P_2(u)\kappa^3 + P_{34}(u)\kappa^4 = \kappa^2(1-\kappa)\bigl[P_1(u) - P_{34}(u)\kappa\bigr],$$
with exact $u^2$-free difference $P_{34}(u) - P_1(u) = 9(2 + u)$. Consequently:
1. For every $u \ge -1$, $W(u, \kappa)$ has a unique sign-change threshold $\kappa_*(u) = \frac{P_1(u)}{P_{34}(u)} = \frac{24 + 12u + 5u^2}{36 + 18u + 5u^2} \in [\frac{2}{3}, 1)$ (global minimum $\kappa_*(0) = \frac{2}{3}$ in Feynman gauge; $\kappa_*(-1) = \frac{17}{23}$ in Landau gauge): $W(u,\kappa) > 0$ on $(0, \kappa_*(u))$ and $W(u,\kappa) < 0$ on $(\kappa_*(u), 1)$.
2. At the **[MRS93 (III.6)]** plateau $h = \frac{1}{2}$,
   $$W\!\left(u, \tfrac{1}{2}\right) = \frac{9}{8}\left(1 + \frac{u}{2} + \frac{5}{12}u^2\right) = \frac{9}{8}\left[\frac{5}{12}\left(u + \frac{3}{5}\right)^2 + \frac{17}{20}\right] \ge \frac{153}{160},$$
   verifying **[MRS93 (III.6)]**'s bracket bound $\ge \frac{17}{20}$ and confirming exact attainment at $u = -\frac{3}{5}$ ($\zeta = \frac{5}{2}$).
3. In Feynman gauge ($u=0$), the optimal plateau height $\kappa_{\mathrm{opt}}(0) = \frac{15 - \sqrt{33}}{24} \in (\frac{385}{1000}, \frac{386}{1000})$ exceeds $W(0, \frac{1}{2}) = \frac{9}{8}$ by strictly more than $23\%$.

**(c) Universal cutoff-stabilization phase diagram.** Let $I[\kappa](u) := \int_0^\infty \frac{dp}{p} W(u, \kappa(p))$.
1. *Heat-kernel cutoff $\kappa_{\mathrm{hk}}(p) = e^{-p^2/\Lambda^2}$:* By Frullani's integral, $I[\kappa_{\mathrm{hk}}](u) = \frac{1}{2}\bigl(P_1(u)\ln\frac{3}{2} - P_{34}(u)\ln\frac{4}{3}\bigr)$. By exact integer power comparisons, $I[\kappa_{\mathrm{hk}}](u)$ is **strictly destabilizing ($< 0$)** in Feynman gauge ($u = 0$: $3^5 = 243 < 256 = 2^8$) and at $\zeta = \frac{5}{2}$ ($u = -\frac{3}{5}$: $3^{76} < 2^{121}$), yet **strictly stabilizing ($> 0$)** in Landau gauge ($u = -1$: $3^{40} > 2^{63}$) and at $\zeta = 5$ ($u = -\frac{4}{5}$: $3^{53} > 2^{84}$).
2. *Pauli–Villars / rational cutoffs $\kappa_m(p) = (1 + p^2/\Lambda^2)^{-m}$ ($m \in \mathbb{Z}_{\ge 1}$):*
   $$I[\kappa_m](u) = \frac{1}{2}(H_{3m-1} - H_{2m-1}) P_1(u) - \frac{1}{2}(H_{4m-1} - H_{3m-1}) P_{34}(u).$$
   For $m = 1$, $I[\kappa_1](u) = \frac{5}{8}u^2 \ge 0$ (vanishing **only** in Feynman gauge $u = 0$). For every $m \ge 2$, $I[\kappa_m](0) < 0$ is **strictly destabilizing** in Feynman gauge ($I[\kappa_2](0) = -\frac{9}{35}$, $I[\kappa_3](0) = -\frac{513}{1540}$, $I[\kappa_4](0) = -\frac{739}{2002}$), while $I[\kappa_m](-1) > 0$ is **strictly stabilizing** in Landau gauge.

**(d) Universal profile-independent non-asymptotic $\eta$-threshold.** For **every** covariant gauge $\zeta > 0$ ($u \ge -1$) and **every** monotone **[MRS93 (II.14)]** plateau cutoff $\kappa$ with plateau height $h = \frac{1}{2}$ on $[2, 2+\eta^{-1}]$ and arbitrary monotone profile $\tau$:
$$I_{\mathrm{MRS}}\!\left(u, \tfrac{1}{2}, \eta\right) \ge W\!\left(u, \tfrac{1}{2}\right)\ln\!\left(1 + \frac{1}{2\eta}\right) - \frac{4}{3}(2 + u)\ln 2 \ge W\!\left(u, \tfrac{1}{2}\right)\left[\ln\!\left(1 + \frac{1}{2\eta}\right) - \frac{64}{27}\ln 2\right].$$
In particular, **$\eta \le \frac{1}{9}$** guarantees $I_{\mathrm{MRS}}(u, \frac{1}{2}, \eta) > 0$ uniformly for **all** $\zeta > 0$ and **all** monotone profiles $\tau$, certified by the exact integer inequality $11^{27} > 2^{91}$.

### Proof
*(a)* For constant $B_\mu^a = \phi\delta_{\mu 0}\delta^{a 1}$, the $a=1$ sector decouples and $a \in \{2,3\}$ diagonalizes into two modes $q = \pm 1$ with shifted momentum $p_\mu = k_\mu + q\phi\delta_{\mu 0}$. Expanding $p^2\delta_{\mu\nu} - p_\mu p_\nu + (\zeta-1)k_\mu k_\nu = M_0 + \phi q V_1 + \phi^2 q^2 V_2$ yields $V_1, V_2$ above; direct contraction gives $k_\mu k_\nu V_1^{\mu\nu} = 2k_0 k^2 - 2k_0 k^2 = 0$. Expanding $2\bigl[-\frac{1}{2}\operatorname{Tr}\ln(I + C_\kappa(\phi V_1 + \phi^2 V_2)) + \operatorname{Tr}\ln(1 + C_{\mathrm{gh},\kappa}\phi k_0)\bigr]$ to orders $\phi^2/2!$ and $\phi^4/4!$ and evaluating the exact $S^3$ angular averages ($\langle \hat{k}_0^2\rangle = \frac{1}{4}$, $\langle \hat{k}_0^4\rangle = \frac{1}{8}$, $\langle \hat{k}_0^2 \hat{k}_1^2\rangle = \frac{1}{24}$, $\langle \hat{k}_0^6\rangle = \frac{5}{64}$, $\langle \hat{k}_0^4\hat{k}_1^2\rangle = \frac{1}{64}$, $\langle \hat{k}_0^2\hat{k}_1^2\hat{k}_2^2\rangle = \frac{1}{192}$) gives every polynomial in (a). For $SU(N)$, $\operatorname{ad}_H$ has $2$ roots of weight $\pm 1$ and $4(N-2)$ roots of weight $\pm \frac{1}{2}$, giving $\sum \alpha(H)^2 = 2 + (N-2) = N$ and $\sum \alpha(H)^4 = 2 + \frac{N-2}{4} = \frac{N+6}{4}$.

*(b)–(c)* Substituting $P_2 = -P_1 - P_{34}$ gives $W(u,\kappa) = \kappa^2(1-\kappa)(P_1 - P_{34}\kappa)$. For $\kappa_m(p) = (1+p^2)^{-m}$, setting $s = (1+p^2)^{-1} \in (0,1)$ gives $\int_0^\infty \frac{dp}{p}((1+p^2)^{-a} - (1+p^2)^{-b}) = \frac{1}{2}\int_0^1 \frac{s^a - s^b}{s(1-s)}\,ds = \frac{1}{2}(H_{b-1} - H_{a-1})$, yielding $I[\kappa_m](u)$. For $\kappa_{\mathrm{hk}}$, Frullani's identity gives $\int_0^\infty \frac{dp}{p}(e^{-ap^2}-e^{-bp^2}) = \frac{1}{2}\ln(b/a)$; the signs follow from exact integer power comparisons.

*(d)* On $[2+\eta^{-1}, 3+\eta^{-1}]$, $\kappa(p) \in [0, \frac{1}{2}] \subset [0, \kappa_*(u)]$, so $W(u,\kappa(p)) \ge 0$ pointwise. On $[1,2]$, $P_1 - P_{34}\kappa \ge -(P_{34}-P_1) = -9(2+u)$ and the exact sum-of-squares identity $\frac{4}{27} - \kappa^2(1-\kappa) = (\kappa - \frac{2}{3})^2(\kappa + \frac{1}{3}) \ge 0$ gives $W(u,\kappa) \ge -\frac{4}{27}\cdot 9(2+u) = -\frac{4}{3}(2+u)$ pointwise. Integrating $\frac{dp}{p}$ over $[1,2]$ and $[2, 2+\eta^{-1}]$ yields the first inequality. The exact sum-of-squares identity
$$\frac{64}{27}W\!\left(u, \tfrac{1}{2}\right) - \frac{4}{3}(2 + u) = \frac{10}{9}u^2 \ge 0$$
yields the second inequality for all $u \in \mathbb{R}$. Finally, $\ln(1 + \frac{1}{2\eta}) > \frac{64}{27}\ln 2 \iff (1 + \frac{1}{2\eta})^{27} > 2^{64}$; at $\eta = \frac{1}{9}$, $(11/2)^{27} > 2^{64} \iff 11^{27} > 2^{91}$, which holds strictly. $\blacksquare$

---

## 2. Theorem 2: Constant-Background Gram Envelope, Axial-Gauge Young Stability, and Lemma III.1 $\leftrightarrow$ Lemma VI.1 Bridge

### Statement
**(a) Sharp Gram-matrix envelope and Abelian flat-cone obstruction.** For any constant $SU(2)$ background $B = (B_0, B_1, B_2, B_3) \in (\mathbb{R}^3)^4 \cong \mathbb{R}^{12}$ with $3 \times 3$ Gram matrix $G_{ab} = \sum_{\mu=0}^3 B_\mu^a B_\mu^b$ and $|B|^2 = \operatorname{Tr} G$, the pure Yang–Mills quartic potential satisfies the exact identity
$$V_{\mathrm{YM}}(B) := \frac{1}{4}\sum_{\mu,\nu=0}^3 |B_\mu \times B_\nu|^2 = \frac{1}{4}\Bigl((\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2)\Bigr)$$
and the sharp two-sided envelope
$$0 \le V_{\mathrm{YM}}(B) \le \frac{1}{6}|B|^4, \qquad \frac{1}{6}|B|^4 - V_{\mathrm{YM}}(B) = \frac{1}{12}\Bigl[(g_1-g_2)^2 + (g_2-g_3)^2 + (g_3-g_1)^2\Bigr] + \frac{1}{2}\sum_{1 \le a < b \le 3} G_{ab}^2 \ge 0.$$
The upper bound is attained iff $G = \frac{|B|^2}{3} I_3$; the zero set $\{V_{\mathrm{YM}}(B) = 0\} = \{\operatorname{rank}(G) \le 1\}$ is a codimension-$6$ cone of Abelian configurations in $\mathbb{R}^{12}$, proving why the bare $F^4$ term alone cannot confine constant backgrounds along Abelian directions.

**(b) Exact axial-gauge pointwise Young stability.** In the regularized axial gauge of **[MRS93 (II.17)]**, combining the subtracted positive quadratic interaction $+\frac{1}{2}\lambda^2 p^2 |A|^2$ with the stabilizing $A^4$ counterterm $-\frac{c_4 \lambda^4}{24}|A|^4$ ($c_4 > 0$) satisfies the exact completing-the-square identity
$$\frac{1}{2}\lambda^2 p^2 |A|^2 - \frac{c_4 \lambda^4}{24}|A|^4 = \frac{3}{2 c_4} p^4 - \frac{c_4}{24}\left(\lambda^2 |A|^2 - \frac{6 p^2}{c_4}\right)^2 \le \frac{3}{2 c_4} p^4,$$
attained uniquely at $|A|^2 = \frac{6 p^2}{c_4 \lambda^2}$.

**(c) Algebraic Lemma III.1 $\leftrightarrow$ Lemma VI.1 bridge.** For any constant Abelian background $B_\mu^a = \phi\delta_{\mu 0}\delta^{a 1}$ on the $V_{\mathrm{YM}} = 0$ flat cone, the quartic derivative $\partial_\phi^4 \Gamma_{\mathrm{1loop}}(0)$ of the cutoff-regularized 1-loop effective potential in **[MRS93 §VI, Lemma VI.1]** equals $\int \frac{d^4 k}{k^4} W(u, \kappa(k))$ from Theorem 1(a) identically.

### Proof
*(a)* By Lagrange's cross-product identity in $\mathbb{R}^3$, $|B_\mu \times B_\nu|^2 = |B_\mu|^2|B_\nu|^2 - (B_\mu\cdot B_\nu)^2$. Summing over $\mu,\nu \in \{0,1,2,3\}$ gives $(\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2)$, whence $V_{\mathrm{YM}} = \frac{1}{4}((\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2))$. Expanding $\frac{1}{6}(g_1+g_2+g_3)^2 - \frac{1}{4}((g_1+g_2+g_3)^2 - (g_1^2+g_2^2+g_3^2+2\sum_{a<b}G_{ab}^2))$ gives the exact SOS gap. The space of rank-$\le 1$ matrices $B_\mu^a = v_\mu w^a$ has dimension $4 + 3 - 1 = 6$, hence codimension $12 - 6 = 6$ in $\mathbb{R}^{12}$. *(b)* Direct expansion of the square. *(c)* Immediate from Theorem 1(a). $\blacksquare$

---

## 3. Theorem 3: Exact Dichotomy for Truncated Gauge-Transformation Defects & Exact BRST Nilpotency / Tree-Level Cutoff Defect

### Statement
**(a) Exact dichotomy for truncated gauge-transformation action defects.** Consider on $\mathfrak{su}(2)$ the linearized (`lin1`), **[MRS93 (II.6)]** (`mrs2`), and full order-$2$ exponential (`exp2`) truncated gauge transformations:
$$A_\mu^{\mathrm{lin1}} = A_\mu + D_\mu\gamma, \qquad A_\mu^{\mathrm{mrs2}} = A_\mu + D_\mu\gamma + \frac{\lambda}{2}[\gamma, \partial_\mu\gamma], \qquad A_\mu^{\mathrm{exp2}} = A_\mu + D_\mu\gamma + \frac{\lambda}{2}[\gamma, D_\mu\gamma],$$
where $D_\mu\gamma = \partial_\mu\gamma + \lambda[\gamma, A_\mu]$. Let $M(A,\gamma) := |F_{01}(A')|^2 - |F_{01}(A)|^2$ be the curvature-density defect (**[MRS93 (IV.2)]**). Comparing $A'_\mu$ against the exact gauge transform $A_\mu^{\mathrm{exact}} = e^{\lambda\gamma}A_\mu e^{-\lambda\gamma} + \lambda^{-1}e^{\lambda\gamma}\partial_\mu e^{-\lambda\gamma}$ (which satisfies $|F_{01}(A^{\mathrm{exact}})|^2 \equiv |F_{01}(A)|^2$ identically to all orders in $\lambda$) gives $A'_\mu = A_\mu^{\mathrm{exact}} - \lambda^2 R_\mu + O(\lambda^3)$ for `mrs2` and `exp2`, with
$$R_\mu^{\mathrm{exp2}} = \frac{1}{6}[\gamma, [\gamma, \partial_\mu\gamma]], \qquad R_\mu^{\mathrm{mrs2}} = \frac{1}{2}[\gamma, [\gamma, A_\mu]] + \frac{1}{6}[\gamma, [\gamma, \partial_\mu\gamma]],$$
and therefore the exact leading curvature-density defect formula
$$M(A,\gamma) = -2\lambda^2\,(\partial_0 A_1 - \partial_1 A_0)\cdot(\partial_0 R_1 - \partial_1 R_0) + O(\lambda^3).$$
This yields a sharp dichotomy:
1. *General spatially varying $(A,\gamma)$ (confirming **[MRS93 (IV.2)]**):* The $O(\lambda^2)$ coefficient is generically nonzero for **both** `mrs2` and `exp2`, and under **[MRS93]** large-field scaling $A = \lambda^{-1/2}\tilde{A}, \gamma = \lambda^{-1/2}\tilde{\gamma}$ it stays $\Theta(1)$ as $\lambda \to 0$ (neither `mrs2` nor `exp2` improves upon **[MRS93 (IV.2)]** for general $(A,\gamma)$). Explicitly, on the flat torus $\mathbb{T}^2 = [0, 2\pi]^2$ with $A_0 = 0$, $A_1 = \sin x \sin y \cos y\, e_1$, and $\gamma = (\sin x, \sin y, 0)$, the integrated $\lambda^2$ coefficient of $\int_{\mathbb{T}^2}(|F_{01}(A')|^2 - |F_{01}(A)|^2)\,dx\,dy$ is **exact**:
   - $-\frac{\pi^2}{8}$ for `mrs2` (full polynomial: $-\frac{\pi^2}{8}\lambda^2 + \frac{13\pi^2}{128}\lambda^4$),
   - $-\frac{\pi^2}{4}$ for `exp2` (full polynomial: $-\frac{\pi^2}{4}\lambda^2 + \frac{67\pi^2}{256}\lambda^4 + \frac{\pi^2}{256}\lambda^6 + \frac{3\pi^2}{2048}\lambda^8$),
   - $+\frac{13\pi^2}{8}$ for `lin1` (full polynomial: $+\frac{13\pi^2}{8}\lambda^2 + \frac{\pi^2}{32}\lambda^4$),
   and under $A, \gamma \sim \lambda^{-1/2}$ the integrated defect converges to $-\frac{\pi^2}{8}$, $-\frac{\pi^2}{4}$, and $+\frac{13\pi^2}{8}$ respectively ($\Theta(1)$).
2. *Abelian-flat / zero-derivative restriction ($\partial_0 A_1 - \partial_1 A_0 = 0$, in particular spatially constant $A$ with $\partial A = 0$):* Whenever $\partial_0 A_1 - \partial_1 A_0 = 0$, the $O(\lambda^2)$ term vanishes identically for both `mrs2` and `exp2`, leaving $M^{\mathrm{mrs2}}, M^{\mathrm{exp2}} = O(\lambda^3)$ at fixed $(A,\gamma)$ and $O(\lambda^{1/2})$ in **[MRS93]** scaling $A,\gamma \sim \lambda^{-1/2}$ (whereas `lin1` still has a nonzero $O(\lambda^2)$ / $\Theta(1)$ defect even when $\partial A = 0$).

**(b) Exact $SU(2)$ BRST nilpotency and tree-level finite-cutoff Slavnov defect.** On the $\mathfrak{su}(2)$ gauge–ghost Grassmann algebra with
$$s A_\mu^a = \partial_\mu c^a - \lambda\varepsilon^{abc} A_\mu^b c^c, \qquad s c^a = +\frac{\lambda}{2}\varepsilon^{abc} c^b c^c,$$
the graded derivation $s$ satisfies exact nilpotency $s^2(c^a) = s^2(\partial_\mu c^a) = s^2(A_\mu^a) = 0$. For the momentum-cutoff action $S_\rho = S_{\mathrm{YM+gf+gh}} + S_{\mathrm{cut}}^\rho + S_{\mathrm{ct}}^\rho$ with $S_{\mathrm{cut}}^\rho = \frac{1}{2}\sum_p (\kappa_\rho(p)^{-1} - 1) p^2 |A(p)|^2$, the formal finite-cutoff Slavnov/BRST identity reads $\langle s\mathcal{O}\rangle_\rho = \langle \mathcal{O}\,\Delta_{\mathrm{BRST}}^\rho\rangle_\rho$ with $\Delta_{\mathrm{BRST}}^\rho = s S_{\mathrm{cut}}^\rho + s S_{\mathrm{ct}}^\rho$. Whenever $\kappa_\rho(p) \equiv 1$ on external modes $|p_{\mathrm{ext}}| \le \Lambda_0 < M^\rho$, the **tree-level** cutoff defect vanishes identically. *(Loop-level finite-cutoff Slavnov insertions and the full limit $E_\rho \to 0$ remain open and are not claimed here.)*

### Proof
*(a)* Expanding $A_\mu^{\mathrm{exact}} = A_\mu + \partial_\mu\gamma + \lambda[\gamma, A_\mu] + \frac{\lambda}{2}[\gamma,\partial_\mu\gamma] + \frac{\lambda^2}{2}[\gamma,[\gamma,A_\mu]] + \frac{\lambda^2}{6}[\gamma,[\gamma,\partial_\mu\gamma]] + O(\lambda^3)$ gives $A'_\mu = A_\mu^{\mathrm{exact}} - \lambda^2 R_\mu + O(\lambda^3)$, whence $F_{01}(A') = F_{01}(A^{\mathrm{exact}}) - \lambda^2(\partial_0 R_1 - \partial_1 R_0) + O(\lambda^3)$. Since $|F_{01}(A^{\mathrm{exact}})|^2 \equiv |F_{01}(A)|^2$ and $F_{01}(A^{\mathrm{exact}}) = (\partial_0 A_1 - \partial_1 A_0) + O(\lambda)$, squaring yields $M(A,\gamma) = -2\lambda^2(\partial_0 A_1 - \partial_1 A_0)\cdot(\partial_0 R_1 - \partial_1 R_0) + O(\lambda^3)$. On the torus counterexample, $\partial_0 A_1 - \partial_1 A_0 = \cos x \sin y \cos y\, e_1$, $(\partial_0 R_1^{\mathrm{exp2}} - \partial_1 R_0^{\mathrm{exp2}})_1 = \frac{1}{2}\cos x \sin y \cos y$, and $(\partial_0 (R_1^{\mathrm{mrs2}} - R_1^{\mathrm{exp2}}))_1 = -\frac{1}{2}\sin^2 y \cos x \sin y \cos y$; integrating over $[0,2\pi]^2$ gives $-\frac{\pi^2}{4}$ (`exp2`) and $-\frac{\pi^2}{4} + \frac{\pi^2}{8} = -\frac{\pi^2}{8}$ (`mrs2`). Both the exact Fourier-polynomial integration over $\mathbb{Q}[i]$ and the $\partial A = 0$ Lagrange-interpolated vanishing orders are independently certified in `verify_certificate.py`. *(b)* Exact Grassmann wedge-product computation over $\mathbb{Q}$ verifies $s^2 = 0$ on all generators; $\kappa_\rho(p) \equiv 1$ on $|p| \le M^\rho$ makes $(\kappa_\rho(p)^{-1}-1) = 0$ identically on all external tree modes $|p_{\mathrm{ext}}| \le \Lambda_0 < M^\rho$. $\blacksquare$

---

## 4. Theorem 4: Exact $\pi$-Free 4D $SU(2)$ Two-Loop RG Envelopes, Multiscale Cauchy Convergence, and Rational Variant of Lemma II.1

### Statement
Let $x(s) := \frac{\lambda(s)^2}{16\pi^2}$ denote the $\pi$-free rescaled coupling as a function of log-scale $s = \ln(\mu/\mu_0) \ge 0$ for pure 4D $SU(2)$ Yang–Mills, obeying the two-loop RG equation
$$\frac{dx}{ds} = -b_0 x^2 - b_1 x^3, \qquad b_0 = \frac{44}{3}, \qquad b_1 = \frac{272}{3}, \qquad \frac{b_1}{b_0^2} = \frac{51}{121}.$$

**(a) Exact non-asymptotic two-sided rational envelope.** For every $x_0 > 0$ and every $s \ge 0$, the exact solution satisfies
$$x_{\mathrm{low}}(s) := \frac{x_0}{1 + (b_0 + b_1 x_0) x_0 s} \le x(s) \le \frac{x_0}{1 + b_0 x_0 s} =: x_{\mathrm{high}}(s).$$

**(b) Multiscale Cauchy convergence rate vs. unrenormalized divergence.** For discrete scale ratio $M = 2$ (with exact rational bracket $\frac{693147}{10^6} < \ell_{\mathrm{low}} < \ln 2 < \ell_{\mathrm{high}} < \frac{693148}{10^6}$ from the $\operatorname{artanh}(1/3)$ series) and $x_i := x(i\ln 2)$, setting $A := b_0 x_0 \ell_{\mathrm{low}}$:
$$\sum_{i=0}^\infty x_i^2 \le x_0^2 + \frac{x_0^2}{A}, \qquad \sum_{i=N}^\infty x_i^2 \le \frac{x_0^2}{A(1 + A(N-1))} \quad (\forall N \ge 1).$$
Hence any multiscale expansion with $O(x_i^2)$ per-slice remainder is uniformly Cauchy as $\rho \to \infty$ with explicit $O(1/N)$ tail rate. Conversely, $\sum_{i=0}^\infty x_i = +\infty$ diverges logarithmically (proving 1-loop coupling renormalization is necessary and sufficient for UV scale-sum convergence).

**(c) Purely rational variant of **[MRS93 Lemma II.1, Eq. (II.28)]** large-field box suppression.** Next to Eq. (II.28), **[MRS93]** states the explicit smallness condition $\sqrt{K}\,\lambda_i^{3\varepsilon/4} \le 1/e$. As a purely rational, transcendental-free variant (avoiding $e$-dependent Stirling estimates via $m! \le m^m$), for any even integer $P_i = \lambda_i^{-\varepsilon/2} \in 2\mathbb{Z}_{>0}$ and cluster constant $K > 0$:
$$(K\lambda_i^\varepsilon)^{P_i} (P_i/2)! \le \left(K\lambda_i^{3\varepsilon/4}\right)^{P_i} \le 2^{-P_i} \qquad \text{whenever } K\lambda_i^{3\varepsilon/4} \le \frac{1}{2}.$$

### Proof
*(a)* Since $x_{\mathrm{high}}' = -b_0 x_{\mathrm{high}}^2 > -b_0 x_{\mathrm{high}}^2 - b_1 x_{\mathrm{high}}^3$, $x_{\mathrm{high}}$ is a strict supersolution; since $0 < x_{\mathrm{low}} \le x_0$, $x_{\mathrm{low}}' = -(b_0 + b_1 x_0) x_{\mathrm{low}}^2 \le -(b_0 + b_1 x_{\mathrm{low}}) x_{\mathrm{low}}^2$, so $x_{\mathrm{low}}$ is a subsolution. Comparison for scalar ODEs yields $x_{\mathrm{low}} \le x \le x_{\mathrm{high}}$. *(b)* Telescoping comparison $f(i) = \frac{x_0^2}{(1+Ai)^2} \le \frac{x_0^2}{A}\bigl(\frac{1}{1+A(i-1)} - \frac{1}{1+Ai}\bigr)$ summed over $i \ge N$ gives the exact tail bound; divergence of $\sum x_i$ follows from $x_i \ge x_{\mathrm{low}}(i\ell_{\mathrm{high}})$. *(c)* $(P_i/2)! \le (P_i/2)^{P_i/2} \le P_i^{P_i/2} = \lambda_i^{-\varepsilon P_i/4}$, so $(K\lambda_i^\varepsilon)^{P_i}(P_i/2)! \le (K\lambda_i^{3\varepsilon/4})^{P_i}$. $\blacksquare$

---

## 5. Theorem 5: Rigorously Controlled Gauge-Invariant Comparison (Continuum Axial/Covariant Cutoff vs. Lattice $SU(2)$ Wilson Action on $\mathbb{T}^4$)

### Statement
**(a) Exact $SU(2)$ plaquette-vs-continuum action sandwich.** Let $U_\mu(x) = \exp(a\lambda A_\mu(x)) \in SU(2)$ on $\mathbb{T}_N^4 = (a\mathbb{Z}/\mathbb{Z})^4$ with Wilson coupling $\beta = 4/\lambda^2$. For any constant Abelian-curvature $SU(2)$ configuration ($F_{\mu\nu}$ constant in a Cartan direction, where $U_p = \exp(a^2\lambda F_{\mu\nu})$ is exact), each plaquette has $\frac{1}{2}\operatorname{Tr} U_p = \cos(x_p)$ with $x_p = \frac{1}{2}a^2\lambda |F_{\mu\nu}|$, and the lattice Wilson action $S_W^{(a)}(U) = \beta\sum_p(1 - \cos x_p)$ satisfies the strict non-asymptotic inequality
$$0 \le S_{\mathrm{YM}}^{\mathrm{cont}}(A) - S_W^{(a)}(U) \le \frac{a^4 \lambda^2}{192}\sum_{\mu\ne\nu} |F_{\mu\nu}|^4.$$

**(b) Exact tree-level gauge-invariant Wilson-loop equivalence on $\mathbb{T}^4$ ($p_0 \ne 0$ and $p_0 = 0$ sectors).** For every closed rectangular Wilson loop $C_{R,T}$ in the $(0,1)$-plane ($0 < R, T < 1$) and every nonzero Fourier mode $p \in \mathbb{Z}^4 \setminus \{0\}$, the loop current $J_\mu(p) = \oint_{C_{R,T}} e^{ip\cdot x}\,dx_\mu$ is identically divergence-free ($p_\mu J_\mu(p) = 0$). Consequently:
1. *All nonzero modes ($p \in \mathbb{Z}^4 \setminus \{0\}$, including $p_0 = 0$):* The covariant $\zeta$-gauge quadratic form $J_\mu^*(p) C_{\zeta}^{\mu\nu}(p) J_\nu(p) = |J(p)|^2 / p^2$ is **identically independent of $u = \frac{1}{\zeta} - 1$**.
2. *Strict axial gauge ($A_0 = 0$) on the $p_0 \ne 0$ sector:* For every mode with **$p_0 \ne 0$**, the axial-gauge propagator $C_{\mathrm{ax}, mn}(p) = \frac{1}{p^2}(\delta_{mn} + \frac{p_m p_n}{p_0^2})$ ($m,n \in \{1,2,3\}$) is the exact inverse of $M_{\mathrm{ax},mn}(p) = p^2\delta_{mn} - p_m p_n$ and satisfies $J_m^*(p) C_{\mathrm{ax}}^{mn}(p) J_n(p) = J_\mu^*(p) C_\zeta^{\mu\nu}(p) J_\nu(p)$ **identically mode-by-mode**.
3. *Explicit treatment of the $p_0 = 0$ Polyakov modes on $\mathbb{T}^4$:* For $p = (0, \mathbf{p})$ with $\mathbf{p} \in \mathbb{Z}^3 \setminus \{0\}$, $J_1 = J_2 = J_3 = 0$ while $J_0(0, \mathbf{p}) = T(1 - e^{i p_1 R})$ is strictly nonzero whenever $p_1 R \notin 2\pi\mathbb{Z}$, contributing $|J_0(0,\mathbf{p})|^2 / \mathbf{p}^2 > 0$ to the covariant sum. Strict $A_0 \equiv 0$ cannot gauge away these periodic holonomy modes on $\mathbb{T}^4$ (the $1/p_0^2$ pole is singular); passing to the **torus-admissible periodic axial gauge** $\partial_0 A_0 = 0$ (which sets $A_0(p) = 0$ for $p_0 \ne 0$ while retaining the static Polyakov mode $A_0(0,\mathbf{p})$ with decoupled quadratic action $\frac{1}{2}\mathbf{p}^2|A_0(0,\mathbf{p})|^2$) gives exact propagator $1/\mathbf{p}^2$ on $A_0(0,\mathbf{p})$, recovering $|J_0(0,\mathbf{p})|^2 / \mathbf{p}^2$ identically and yielding exact mode-by-mode equivalence across **all** $p \in \mathbb{Z}^4 \setminus \{0\}$.

**(c) Infrared lattice-vs-continuum propagator discrepancy bound.** For every infrared mode $p \in \mathbb{Z}^4 \setminus \{0\}$ with $a|p| \le 1$, the lattice squared momentum $\hat{p}^2 = \sum_\mu \frac{4}{a^2}\sin^2(\frac{a p_\mu}{2})$ satisfies $p^2(1 - \frac{a^2 p^2}{12}) \le \hat{p}^2 \le p^2$, yielding the exact relative propagator bound
$$0 \le \frac{1/\hat{p}^2 - 1/p^2}{1/p^2} \le \frac{a^2 p^2}{11}.$$

### Proof
*(a)* For all $x \in \mathbb{R}$, $\frac{1}{2}x^2 - \frac{1}{24}x^4 \le 1 - \cos x \le \frac{1}{2}x^2$. With $\beta = 4/\lambda^2$ and $x_p = \frac{1}{2}a^2\lambda|F_{\mu\nu}|$, $\beta\cdot\frac{1}{2}x_p^2 = \frac{1}{2}a^4|F_{\mu\nu}|^2$ equals the continuum plaquette action, and $\beta\cdot\frac{1}{24}x_p^4 = \frac{a^8\lambda^2}{96}|F_{\mu\nu}|^4$ per unordered plaquette ($\frac{1}{192}$ per ordered pair, summed over $a^{-4}$ sites gives $\frac{a^4\lambda^2}{192}\sum_{\mu\ne\nu}|F_{\mu\nu}|^4$). *(b)* For all $p \ne 0$, $p\cdot J(p) = 0 \implies J_\mu^* C_\zeta^{\mu\nu}(p) J_\nu = |J(p)|^2 / p^2$ is $u$-independent. For $p_0 \ne 0$, $p_0 J_0 = -\sum_{m=1}^3 p_m J_m$ gives $\sum_m |J_m|^2 + |\sum_m p_m J_m|^2/p_0^2 = \sum_m |J_m|^2 + |J_0|^2 = |J|^2$, matching $C_\zeta$ identically. For $p_0 = 0$, $J_m(0,\mathbf{p}) = 0$ ($m=1,2,3$) and the quadratic YM action at $p_0 = 0$ decouples into $\frac{1}{2}\mathbf{p}^2|A_0(0,\mathbf{p})|^2 + \frac{1}{2}(\mathbf{p}^2\delta_{mn} - p_m p_n)A_m^*(0,\mathbf{p})A_n(0,\mathbf{p})$, so in the periodic axial gauge $\partial_0 A_0 = 0$ only $A_0(0,\mathbf{p})$ couples to $J_0(0,\mathbf{p})$ with propagator $1/\mathbf{p}^2$, matching $C_\zeta(0,\mathbf{p}; J) = |J_0(0,\mathbf{p})|^2/\mathbf{p}^2$ identically. *(c)* From $\sin^2(y) \ge y^2 - \frac{1}{3}y^4$ ($y = ap_\mu/2$) and $\sum_\mu p_\mu^4 \le (p^2)^2$, $\hat{p}^2 \ge p^2(1 - \frac{a^2 p^2}{12})$; for $a^2 p^2 \le 1$, $\frac{a^2 p^2/12}{1 - a^2 p^2/12} \le \frac{a^2 p^2}{11}$. $\blacksquare$

---

## 6. Summary of Negative Controls (9/9 Certified)

| ID | Hypothesis Perturbed | Exact Certified Failure |
|---|---|---|
| **NC1** | Drop ghost graph $G_4$ (Thm 1) | Ward cancellation fails: $P_1 + P_2 + P_3 = +\frac{3}{2} \ne 0$ for all $u$ |
| **NC2** | Replace plateau by heat-kernel cutoff at $u=0$ (Thm 1) | Strictly destabilizing: $3^5/2^8 = 243/256 < 1 \implies I_{\mathrm{hk}}(0) < 0$ |
| **NC3** | Raise plateau to $h = \frac{3}{4} > \kappa_*(0) = \frac{2}{3}$ (Thm 1) | Flips sign negative: $W(0, \frac{3}{4}) = -\frac{81}{128} < 0$ |
| **NC4** | Restrict $B$ to Abelian flat cone $\operatorname{rank}(G)=1$ (Thm 2) | $V_{\mathrm{YM}}(B) = 0$ at $|B| = 1000$ ($F^4$ alone fails confinement) |
| **NC5** | Use linearized gauge transform `lin1` in MRS scaling even at $\partial A = 0$ (Thm 3) | Defect stays $\Theta(1)$ ($> 50$ at $s = 1000$) as $\lambda \to 0$ |
| **NC6** | Turn on non-constant cutoff $\kappa(3) = \frac{1}{2}$ (Thm 3) | Tree-level BRST defect becomes $+9 \ne 0$ |
| **NC7** | Keep unrenormalized $O(x_i)$ slice errors (Thm 4) | Partial sum fails Cauchy: tail on $[500, 2000]$ exceeds $0.12$ |
| **NC8** | Replace closed Wilson loop by open path $J_{\mathrm{open}}$ (Thm 5) | Breaks $\zeta$-independence: $1/6 \ne 5/36$ |
| **NC9** | Drop $\partial A = 0$ (spatially varying $A$ on $\mathbb{T}^2 = [0,2\pi]^2$) (Thm 3) | Breaks $O(\lambda^3)$ / $O(\lambda^{1/2})$ for both `mrs2` ($-\frac{\pi^2}{8}$) and `exp2` ($-\frac{\pi^2}{4}$), staying $\Theta(1)$ in MRS scaling |
