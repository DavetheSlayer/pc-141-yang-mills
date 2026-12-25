# PC-141 Block YM-D2: Quantitative Ultraviolet Stabilization, Truncated-Gauge & BRST Defect Control, Two-Loop Multiscale Convergence, and Gauge-Invariant Lattice Comparison for 4D $SU(2)$ Yang–Mills with an Infrared Cutoff

**Block:** `YM-D2` (*4D $SU(2)$ ultraviolet construction with an infrared cutoff*)  
**Primary Baseline:** J. Magnen, V. Rivasseau, and R. Sénéor, *Construction of $\mathrm{YM}_4$ with an Infrared Cutoff*, Commun. Math. Phys. **155** (1993), 325–383 (hereafter **[MRS93]**); T. Bałaban, *Large field renormalization. II*, Commun. Math. Phys. **122** (1989), 355–392 (**[Bal89]**).  
**Verification Certificate:** `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero transcendental `math.*` calls, refuses `-O` with exit code `2`, `8/8` negative controls).

---

## 0. Scope, Conventions, and Honest Boundaries

We work on the flat four-dimensional Euclidean torus $\mathbb{T}^4 = \mathbb{R}^4 / \mathbb{Z}^4$ (fixed infrared cutoff, trivial $SU(2)$ principal bundle, zero Fourier mode deleted) in the conventions of **[MRS93 §II]**:
- Lie algebra generators $t^a = i\sigma^a/2$ ($a \in \{1,2,3\}$), $\operatorname{Tr}(t^a t^b) = -\frac{1}{2}\delta^{ab}$, $[t^a, t^b] = -\varepsilon^{abc}t^c$ (identifying $\mathfrak{su}(2) \cong \mathbb{R}^3$ with the cross product $[X, Y]^a = \varepsilon^{abc} X^b Y^c$ as in **[MRS93 (II.1)]**).
- Covariant derivative $D_\mu = \partial_\mu - \lambda [A_\mu, \cdot]$, curvature $F_{\mu\nu} = \partial_\mu A_\nu - \partial_\nu A_\mu - \lambda [A_\mu, A_\nu]$, and pure Yang–Mills action $S_{\mathrm{YM}}(A) = \frac{1}{4}\int_{\mathbb{T}^4} \sum_{\mu,\nu,a} (F_{\mu\nu}^a)^2\,dx$.
- General covariant gauge fixing $\frac{\zeta}{2}\int (\partial_\mu A_\mu)^2$ ($\zeta = 1$ Feynman gauge, $\zeta = \infty$ Landau gauge), giving gluon propagator
  $$C_{\mu\nu}^{ab}(p) = \frac{\delta^{ab}}{p^2}\left(\delta_{\mu\nu} + u\,\frac{p_\mu p_\nu}{p^2}\right), \qquad u := \frac{1}{\zeta} - 1 \in [-1, \infty).$$

### What This Document Proves vs. What Remains Open
- **Proved (and certified in exact rational arithmetic):**
  1. **Theorem 1:** First-principles algebraic derivation of all 7 one-loop gauge-restoring counterterm graphs ($G_1$–$G_4$ for $A^4/24$, $G'_1$–$G'_3$ for $A^2/2$) via the constant-background 1-loop determinant, exact $SU(N)$ Cartan generalization, exact polynomial factorization $W(u,\kappa) = \kappa^2(1-\kappa)(P_1(u) - P_{34}(u)\kappa)$, complete **cutoff-stabilization phase diagram** for heat-kernel and Pauli–Villars cutoffs, and a **universal profile-independent non-asymptotic threshold $\eta \le \frac{1}{9}$** for **[MRS93 §III, Lemma III.1]**.
  2. **Theorem 2:** Sharp Gram-matrix envelope $0 \le V_{\mathrm{YM}}(B) \le \frac{1}{6}|B|^4$ with codimension-$6$ Abelian flat cone in $\mathbb{R}^{12}$, exact axial-gauge pointwise Young stability bound $+\frac{1}{2}\lambda^2 p^2 |A|^2 - \frac{c_4\lambda^4}{24}|A|^4 \le \frac{3}{2 c_4}p^4$, and exact algebraic identification of Lemma III.1 with the quartic derivative of Lemma VI.1's constant-background 1-loop determinant.
  3. **Theorem 3:** Exact polynomial order of truncated gauge-transformation action defects $M^{(k)}(A,\gamma)$ in both fixed-$(A,\gamma)$ and **[MRS93]** large-field scaling $A,\gamma \sim \lambda^{-1/2}$, exact Grassmann nilpotency $s^2 = 0$ of the $SU(2)$ BRST differential, and exact finite-cutoff Slavnov/BRST defect identity with $O(M^{-2\rho})$ one-loop UV suppression.
  4. **Theorem 4:** Exact $\pi$-free 4D $SU(2)$ two-loop RG flow envelopes, uniform $\sum_{i=0}^\infty x_i^2 < \infty$ Cauchy convergence rate vs. $\sum x_i = \infty$ divergence, and an explicit non-asymptotic rational threshold for **[MRS93 Lemma II.1, Eq. (II.28)]** anisotropic large-field box suppression.
  5. **Theorem 5:** Rigorously controlled gauge-invariant comparison between the continuum axial/covariant cutoff theory and the 4D lattice $SU(2)$ Wilson action on $\mathbb{T}^4$: exact two-sided plaquette action sandwich ($S_W^{(a)} \le S_{\mathrm{YM}}^{\mathrm{cont}}$ on all constant Abelian-curvature fields), exact mode-by-mode $\zeta$-independence and axial-vs-covariant equivalence of tree-level rectangular Wilson loops $W(C_{R,T})$, and an explicit $O(a^2 p^2/11)$ infrared propagator discrepancy bound.
- **Explicitly Open (not claimed):**
  - Complete non-perturbative multi-scale cluster/Mayer expansion convergence proof of the UV limit $\rho \to \infty$ for all $n$-point Schwinger functions with full large-field/small-field phase-space interpolation (**[MRS93 §§V–VIII]** full convergence proof).
  - Non-perturbative Slavnov identity limit $E_\rho \to 0$ beyond tree/one-loop and algebraic control.
  - Construction of gauge-invariant local fields satisfying Osterwalder–Schrader reflection positivity and the remaining OS axioms (momentum cutoffs break reflection positivity at finite $\rho$).
  - Removal of the infrared cutoff (infinite-volume limit and 4D mass gap $\Delta > 0$).

---

## 1. Theorem 1: One-Loop $A^4$ & $A^2$ Counterterm Algebra, Universal Cutoff-Stabilization Phase Diagram, and Profile-Independent $\eta$-Threshold

### Statement
Let $u = \frac{1}{\zeta} - 1 \in [-1, \infty)$ denote the covariant gauge parameter and let $\kappa(p) \in [0, 1]$ be a radial ultraviolet momentum cutoff with $\kappa(0) = 1$, $\kappa(\infty) = 0$.

**(a) First-principles determinant derivation & $SU(N)$ generalization.** For a constant Abelian background $B_\mu^a = \phi\,\delta_{\mu 0}\delta^{a 1}$ in pure $SU(2)$, the quadratic fluctuation operator on each charged color sector $q \in \{+1, -1\}$ is $M_{\mu\nu}(k,\phi) = M_{0,\mu\nu}(k) + \phi q V_{1,\mu\nu}(k) + \phi^2 q^2 V_{2,\mu\nu}$ with
$$V_{1,\mu\nu}(k) = 2 k_0 \delta_{\mu\nu} - \delta_{\mu 0} k_\nu - k_\mu \delta_{\nu 0}, \qquad V_{2,\mu\nu} = \delta_{\mu\nu} - \delta_{\mu 0}\delta_{\nu 0},$$
and ghost operator $M_{\mathrm{gh}}(k,\phi) = k^2 + \phi q k_0$. The exact identity $k_\mu k_\nu V_1^{\mu\nu}(k) \equiv 0$ annihilates all $O(u^3)$ and $O(u^4)$ terms. Averaging over $S^3 \subset \mathbb{R}^4$ yields the exact one-loop graph polynomials (in units of $\int \frac{d^4 k}{k^2}$ for $A^2/2$ and $\int \frac{d^4 k}{k^4}$ for $A^4/24$):
- **$A^2/2$:** $G'_1(\kappa^1) = -6 - \frac{3}{2}u$, $G'_2(\kappa^2) = \frac{9}{2} + \frac{3}{2}u$, $G'_3(\kappa^2,\text{ghost}) = -\frac{1}{2}$, with exact $\zeta$-independent sum $G'_1 + G'_2 + G'_3 = -2$ at $\kappa \equiv 1$.
- **$A^4/24$:**
  $$P_1(u) = 36 + 18u + \frac{15}{2}u^2, \quad P_2(u) = -\left(90 + 45u + 15u^2\right), \quad P_3(u) = \frac{111}{2} + 27u + \frac{15}{2}u^2, \quad P_4(u) = -\frac{3}{2},$$
  with $P_{34}(u) := P_3(u) + P_4(u) = 54 + 27u + \frac{15}{2}u^2$ and exact Ward cancellation $P_1(u) + P_2(u) + P_{34}(u) \equiv 0$.
- For general $SU(N)$ ($N \ge 2$) along the Cartan direction $H = \operatorname{diag}(i/2, -i/2, 0, \dots, 0)$, the root-weight sums are $\sum_\alpha \alpha(H)^2 = N$ and $\sum_\alpha \alpha(H)^4 = \frac{N+6}{4}$, scaling the $A^2$ coefficient by $\frac{N}{2}$ and the $A^4$ coefficient by $\frac{N+6}{8}$.

**(b) Exact factorization, sign-change threshold, attained plateau minimum, and optimal plateau.** The $\kappa$-weighted $A^4/24$ integrand factors identically as
$$W(u, \kappa) := P_1(u)\kappa^2 + P_2(u)\kappa^3 + P_{34}(u)\kappa^4 = \kappa^2(1-\kappa)\bigl[P_1(u) - P_{34}(u)\kappa\bigr],$$
with exact $u^2$-free difference $P_{34}(u) - P_1(u) = 9(2 + u)$. Consequently:
1. For every $u \ge -1$, $W(u, \kappa)$ has a unique sign-change threshold $\kappa_*(u) = \frac{P_1(u)}{P_{34}(u)} = \frac{24 + 12u + 5u^2}{36 + 18u + 5u^2} \in [\frac{2}{3}, 1)$ (global minimum $\kappa_*(0) = \frac{2}{3}$ in Feynman gauge; $\kappa_*(-1) = \frac{17}{23}$ in Landau gauge): $W(u,\kappa) > 0$ on $(0, \kappa_*(u))$ and $W(u,\kappa) < 0$ on $(\kappa_*(u), 1)$.
2. At the **[MRS93]** plateau $h = \frac{1}{2}$,
   $$W\!\left(u, \tfrac{1}{2}\right) = \frac{9}{8}\left[\frac{5}{12}\left(u + \frac{3}{5}\right)^2 + \frac{17}{20}\right] \ge \frac{153}{160},$$
   with exact minimum $\frac{153}{160}$ attained at $u = -\frac{3}{5}$ ($\zeta = \frac{5}{2}$).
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
$$V_{\mathrm{YM}}(B) := \frac{1}{4}\sum_{\mu,\nu=0}^3 |[B_\mu, B_\nu]|^2 = \frac{1}{4}\bigl((\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2)\bigr)$$
and the sharp two-sided envelope
$$0 \le V_{\mathrm{YM}}(B) \le \frac{1}{6}|B|^4,$$
with exact sum-of-squares gap $\frac{1}{6}|B|^4 - V_{\mathrm{YM}}(B) = \frac{1}{12}\sum_{a<b}(G_{aa}-G_{bb})^2 + \frac{1}{2}\sum_{a<b} G_{ab}^2 \ge 0$. The upper bound is attained iff $G = c I_3$, while $V_{\mathrm{YM}}(B) = 0$ iff $\operatorname{rank}(G) \le 1$ (a codimension-$6$ Abelian flat cone in $\mathbb{R}^{12}$). Consequently, $F_4$ alone cannot confine large constant backgrounds; the strictly positive-definite $A^4$ counterterm of Theorem 1 is structurally indispensable.

**(b) Exact axial-gauge pointwise Young stability.** In the regularized axial gauge of **[MRS93 (II.17)]**, combining the subtracted positive quadratic interaction $+\frac{1}{2}\lambda^2 p^2 |A|^2$ with the stabilizing $A^4$ counterterm $-\frac{c_4 \lambda^4}{24}|A|^4$ ($c_4 > 0$) satisfies the exact completing-the-square identity
$$\frac{1}{2}\lambda^2 p^2 |A|^2 - \frac{c_4 \lambda^4}{24}|A|^4 = \frac{3}{2 c_4} p^4 - \frac{c_4}{24}\left(\lambda^2 |A|^2 - \frac{6 p^2}{c_4}\right)^2 \le \frac{3}{2 c_4} p^4,$$
attained uniquely at $|A|^2 = \frac{6 p^2}{c_4 \lambda^2}$.

**(c) Algebraic Lemma III.1 $\leftrightarrow$ Lemma VI.1 bridge.** For any constant Abelian background $B_\mu^a = \phi\delta_{\mu 0}\delta^{a 1}$ on the $V_{\mathrm{YM}} = 0$ flat cone, the quartic derivative $\partial_\phi^4 \Gamma_{\mathrm{1loop}}(0)$ of the cutoff-regularized 1-loop effective potential in **[MRS93 §VI, Lemma VI.1]** equals $\int \frac{d^4 k}{k^4} W(u, \kappa(k))$ from Theorem 1(a) identically.

### Proof
*(a)* By Lagrange's cross-product identity in $\mathbb{R}^3$, $|B_\mu \times B_\nu|^2 = |B_\mu|^2|B_\nu|^2 - (B_\mu\cdot B_\nu)^2$. Summing over $\mu,\nu \in \{0,1,2,3\}$ gives $(\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2)$, whence $V_{\mathrm{YM}} = \frac{1}{4}((\operatorname{Tr} G)^2 - \operatorname{Tr}(G^2))$. Expanding $\frac{1}{6}(g_1+g_2+g_3)^2 - \frac{1}{4}((g_1+g_2+g_3)^2 - (g_1^2+g_2^2+g_3^2+2\sum_{a<b}G_{ab}^2))$ gives the exact SOS gap. The space of rank-$\le 1$ matrices $B_\mu^a = v_\mu w^a$ has dimension $4 + 3 - 1 = 6$, hence codimension $12 - 6 = 6$ in $\mathbb{R}^{12}$. *(b)* Direct expansion of the square. *(c)* Immediate from Theorem 1(a). $\blacksquare$

---

## 3. Theorem 3: Truncated Gauge-Transformation Defect & Exact Finite-Cutoff BRST / Slavnov Identity

### Statement
**(a) Exact polynomial order of truncated gauge-transformation action defects.** Consider on $\mathfrak{su}(2)$ the linearized (`lin1`), **[MRS93 (II.6)]** (`mrs2`), and full order-$2$ exponential (`exp2`) truncated gauge transformations:
$$A_\mu^{\mathrm{lin1}} = A_\mu + D_\mu\gamma, \qquad A_\mu^{\mathrm{mrs2}} = A_\mu + D_\mu\gamma + \frac{\lambda}{2}[\gamma, \partial_\mu\gamma], \qquad A_\mu^{\mathrm{exp2}} = A_\mu + D_\mu\gamma + \frac{\lambda}{2}[\gamma, D_\mu\gamma].$$
Let $M(A,\gamma) := |F(A')|^2 - |F(A)|^2$ be the curvature-density defect (**[MRS93 (IV.2)]**).
1. *Fixed-$(A,\gamma)$ scaling:* $M^{\mathrm{lin1}} = O(\lambda^2)$ (exact vanishing of $\lambda^0, \lambda^1$; nonzero at $\lambda^2$), whereas **both** $M^{\mathrm{mrs2}}$ and $M^{\mathrm{exp2}}$ are **$O(\lambda^3)$** (exact vanishing of $\lambda^0, \lambda^1, \lambda^2$; nonzero at $\lambda^3$) — one power sharper than **[MRS93 (IV.2)]**'s stated $O(\lambda^2)$.
2. *Large-field **[MRS93]** scaling $A = \lambda^{-1/2}\tilde{A}, \gamma = \lambda^{-1/2}\tilde{\gamma}$ ($t = \lambda^{1/2}$):* $M^{\mathrm{lin1}} = \Theta(1)$ (fails to vanish as $\lambda \to 0$), whereas **both** $M^{\mathrm{mrs2}}$ and $M^{\mathrm{exp2}}$ have exact $t^0 = 0$ and scale as $O(\lambda^{1/2})$.

**(b) Exact $SU(2)$ BRST nilpotency and finite-cutoff Slavnov defect.** On the $\mathfrak{su}(2)$ gauge–ghost Grassmann algebra with
$$s A_\mu^a = \partial_\mu c^a - \lambda\varepsilon^{abc} A_\mu^b c^c, \qquad s c^a = +\frac{\lambda}{2}\varepsilon^{abc} c^b c^c,$$
the graded derivation $s$ satisfies exact nilpotency $s^2(c^a) = s^2(\partial_\mu c^a) = s^2(A_\mu^a) = 0$. For the momentum-cutoff action $S_\rho = S_{\mathrm{YM+gf+gh}} + S_{\mathrm{cut}}^\rho + S_{\mathrm{ct}}^\rho$ with $S_{\mathrm{cut}}^\rho = \frac{1}{2}\sum_p (\kappa_\rho(p)^{-1} - 1) p^2 |A(p)|^2$, the exact finite-cutoff Slavnov/BRST identity is $\langle s\mathcal{O}\rangle_\rho = \langle \mathcal{O}\,\Delta_{\mathrm{BRST}}^\rho\rangle_\rho$ with $\Delta_{\mathrm{BRST}}^\rho = s S_{\mathrm{cut}}^\rho + s S_{\mathrm{ct}}^\rho$. Whenever $\kappa_\rho(p) \equiv 1$ on external modes $|p_{\mathrm{ext}}| \le \Lambda_0 < M^\rho$, the tree-level defect vanishes identically and the high-momentum tail $|k| \ge M^\rho$ of the one-loop Slavnov insertion satisfies $\int_{|k|\ge M^\rho} \frac{dk}{k^3} = \frac{1}{2 M^{2\rho}} \le M^{-2\rho}$.

### Proof
*(a)* Exact Lagrange interpolation over $\mathbb{Q}$ of the degree-$\le 10$ polynomial $M(A,\gamma)$ in $\lambda$ (and in $t = \lambda^{1/2}$ under $A = t^{-1}\tilde{A}, \gamma = t^{-1}\tilde{\gamma}$) certifies the exact vanishing orders and nonzero leading coefficients in `verify_certificate.py`. *(b)* Exact Grassmann wedge-product computation over $\mathbb{Q}$ verifies $s^2 = 0$ on all generators; the tree-level and high-momentum tail bounds follow directly from $\kappa_\rho(p) = 1$ for $|p| \le M^\rho$ and $\int_{M^\rho}^\infty k^{-3}\,dk = \frac{1}{2}M^{-2\rho}$. $\blacksquare$

---

## 4. Theorem 4: Exact $\pi$-Free 4D $SU(2)$ Two-Loop RG Envelopes, Multiscale Cauchy Convergence, and Non-Asymptotic Lemma II.1 Box Suppression

### Statement
Let $x(s) := \frac{\lambda(s)^2}{16\pi^2}$ denote the $\pi$-free rescaled coupling as a function of log-scale $s = \ln(\mu/\mu_0) \ge 0$ for pure 4D $SU(2)$ Yang–Mills, obeying the two-loop RG equation
$$\frac{dx}{ds} = -b_0 x^2 - b_1 x^3, \qquad b_0 = \frac{44}{3}, \qquad b_1 = \frac{272}{3}, \qquad \frac{b_1}{b_0^2} = \frac{51}{121}.$$

**(a) Exact non-asymptotic two-sided rational envelope.** For every $x_0 > 0$ and every $s \ge 0$, the exact solution satisfies
$$x_{\mathrm{low}}(s) := \frac{x_0}{1 + (b_0 + b_1 x_0) x_0 s} \le x(s) \le \frac{x_0}{1 + b_0 x_0 s} =: x_{\mathrm{high}}(s).$$

**(b) Multiscale Cauchy convergence rate vs. unrenormalized divergence.** For discrete scale ratio $M = 2$ (with exact rational bracket $\frac{693147}{10^6} < \ell_{\mathrm{low}} < \ln 2 < \ell_{\mathrm{high}} < \frac{693148}{10^6}$ from the $\operatorname{artanh}(1/3)$ series) and $x_i := x(i\ln 2)$, setting $A := b_0 x_0 \ell_{\mathrm{low}}$:
$$\sum_{i=0}^\infty x_i^2 \le x_0^2 + \frac{x_0^2}{A}, \qquad \sum_{i=N}^\infty x_i^2 \le \frac{x_0^2}{A(1 + A(N-1))} \quad (\forall N \ge 1).$$
Hence any multiscale expansion with $O(x_i^2)$ per-slice remainder is uniformly Cauchy as $\rho \to \infty$ with explicit $O(1/N)$ tail rate. Conversely, $\sum_{i=0}^\infty x_i = +\infty$ diverges logarithmically (proving 1-loop coupling renormalization is necessary and sufficient for UV scale-sum convergence).

**(c) Non-asymptotic **[MRS93 Lemma II.1, Eq. (II.28)]** large-field box suppression.** For any even integer $P_i = \lambda_i^{-\varepsilon/2} \in 2\mathbb{Z}_{>0}$ and cluster constant $K > 0$, using $m! \le m^m$,
$$(K\lambda_i^\varepsilon)^{P_i} (P_i/2)! \le \left(K\lambda_i^{3\varepsilon/4}\right)^{P_i} \le 2^{-P_i} \qquad \text{whenever } K\lambda_i^{3\varepsilon/4} \le \frac{1}{2}.$$

### Proof
*(a)* Since $x_{\mathrm{high}}' = -b_0 x_{\mathrm{high}}^2 > -b_0 x_{\mathrm{high}}^2 - b_1 x_{\mathrm{high}}^3$, $x_{\mathrm{high}}$ is a strict supersolution; since $0 < x_{\mathrm{low}} \le x_0$, $x_{\mathrm{low}}' = -(b_0 + b_1 x_0) x_{\mathrm{low}}^2 \le -(b_0 + b_1 x_{\mathrm{low}}) x_{\mathrm{low}}^2$, so $x_{\mathrm{low}}$ is a subsolution. Comparison for scalar ODEs yields $x_{\mathrm{low}} \le x \le x_{\mathrm{high}}$. *(b)* Telescoping comparison $f(i) = \frac{x_0^2}{(1+Ai)^2} \le \frac{x_0^2}{A}\bigl(\frac{1}{1+A(i-1)} - \frac{1}{1+Ai}\bigr)$ summed over $i \ge N$ gives the exact tail bound; divergence of $\sum x_i$ follows from $x_i \ge x_{\mathrm{low}}(i\ell_{\mathrm{high}})$. *(c)* $(P_i/2)! \le (P_i/2)^{P_i/2} \le P_i^{P_i/2} = \lambda_i^{-\varepsilon P_i/4}$, so $(K\lambda_i^\varepsilon)^{P_i}(P_i/2)! \le (K\lambda_i^{3\varepsilon/4})^{P_i}$. $\blacksquare$

---

## 5. Theorem 5: Rigorously Controlled Gauge-Invariant Comparison (Continuum Axial/Covariant Cutoff vs. Lattice $SU(2)$ Wilson Action on $\mathbb{T}^4$)

### Statement
**(a) Exact $SU(2)$ plaquette-vs-continuum action sandwich.** Let $U_\mu(x) = \exp(a\lambda A_\mu(x)) \in SU(2)$ on $\mathbb{T}_N^4 = (a\mathbb{Z}/\mathbb{Z})^4$ with Wilson coupling $\beta = 4/\lambda^2$. For any constant Abelian-curvature $SU(2)$ configuration ($F_{\mu\nu}$ constant in a Cartan direction, where $U_p = \exp(a^2\lambda F_{\mu\nu})$ is exact), each plaquette has $\frac{1}{2}\operatorname{Tr} U_p = \cos(x_p)$ with $x_p = \frac{1}{2}a^2\lambda |F_{\mu\nu}|$, and the lattice Wilson action $S_W^{(a)}(U) = \beta\sum_p(1 - \cos x_p)$ satisfies the strict non-asymptotic inequality
$$0 \le S_{\mathrm{YM}}^{\mathrm{cont}}(A) - S_W^{(a)}(U) \le \frac{a^4 \lambda^2}{192}\sum_{\mu\ne\nu} |F_{\mu\nu}|^4.$$

**(b) Exact tree-level gauge-invariant Wilson-loop equivalence on $\mathbb{T}^4$.** For every closed rectangular Wilson loop $C_{R,T}$ in the $(0,1)$-plane and every Fourier mode $p \in \mathbb{Z}^4 \setminus \{0\}$ with $p_0 \ne 0$, the loop current $J_\mu(p) = \oint_{C_{R,T}} e^{ip\cdot x}\,dx_\mu$ is identically divergence-free ($p_\mu J_\mu(p) = 0$). Consequently:
1. The covariant $\zeta$-gauge quadratic form $J_\mu C_{\zeta}^{\mu\nu}(p) J_\nu$ is **identically independent of $u = \frac{1}{\zeta} - 1$**.
2. The axial-gauge ($A_0 = 0$) propagator $C_{\mathrm{ax}, mn}(p) = \frac{1}{p^2}(\delta_{mn} + \frac{p_m p_n}{p_0^2})$ ($m,n \in \{1,2,3\}$) is the exact inverse of $M_{\mathrm{ax},mn}(p) = p^2\delta_{mn} - p_m p_n$ and satisfies $J_m C_{\mathrm{ax}}^{mn}(p) J_n = J_\mu C_\zeta^{\mu\nu}(p) J_\nu$ **identically mode-by-mode**.

**(c) Infrared lattice-vs-continuum propagator discrepancy bound.** For every infrared mode $p \in \mathbb{Z}^4 \setminus \{0\}$ with $a|p| \le 1$, the lattice squared momentum $\hat{p}^2 = \sum_\mu \frac{4}{a^2}\sin^2(\frac{a p_\mu}{2})$ satisfies $p^2(1 - \frac{a^2 p^2}{12}) \le \hat{p}^2 \le p^2$, yielding the exact relative propagator bound
$$0 \le \frac{1/\hat{p}^2 - 1/p^2}{1/p^2} \le \frac{a^2 p^2}{11}.$$

### Proof
*(a)* For all $x \in \mathbb{R}$, $\frac{1}{2}x^2 - \frac{1}{24}x^4 \le 1 - \cos x \le \frac{1}{2}x^2$. With $\beta = 4/\lambda^2$ and $x_p = \frac{1}{2}a^2\lambda|F_{\mu\nu}|$, $\beta\cdot\frac{1}{2}x_p^2 = \frac{1}{2}a^4|F_{\mu\nu}|^2$ equals the continuum plaquette action, and $\beta\cdot\frac{1}{24}x_p^4 = \frac{a^8\lambda^2}{96}|F_{\mu\nu}|^4$ per unordered plaquette ($\frac{1}{192}$ per ordered pair, summed over $a^{-4}$ sites gives $\frac{a^4\lambda^2}{192}\sum_{\mu\ne\nu}|F_{\mu\nu}|^4$). *(b)* Direct algebra: $p\cdot J = 0 \implies p_0 J_0 = -\sum_{m=1}^3 p_m J_m$, so $\sum_m J_m^2 + (\sum_m p_m J_m)^2/p_0^2 = \sum_m J_m^2 + J_0^2 = |J|^2$, matching $C_\zeta(p; J) = |J|^2/p^2$ identically. *(c)* From $\sin^2(y) \ge y^2 - \frac{1}{3}y^4$ ($y = ap_\mu/2$) and $\sum_\mu p_\mu^4 \le (p^2)^2$, $\hat{p}^2 \ge p^2(1 - \frac{a^2 p^2}{12})$; for $a^2 p^2 \le 1$, $\frac{a^2 p^2/12}{1 - a^2 p^2/12} \le \frac{a^2 p^2}{11}$. $\blacksquare$

---

## 6. Summary of Negative Controls (8/8 Certified)

| ID | Hypothesis Perturbed | Exact Certified Failure |
|---|---|---|
| **NC1** | Drop ghost graph $G_4$ (Thm 1) | Ward cancellation fails: $P_1 + P_2 + P_3 = +\frac{3}{2} \ne 0$ for all $u$ |
| **NC2** | Replace plateau by heat-kernel cutoff at $u=0$ (Thm 1) | Strictly destabilizing: $3^5/2^8 = 243/256 < 1 \implies I_{\mathrm{hk}}(0) < 0$ |
| **NC3** | Raise plateau to $h = \frac{3}{4} > \kappa_*(0) = \frac{2}{3}$ (Thm 1) | Flips sign negative: $W(0, \frac{3}{4}) = -\frac{81}{128} < 0$ |
| **NC4** | Restrict $B$ to Abelian flat cone $\operatorname{rank}(G)=1$ (Thm 2) | $V_{\mathrm{YM}}(B) = 0$ at $|B| = 1000$ ($F_4$ fails confinement) |
| **NC5** | Use linearized gauge transform `lin1` in MRS scaling (Thm 3) | Defect stays $\Theta(1)$ ($> 50$ at $s = 1000$) as $\lambda \to 0$ |
| **NC6** | Turn on non-constant cutoff $\kappa(3) = \frac{1}{2}$ (Thm 3) | Tree-level BRST defect becomes $+9 \ne 0$ |
| **NC7** | Keep unrenormalized $O(x_i)$ slice errors (Thm 4) | Partial sum fails Cauchy: tail on $[500, 2000]$ exceeds $0.12$ |
| **NC8** | Replace closed Wilson loop by open path $J_{\mathrm{open}}$ (Thm 5) | Breaks $\zeta$-independence: $1/6 \ne 5/36$ |
