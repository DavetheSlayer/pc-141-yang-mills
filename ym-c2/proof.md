# YM-C2: Logarithmic Perimeter Gain up to $\beta_W^{3/10}$, Sharp Haar Total-Variation Prefactor, and Sharpened Conditional Area Law for 3D $SU(2)$ Lattice Yang–Mills

## 1. Setting, Conventions, and Main Theorems

We work on the unit-spacing three-dimensional cubic lattice $\mathbb{Z}^3$ with the isotropic defining $SU(2)$ Wilson action. Identifying $SU(2) \cong S^3 \subset \mathbb{H}$ with unit quaternions, each unoriented unit square (plaquette) $p$ appears once with deficit
$$
 d_p(U) := 1 - \operatorname{sc}(U_p) = \tfrac{1}{2} |1 - U_p|^2,
$$
where $\operatorname{sc}(q) = \tfrac{1}{2}\operatorname{ReTr}(q)$ is the quaternion scalar part. The finite-volume Wilson measure on a free box $\Lambda \subset \mathbb{Z}^3$ has density proportional to
$$
 \exp\!\left(b \sum_{p \subset \Lambda} \operatorname{ReTr} U_p\right) = \exp\!\left(\beta \sum_{p \subset \Lambda} \operatorname{sc} U_p\right),
 \qquad \beta := \beta_W = 2b.
$$
For any coordinate rectangle $\partial(R, T)$ with positive integer side lengths $R, T \ge 1$, write
$$
 W(R, T) := \operatorname{sc}(U_{\partial(R, T)}) = \tfrac{1}{2}\operatorname{ReTr}(U_{\partial(R, T)}),
 \qquad P := 2(R + T),
 \qquad m := \min(R, T).
$$
All expectations $\mu$ below range over every free-box subsequential thermodynamic limit on $\mathbb{Z}^3$ (and every infinite-volume Wilson Gibbs specification), uniformly over all positions, coordinate orientations, and aspect ratios.

### Theorem 1 (Unconditional Logarithmic Perimeter Gain up to $\beta^{3/10}$ and Sharp Haar TV Prefactor)
There exists an absolute finite constant $C > 0$ such that for every $\beta = \beta_W = 2b \ge 1$, every free-box subsequential thermodynamic limit (and every infinite-volume Wilson Gibbs state) $\mu$, and all positive integers $R, T \ge 1$,
$$
 \max\!\left\{\, |\mu W(R, T)|,\; \tfrac{1}{10}\,\|\mathcal{L}_\mu(U_{\partial(R, T)}) - \mathrm{Haar}_{SU(2)}\|_{\mathrm{TV}} \,\right\}
 \;\le\;
 \exp\!\left[-\frac{P}{\beta}\left(\frac{3}{4\pi}\log\min\!\big(m,\, \beta^{3/10}\big) - C\right)\right].
 \tag{T1}
$$
In particular, for every fixed $R \ge 1$, the static potential lower bound satisfies
$$
 \liminf_{T \to \infty} -\frac{1}{T}\log|\mu W(R, T)|
 \;\ge\;
 \frac{2}{\beta}\left(\frac{3}{4\pi}\log\min\!\big(R,\, \beta^{3/10}\big) - C\right),
$$
and for $m \ge \beta^{3/10}$ the leading saturated coefficient of $\log \beta$ inside the braces increases from $\frac{3}{16\pi}$ (#4731) and $\frac{3}{14\pi}$ (#6645) to
$$
 \frac{9}{40\pi} \approx 0.07162,
$$
a strictly diverging logarithmic gain of $+\frac{1}{70}\log\beta$ over #6645 and $+\frac{1}{20}\log\beta$ over #4731, with no $\log\log\beta$ loss, while simultaneously cutting the Haar total-variation prefactor from $27$ (#6645) to $10$ ($2.7\times$ tighter).

### Theorem 2 (Sharpened Conditional Area-Law Criterion)
Fix any $b > 0$ and let $Z_A(t; \Sigma)$ denote the 3D $SU(2)$ Wilson partition function (full-trace coupling $b$) in direction $A \in \{F, P\}$ of length $t$ over a $2s \times 2s$ transverse section $\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PP}\}$. Set
$$
 g(p) := \big((1 + p)(1 + p^2)\big)^2 - 1 = 2p + 3p^2 + 4p^3 + 3p^4 + 2p^5 + p^6,
 \qquad
 q(\rho) := \frac{g(g(\rho))^2}{\rho}.
$$
Suppose that at some integer $s \ge 3$ and some $0 < \rho \le \frac{10}{241}$ (note $\frac{10}{241} \approx 0.041494 > \frac{1}{25} = 0.04$),
$$
 \max_{\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PP}\}}
 \left\{\frac{Z_F(s; \Sigma)\, Z_P(s; \Sigma)}{Z_F(2s; \Sigma)} - 1\right\} \;\le\; \rho.
 \tag{T2}
$$
Then $q(\rho) < 1$ (and strictly $q(\rho) < 24\rho$ for every $\rho \in (0, 1/25]$, with $q(\rho)/\rho \to 16$ as $\rho \to 0^+$), and every free-box subsequential thermodynamic limit $\mu$ satisfies, for all integers $R, T \ge 1$,
$$
 0 \;\le\; \mu W(R, T) \;\le\; q(\rho)^{RT / (4 s^2)} = \exp\!\left[-\frac{\log(1/q(\rho))}{4 s^2}\, R T\right].
 \tag{T3}
$$

### Comparison Against Accepted Baselines (#4731 and #6645)

| Quantity | #4731 (accepted) | #6645 (accepted) | **This work** | Improvement over #6645 |
|---|---:|---:|---:|---|
| Unconditional cutoff $L(\beta)$ | $\beta^{1/4}$ ($0.2500$) | $\beta^{2/7}$ ($0.2857$) | **$\beta^{3/10}$ ($0.3000$)** | $+\frac{1}{70}\log\beta$ (pure, no $\log\log\beta$ loss) |
| Saturated $\log\beta$ coefficient | $\frac{3}{16\pi} \approx 0.05968$ | $\frac{3}{14\pi} \approx 0.06821$ | **$\frac{9}{40\pi} \approx 0.07162$** | $+\frac{3}{280\pi}$ ($+5.0\%$) |
| Cell comparison threshold | — | $\beta \ge A d^7$ | **$\beta \ge A d^5$** | Two full powers of $d$ saved |
| Haar TV prefactor vs. $B_1$ | — | $27$ | **$10$** | **$2.7\times$ tighter** |
| Conditional area-law threshold $\rho$ | — | $\rho \le \frac{1}{25} = 0.04000$ | **$\rho \le \frac{10}{241} \approx 0.04149$** | Strictly wider range |
| Conditional decay factor $q$ | — | $24\rho$ | **$q(\rho) = g(g(\rho))^2/\rho$** | Strictly smaller $\forall \rho \in (0, 1/25]$ ($16\rho$ as $\rho \to 0^+$) |

*Scope note:* Theorem 1 saturates at fixed $\beta$ and Theorem 2 is conditional on (T2); the unconditional fixed-coupling weak-coupling area law requested by YM-C2 remains open.

---

## 2. Exact 3D Discrete Gaffney Identity and Mixed-BC Sobolev / Green's Function Bounds

Fix a pinned cell $c = [0, d]^3$ with $d \ge 2$. Let $V_{\mathrm{int}} := \{1, \dots, d-1\}^3$ ($|V_{\mathrm{int}}| = (d-1)^3$) be the interior vertices, and let $E_{\mathrm{int}}$ be the interior links (those with at least one endpoint in $V_{\mathrm{int}}$, so $|E_{\mathrm{int}}| = 3d(d-1)^2$). The gauge-invariant degree-of-freedom count is
$$
 M := |E_{\mathrm{int}}| - |V_{\mathrm{int}}| = (2d + 1)(d - 1)^2.
$$
For any 1-form $Y \in \mathfrak{su}(2)^{E_{\mathrm{int}}}$, extend $Y$ by $0$ on all boundary links $\partial c$. Define the discrete curl $D Y$ on all plaquettes of $[0, d]^3$ (note boundary plaquettes contribute $0$ since $Y = 0$ on $\partial c$) and the interior divergence at $x \in V_{\mathrm{int}}$:
$$
 (\operatorname{div} Y)(x) := \sum_{i=1}^3 \big(Y_i(x) - Y_i(x - e_i)\big),
 \qquad
 \Sigma := \{Y \in \mathfrak{su}(2)^{E_{\mathrm{int}}} : (\operatorname{div} Y)(x) = 0\; \forall x \in V_{\mathrm{int}}\}.
$$

### Lemma 2.1 (Exact Discrete Gaffney Identity with Zero Boundary Error)
For every $d \ge 2$ and every $Y \in \mathfrak{su}(2)^{E_{\mathrm{int}}}$ vanishing on $\partial c$,
$$
 \|D Y\|_2^2 + \|\operatorname{div} Y\|_{V_{\mathrm{int}}}^2 = \|\nabla_{\mathrm{mixed}} Y\|_2^2 := \sum_{i=1}^3 \left( \sum_{j \ne i} \|\Delta_j Y_i\|_2^2 + \|\nabla_i^* Y_i\|_{V_{\mathrm{int}}}^2 \right),
 \tag{1}
$$
where each component $Y_i$ has Dirichlet boundary conditions in the two transverse directions $j \ne i$ and Neumann boundary conditions in its longitudinal direction $i$.

*Proof.* Expanding $\|D Y\|_2^2 = \sum_{i < j} \sum_{p \in P_{ij}} |\Delta_i Y_j - \Delta_j Y_i|^2$ produces the transverse gradient terms $\sum_{j \ne i} \|\Delta_j Y_i\|_2^2$ minus the cross terms $2\sum_{i<j} \sum_{p \in P_{ij}} \langle \Delta_i Y_j, \Delta_j Y_i \rangle$. For a fixed $xy$-plane $z \in \{1, \dots, d-1\}$, since $Y_y(0, y, z) = Y_y(d, y, z) = 0$ and $Y_x(x, 0, z) = Y_x(x, d, z) = 0$, expanding the four terms of $\sum_{x=0}^{d-1} \sum_{y=0}^{d-1} \langle Y_y(x+1,y) - Y_y(x,y),\, Y_x(x,y+1) - Y_x(x,y) \rangle$ and shifting indices by $1$ yields identically
$$
 \sum_{x=1}^{d-1} \sum_{y=1}^{d-1} \langle Y_y(x, y) - Y_y(x, y-1),\, Y_x(x, y) - Y_x(x-1, y) \rangle
 = \sum_{x \in V_{\mathrm{int}}} \langle \nabla_y^* Y_y(x),\, \nabla_x^* Y_x(x) \rangle.
$$
By axis symmetry, all three pairs $(i, j)$ cancel the cross terms of $\|\operatorname{div} Y\|_{V_{\mathrm{int}}}^2$ identically, leaving (1). $\square$

### Lemma 2.2 (Explicit 3D Mixed-BC Sobolev Inequality and Green's Function Diagonal Bound)
For every $d \ge 2$ and every $Y \in \Sigma$, with $H := \|D Y\|_2$ and $C_{\mathrm{Sob}} := \frac{8}{5}$,
$$
 \|Y\|_\infty \le \|Y\|_6 \le C_{\mathrm{Sob}}\, H,
 \qquad
 \|Y\|_4^2 \le (3d^3)^{1/6} \|Y\|_6^2 \le 2 C_{\mathrm{Sob}}^2\, d^{1/2} H^2,
 \qquad
 \|Y\|_3 \le (3d^3)^{1/6} \|Y\|_6 \le 2 C_{\mathrm{Sob}}\, d^{1/2} H,
 \qquad
 \|Y\|_2 \le \frac{d}{2}\, H.
 \tag{2}
$$
Similarly, for every scalar or $\mathbb{R}^k$-valued vertex field $u$ on $[0, d]^3$ vanishing on all of $\partial c$ (Dirichlet BC in all three directions), $\|u\|_\infty \le \|u\|_6 \le C_{\mathrm{Sob}, D}\,\|\nabla u\|_2$ with $C_{\mathrm{Sob}, D} := 2/\sqrt{3} < C_{\mathrm{Sob}}$. Moreover, letting $Q := (D^* D)|_\Sigma$ and $-\Delta_D := \nabla^* \nabla$ on $H^1_0(V_{\mathrm{int}})$, every interior link $e \in E_{\mathrm{int}}$ and every interior vertex $x \in V_{\mathrm{int}}$ satisfy
$$
 (Q^{-1})_{ee} \le C_{\mathrm{Sob}}^2 = \frac{64}{25},
 \qquad
 (-\Delta_D)^{-1}(x, x) \le C_{\mathrm{Sob}}^2 = \frac{64}{25}.
 \tag{3}
$$

*Proof.* Consider a scalar component $u = Y_1$ on $\{0, \dots, d-1\} \times \{1, \dots, d-1\}^2$ (zero at $y, z \in \{0, d\}$). Using the exact algebraic identity $2(a^3 + b^3) - (a + b)(a^2 + b^2) = (a - b)^2(a + b) \ge 0$ for $a, b \ge 0$, we have $|p^4 - q^4| \le 2(|p|^3 + |q|^3)|p - q|$.
- In $y$ (Dirichlet): $|u(x,y,z)|^4 \le \tfrac{1}{2}\sum_{y'=0}^{d-1} |u(y'+1)^4 - u(y')^4| \le \sum_{y'=0}^{d-1} (|u(y'+1)|^3 + |u(y')|^3)|\Delta_y u| =: G_y(x,z)$. By Cauchy–Schwarz and $(p+q)^2 \le 2(p^2+q^2)$, $\sum_{x,z} G_y \le 2 \|u\|_6^3 \|\Delta_y u\|_2$.
- In $z$ (Dirichlet): identically $|u(x,y,z)|^4 \le G_z(x,y)$ with $\sum_{x,y} G_z \le 2 \|u\|_6^3 \|\Delta_z u\|_2$.
- In $x$ (Neumann): averaging $|u(x,y,z)|^4 \le |u(x_0,y,z)|^4 + 2\sum_{x'=0}^{d-2}(|u(x'+1)|^3+|u(x')|^3)|\Delta_x u|$ over $x_0 \in \{0,\dots,d-1\}$ gives $|u|^4 \le \tilde G_x(y,z)$ with $\sum_{y,z} \tilde G_x \le \frac{1}{d}\|u\|_4^4 + 4\|u\|_6^3\|\Delta_x u\|_2$.
By 1D discrete Dirichlet Poincaré in $y$, $|u(x,y,z)| \le \frac{1}{2}\sum_{y'}|\Delta_y u| \le \frac{\sqrt{d}}{2}\|\Delta_y u(x,\cdot,z)\|_2$, so $\|u\|_2 \le \frac{d}{2}\|\Delta_y u\|_2$ and $\frac{1}{d}\|u\|_4^4 \le \frac{1}{d}\|u\|_6^3\|u\|_2 \le \frac{1}{2}\|u\|_6^3\|\Delta_y u\|_2$.

Writing $|u|^6 = (|u|^4)^{3/2} \le \tilde G_x^{1/2} G_y^{1/2} G_z^{1/2}$ and applying Loomis–Whitney gives
$$
 \|u\|_6^6 \le \left(\|u\|_6^3(4a + \tfrac{1}{2}b)\right)^{1/2} \left(2\|u\|_6^3 b\right)^{1/2} \left(2\|u\|_6^3 c\right)^{1/2}
 \implies \|u\|_6^3 \le 4(4a + \tfrac{1}{2}b) b c,
$$
where $a = \|\Delta_x u\|_2$, $b = \|\Delta_y u\|_2$, $c = \|\Delta_z u\|_2$. Setting $x = a^2, y = b^2, z = c^2$ with $x + y + z = E$:
by Cauchy–Schwarz with weight $t = 8/9$, $(4\sqrt{x} + \tfrac{1}{2}\sqrt{y})^2 \le \left(\frac{16}{8/9} + \frac{1/4}{1/9}\right)(\frac{8}{9}x + \frac{1}{9}y) = 18x + \frac{9}{4}y$; then by 3-term AM–GM,
$$
 (18x + \tfrac{9}{4}y) y z = \frac{144}{7}\left(x + \frac{1}{8}y\right)\left(\frac{7}{8}y\right) z \le \frac{144}{7}\left(\frac{x+y+z}{3}\right)^3 = \frac{16}{21} E^3.
$$
Thus $\|u\|_6^6 \le 16 \cdot \frac{16}{21} E^3 = \frac{256}{21} E^3 < (8/5)^6 E^3$. Summing over the three components (using $\ell^6 \le \ell^2$ on $\mathbb{R}^3$ and Lemma 2.1) yields $\|Y\|_6 \le C_{\mathrm{Sob}} H$. For a vertex field $u$ with Dirichlet BC in all three directions, all three faces obey the Dirichlet bound $2\|u\|_6^3\|\Delta_i u\|_2$, so Loomis–Whitney gives $\|u\|_6^6 \le 64 a^2 b^2 c^2 \le \frac{64}{27} E^3$, i.e. $C_{\mathrm{Sob}, D} = (64/27)^{1/6} = 2/\sqrt{3} < 8/5$ (and summing over $\mathbb{R}^k$ components preserves the constant). The $\ell^4$, $\ell^3$, and $\ell^2$ bounds follow by Hölder and 1D Dirichlet Poincaré. Finally, (3) follows immediately from the variational identity
$$
 (Q^{-1})_{ee} = \sup_{Y \in \Sigma \setminus \{0\}} \frac{|Y_e|^2}{\|DY\|_2^2} \le \sup_{Y \in \Sigma \setminus \{0\}} \frac{\|Y\|_6^2}{\|DY\|_2^2} \le C_{\mathrm{Sob}}^2 = \frac{64}{25},
$$
and identically for $(-\Delta_D)^{-1}(x, x)$ (which has Dirichlet BC in all three directions). $\square$

---

## 3. Surface-Order Cell Comparison at $\beta \ge A d^5$ via 3D Coulomb Gauge

On a pinned cell $c = [0, d]^3$, define the half-surface-weighted cell energy
$$
 E_c(U) := \sum_{p \subset c} w_p d_p(U), \qquad w_p = \tfrac{1}{2} \text{ on } \partial c,\quad w_p = 1 \text{ elsewhere},
$$
and let $m := \min_{\partial c\text{ fixed}} E_c(U)$ attained at a minimizer $U^0$. Let $G = G_{\beta, d} := (2\pi^2)^{-M} \det(-\Delta_D)^{1/2} \int_{\Sigma} e^{-\frac{\beta}{2}\|D\tilde Y\|_2^2}\, d\tilde Y$, which is independent of boundary data and coincides identically with the forest-gauge Gaussian integral of #6645 (hence $(c\beta^{-3/2})^M \le G \le (C\beta^{-3/2})^M$).

### Proposition 3.1 (Cell Comparison with Weighted Fluctuations at $\beta \ge A d^5$)
There exist absolute constants $d_0, A, C, c > 0$ such that for all $d \ge d_0$, $\beta \ge A d^5$, $\beta \ge e^2$, $\beta(1 - 1/d) \le \gamma \le \beta$, and any nonnegative weights $\{w_e\}_{e \in E_{\mathrm{int}}}$ supported on links transverse to a chosen axis $z$ with $\lambda \ge 0$ satisfying
$$
 \frac{\lambda\, d^2 \max_e w_e}{\beta} \le c_0
$$
(for a sufficiently small absolute $c_0 > 0$), there exists a measurable boundary-fixing vertex gauge $g_c(U) \in SU(2)^{V_{\mathrm{int}}}$ ($g_c = 1$ on $\partial c$) such that
$$
 G\, e^{-C d^2 - C \beta m} \;\le\; Z_c(\beta),
 \qquad
 \int \exp\!\left(-\gamma E_c(U) + \lambda \sum_{e \in E_{\mathrm{int}}} w_e |U_e^{g_c(U)} - U_e^0|^2\right) dU
 \;\le\;
 G\, \exp\!\left(C d^2 - c \beta m + \frac{4 C_{\mathrm{Sob}}^2 \lambda}{\beta} \sum_{e \in E_{\mathrm{int}}} w_e\right).
 \tag{4}
$$

### Proof of Proposition 3.1

**Step 1 (Reference straightening and large-field / large-$m$ regimes).**
Apply the common vertex gauge of #6645 (Section 1, Eq. (3)) to both $U^0$ and $U$, straightening $U^0$ so that
$$
 \|U^0 - 1\|_\infty \le C\sqrt{d m}, \qquad \|U^0 - 1\|_2 \le C d\sqrt{m}.
 \tag{5}
$$
Fix $\tau := A_0 d^3 / \beta$ for a sufficiently large absolute $A_0$, then take $A$ sufficiently large so that $d\sqrt{\tau} = \sqrt{A_0} d^{5/2} \beta^{-1/2} \le \sqrt{A_0/A} \ll 1$.
- Whenever $E_c(U) > \tau$ or $m > \tau$, define $g_c(U)$ to be the vertical forest gauge of #6645 (with forest axis $z$), which satisfies $\sum_{e \perp z} |U_e^{g_c} - U_e^0|^2 \le C d^2 E_c(U)$ unconditionally. For $\frac{\lambda d^2 \max w_e}{\beta} \le c_0$, we have $\lambda \sum_e w_e |U_e^{g_c} - U_e^0|^2 \le \frac{\beta}{4d} E_c(U)$, so the large-field integral $E_c > \tau$ is bounded by $e^{-\gamma(m+\tau)/4} Z_c(\gamma/2) \le G e^{C d^2 - c\beta m}$ exactly as in #6645, and the $m > \tau$ lower bound follows identically by restricting the $M$ forest-free links to a $\beta^{-1/2}$-neighborhood of $U^0$.

**Step 2 (Existence and uniqueness of 3D covariant Coulomb gauge on $E_c(U) \le \tau$, $m \le \tau$).**
First, interpolating $\ell^3$ between the $\ell^\infty$ and $\ell^2$ bounds of (5) gives, for all $m \le \tau = A_0 d^3/\beta$ and $\beta \ge A d^5$,
$$
 \|U^0 - 1\|_3 \le \|U^0 - 1\|_\infty^{1/3} \|U^0 - 1\|_2^{2/3}
 \le C d^{5/6} m^{1/2}
 \le C\sqrt{A_0}\, d^{7/3}\beta^{-1/2}
 \le C\sqrt{A_0/A}\, d^{-1/6} \ll 1.
 \tag{5'}
$$
For $W_e := (g \cdot U)_e (U^0_e)^{-1} \in SU(2)$ with $\operatorname{sc}(W_e) > 0$, use the sine-coordinate $Y_e := \operatorname{Im}(W_e) \in \mathfrak{su}(2)$, so $W_e = s_e + Y_e$ with $s_e = \sqrt{1 - |Y_e|^2}$. Define the gauge-fixing functional $\mathcal{F}(g; U) := \sum_{e \in E_{\mathrm{int}}} (1 - \operatorname{sc} W_e)$. Its stationarity condition $\nabla_\theta \mathcal{F} = 0$ is the covariant Coulomb condition
$$
 (\operatorname{div}_{U^0} Y)(x) := \sum_{i=1}^3 \big(Y_i(x) - \operatorname{Ad}(U^0_i(x - e_i))^{-1} Y_i(x - e_i)\big) = 0
 \qquad (\forall x \in V_{\mathrm{int}}),
 \tag{6}
$$
defining the subspace $\Sigma_{U^0} := \operatorname{Ker}(\operatorname{div}_{U^0})$. For pure imaginary $\alpha, \beta \in \mathfrak{su}(2)$ and unit quaternion $W = s + y$, exact quaternion expansion gives
$$
 \frac{d^2}{dt^2}\Big|_{t=0} \big(1 - \operatorname{sc}(e^{t\alpha} W e^{-t\beta})\big)
 = \frac{s}{2} |\alpha - \beta|^2 - \det(\alpha - \beta, y, \beta).
 \tag{7}
$$
Summing (7) over $e = (x, y) \in E_{\mathrm{int}}$ with $\alpha = \theta_x$, $\beta = \operatorname{Ad}(U^0_e)\theta_y$ ($\theta|_{\partial c} = 0$), write $(\nabla_{U^0}\theta)_e := \theta_x - \operatorname{Ad}(U^0_e)\theta_y = (\theta_x - \theta_y) - (\operatorname{Ad}(U^0_e) - I)\theta_y$. By Hölder ($\frac{1}{2} = \frac{1}{3} + \frac{1}{6}$), Lemma 2.2 ($\|\theta\|_6 \le C_{\mathrm{Sob}, D}\|\nabla\theta\|_2$, with each vertex incident to at most $6$ edges), and (5'),
$$
 \|\nabla_{U^0}\theta - \nabla\theta\|_2
 \le 2 \cdot 6^{1/6} C_{\mathrm{Sob}, D} \|U^0 - 1\|_3 \|\nabla\theta\|_2
 \le \tfrac{1}{8}\|\nabla\theta\|_2,
$$
so $\frac{7}{8}\|\nabla\theta\|_2 \le \|\nabla_{U^0}\theta\|_2 \le \frac{9}{8}\|\nabla\theta\|_2$. Applying Hölder ($\frac{1}{2} + \frac{1}{3} + \frac{1}{6} = 1$) to the determinant term in (7) gives
$$
 \operatorname{Hess} \mathcal{F}(W)[\theta, \theta]
 \ge \left(\frac{3}{8}\left(\frac{7}{8}\right)^2 - \frac{9}{8} \cdot 6^{1/6} C_{\mathrm{Sob}, D} \|Y\|_3\right)\|\nabla\theta\|_2^2
 \ge \frac{1}{4}\|\nabla\theta\|_2^2
 \tag{7'}
$$
whenever $\min_e s_e \ge 3/4$ and $\|Y\|_3 \le c_1$ for a sufficiently small absolute constant $c_1 > 0$ (since $\frac{3}{8}(\frac{7}{8})^2 = \frac{147}{512} > \frac{1}{4}$).

*Existence via uniform vertical gauge, path energy bound, and continuity bootstrap:* Start from the vertical forest gauge $g_{\mathrm{for}}$ rooted at $z = 0$ ($g_{\mathrm{for}}|_{\partial c} = 1$, $(g_{\mathrm{for}} \cdot U)_{(x,y,z),3} = U^0_{(x,y,z),3}$ for $0 \le z \le d-2$). Because $g_{\mathrm{for}}$ concentrates each column's vertical holonomy discrepancy onto the single top link $z = d-1$ (whose $\ell^4$ norm would scale as $d^5\tau^2$), we first spread each vertical holonomy evenly across all $d$ links of the column:
- For each $(x,y) \in \{0,\dots,d\}^2$, let $R(x,y)$ and $Q(x,y)$ be the $(g_{\mathrm{for}} \cdot U)$- and $U^0$-holonomies along $(x,y,0) \to (x,y,d)$, and set $H(x,y) := R(x,y) Q(x,y)^{-1}$ (so $H = 1$ on $x \in \{0,d\}$ or $y \in \{0,d\}$). Across each $1 \times d$ vertical strip $S_{x,y}$ between $(x,y)$ and $(x+1,y)$ (whose bottom edge $e_0$ and top edge $e_d$ both lie on $\partial c$, where $g_{\mathrm{for}} \cdot U = U^0$), the $U^0_{e_d}$ factors cancel identically:
  $$
   H(x,y) = \mathrm{Hol}_{g_{\mathrm{for}} \cdot U}(S_{x,y}) \big(U^0_{e_0} H(x+1,y) (U^0_{e_0})^{-1}\big) \mathrm{Hol}_{U^0}(S_{x,y})^{-1},
  $$
  so $|H(x,y) - U^0_{e_0} H(x+1,y)(U^0_{e_0})^{-1}| \le 2\sqrt{d}\,\sigma_{x,y}$, where $\sigma_{x,y}^2 := \sum_{p \in S_{x,y}}(d_p(U) + d_p(U^0))$. Telescoping from $x = 0$ yields $|H(x,y) - 1| \le 2 d S_y \le 2\sqrt{2}\,d\sqrt{\tau} \ll 1/4$ (where $S_y^2 := \sum_{p \in \mathrm{slice}(y)}(d_p(U) + d_p(U^0))$), so $\widehat V(x,y) := \log H(x,y) \in \mathfrak{su}(2)$ satisfies $|\widehat V(x,y)| \le 4 d S_y$.
- Let $P_z(x,y)$ be $U^0$-parallel transport from $(x,y,0)$ to $(x,y,z)$, define $\tilde g(x,y,z) := P_z(x,y)^{-1} H(x,y)^{-z/d} P_z(x,y)$ for $0 \le z \le d-1$ and $\tilde g(x,y,d) := 1$ (so $\tilde g|_{\partial c} = 1$), and set $g_{\mathrm{unif}} := \tilde g\, g_{\mathrm{for}}$, $W^{\mathrm{unif}}_e := (g_{\mathrm{unif}} \cdot U)_e (U^0_e)^{-1} = e^{Y^{\mathrm{unif}}_e}$.
- On every *vertical* link $(x,y,z) \to (x,y,z+1)$ ($0 \le z \le d-1$), direct substitution gives $W^{\mathrm{unif}}_e = P_z^{-1} e^{\frac{1}{d}\widehat V(x,y)} P_z$, so $|Y^{\mathrm{unif}}_e| = \frac{1}{d}|\widehat V(x,y)| \le 4 S_y$ and (since the $xz$-slices are disjoint) $\sum_{e\,\mathrm{vert}} |Y^{\mathrm{unif}}_e|^4 \le 256 d^2 \sum_y S_y^4 \le 1024 d^2 \tau^2$.
- On every *horizontal* $x$-link $e$ at height $z \in \{1,\dots,d-1\}$, the $1 \times z$ strip $R_z$ below $e$ gives $|W^{\mathrm{for}}_e - 1| \le 2\sqrt{d}\,\sigma_{x,y}$. Conjugating $\tilde g(x,y,z) - U^0_e \tilde g(x+1,y,z)(U^0_e)^{-1}$ by $P_z(x,y)$ and writing $P_z(x,y) U^0_e P_z(x+1,y)^{-1} = \Gamma_z U^0_{e_0}$ (with $\Gamma_z = \mathrm{Hol}_{U^0}(R_z)$ satisfying $|\Gamma_z - 1| \le \sqrt{2d}\,\sigma_{x,y}$) gives, using 2-Lipschitz $\log$ on $B_{1/4}(1)$ and 1-Lipschitz $\exp$,
  $$
   |W^{\mathrm{unif}}_e - 1| \le |W^{\mathrm{for}}_e - 1| + 2|H(x,y) - U^0_{e_0} H(x+1,y)(U^0_{e_0})^{-1}| + 2|H(x+1,y)^{-z/d} - 1|\,|\Gamma_z - 1| \le 7\sqrt{d}\,\sigma_{x,y},
  $$
  so $|Y^{\mathrm{unif}}_e| \le 14\sqrt{d}\,\sigma_{x,y}$ (and identically for horizontal $y$-links). Since the strips $S_{x,y}$ are pairwise disjoint, $\sum_{e\,\mathrm{horiz}} |Y^{\mathrm{unif}}_e|^4 \le 8 \cdot 14^4 d^3 \tau^2$. Summing over all $e \in E_{\mathrm{int}}$ yields $\|Y^{\mathrm{unif}}\|_4^4 \le C d^3 \tau^2 = C A_0 (d^6/\beta)\tau$.

Now define the smooth path $U(t) := e^{t Y^{\mathrm{unif}}} U^0$ ($t \in [0, 1]$), connecting $U(0) = U^0$ to $U(1) = g_{\mathrm{unif}} \cdot U$ with fixed boundary $U(t)|_{\partial c} = U^0|_{\partial c}$. On each plaquette $p$, $f(t) := U(t)_p (U^0_p)^{-1} = e^{t\tilde Y_1} e^{t\tilde Y_2} e^{-t\tilde Y_3} e^{-t\tilde Y_4}$ ($|\tilde Y_k| = |Y^{\mathrm{unif}}_{e_k}|$) satisfies $|f''(s)| \le (\sum_{k=1}^4 |Y^{\mathrm{unif}}_{e_k}|)^2 \le 4\sum_{k=1}^4 |Y^{\mathrm{unif}}_{e_k}|^2$ for all $s \in [0, 1]$. Eliminating $f'(0)$ between Taylor expansions at $t$ and $1$ gives $|f(t) - 1| \le t|f(1) - 1| + 4\sum_{e \in \partial p} |Y^{\mathrm{unif}}_e|^2$, hence $|U(t)_p - 1| \le \sqrt{2 d_p(U)} + 2\sqrt{2 d_p(U^0)} + 4\sum_{e \in \partial p} |Y^{\mathrm{unif}}_e|^2$. Squaring, weighting by $w_p$, and summing over $p \subset c$ yields, for every $t \in [0, 1]$,
$$
 E_c(U(t)) \le 3 E_c(U) + 12 E_c(U^0) + 384\|Y^{\mathrm{unif}}\|_4^4 \le C_0\,\tilde\tau,
 \qquad
 \tilde\tau := \left(1 + A_0\frac{d^6}{\beta}\right)\tau = \frac{A_0 d^3}{\beta} + \frac{A_0^2 d^9}{\beta^2}
 \tag{7''}
$$
(note $\tilde\tau = O(d\tau)$ at $\beta = A d^5$). Define
$$
 I := \big\{t \in [0, 1] : \exists g(t) \in SU(2)^{V_{\mathrm{int}}}\text{ with } g(t)|_{\partial c} = 1,\; \operatorname{sc}(W(t)_e) > 0,\; Y(t) \in \Sigma_{U^0},\; \|Y(t)\|_6 \le B\sqrt{\tilde\tau}\big\},
$$
where $B := 4 C_{\mathrm{Sob}}(\sqrt{2 C_0} + \sqrt{2})$. At any $t \in I$, every smallness condition closes at $\beta \ge A d^5$ (for $A$ sufficiently large depending only on $A_0$ and absolute constants):
1. *Divergence perturbation:* By (6) and (5'), $\|\operatorname{div} Y\|_2 \le 6\|U^0 - 1\|_3 \|Y\|_6 \le C\sqrt{A_0/A}\, d^{-1/6}\|Y\|_6$. Lemma 2.1 and Lemma 2.2 then give $\|Y\|_6 \le \frac{4}{3} C_{\mathrm{Sob}}\|DY\|_2$.
2. *Pointwise smallness:* $\sqrt{\tilde\tau} \le \sqrt{A_0/A}\, d^{-1} + (A_0/A)\, d^{-1/2} \ll 1$, so $\|Y(t)\|_\infty \le \|Y(t)\|_6 \le B\sqrt{\tilde\tau} \ll 1/16$ and $\min_e s(t)_e > 3/4$.
3. *Curl bootstrap & Hessian $L^3$ smallness:* Expanding $(g(t) \cdot U(t))_p - U^0_p$ on each plaquette gives $|(DY)_p| \le |(g(t)\cdot U(t))_p - U^0_p| + C\sum_{j,k \in \partial p}|U^0_j - 1|\,|Y_k| + C\sum_{k \in \partial p}|Y_k|^2$, whence by (7''), (5'), and (2),
   $$
    \|DY\|_2 \le (\sqrt{2 C_0} + \sqrt{2})\sqrt{\tilde\tau} + C\big(\|U^0 - 1\|_3 + d^{1/2}\|Y\|_6\big)\|Y\|_6.
   $$
   Crucially, at $\beta \ge A d^5$,
   $$
    d^{1/2}\sqrt{\tilde\tau} \le \sqrt{\frac{A_0}{A}}\, d^{-1/2} + \frac{A_0}{A} \ll 1,
   $$
   with **no positive power of $d$ remaining**. Thus the quadratic term $C d^{1/2} B\sqrt{\tilde\tau}$ is absorbed, strictly improving the bootstrap bound to $\|Y(t)\|_6 \le \frac{1}{2} B\sqrt{\tilde\tau}$, while simultaneously $\|Y(t)\|_3 \le 2 C_{\mathrm{Sob}} d^{1/2}\|Y(t)\|_6 \le C(\sqrt{A_0/A}\, d^{-1/2} + A_0/A) \ll c_1$, so $\operatorname{Hess}\mathcal{F}(W(t)) \ge \frac{1}{4}(-\Delta_D)$ by (7') is strictly invertible.

Hence $I$ is nonempty ($0 \in I$ with $g(0) = 1$), open in $[0, 1]$ by the Implicit Function Theorem (since $\|Y(t)\|_6 \le \frac{1}{2} B\sqrt{\tilde\tau} < B\sqrt{\tilde\tau}$), and closed by compactness of $SU(2)^{V_{\mathrm{int}}}$, so $I = [0, 1]$. At $t = 1$, $g_c(U) := g(1) g_{\mathrm{unif}}$ satisfies $E_c(g_c(U) \cdot U) = E_c(U) \le \tau$; re-applying the exact same curl/Sobolev bound with $E_c \le \tau$ immediately upgrades the endpoint to $\|Y(1)\|_\infty \le \|Y(1)\|_6 \le C_1\sqrt{\tau}$ and $\|Y(1)\|_3 \le 2 C_{\mathrm{Sob}} d^{1/2} C_1\sqrt{\tau} = O(d^2\beta^{-1/2})$.

*Uniqueness on $\{Y \in \Sigma_{U^0} : \|Y\|_6 \le C_1\sqrt{\tau}\}$ (valid for all $m \le \tau$ and $\beta \ge A d^5$):* Suppose $g_1, g_2 \in SU(2)^{V_{\mathrm{int}}}$ ($g_i|_{\partial c} = 1$) both produce $W^{(i)} = s^{(i)} + Y^{(i)}$ with $\operatorname{sc}(W^{(i)}_e) > 0$, $Y^{(i)} \in \Sigma_{U^0}$, and $\|Y^{(i)}\|_6 \le C_1\sqrt{\tau}$. By the curl bound, Lemma 2.1, and Lemma 2.2, $\|Y^{(i)}\|_2 \le \frac{d}{2}\|\nabla_{\mathrm{mixed}} Y^{(i)}\|_2 \le C d\sqrt{\tau}$, hence $\|W^{(i)} - 1\|_2 \le \sqrt{2}\|Y^{(i)}\|_2 \le C d\sqrt{\tau}$. Set $h := g_2 g_1^{-1}$ ($h|_{\partial c} = 1$). On every interior edge $e = (x, y) \in E_{\mathrm{int}}$, the identity $W^{(2)}_e U^0_e = h_x W^{(1)}_e U^0_e h_y^{-1}$ rearranges to
$$
 h_x - h_y = h_x(1 - W^{(1)}_e U^0_e) - (1 - W^{(2)}_e U^0_e) h_y
 \implies |h_x - h_y| \le |W^{(1)}_e - 1| + |W^{(2)}_e - 1| + 2|U^0_e - 1|.
$$
Taking the $\ell^2(E_{\mathrm{int}})$ norm and using (5) ($\|U^0 - 1\|_2 \le C d\sqrt{m} \le C d\sqrt{\tau}$) yields $\|\nabla h\|_2 \le C d\sqrt{\tau}$. Applying the 3D discrete Dirichlet Sobolev inequality (Lemma 2.2) to $h - 1 : [0, d]^3 \to \mathbb{H} \cong \mathbb{R}^4$ (which vanishes on all of $\partial c$) gives
$$
 \|h - 1\|_\infty \le \|h - 1\|_6 \le C_{\mathrm{Sob}, D} \|\nabla h\|_2 \le C d\sqrt{\tau} = C\sqrt{A_0}\, d^{5/2}\beta^{-1/2} \le C\sqrt{A_0/A} \ll \frac{1}{4}.
$$
Hence $h = e^\theta$ with $\theta \in \mathfrak{su}(2)^{V_{\mathrm{int}}}$, $\theta|_{\partial c} = 0$, $\|\theta\|_\infty \le 2\|h - 1\|_\infty \ll 1/2$, and $\|\nabla\theta\|_2 \le 2\|\nabla h\|_2 \le C d\sqrt{\tau}$ (as $\log$ is 2-Lipschitz on $B_{1/4}(1)$). Along the geodesic $g(r) := e^{r\theta} g_1$ ($r \in [0, 1]$), $W(r)_e = e^{r\theta_x} W^{(1)}_e e^{-r\operatorname{Ad}(U^0_e)\theta_y}$ satisfies $|W(r)_e - 1| \le |W^{(1)}_e - 1| + |\theta_x - \theta_y| + 2|U^0_e - 1|\,|\theta_y|$ (as $\exp$ is 1-Lipschitz on $\mathfrak{su}(2)$), so uniformly for all $r \in [0, 1]$:
- $\|W(r) - 1\|_\infty \le C d\sqrt{\tau} \ll 1/4 \implies \min_e s(r)_e \ge 3/4$, and
- $\|Y(r)\|_3 \le \|W(r) - 1\|_3 \le \|W^{(1)} - 1\|_3 + \|\nabla\theta\|_2 + 2\|U^0 - 1\|_3\|\theta\|_\infty \le C d\sqrt{\tau} = O(d^{5/2}\beta^{-1/2}) \ll c_1$ (using $\ell^2 \hookrightarrow \ell^3$ and (5')).

By (7'), $\frac{d^2}{dr^2}\mathcal{F}(g(r); U) = \operatorname{Hess}\mathcal{F}(W(r))[\theta, \theta] \ge \frac{1}{4}\|\nabla\theta\|_2^2$ for all $r \in [0, 1]$. Since $g_1 = g(0)$ and $g_2 = g(1)$ are both critical points of $\mathcal{F}(\cdot; U)$, integrating gives $0 = \int_0^1 \frac{d^2}{dr^2}\mathcal{F}(g(r); U)\,dr \ge \frac{1}{4}\|\nabla\theta\|_2^2$, forcing $\theta = 0$ and $g_1 = g_2$.

**Step 3 (Exact Faddeev–Popov Jacobian and skew-symmetry trace cancellation).**
Consider $\Phi : SU(2)^{V_{\mathrm{int}}} \times \Sigma_{U^0} \to SU(2)^{E_{\mathrm{int}}}$, $\Phi(g, Y) := g \cdot (W(Y) U^0)$. By left Haar invariance, its Jacobian is independent of $g$. Right-translating $d\Phi_{(1, Y)}$ by $(W U^0)^{-1}$ gives:
- Along $\delta Y \in \Sigma_{U^0}$: exact quaternion differentiation yields
  $$
   A_W(\delta Y) := \operatorname{Im}(dW[\delta Y]\, W^{-1}) = s\,\delta Y + \frac{\langle Y, \delta Y \rangle}{s}\, Y + Y \times \delta Y,
   \qquad
   \det_{\mathbb{R}^3}(A_W) = \frac{1}{s} = (1 - |Y|^2)^{-1/2}.
   \tag{8}
  $$
- Along $\theta \in \mathfrak{su}(2)^{V_{\mathrm{int}}}$: $(\nabla_{U^0}\theta)_e - (\operatorname{Ad}(W_e) - I)\operatorname{Ad}(U^0_e)\theta_y$, where $(\nabla_{U^0}\theta)_e := \theta_x - \operatorname{Ad}(U^0_e)\theta_y$.

With respect to the orthogonal decomposition $\mathfrak{su}(2)^{E_{\mathrm{int}}} = \operatorname{Im}(\nabla_{U^0}) \oplus \Sigma_{U^0}$, the Jacobian at $Y = 0$ is $(2\pi^2)^{-M} \det(-\Delta_{D, U^0})^{1/2}$, where $-\Delta_{D, U^0} = \nabla_{U^0}^* \nabla_{U^0}$.
- *Comparing $\det(-\Delta_{D, U^0})$ to $\det(-\Delta_D)$:* Writing $\nabla_{U^0}(-\Delta_D)^{-1/2} = V + K_{U^0}$ with $V = \nabla(-\Delta_D)^{-1/2}$ an isometry and $K_{U^0} = -M_{\operatorname{Ad}(U^0) - I}(-\Delta_D)^{-1/2}$, we have by (3) and (5) that $\|K_{U^0}\|_{\mathrm{HS}}^2 \le C \|U^0 - 1\|_2^2 \le C d^2 m$ and $\|K_{U^0}\|_{\mathrm{op}} \le C d\sqrt{m} \ll 1/4$. By the exact $SO(3)$ identity $\operatorname{tr}_{\mathbb{R}^3}(\operatorname{Ad}(q) - I) = -4|\operatorname{Im}(q)|^2$, the linear trace $\operatorname{Tr}(V^* K_{U^0})$ is **purely quadratic** in $U^0 - 1$: $|\operatorname{Tr}(V^* K_{U^0})| \le C \|U^0 - 1\|_2^2 \le C d^2 m$. Hence $|\log\det((-\Delta_D)^{-1}(-\Delta_{D, U^0}))| \le C d^2 m$.
- *Comparing $Y$ to $Y = 0$:* Writing the differential as $(I + \mathcal{M}(Y)) \circ (\nabla_{U^0} \oplus I_{\Sigma_{U^0}})$, we have $\|\mathcal{M}(Y)\|_{\mathrm{op}} \le C d^{1/2}\sqrt{\tau} \ll 1/4$ and $\|\mathcal{M}(Y)\|_{\mathrm{HS}}^2 \le C \|Y\|_2^2 \le C d^2 H^2$. For the trace $\operatorname{Tr}(\mathcal{M}(Y))$:
  1. On $\Sigma_{U^0}$, the only linear-in-$Y$ part of $A_W - I$ in (8) is $+(Y_e \times \cdot)$, which is **skew-symmetric**, while the orthogonal projection $\Pi_{\Sigma_{U^0}}$ is **symmetric**; hence $\operatorname{Tr}((Y \times \cdot)\Pi_{\Sigma_{U^0}}) \equiv 0$ identically, leaving $|\operatorname{Tr}(\mathcal{M}_2 \Pi_{\Sigma_{U^0}})| \le C\|Y\|_2^2 \le C d^2 H^2$.
  2. On $\operatorname{Im}(\nabla_{U^0})$, at $U^0 = 1$ the diagonal block of $(-\Delta_D)^{-1}\nabla^*$ is scalar ($\otimes I_3$), so $\operatorname{tr}_{\mathbb{R}^3}(Y_e \times \cdot) = 0$ identically; the $U^0 \ne 1$ perturbation contributes at most $C \|\mathcal{M}_1\|_{\mathrm{HS}}\|K_{U^0}\|_{\mathrm{HS}} \le C d^2 \sqrt{m} H \le C d^2(H^2 + m)$.
  Therefore,
  $$
   \left|\log\frac{J_{\mathrm{Coulomb}}(U^0, Y)}{(2\pi^2)^{-M}\det(-\Delta_D)^{1/2}}\right| \le C d^2 (H^2 + m).
   \tag{9}
  $$

**Step 4 (Projection to $\Sigma$, Taylor expansion, and Gaussian integration at $\beta \ge A d^5$).**
Map $Y \in \Sigma_{U^0}$ linearly onto the boundary-independent subspace $\Sigma = \operatorname{Ker}(\operatorname{div})$ via $\tilde Y := \Pi_\Sigma Y$. Since $Y - \tilde Y = \nabla\phi$ with $-\Delta_D\phi = \operatorname{div}((\operatorname{Ad}(U^0)^{-1} - I)Y)$, we have $Y = (I + \mathcal{S}_{U^0})\tilde Y$ with $\|\mathcal{S}_{U^0}\|_{\mathrm{op}} \le C d\sqrt{m} \ll 1/4$ and $\|\mathcal{S}_{U^0}\|_{\mathrm{HS}}^2 \le C d^2 m$. Crucially, $D \circ \nabla \equiv 0$ gives $D Y = D \tilde Y$ identically, and the Jacobian $\det(I + \mathcal{S}_{U^0}^*\mathcal{S}_{U^0})^{1/2}$ satisfies $0 \le \frac{1}{2}\log\det(I + \mathcal{S}_{U^0}^*\mathcal{S}_{U^0}) \le C d^2 m$.

Expanding $F(Y) = F_0 + L Y + B(Y, Y) + J(Y)$ (with $2 E_c = \|F(Y)\|_2^2$ and $\langle F_0, L Y \rangle = 0$ by stationarity at $U^0$) and applying Lemma 2.2 on $H \le C_1\sqrt{\tau}$ gives:
- $\|(L - D)Y\|_2 \le C \|U^0 - 1\|_2 \|Y\|_\infty \le C d\sqrt{m}\, H$, and for $S := (L - D)D^+$, $\|S\|_{\mathrm{op}} \le C d\sqrt{m} \ll 1/4$, $\|S\|_{\mathrm{HS}}^2 \le C d^2 m$, and $|\operatorname{Tr}(S)| \le \sqrt{3M}\|S\|_{\mathrm{HS}} \le C d^{5/2}\sqrt{m}$. Thus replacing $\|DY\|_2^2$ by $\|LY\|_2^2$ shifts the Gaussian log-integral by at most $C(d^{5/2}\sqrt{m} + d^2 m) \le C d^2 + \frac{1}{16}\beta m$ (for $\beta \ge A d^5$).
- $\|B(Y, Y)\|_2 \le C\|Y\|_4^2 \le C d^{1/2} H^2$ and $\|J(Y)\|_2 \le C\|Y\|_6^3 \le C H^3$.
- Hence $E_c = m + \tfrac{1}{2}\|L Y\|_2^2 + P(Y) + \mathcal{E}(Y)$ with $P(Y) = \langle L Y, B(Y, Y)\rangle$ odd cubic in $\tilde Y$ and $|\mathcal{E}(Y)| \le C(d^{1/2}\sqrt{m} + d\tau) H^2$.

Setting $\eta := C(1/d + d^{1/2}\sqrt{m} + d\tau + d^2/\beta) < 1/2$, the quadratic-shift log-cost is
$$
 M\eta \le C d^3\!\left(\frac{1}{d} + d^{1/2}\sqrt{m} + \frac{d^4}{\beta} + \frac{d^2}{\beta}\right) \le C' d^2 + \frac{1}{8}\beta m
 \qquad (\text{since } \beta \ge A d^5).
$$
Extending $P(\tilde Y)$ radially outside $H \le C_1\sqrt{\tau}$ yields an odd function whose Lipschitz constant in standard Gaussian coordinates $Z = \sqrt{\beta} D\tilde Y$ is $L_{\mathrm{Lip}} \le C \beta^{1/2} d^{1/2} \tau = C d^{7/2}\beta^{-1/2}$. By the Gaussian Lipschitz concentration inequality $\mathbb{E}[e^{f(X) - \mathbb{E}f(X)}] \le e^{\pi^2 L^2/8}$,
$$
 \mathbb{E}_G[e^{-\gamma P}] \le \exp\!\left(C\frac{d^7}{\beta}\right) \le \exp(C' d^2)
 \qquad (\text{since } \beta \ge A d^5).
$$
Finally, for the weighted fluctuation term on $E_c \le \tau$, $|U_e^{g_c} - U_e^0|^2 = |W_e - 1|^2 \le 2|Y_e|^2 \le 4|\tilde Y_e|^2 + 4|(\mathcal{S}_{U^0}\tilde Y)_e|^2$. Under $\frac{\lambda d^2 \max w_e}{\beta} \le c_0$, the $\mathcal{S}_{U^0}$ term is absorbed into $\eta$, and the main quadratic form $4\lambda \langle \tilde Y, W \tilde Y \rangle$ has operator norm $\le 1/2$ relative to $\frac{\beta(1-\eta)}{2} Q$, so its Gaussian log-determinant is bounded by
$$
 -\frac{1}{2}\log\det\!\left(I - \frac{8\lambda}{\beta(1-\eta)} Q^{-1/2} W Q^{-1/2}\right)
 \le \frac{4\lambda}{\beta}\operatorname{Tr}(W Q^{-1})
 \le \frac{4 C_{\mathrm{Sob}}^2 \lambda}{\beta} \sum_{e \in E_{\mathrm{int}}} w_e
$$
by (3). For the lower bound on $Z_c(\beta)$, restricting to $H^2 \le \tau$ and pairing $\pm\tilde Y$ cancels the odd cubic $P$ as in #6645. This completes the proof of Proposition 3.1. $\square$

---

## 4. Proof of Theorem 1 ($L(\beta) = \beta^{3/10}$ and Haar TV Prefactor $10$)

### Step 1 (Sharp Haar TV prefactor $10$ on $S^3$)
In the frozen-plane score analysis of #4731 (Sections 7–8) and #6645 (Section 3), the conditional operator norm on degree-$l$ spherical harmonics on $S^3$ (dimension $d_l = (l+1)^2$, negative Laplacian eigenvalue $c_l = l(l+2) = d_l - 1$) is bounded by
$$
 B_l = \prod_e (1 + c_l \lambda_e)^{-1/2}, \qquad \lambda_e = \frac{H^2}{\beta D_e} \in [0, 1], \qquad S := \sum_e \lambda_e.
$$
By the exact $L^1$–$L^2$ total-variation identity $\mathrm{TV}(\nu, \mathrm{Haar}) = \frac{1}{2}\|f - 1\|_{L^1} \le \frac{1}{2}\|f - 1\|_{L^2} = \frac{1}{2}\big(\sum_{l \ge 1} d_l B_l^2\big)^{1/2}$ (note #6645 omitted the factor $\frac{1}{2}$ and split at $S = 2$), split at $S_0 := \frac{38}{25} = 1.52$:
- **Case $S \le S_0$:** Since $1 + 3\lambda_e \le e^{3\lambda_e}$, $B_1 \ge e^{-3S/2} \ge e^{-57/25}$, so $\mathrm{TV} \le 1 \le e^{57/25} B_1 < 9.7767\, B_1 < 10\, B_1$.
- **Case $S > S_0$:** For $l \ge 2$ ($c_l > 3$), $\lambda \mapsto \log\frac{1 + c_l \lambda}{1 + 3\lambda}$ is strictly concave on $[0, 1]$, hence $\ge \lambda \log(d_l / 4)$, giving $B_l^2 / B_1^2 \le 4^S (l + 1)^{-2S}$. Extracting $l = 1$ ($d_1 = 4$) and applying the integral test to $m \mapsto m^{-26/25}$:
  $$
   \sum_{l \ge 1} d_l \frac{B_l^2}{B_1^2}
   \le 4 + 4^{38/25}\sum_{m=3}^\infty m^{-26/25}
   \le 4 + \frac{33}{4}\left(\frac{1}{3} + 25\right)\frac{24}{25}
   = 4 + \frac{33}{4} \cdot \frac{608}{25}
   = \frac{5116}{25} = 204.64 < 400.
  $$
  Taking $\frac{1}{2}\sqrt{\cdot}$ yields $\mathrm{TV} \le 10\, B_1$ in both cases! (All rational bounds $e^{57/25} < 10$, $2^{76} < (33/4)^{25}$, $3(24/25)^{25} > 1$ are certified in `verify_certificate.py`.)

### Step 2 (Joint conditional exponential moment and closure at $L(\beta) = \beta^{3/10}$)
Let $K := \lfloor \min(m, \beta^{3/10}) \rfloor$ (bounded $K$ is absorbed in $C$). Choose the cell side
$$
 d := \left\lfloor \min\!\left( \eta \beta^{1/5},\; \frac{K}{M_0 \log^2 K} \right) \right\rfloor,
$$
where $\eta := A^{-1/5}$ and $M_0$ is the absolute constant from #6645 Section 2. On each chunk of length $K$ along a side of $\partial(R, T)$, take the cube $B_A$ of radius $A = d\lceil 2K/d \rceil \in [2K, 3K]$ and glue the cell gauges $g_c(U)$ of Proposition 3.1 across all cells $c \subset B_A$ (all equal to $1$ on every cell boundary). With $Y_A := \sum_{c \subset B_A} \sum_{e \in c} w_e |U_e^{g(U)} - \widehat U_e|^2$ where $w_e = h_x h_y + (h_x h_y)^2$ on the chunk's transverse squares (so $\sum_{e \in B_A} w_e \le C K^3$ and $\max_e w_e \le C\log^4 K$), #6645's planar straightening of $\widehat U$ gives
$$
 \sum_{\mathrm{chunk}} (J_e + G_e) \le C K^2 Q_A + C Y_A + C E_A \le C K^2 \left( X_A + \frac{1}{K^2} Y_A \right),
 \qquad X_A := Q_A + \frac{E_A}{d}.
$$
Set $\lambda' := \frac{\delta \beta}{K^2}$ (for small absolute $\delta > 0$). By our choice of $d$,
$$
 \frac{\lambda' d^2 \max_e w_e}{\beta} \le C \delta \frac{d^2 \log^4 K}{K^2} \le \frac{C\delta}{M_0^2} \le c_0,
$$
so Proposition 3.1 applies to every cell $c \subset B_D$ for all aligned $D \in [A, 2A]$. Running #6645's Section 2 numerator/denominator comparison with $\exp(\delta\beta X_D + \lambda' Y_A)$ in the numerator (using Proposition 3.1 on each cell $c$, canceling $G^{(2D/d)^3}$ and all face powers of $\beta$ identically) and adaptive radius selection $D \in [A, 3A/2]$ gives, conditionally on the exterior of $B_{2A^2}$,
$$
 \log\mathbb{E}\!\left[\exp\!\left(\mu\Big(X_A + \frac{1}{K^2} Y_A\Big)\right) \,\Big|\, \text{outside } B_{2A^2}\right]
 \le C\mu\left(\frac{1}{K} + \frac{K^3(1 + d^{-2}\log\beta)}{\beta d} + \frac{K}{\beta}\right)
$$
for $0 \le \mu \le c\beta$. Applying #6645's $N = 4\lceil 100 K \rceil$-coloring and Hölder (with $\mu = C N K^2/\beta \asymp K^3/\beta \ll c\beta$), the total log-moment across at most $2P/K$ chunks is bounded by
$$
 \log\mathbb{E}\exp\!\left(\frac{C}{\beta}\sum_e (J_e + G_e)\right)
 \le \frac{C' P}{\beta}\left(1 + \frac{K^4}{\beta d} + \frac{K^4\log\beta}{\beta d^3} + \frac{K^2}{\beta}\right).
$$
Check both regimes of $d$:
1. **Regime 1** ($K / (M_0 \log^2 K) \ge \eta \beta^{1/5}$, so $d \asymp \beta^{1/5}$):
   $\frac{K^4}{\beta d} \le \frac{\beta^{6/5}}{\eta \beta^{6/5}} = O(1)$, $\frac{K^4\log\beta}{\beta d^3} \le O(\beta^{-2/5}\log\beta) = O(1)$, and $\frac{K^2}{\beta} \le \beta^{-2/5} = O(1)$.
2. **Regime 2** ($K / (M_0 \log^2 K) < \eta \beta^{1/5}$, so $d \asymp K / (M_0 \log^2 K)$):
   $\frac{K^4}{\beta d} \asymp \frac{K^3 \log^2 K}{\beta} \le O(\beta^{-2/5}\log^8\beta) = O(1)$, $\frac{K^4\log\beta}{\beta d^3} \asymp \frac{K\log^7\beta}{\beta} = O(\beta^{-4/5}\log^7\beta) = O(1)$, and $\frac{K^2}{\beta} = O(1)$.

In both regimes the bracket is $O(1)$, completing the proof of Theorem 1. $\square$

---

## 5. Proof of Theorem 2 (Sharpened Conditional Area-Law Criterion)

Since $g(p) = 2p + 3p^2 + 4p^3 + 3p^4 + 2p^5 + p^6$ has strictly positive coefficients with $g(p)/p \ge 2$, the rational function $C(\rho) := g(g(\rho))^2 / \rho^2$ is strictly increasing on $(0, \infty)$ with $C(\rho) \ge 16$. At $\rho_{\max} := \frac{10}{241} > \frac{1}{25}$, exact rational arithmetic certifies $q(\rho_{\max}) = \rho_{\max} C(\rho_{\max}) < 0.9964 < 1$, and for all $\rho \in (0, 1/25]$, $16 < C(\rho) < 23.64 < 24$, so $q(\rho) < 24\rho$ strictly.

Fixing $\rho \in (0, 10/241]$ and setting $C := C(\rho) \ge 16$, $q := q(\rho) = C\rho < 1$, we have $g(g(x))^2 \le C x^2$ for all $x \in [0, \rho]$. By the doubling recurrence of #6645 Section 4, at $t = 2^j s$ on sections with both lengths in $[2s, 2t]$,
$$
 R_t \le \frac{q^{t/s}}{C}.
$$
In the twisted-trace propagation on tori $(n, n, h)$ with $u = 2^j$, $n = 2su$, $h = nu$, we have $z_1 \le q^2 / C^2 \le q^2 / 256$ and $r \le (q^u / C)^u \le (q^u / 16)^u$. The log-cost of doubling both widths at height $H = 4h$ is at most
$$
 4u\left(\frac{4}{C^2} + \frac{3}{C}\right) q^{2u} \le 4u\left(\frac{4}{256} + \frac{3}{16}\right) q^{2u} = \frac{13}{16} u q^{2u} < u \log\!\left(\frac{23}{10}\right),
$$
since exact rational Taylor bounds give $e^{13/16} < \frac{23}{10}$ (certified in `verify_certificate.py`). Thus
$$
 z_{2u} \le \left(\frac{23}{10}\right)^u \left(8 z_u + \frac{9}{2}\left(\frac{q^u}{16}\right)^u\right)^4.
$$
Exact rational evaluation certifies $z_2 \le 0.022\, q^4$, $z_4 \le 0.008\, q^{16}$, $z_8 \le 0.0004\, q^{64}$, and $z_{16} < \frac{1}{16 \cdot 2^{16}} q^{256}$. For all $u \ge 16$, the inductive bound $z_u \le \frac{1}{16 \cdot 2^u} q^{u^2}$ propagates because
$$
 16 \left(\frac{23}{40}\right)^u \left(\frac{1}{2} + \frac{9}{2 \cdot 8^u}\right)^4 \le 16 \left(\frac{23}{40}\right)^{16} \left(\frac{1}{2} + \frac{9}{2 \cdot 8^{16}}\right)^4 < 1.
$$
Hence $z_u \le q^{u^2}$ for all $u = 2^j$, and the charged-trace transfer argument and free-limit comparison of #6645 Section 4 immediately yield (T3). $\square$

---

## 6. Reproducibility

Run the standalone pure-Python 3 stdlib exact rational verifier:
```bash
python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c2/verify_certificate.py
```
Expected output: 8 `PASS` lines (including 8 failing negative controls) ending in `ALL_CHECKS_PASSED`. Running with `-O` exits with code `2`.
