# Sharp Spatial-Transfer, Local-Excitation, Trace, and Rectangular-Enlargement Bounds for 4D Defining SU(2) Wilson Lattice Gauge Theory

**Collection:** Physics Commons PC-141 (*Yang–Mills existence and mass gap*)  
**Block:** Track E · `YM-E1` (*Physical-scale $SU(2)$ spatial-transfer bound on the selected Wilson family*)  
**Builds on:** Accepted issues [#4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770) (H.-M. Yu) and [#6454](https://github.com/OpenRSI-Foundation/physics-commons/issues/6454) (D. Titov)  
**Scope:** Partial result strictly sharpening the quantitative finite-regulator trace, local-excitation, spectral-readout, weak-coupling obstruction, and rectangular block-enlargement bounds of `#4770` and `#6454`. Neither an unconditional uniform physical-scale spatial-transfer bound on the `YM-D15` sequence nor the Millennium Yang–Mills mass gap is claimed; `YM-E1` remains open.

---

## 0. Setup and Conventions

We work in four-dimensional pure defining $SU(2)$ Wilson lattice gauge theory on periodic four-rectangles $\Lambda = (\mathbb{Z}/n\mathbb{Z}) \times \mathbb{T}_L$, where the spatial three-torus $\mathbb{T}_L = (\mathbb{Z}/L_1\mathbb{Z}) \times (\mathbb{Z}/L_2\mathbb{Z}) \times (\mathbb{Z}/L_3\mathbb{Z})$ has integer side lengths $L_1, L_2, L_3 \ge 2$ and spatial site count $V = L_1 L_2 L_3 \ge 8$. Each positive link carries an independent Haar-distributed variable $U_e \in SU(2) \cong S^3$ (unit quaternions in $\mathbb{R}^4$). For isotropic coupling $b > 0$, each plaquette $p$ carries the shifted probability-Haar Boltzmann weight
$$
k_b(U_p) = e^{-b A(U_p)}, \qquad A(U) = 1 - \tfrac{1}{2}\operatorname{Tr} U = \tfrac{1}{2}|1 - U|^2 \in [0, 2].
$$
Let $S = \Pi W^{1/2} C W^{1/2} \Pi$ be the positive trace-class gauge-invariant one-step transfer operator on the spatial slice (where $W$ multiplies by the spatial plaquette weights, $C$ is the $3V$-fold link convolution by $k_b$, and $\Pi$ projects onto gauge-invariant states), with simple strictly positive top eigenvalue $\lambda_0 > \lambda_1 \ge \lambda_2 \ge \cdots \ge 0$ and normalized ground vector $\Omega$. Set
$$
T = \lambda_0^{-1} S, \qquad m = m_{\mathrm{lat}} = -\log\|T|_{\Omega^\perp}\| = -\log(\lambda_1/\lambda_0) > 0,
$$
$$
Z_b(n) = \operatorname{Tr} S^n, \qquad R_n = \operatorname{Tr} T^n - 1 = \sum_{i \ge 1} (\lambda_i/\lambda_0)^n,
$$
$$
P_n = \frac{Z_b(2n)}{Z_b(n)^2}, \qquad E_n = 1 - P_n, \qquad G(P) = \begin{cases} \log\dfrac{1 + \sqrt{2P-1}}{1 - \sqrt{2P-1}}, & P > \tfrac{1}{2}, \\ 0, & P \le \tfrac{1}{2}. \end{cases}
$$
All numerical inequalities below are independently certified in exact rational arithmetic (`fractions.Fraction`, zero floats) by `verify_certificate.py`.

---

## 1. Theorem 1 — Sharp One-Step Trace Bounds and Weak-Coupling Purity Obstruction

**Theorem 1.** *For 4D pure defining $SU(2)$ Wilson lattice gauge theory on any periodic spatial torus with $L_1, L_2, L_3 \ge 2$ ($V \ge 8$) and any $b > 0$:*
1. *(One-step normalized trace)*
   $$
   e^{-26 V} (1+b)^{3/2} \log(e+b) \le \operatorname{Tr} T \le e^{18 V} (1+b)^{3/2} \log(e+b). \tag{1.1}
   $$
2. *(Weak-coupling purity obstruction)* *For every integer $n \ge 1$,*
   $$
   P_n = \frac{Z_b(2n)}{Z_b(n)^2} \le e^{55 n V} (1+b)^{-3/2} / \log(e+b). \tag{1.2}
   $$

*(Compare `#6454` Eq. (4) & Section 4: $e^{-150 V} \dots e^{64 V}$ and $P_n \le e^{428 n V}(1+b)^{-3/2}/\log(e+b)$ — improvements of $3.56\times$ in the trace upper exponent, $5.77\times$ in the trace lower exponent, and $7.78\times$ in the weak-coupling obstruction exponent.)*

### Lemma 1.1 (Sharp all-coupling one-link integral)
*Let $\alpha(b) = \int_{SU(2)} e^{-b A(U)}\,dU$. For every $b > 0$,*
$$
\frac{3}{4}(1+b)^{-3/2} \le \alpha(b) \le \frac{6}{5}(1+b)^{-3/2}. \tag{1.3}
$$

*Proof.* Under $SU(2)$ Haar measure, the class angle $\theta \in [0, \pi]$ has density $\frac{2}{\pi}\sin^2\theta\,d\theta$. Setting $A = 1 - \cos\theta \in [0, 2]$ gives $dA = \sin\theta\,d\theta$ and $\sin\theta = \sqrt{A(2-A)}$, so
$$
\alpha(b) = \frac{2}{\pi} \int_0^2 \sqrt{A(2-A)}\,e^{-bA}\,dA.
$$
Setting $A = 1 - t$ ($t \in [-1, 1]$) and expanding $e^{bt}$ yields the exact power series
$$
\alpha(b) = e^{-b} \sum_{k=0}^\infty \frac{(b^2/4)^k}{k!(k+1)!}.
$$
- **Upper bound.** Since $(k+1)! \ge 2^k$ for all $k \ge 0$, the series gives $\alpha(b) \le e^{-b + b^2/8}$. Let $f(b) = \frac{3}{2}\log(1+b) - b + \frac{b^2}{8}$. Its derivative factors exactly as
  $$
  f'(b) = \frac{3}{2(1+b)} - 1 + \frac{b}{4} = \frac{(b-1)(b-2)}{4(1+b)}.
  $$
  Hence on $[0, 5/2]$, $f$ increases on $[0, 1]$, decreases on $[1, 2]$, and increases on $[2, 5/2]$, so its maximum on $[0, 5/2]$ is $\max(f(1), f(5/2))$. Both satisfy $e^{f(1)} = 2^{3/2} e^{-7/8} < 6/5$ (equivalently $e^{7/4} > 50/9$) and $e^{f(5/2)} = (7/2)^{3/2} e^{-55/32} < 6/5$ (equivalently $\frac{343}{8} e^{-55/16} < \frac{36}{25}$). On $[5/2, \infty)$, use $1 - A/2 \le e^{-A/2}$ on $[0, 2]$ to get $\sqrt{2-A} \le \sqrt{2}\,e^{-A/4}$, whence
  $$
  \alpha(b) \le \frac{2\sqrt{2}}{\pi}\int_0^\infty \sqrt{A}\,e^{-(b+1/4)A}\,dA = \sqrt{\frac{2}{\pi}}\left(b + \frac{1}{4}\right)^{-3/2}.
  $$
  Thus $(1+b)^{3/2}\alpha(b) \le \sqrt{\frac{2}{\pi}}\left(\frac{1+b}{b+1/4}\right)^{3/2} \le \sqrt{\frac{2}{\pi}}\left(\frac{14}{11}\right)^{3/2} < \frac{6}{5}$ for all $b \ge 5/2$.
- **Lower bound.** On $(0, 3/2]$, keeping $k = 0$ in the series gives $\alpha(b) \ge e^{-b}$. The function $g(b) = \frac{3}{2}\log(1+b) - b$ has $g'(b) = \frac{1-2b}{2(1+b)}$, so its minimum on $[0, 3/2]$ is $\min(g(0), g(3/2)) = g(3/2) > \log(3/4)$ (equivalently $e^3 < 250/9$). On $[3/2, \infty)$, since $\sqrt{1-u} \ge 1-u$ on $[0, 1]$ and $1 - A/2 < 0$ for $A > 2$,
  $$
  \alpha(b) \ge \frac{2\sqrt{2}}{\pi}\int_0^2 \sqrt{A}\left(1 - \frac{A}{2}\right)e^{-bA}\,dA > \frac{2\sqrt{2}}{\pi}\int_0^\infty \sqrt{A}\left(1 - \frac{A}{2}\right)e^{-bA}\,dA = \sqrt{\frac{2}{\pi}}\,b^{-3/2}\left(1 - \frac{3}{4b}\right).
  $$
  Using $(1 + 1/b)^{3/2} \ge 1 + \frac{3}{2b}$ gives $(1 + 1/b)^{3/2}(1 - \frac{3}{4b}) \ge 1 + \frac{3(2b-3)}{8b^2} \ge 1$ for all $b \ge 3/2$, and $\sqrt{2/\pi} > 3/4$ (since $\pi < 32/9$). $\square$

### Lemma 1.2 (Sharp four-holonomy commutator integral)
*Let $A_0(H) = \sum_{1 \le i < j \le 4} A([H_i, H_j])$ and $J(u) = \int_{SU(2)^4} e^{-u A_0(H)}\,dH$. For every $u \ge 0$,*
$$
2^{-29}\frac{\log(e+u)}{(1+u)^3} \le J(u) \le 652\frac{\log(e+u)}{(1+u)^3}. \tag{1.4}
$$

*Proof.* Following the quaternion reduction of `#6454` Section 2, write $X_i$ for the vector part of $H_i$ (radial density $\frac{4r^2}{\pi\sqrt{1-r^2}}$ on $[0, 1]$, uniform direction), order by the largest radius $r = |X_1|$ (factor $4$), and put $D = \sum_{i=2}^4 |X_1 \times X_i|^2$, so $2D \le A_0 \le 10D$.
- **Upper bound.** For each of the three remaining vectors of length $s \le r$, the angular average is at most $\min(1, (2 u r^2 s^2)^{-1})$. Integrating in $s \in [0, r]$ yields both $\le 2 r^3$ (via $\arcsin r \le \frac{\pi}{2} r$) and $\le (u r)^{-1}$, hence $\le \frac{4r^3}{1 + u r^4}$. Thus $J(u) \le \frac{1024}{\pi} I(u)$ where
  $$
  I(u) = \int_0^1 \frac{r^{11}\,dr}{(1+u r^4)^3 \sqrt{1-r^2}} = \frac{1}{4}\int_0^1 \frac{x^2\,dx}{(1+ux)^3\sqrt{1-\sqrt{x}}}.
  $$
  Notice that $1 + ux \ge (1+u)x$ for all $x \in [0, 1]$ and $u \ge 0$. Split $[0, 1]$ at $1/(1+u)$ and $1/2$:
  - On $[0, 1/2]$, $(1-\sqrt{x})^{-1/2} \le (1 - 2^{-1/2})^{-1/2} < 2$. Integrating $(1+u)^3 x^2$ on $[0, 1/(1+u)]$ gives $\le 2/3$, and integrating $1/x$ on $[1/(1+u), 1/2]$ gives $\le 2\log(1+u)$.
  - On $[1/2, 1]$, $(1+u)^3 x^2/(1+ux)^3 \le 1/x \le 2$, and substituting $t = \sqrt{x}$ gives $\int_{1/2}^1 (1-\sqrt{x})^{-1/2}\,dx = \int_{1/\sqrt{2}}^1 \frac{2t\,dt}{\sqrt{1-t}} \le 4\sqrt{1 - 2^{-1/2}} < 3$, contributing $\le 6$.
  Hence $(1+u)^3 I(u) \le \frac{1}{4}(\frac{2}{3} + 2\log(1+u) + 6) = \frac{5}{3} + \frac{1}{2}\log(1+u) \le 2\log(e+u)$ (since $5/3 < 2$ at $u=0$ and $\frac{2}{e+u} > \frac{1}{2(1+u)}$ for all $u \ge 0$ because $4 > e$). Therefore $J(u) \le \frac{2048}{\pi}\frac{\log(e+u)}{(1+u)^3} < 652\frac{\log(e+u)}{(1+u)^3}$.
- **Lower bound.** For each remaining vector with $a = 10 u r^2 s^2$, the angular integral is at least $\frac{e^{-1}}{1+2a} \ge \frac{e^{-1}}{20(1 + u r^4)}$. Integrating $\frac{4s^2}{\pi\sqrt{1-s^2}} \ge \frac{4s^2}{\pi}$ over $[0, r]$ gives $\ge \frac{4}{3\pi e}\cdot\frac{r^3}{20(1+ur^4)} > \frac{r^3}{140(1+ur^4)}$ (since $28 > 3\pi e$). For $I(u)$, $1+ux \le 1+u$ gives $(1+u)^3 I(u) \ge \frac{1}{12}$, while on $[1/(1+u), 1]$ we have $1+ux \le 2(1+u)x$, giving $(1+u)^3 I(u) \ge \frac{1}{32}\log(1+u)$. Since $\max(1/12, \log(1+u)/32) \ge \log(e+u)/64$ for all $u \ge 0$ (verified by splitting at $u = e^2 - e > 4$ where $(1+u)^2 > e+u$), we obtain $J(u) \ge \frac{16}{\pi}\cdot 140^{-3}\cdot 64^{-1}\frac{\log(e+u)}{(1+u)^3} > 2^{-29}\frac{\log(e+u)}{(1+u)^3}$. $\square$

### Proof of Theorem 1
Let $v$ be the number of sites of a periodic four-rectangle and $l = 3(v-1)$.
1. **Top eigenvalue $\lambda_0$.** From `#6454` Eq. (5) and Lemma 1.1:
   $$
   \left(\frac{3}{4\cdot 20^{3/2}}\right)^{3V}(1+b)^{-9V/2} \le \alpha(20b)^{3V} \le \lambda_0 \le \alpha(b)^{3V} \le \left(\frac{6}{5}\right)^{3V}(1+b)^{-9V/2}. \tag{1.5}
   $$
2. **Upper bound on $Z_b(v)$ and $\operatorname{Tr} T$.** Using the triangular tree-reduction of `#6454` Section 2, $A_0(H) \le v\sum_p A(U_p)$. Split the action with weight $\theta = 4/5$ on the $l$ independent retained plaquettes and $1 - \theta = 1/5$ on $A_0(H)/v$:
   $$
   Z_b(v) \le \alpha(4b/5)^l\, J(b/(5v)) \le \left[\frac{6}{5}\left(\frac{5}{4}\right)^{3/2}\right]^{3(v-1)} \cdot 652\,(5v)^3\,(1+b)^{-(9v-3)/2}\log(e+b). \tag{1.6}
   $$
   Setting $v = V \ge 8$ and dividing by the lower bound in (1.5), notice the exact algebraic identity
   $$
   \frac{6}{5}\left(\frac{5}{4}\right)^{3/2}\cdot\frac{4}{3}\cdot 20^{3/2} = \frac{8}{5}\cdot 25^{3/2} = 200.
   $$
   Hence $\operatorname{Tr} T = Z_b(1)/\lambda_0 \le 200^{3V} \cdot 652\left(\frac{5}{c_\theta}\right)^3 V^3 (1+b)^{3/2}\log(e+b)$ where $c_\theta = \frac{6}{5}(\frac{5}{4})^{3/2} = \sqrt{45/16}$. Because $V \mapsto V^{-1}(\log C + 3\log V)$ is strictly decreasing for $V \ge 8$ (as $\log C > 3$) and $3\log(200) + \frac{1}{8}(\log C + 3\log 8) < 18$, the upper bound in (1.1) holds for all $V \ge 8$.
3. **Lower bound on $Z_b(v)$ and $\operatorname{Tr} T$.** Fix the four origin closing links $H_i$ and restrict each of the $l = 3(v-1)$ remaining links to the geodesic ball of radius $r = \frac{1}{4}(1+b)^{-1/2} \le \frac{1}{4}$ around its reference value. On $[0, 1/4]$, $\sin t \ge t(1 - t^2/6) \ge \frac{95}{96}t$, so each ball has Haar volume at least $\frac{2}{3\pi}(\frac{95}{96})^2 r^3 > \frac{1}{5}r^3 = \frac{1}{320}(1+b)^{-3/2}$. By the chord bound on each of the $6v$ plaquettes, $A(U_p) \le 2 A(U_p^{\mathrm{ref}}) + 16 r^2$, so $b\sum_p A(U_p) \le 2 v b A_0(H) + 6v$. Therefore
   $$
   Z_b(v) \ge e^{-6v}\, 320^{-3(v-1)}\, 2^{-29}\,(2v)^{-3}\,(1+b)^{-(9v-3)/2}\log(e+b). \tag{1.7}
   $$
   Setting $v = V \ge 8$ and dividing by the upper bound in (1.5) gives $\log\operatorname{Tr} T \ge -26 V + \frac{3}{2}\log(1+b) + \log\log(e+b)$ (monotonicity in $V \ge 8$ holds since $32\log 2 - 3\log 320 > 3$).
4. **Weak-coupling purity obstruction.** Applying (1.6) at $v = 2nV$ and (1.7) at $v = nV$ ($nV \ge 8$) gives
   $$
   P_n = \frac{Z_b(2n)}{Z_b(n)^2} \le e^{55 n V} (1+b)^{-3/2}/\log(e+b),
   $$
   with the remaining $(nV)^{-1}(K_3 + 9\log(nV))$ term strictly decreasing for $nV \ge 8$ because $K_3 > 9$. $\square$

---

## 2. Theorem 2 — Sharp Volume-Independent Local-Excitation Gap Upper Bound

**Theorem 2.** *For 4D pure defining $SU(2)$ Wilson lattice gauge theory on any periodic spatial torus with $L_1, L_2, L_3 \ge 2$ and every $b > 0$,*
$$
0 < m_{\mathrm{lat}}(b) \le M_0(b) := 790 + 4\max(0, \log(1/b)). \tag{2.1}
$$

*(Compare `#6454` Eq. (8): $13000 + 4\max(0, \log(1/b))$ — a $16.46\times$ sharper volume-independent constant.)*

*Proof.* Choose a spatial plaquette with four distinct spatial links (existing since $L_i \ge 2$), let $\theta \in [0, \pi]$ be the class angle of its holonomy, and set $f = \cos\theta$.
- **Small and moderate coupling ($0 < b \le 49$).** By the exact form comparison of `#6454` Section 3, $S_f \succeq e^{-4b}(S' + \frac{b^4}{64} f S' f)$ and $\operatorname{Var}_{\psi^2}(f) \ge \frac{1}{4}e^{-8b}$, yielding
  $$
  \lambda_1/\lambda_0 \ge \frac{1}{8} e^{-12b} \min(1, b^4/64).
  $$
  Taking $-\log$ gives $m \le 12b + 3\log 2 + 4\max(0, \log(2\sqrt{2}/b)) \le 12\cdot 49 + 9\log 2 + 4\max(0, \log(1/b)) < 595 + 4\max(0, \log(1/b)) < M_0(b)$.
- **Large coupling ($b \ge 49$).** Set $\delta = b^{-1/2} \le 1/7$, $w = 1/4$, $D = 41/4$, $s = D - 2w = 39/4$, $\eta = 1/4$, and $c = 1/10$.
  1. *Symmetric alternating band placement.* Set $M = \lfloor (\pi\sqrt{b} - 2w)/D \rfloor$. Since $7\pi - 1/2 > 20.5 = 2D$, we have $M \ge 2$ for all $b \ge 49$. Define $D' = (\pi\sqrt{b} - 2w)/M \in [D, \frac{3}{2}D)$ and centers $c_j = (w + j D')\delta$ for $j = 0, 1, \dots, M$ (so $c_0 = w\delta$ and $c_M = \pi - w\delta$). Assign the intervals $[c_j - w\delta, c_j + w\delta] \subset [0, \pi]$ with even $j$ to band $A$ and odd $j$ to band $B$. Any two points in $A$ and $B$ have $|\theta_A - \theta_B| \ge (D' - 2w)\delta \ge s\delta$. Moreover, for every $\theta \in [0, \pi]$ and each parity ($A$ or $B$), there is a center of that parity at distance $\le (D' + w)\delta$, so a geodesic ball of radius $w\delta$ around a point with that class angle lies inside that band and within geodesic distance $\le (D' + 2w)\delta \le (\frac{3}{2}D + 2w)\delta = \frac{127}{8}\delta$.
  2. *Local chord-to-geodesic cross-term bound.* Replace $b$ by $(1-\eta)b = \frac{3}{4}b$ on the four selected temporal convolutions to form $S''$. By the 4D Gaussian Fourier representation of $e^{-b|x-y|^2/2}$ on $\mathbb{R}^4$, $0 \preceq S'' \preceq (1-\eta)^{-8} S_f = (4/3)^8 S_f$. Between $x \in A$ and $y \in B$, let $d_i = |x_i - y_i|$ and $\theta_i = 2\arcsin(d_i/2)$ be the chord and geodesic link distances, so $\sum_{i=1}^4 \theta_i \ge s\delta$ by bi-invariance.
     - If $\sum_{i=1}^4 d_i^2 \ge 1$, then $\frac{\eta b}{2}\sum d_i^2 \ge \frac{\eta b}{2} \ge \frac{49\eta}{2}$.
     - If $\sum_{i=1}^4 d_i^2 < 1$, then every $d_i < 1$; since $t \mapsto 2\arcsin(t/2)/t$ is increasing on $(0, 1]$, $\theta_i \le \frac{\pi}{3} d_i$, so $\sum d_i \ge \frac{3}{\pi} s\delta$ and $\sum d_i^2 \ge \frac{9}{4\pi^2} s^2 \delta^2$, giving $\frac{\eta b}{2}\sum d_i^2 \ge \frac{9\eta s^2}{8\pi^2}$.
     Since $49 > \frac{9 s^2}{4\pi^2}$, the second exponent is always smaller, hence $S_f(x, y) \le \exp(-\frac{9\eta s^2}{8\pi^2}) S''(x, y)$ on $A \times B$. For nonnegative $u, v$ supported on $A, B$, Cauchy–Schwarz for $S''$ gives
     $$
     |\langle u, S_f v \rangle| \le \theta_{\times} \sqrt{\langle u, S_f u \rangle \langle v, S_f v \rangle}, \qquad \theta_{\times} := (1-\eta)^{-8} \exp\!\left(-\frac{9\eta s^2}{8\pi^2}\right) < \frac{7}{10}.
     $$
  3. *Band mass lower bound.* Under $\Omega^2$, the conditional law of the plaquette holonomy given the other links is a mixture of von Mises–Fisher laws $e^{-\kappa(1 - y\cdot x)}/\alpha(\kappa)$ with $0 \le \kappa \le 6b$. For one component set $r = c(1+\kappa)^{-1/2} \le c = 1/10$. On $S^3$, $\mathrm{Vol}(B(y, \rho)) = \frac{2}{\pi}\int_0^\rho \sin^2 t\,dt$ satisfies $\frac{2}{3\pi}(1 - \rho^2/5)\rho^3 \le \mathrm{Vol}(B(y, \rho)) \le \frac{2}{3\pi}\rho^3$ for all $\rho \in (0, 1]$. Integrating over $x \in B(y, r)$ and reversing the order of integration shows each band's Haar mass inside $B(y, r + \frac{127}{8}\delta)$ is at least
     $$
     \frac{\mathrm{Vol}(B(y, r))\,\mathrm{Vol}(B(x_*, w\delta))}{\mathrm{Vol}(B(z, \frac{127}{8}\delta))} \ge \frac{2}{3\pi}\left(1 - \frac{c^2}{5}\right)\left(1 - \frac{w^2}{5 b_0}\right)\left(\frac{c w}{127/8}\right)^3 (1+\kappa)^{-3/2}.
     $$
     On $B(y, r + \frac{127}{8}\delta)$, the component density is at least $\frac{5}{6}(1+\kappa)^{3/2}\exp(-\frac{1}{2}(c + \frac{127}{8}\sqrt{6})^2)$ by Lemma 1.1 and $\sqrt{\kappa}(r + \frac{127}{8}\delta) \le c + \frac{127}{8}\sqrt{6}$. Thus every component (and hence $\Omega^2$) assigns probability $p_{\min}$ to each band satisfying $-\log(\frac{3}{10} p_{\min}) < 790$.
  4. *2D Rayleigh min-max.* Let $u = \Omega|_A/\|\Omega|_A\|$ and $v = \Omega|_B/\|\Omega|_B\|$. They are orthogonal, unit-norm, and gauge-invariant, with $\langle u, S_f u\rangle, \langle v, S_f v\rangle \ge \lambda_0 p_{\min}$. On $\operatorname{span}(u, v)$, the cross bound $\theta_{\times} < 7/10$ gives Rayleigh quotient $\ge (1 - \theta_{\times})\lambda_0 p_{\min} > \frac{3}{10}\lambda_0 p_{\min}$, whence $\lambda_1/\lambda_0 > \frac{3}{10} p_{\min}$ and $m < 790$. $\square$

---

## 3. Theorem 3 — Sharper Spectral Readout and Prescribed Physical-Resolution Schedule

**Theorem 3.** *Let $T$ be any positive trace-class transfer operator with simple top eigenvalue $1$, gap $m = -\log\|T|_{\Omega^\perp}\| > 0$, and $\operatorname{Tr} T \le e^B$.*
1. *(Exact deficit and $H(P_n)$ readout)* *For every integer $n \ge 2$,*
   $$
   E_n = 1 - P_n \ge \frac{2 e^{-nm}}{(1 + e^{-nm})^2} = \frac{1}{2\cosh^2(nm/2)}, \qquad R_n \ge P_n^{-1/2} - 1 \ge \frac{E_n}{2}. \tag{3.1}
   $$
   *Setting $H(P_n) := -\log(P_n^{-1/2} - 1)$ (which satisfies $0 \le G(P_n) - H(P_n) \le \log(1+\sqrt{2})$ for $P_n > 1/2$ and $G(P_n) - H(P_n) \to 0$ as $P_n \to 1$),*
   $$
   \frac{G(P_n)}{n} \le m \le \frac{H(P_n) + B}{n - 1} \le \frac{G(P_n) + B + \log(1 + \sqrt{2})}{n - 1}. \tag{3.2}
   $$
2. *(Sharper prescribed physical-resolution schedule for 4D $SU(2)$ Wilson theory)* *For 4D defining $SU(2)$ Wilson theory on any periodic spatial torus with $L_1, L_2, L_3 \ge 2$ ($V \ge 8$), physical spacing $a > 0$, tolerance $\epsilon > 0$, and any even $n \ge 2$ satisfying*
   $$
   n a \epsilon \ge 18 V + \frac{3}{2}\log(1+b) + \log\log(e+b) + 791 + 4\max(0, \log(1/b)), \tag{3.3}
   $$
   *the physical gap $m/a$ lies in*
   $$
   \left[\frac{G(P_n)}{na},\, \frac{G(P_n)}{na} + \epsilon\right], \qquad \left|\frac{-\log E_n}{na} - \frac{m}{a}\right| \le \epsilon. \tag{3.4}
   $$
   *Consequently, along any selected regulator family $(N, p_k)$ with $a = a_N$ and $\epsilon = \epsilon_*/k$, the exact ordered-limit identity (Eq. (10) of `#6454`) holds without assuming any physical thermal-weight bound.*

*(Compare `#6454` Eq. (9): $64 V + 13001 + \dots$ — $3.56\times$ sharper in $V$ and $16.44\times$ sharper in the additive constant; and $E_n \ge \frac{2e^{-nm}}{(1+e^{-nm})^2}$ is $4\times$ asymptotically sharper than `#6454`'s $\frac{1}{2}e^{-nm}$.)*

*Proof.* Write $\mu_i = (\lambda_i/\lambda_0)^n$ with $\mu_0 = 1 > \mu_1 = e^{-nm} \ge \mu_2 \ge \cdots \ge 0$ and $R_n = \sum_{i \ge 1}\mu_i$.
- For (3.1): If $R_n \le 1$, then $\sum_{i\ge 1}\mu_i^2 \le R_n^2$, so $P_n \le \frac{1+R_n^2}{(1+R_n)^2}$ and $E_n \ge \frac{2 R_n}{(1+R_n)^2}$. Since $t \mapsto \frac{2t}{(1+t)^2}$ is strictly increasing on $[0, 1]$ and $\mu_1 \le R_n \le 1$, we obtain $E_n \ge \frac{2\mu_1}{(1+\mu_1)^2}$. If $R_n > 1$, then $\sum_{i\ge 1}\mu_i^2 \le R_n$, so $P_n \le \frac{1}{1+R_n} < \frac{1}{2}$ and $E_n > \frac{1}{2} \ge \frac{2\mu_1}{(1+\mu_1)^2}$ for all $\mu_1 > 0$. Next, $P_n \ge (1+R_n)^{-2}$ gives $R_n \ge P_n^{-1/2} - 1$, and $(1 - E_n)(1 + E_n/2)^2 = 1 - \frac{3}{4}E_n^2 - \frac{1}{4}E_n^3 \le 1$ gives $P_n^{-1/2} - 1 \ge E_n/2$.
- For (3.2): Since $R_n \le e^{-(n-1)m}\operatorname{Tr} T \le e^{B - (n-1)m}$, taking $-\log$ of $P_n^{-1/2} - 1 \le R_n \le e^{B - (n-1)m}$ yields $(n-1)m \le H(P_n) + B$. For $P_n > 1/2$, $u = e^{-G(P_n)} \in (0, 1)$ satisfies $P_n^{-1/2} - 1 = \frac{1+u}{\sqrt{1+u^2}} - 1 \ge (\sqrt{2}-1)u$, giving $H(P_n) \le G(P_n) + \log(1+\sqrt{2})$.
- For (3.3)–(3.4): Substitute $B = 18V + \frac{3}{2}\log(1+b) + \log\log(e+b)$ from Theorem 1 and $M_0 = 790 + 4\max(0, \log(1/b))$ from Theorem 2 into $0 \le m - G(P_n)/n \le (B + M_0 + \log(1+\sqrt{2}))/n$ and $|-\log E_n/n - m| \le (B + M_0 + \log 2)/n$, noting $\log 2 < \log(1+\sqrt{2}) < 1$. $\square$

---

## 4. Theorem 4 — Dimension-Adaptive & Exact-Dyadic Rectangular Block Enlargement

**Theorem 4.** *For 4D isotropic defining $SU(2)$ Wilson lattice gauge theory on periodic spatial tori (same coupling $b > 0$ across all auxiliary boxes, arbitrary integer aspect ratios and odd side lengths, without assuming monotonicity of $m_{\mathrm{lat}}$ in transverse size), suppose $3 - k$ spatial axes are held fixed at $(L_i^{(0)})$ ($k \in \{1, 2, 3\}$) and the remaining $k$ spatial axes start at $L$. Let $P_n$ be the thermal purity measured on this starting spatial torus at period $n$.*

1. **(Exact-Dyadic Enlargement, $\rho = 2$, ALL $L \ge 4$):** *For every $L \ge 4$ and every $2 \le n \le h \le \lfloor L/2 \rfloor$,*
   $$
   \inf_{\substack{L_i \ge L\ (k\text{ active axes})\\ L_i = L_i^{(0)}\ (3-k\text{ fixed})}} m_{\mathrm{lat}}(L_1, L_2, L_3) \ge \left[\frac{G(P_n)}{n} - \frac{\log M_k^{(2)}}{h}\right]_+, \qquad (M_1^{(2)}, M_2^{(2)}, M_3^{(2)}) = (10,\, 27,\, 87). \tag{4.1}
   $$
2. **(Refined $3/2$-Step Enlargement, $L \ge 50$):** *For every $L \ge 50$ and every $2 \le n \le h = \lfloor 2L/3 \rfloor$,*
   $$
   \inf_{\substack{L_i \ge L\ (k\text{ active axes})\\ L_i = L_i^{(0)}\ (3-k\text{ fixed})}} m_{\mathrm{lat}}(L_1, L_2, L_3) \ge \left[\frac{G(P_n)}{n} - \frac{\log M_k^{(3/2)}}{h}\right]_+, \qquad (M_1^{(3/2)}, M_2^{(3/2)}, M_3^{(3/2)}) = (14,\, 42,\, 121). \tag{4.2}
   $$
   *In particular, for full 3D enlargement ($k = 3$) at $L = 2n$, $n \ge 300$, purity $P_n \ge 19/20$ implies $m_{\mathrm{lat}}(L_1, L_2, L_3) \ge 1/(30 n)$ on all larger rectangular tori (and $\ge 1/(25 n)$ when $3 \mid n$).*

*(Compare `#4770` Theorem 1 & Corollary 2: $M = 125$ for all $k$, requiring $L \ge 50$, and $m_{\mathrm{lat}} \ge 1/(128n)$ [$1/(64n)$ for $3\mid n$] at $P = 19/20$. Part (1) eliminates $L \ge 50$ completely and cuts $\log M$ to $\log 10 = 2.30$, $\log 27 = 3.30$, $\log 87 = 4.47$ vs $\log 125 = 4.83$; Part (2) cuts $M$ to $(14, 42, 121)$ and boosts the $P = 19/20$ certified gap by $4.27\times$ [$2.56\times$ for $3\mid n$].)*

*Proof.* By reflection positivity of the isotropic Wilson action (`#4770` Section 2), the free-energy density $F(x) = \mathrm{vol}(x)^{-1}\log Z_b(x)$ is nonincreasing separately in all four integer side lengths. On any fixed transverse torus, $R_v \le R_u^{v/u}$ and $R_v \le R_u$ for $v \ge u \ge 1$. For short length $h$ and current side $s$ with $q = s/h$, the dimensionless drop $d = h B[F(h, \perp) - F(s, \perp)] = \log(1+R_h) - q^{-1}\log(1+R_s)$ satisfies $d \ge (1 - q^{-1})\log(1+R_h)$ and $d \ge \phi_q(R_h) := \log(1+R_h) - q^{-1}\log(1+R_h^q)$. Telescoping $j \le k$ single-axis enlargements from $s$ to $z_i \in [s, s']$ with volume ratios $b_j = B_j/B_{j-1} \le b_*$ and $v_j = B_j/B_0 \le b_*^j$ gives (`#4770` Eq. (13))
$$
d_j \le v_j\log(1+r) + \frac{h}{s}\sum_{i=1}^{j-1}\frac{v_j}{v_i}\log(1+R_{s, i}) \qquad (1 \le j \le k),
$$
where the $i = 0$ term cancels the negative logarithm in $d_0$ exactly.

1. **Part (1): Exact-Dyadic ($\rho = 2$, $s' = 2s$, $b_* = 2$ exact for ALL $s \ge 2$).** Here $q = s/h \ge 2$, so $d \ge \frac{1}{2}\log(1+R_h)$; thus $d < 1/3$ implies $\log(1+R_h) < 2/3 < \log 2$, placing $R_h \in [0, 1]$ where $\phi_2$ is strictly increasing. On $[0, 1]$, $\log(1+x) \ge x - \frac{1}{2}x^2$ (since $\frac{x^3}{3} - \frac{x^4}{4} \ge 0$) and $\frac{1}{2}\log(1+x^2) \le \frac{1}{2}x^2$, giving the elementary lower bound $\phi_2(x) \ge x - x^2$. Setting $r_* = 1/M_k^{(2)}$, $A_1 = 2$, and $A_{j+1} = 2 A_j + C_j^2 r_*$, the rational constants
   - $k = 1$, $M_1^{(2)} = 10$: $C_1 = 28/10$;
   - $k = 2$, $M_2^{(2)} = 27$: $(C_1, C_2) = (22/10, 519/100)$;
   - $k = 3$, $M_3^{(2)} = 87$: $(C_1, C_2, C_3) = (206/100, 428/100, 932/100)$
   each satisfy $A_j r_* < 1/3$, $C_j r_* \le 1$, $C_j - C_j^2 r_* > A_j$, and the induction closure $C_k^2 r_* \le 1$ (certified in `verify_certificate.py`). Hence $R_{h,j} \le C_j r$ inductively for $j = 1, \dots, k$, and $R_s^{\mathrm{new}} \le (C_k r)^{s/h}$. Iterating $s_{j+1} = 2 s_j$, $h_{j+1} = s_j$ with $r_j = r_* e^{-h_j \gamma}$ closes via $(C_k r_j)^2 = (C_k^2 r_*) r_* e^{-2 h_j \gamma} \le r_* e^{-h_{j+1}\gamma}$, proving (4.1).
2. **Part (2): Refined $3/2$-Step ($s' = \lceil 3s/2 \rceil$, $b_* = 151/100$ for $s \ge 50$).** Here $q = s/h \ge 3/2$, $d < 1/5 \implies R_h < 1$, and $\phi_{3/2}(x) \ge x - \frac{1}{2}x^2 - \frac{2}{3}x^{3/2}$. Setting $r_* = 1/M_k^{(3/2)}$, $A_1 = b_*$, and $A_{j+1} = b_*(A_j + \frac{2}{3} C_j u_j)$ with $u_j^2 \ge C_j r_*$, the rational pairs
   - $k = 1$, $M_1^{(3/2)} = 14$: $(C_1, u_1) = (236/100, 411/1000)$;
   - $k = 2$, $M_2^{(3/2)} = 42$: $(180/100, 208/1000)$, $(347/100, 288/1000)$;
   - $k = 3$, $M_3^{(3/2)} = 121$: $(165/100, 117/1000)$, $(279/100, 152/1000)$, $(493/100, 202/1000)$
   each satisfy $A_j r_* < 1/5$, $C_j - \frac{1}{2}C_j^2 r_* - \frac{2}{3}C_j u_j > A_j$, and closure $C_k^3 r_* \le 1$. Iterating $s_{j+1} = \lceil 3 s_j/2 \rceil$, $h_{j+1} = s_j$ gives $(C_k r_j)^{q_j} = (C_k^3 r_*)^{q_j/3} r_*^{2 q_j/3} e^{-h_{j+1}\gamma} \le r_* e^{-h_{j+1}\gamma}$ (since $C_k^3 r_* \le 1$ and $2 q_j/3 \ge 1$), proving (4.2). At $L = 2n$, $n \ge 300$, $h/n \ge 599/450$, exact rational verification gives $G(19/20) - \frac{450}{599}\log(121) > 1/30$ and $G(19/20) - \frac{3}{4}\log(121) > 1/25$. $\square$

---

## 5. Honest Scope and What Remains Open

All four theorems are finite-regulator results for 4D defining $SU(2)$ Wilson lattice gauge theory. They strictly tighten the quantitative trace, local-excitation, spectral-readout, weak-coupling obstruction, and rectangular block-enlargement bounds of `#4770` and `#6454`, but **do not** prove a uniform positive lower bound $\liminf_k \liminf_N m_{\mathrm{lat}}(N, p_k)/a_N > 0$ along the `YM-D15` weak-coupling sequence, nor do they prove the exponential deficit decay $E_n \le e^{-2\epsilon n a_N}$ or a high-purity bound $P_n > 1/2$ at bounded physical time on that sequence. Block `YM-E1` remains open.
