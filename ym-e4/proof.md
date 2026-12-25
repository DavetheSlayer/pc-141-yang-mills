# PC-141 Block YM-E4: Sharp Fourth-Cumulant Bounds, Optimal-Stencil Creutz Interpolation, Affine-Invariant Zero-Force Criteria, and Quantitative Borderline Static-Force Extraction

**Block:** YM-E4 (*Positive renormalized static force in 4D $SU(3)$*)  
**Status:** Partial result strictly advancing beyond accepted submissions [#4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733) (Yu), [#6377](https://github.com/OpenRSI-Foundation/physics-commons/issues/6377) (Kim), and [#6817](https://github.com/OpenRSI-Foundation/physics-commons/issues/6817) (Titov).  
**Honesty & Scope Statement:** No claim is made of an unconditional positive renormalized continuum static force, positive asymptotic string tension, or continuum mass gap in 4D $SU(3)$ Yang–Mills theory. Every theorem below states its exact hypotheses and separates proved consequences from the remaining open continuum scaling inputs of YM-E4.

---

## 1. Conventions and Setup

Let $g : I \to \mathbb{R}$ be the logarithm of a bilateral Laplace transform (moment generating function) of a nonzero positive Borel measure $\nu$ on $\mathbb{R}$,
$$
g(x) = \log \int_{\mathbb{R}} e^{u x}\, d\nu(u),
$$
assumed finite on an open interval $I \subset \mathbb{R}$. Such $g$ is real-analytic and convex on $I$. For $x \in I$ and $d > 0$ with $[x-d, x+d] \subset I$, define the symmetric second difference
$$
B_d(g; x) := g(x+d) + g(x-d) - 2 g(x) \ge 0.
$$

For a positive table $W(x, y) > 0$ on a 2D lattice grid (or an open rectangle in $(0, \infty)^2$), we say $W$ has **separate positive exponential spectra** if every horizontal section $x \mapsto W(x, y)$ and every vertical section $y \mapsto W(x, y)$ is of the form $\int e^{u \cdot}\, d\nu(u)$ for a nonzero positive Borel measure $\nu$ (possibly depending on the other coordinate). As established in [#4733, §2] and [#6817, Part I], normalized rectangular Wilson loop expectations $W_{a,L}(m, n) = \frac{1}{3}\langle \operatorname{Re}\operatorname{Tr} U(\partial R_{m,n}) \rangle_{a,L}$ in 4D $SU(3)$ Wilson lattice gauge theory on periodic hypercubes of side $N \ge 5$ (for both even and odd $N$) are strictly positive and possess separate positive exponential spectra in each coordinate.

For any table $f$ and mesh step $a > 0$, the one-cell mixed difference quotient at base $z = (x, y)$ is
$$
\mathcal{D}_a f(z) := \frac{f(x+a, y+a) - f(x+a, y) - f(x, y+a) + f(x, y)}{a^2}.
$$
When $f = \log W_{a,L}$, the one-cell lattice Creutz force is $C_{a,L}(m,n) = -\mathcal{D}_a f(m a, n a)$.

---

## 2. Theorem 1 — Sharp Vanishing-at-Zero Fourth-Cumulant Bound and Optimal-Stencil 16-Rectangle Creutz Interpolation

### Theorem 1A (Exact Sharp Fourth-Cumulant Bound)

Let $g(x) = \log \int_{\mathbb{R}} e^{ux}\, d\nu(u)$ be finite on $[x-d, x+d]$ with $d > 0$, and let $B_d = g(x+d) + g(x-d) - 2g(x) \ge 0$. Then:

1. **(Universal Sharp Cumulant–Moment Inequality.)** For every real random variable $X$ with $\mathbb{E}[X^4] < \infty$, its fourth cumulant $\kappa_4(X) := \mathbb{E}[(X - \mathbb{E}X)^4] - 3(\operatorname{Var} X)^2$ satisfies
   $$
   |\kappa_4(X)| \le 2\,\mathbb{E}[X^4],
   $$
   and the constant $2$ is **exact** (equality holds for the symmetric Rademacher variable $\mathbb{P}(X = \pm 1) = \frac{1}{2}$, where $\kappa_4(X) = -2$ and $\mathbb{E}[X^4] = 1$).
2. **(Vanishing-at-Zero Fourth-Derivative Bound.)**
   $$
   |g^{(4)}(x)| \le \frac{98}{5}\,\big(e^{B_d/2} - 1\big)\, d^{-4}.
   $$
   This improves [#4733, Eq. (10)] ($|g^{(4)}(x)| \le 768\, e^{B_d/2} d^{-4}$) by a factor of $\frac{3840}{98} = \frac{1920}{49} \approx 39.18\times$ at large $B_d$ and vanishes linearly as $\frac{49}{5} B_d d^{-4}$ when $B_d \to 0^+$ (whereas [#4733] remains bounded below by $768\, d^{-4}$).
3. **(Asymptotic Sharpness of Linear Vanishing.)** For every $B > 0$ sufficiently small, there exists a symmetric 3-point probability measure $\nu_B$ supported on $\{0, \pm v_0\}$ ($v_0 = \frac{19}{5}$) with $B_1(g; 0) = B$ such that
   $$
   \lim_{B \to 0^+} \frac{|g^{(4)}(0)|}{e^{B/2} - 1} = \frac{v_0^4}{\cosh v_0 - 1} > \frac{39}{4} = 9.75,
   $$
   showing that the $O(e^{B_d/2} - 1)$ scaling is sharp and our prefactor $\frac{98}{5} = 19.6$ is within a factor of $2.01$ of the optimal constant.

#### Proof of Theorem 1A

**Step 1 (Proof of $|\kappa_4(X)| \le 2\,\mathbb{E}[X^4]$).**  
Set $\mu := \mathbb{E}[X]$, $Y := X - \mu$, $\sigma^2 := \mathbb{E}[Y^2]$, $\mu_3 := \mathbb{E}[Y^3]$, $\mu_4 := \mathbb{E}[Y^4]$, and $m_4 := \mathbb{E}[X^4]$.  
For the lower bound, Cauchy–Schwarz gives $\sigma^4 = (\mathbb{E}[Y^2])^2 \le \mu_4$ and $\sigma^2 \le \mathbb{E}[X^2] \le m_4^{1/2}$, whence
$$
\kappa_4(X) = \mu_4 - 3\sigma^4 \ge \sigma^4 - 3\sigma^4 = -2\sigma^4 \ge -2 m_4.
$$
For the upper bound, expand $X^4 = (Y + \mu)^4$ and use $\mathbb{E}[Y] = 0$:
$$
m_4 = \mu_4 + 4\mu\mu_3 + 6\mu^2\sigma^2 + \mu^4.
$$
By Cauchy–Schwarz, $|\mu_3| = |\mathbb{E}[Y \cdot Y^2]| \le \sigma \mu_4^{1/2}$. By AM–GM,
$$
4|\mu|\sigma \mu_4^{1/2} \le \frac{1}{2}\mu_4 + 8\mu^2\sigma^2.
$$
Substituting this into the expansion of $m_4$ gives
$$
m_4 \ge \frac{1}{2}\mu_4 - 2\mu^2\sigma^2 + \mu^4.
$$
Multiplying by $2$ and subtracting $\kappa_4(X) = \mu_4 - 3\sigma^4$ yields the sum-of-squares identity
$$
2 m_4 - \kappa_4(X) \ge (\mu_4 - 4\mu^2\sigma^2 + 2\mu^4) - (\mu_4 - 3\sigma^4) = 2(\mu^2 - \sigma^2)^2 + \sigma^4 \ge 0.
$$
Hence $-2 m_4 \le \kappa_4(X) \le 2 m_4$. For $\mathbb{P}(X = \pm 1) = \frac{1}{2}$, $\mu = 0$, $\sigma^2 = 1$, $\mu_4 = 1$, $m_4 = 1$, and $\kappa_4(X) = 1 - 3 = -2 = -2 m_4$.

**Step 2 (Exact hyperbolic inequality $\frac{v^4}{\cosh v - 1} \le \frac{49}{5}$ for all $v \in \mathbb{R}\setminus\{0\}$).**  
For every real $v \neq 0$, truncating the nonnegative Taylor series of $\cosh v - 1$ at $v^{10}/10!$ gives
$$
\frac{49}{5}(\cosh v - 1) - v^4 \ge \frac{49}{5}\left(\frac{v^2}{2} + \frac{v^4}{24} + \frac{v^6}{720} + \frac{v^8}{40320} + \frac{v^{10}}{3628800}\right) - v^4 = v^2 Q(v^2),
$$
where
$$
Q(u) := \frac{49}{10} - \frac{71}{120} u + \frac{49}{3600} u^2 + \frac{49}{201600} u^3 + \frac{49}{18144000} u^4.
$$
For all $u \ge 0$, every term of $Q''(u) = \frac{49}{1800} + \frac{49}{33600} u + \frac{49}{1512000} u^2$ is nonnegative, so $Q''(u) \ge Q''(0) = \frac{49}{1800} > 0$. By Taylor's theorem around $u_0 = \frac{147}{10}$ with remainder bounded below by $\frac{1}{2}Q''(0)(u - u_0)^2$,
$$
Q(u) \ge Q(u_0) + Q'(u_0)(u - u_0) + \frac{Q''(0)}{2}(u - u_0)^2 = \left(Q(u_0) - \frac{Q'(u_0)^2}{2 Q''(0)}\right) + \frac{Q''(0)}{2}\left(u - u_0 + \frac{Q'(u_0)}{Q''(0)}\right)^2.
$$
Direct exact-rational evaluation at $u_0 = \frac{147}{10}$ (certified in `verify_certificate.py`) gives
$$
Q(u_0) - \frac{Q'(u_0)^2}{2 Q''(0)} > \frac{41}{1000} > 0.
$$
Hence $Q(u) > 0$ for all $u \ge 0$, so $v^4 \le \frac{49}{5}(\cosh v - 1)$ for all $v \in \mathbb{R}$.

**Step 3 (Tilted measure and fourth cumulant).**  
Tilt $\nu$ at $x$ to the probability measure $d\mathbb{P}_x(u) = e^{ux - g(x)} d\nu(u)$. Set $m := \frac{g(x+d) - g(x-d)}{2d}$ and $X := d(u - m)$ under $\mathbb{P}_x$. Then
$$
\mathbb{E}_x[e^X] = e^{g(x+d) - g(x) - d m} = e^{B_d/2}, \qquad \mathbb{E}_x[e^{-X}] = e^{g(x-d) - g(x) + d m} = e^{B_d/2}.
$$
Averaging yields $\mathbb{E}_x[\cosh X - 1] = e^{B_d/2} - 1$. Since $g^{(4)}(x) d^4 = \kappa_4(X)$, Steps 1 and 2 give
$$
|g^{(4)}(x)| d^4 = |\kappa_4(X)| \le 2\,\mathbb{E}_x[X^4] \le 2 \cdot \frac{49}{5}\,\mathbb{E}_x[\cosh X - 1] = \frac{98}{5}\big(e^{B_d/2} - 1\big).
$$

**Step 4 (Linear-vanishing sharpness witness).**  
For $p \in (0, \frac{1}{2})$ and $v_0 = \frac{19}{5}$, let $\nu$ assign mass $1 - 2p$ to $0$ and mass $p$ to each of $\pm v_0$. Then $g(0) = 0$, $B = B_1(g; 0) = 2\log(1 + 2p(\cosh v_0 - 1))$, so $e^{B/2} - 1 = 2p(\cosh v_0 - 1)$, while $\mu = 0$, $\sigma^2 = 2 p v_0^2$, $\mu_4 = 2 p v_0^4$, and $\kappa_4 = 2 p v_0^4 - 12 p^2 v_0^4$. Dividing by $e^{B/2} - 1$ and letting $p \to 0^+$ yields $\frac{v_0^4}{\cosh v_0 - 1} > \frac{39}{4}$. $\square$

---

### Theorem 1B (Optimal-Stencil 16-Rectangle Creutz-Ratio Interpolation)

Let $f$ be a real table on a grid of mesh $a > 0$, let $z = (x, y)$ be a grid point, and let $h = N a$ with integer $N \ge 1$. Consider the 16-point tensor cubic interpolant $P_h$ of $f$ on:
- the **forward stencil** $S_h^{\text{fwd}}(z) := z + \{0, h, 2h, 3h\}^2$ with cardinal polynomials $\ell_i^{\text{fwd}}$ on $\{0, 1, 2, 3\}$; or
- the **centered stencil** $S_h^{\text{cent}}(z) := z + \{-h, 0, h, 2h\}^2$ with cardinal polynomials $\ell_i^{\text{cent}}$ on $\{-1, 0, 1, 2\}$.

Define $w_i(u) := \frac{\ell_i(u) - \ell_i(0)}{u}$ ($w_i(0) := \ell_i'(0)$), so that
$$
\mathcal{D}_a P_h(z) = \frac{1}{h^2} \sum_{i, j} w_i(a/h) w_j(a/h) f(z + (ih, jh)).
$$
Suppose every grid line of $f$ through the stencil square ($z + [0, 3h]^2$ for forward; $z + [-h, 2h]^2$ for centered) admits a $C^4$ interpolation with $|f^{(4)}| \le M$. Then:

1. **(Forward Stencil $\{0, 1, 2, 3\}^2$):**
   $$
   \big|\mathcal{D}_a f(z) - \mathcal{D}_a P_h^{\text{fwd}}(z)\big| \le \frac{4505}{216}\, M h^2 \approx 20.8565\, M h^2,
   $$
   with noise amplification at most $\frac{400}{9}\,\eta/h^2 \approx 44.4444\,\eta/h^2$ under pointwise perturbation $|f - \tilde{f}| \le \eta$ on the 16 stencil points (**$14.38\times$ sharper** than [#4733, Eq. (12)]'s $300 M h^2$ and **$2.25\times$** lower noise sensitivity than $100\eta/h^2$).
2. **(Centered Stencil $\{-1, 0, 1, 2\}^2$):**
   $$
   \big|\mathcal{D}_a f(z) - \mathcal{D}_a P_h^{\text{cent}}(z)\big| \le \frac{24327}{10240}\, M h^2 \approx 2.3757\, M h^2,
   $$
   with noise amplification at most $\frac{81}{16}\,\eta/h^2 = 5.0625\,\eta/h^2$ under $|f - \tilde{f}| \le \eta$ (**$126.28\times$ sharper** than [#4733, Eq. (12)]'s $300 M h^2$ and **$19.75\times$** lower noise sensitivity than $100\eta/h^2$).
3. **(Limit $a \to 0$):** At $u = 0$, $\sum_{i=-1}^2 |w_i^{\text{cent}}(0)| = 2$ (weights $\big(-\frac{1}{3}, -\frac{1}{2}, 1, -\frac{1}{6}\big)$), so for $C^4$ separate-section functions on $z + [-h, 2h]^2$,
   $$
   \big|\partial_{xy} f(z) - J_h^{\text{cent}} f(z)\big| \le \frac{24327}{10240}\, M h^2, \qquad J_h^{\text{cent}} f(z) := \frac{1}{h^2}\sum_{i,j=-1}^2 w_i^{\text{cent}}(0) w_j^{\text{cent}}(0) f(z+(ih,jh)),
   $$
   with noise sensitivity $\frac{4\eta}{h^2}$.

#### Proof of Theorem 1B

**Lemma 1 (Sharp Cubic Lebesgue & Pointwise Remainder Bound).**  
For the nodes $\{0, 1, 2, 3\}$ and all $u \in [0, 3]$, $\left|\prod_{i=0}^3 (u - i)\right| \le 1$ and $\Lambda(u) := \sum_{i=0}^3 |\ell_i^{\text{fwd}}(u)| \le \frac{33}{20}$.  
*Proof.* For $u \in [0, 1]$, $\ell_0, \ell_1, \ell_3 \ge 0$ and $\ell_2(u) = -\frac{1}{2} u(1-u)(3-u) \le 0$. Since $\sum \ell_i = 1$,
$$
\Lambda(u) = 1 - 2\ell_2(u) = 1 + u(1-u)(3-u) = 1 + 3u - 4u^2 + u^3.
$$
Set $\psi(u) := \frac{33}{20} - \Lambda(u) = \frac{13}{20} - 3u + 4u^2 - u^3$. On $[0, 1]$, $\psi''(u) = 8 - 6u \ge 2 > 0$, so $\psi$ is strictly convex on $[0, 1]$. By Taylor's theorem at $u_0 = \frac{9}{20}$,
$$
\psi(u) \ge \psi(u_0) + \psi'(u_0)(u - u_0) + (u - u_0)^2 = \left(\psi(u_0) - \frac{\psi'(u_0)^2}{4}\right) + \left(u - u_0 + \frac{\psi'(u_0)}{2}\right)^2 > 0
$$
(certified in exact rationals in `verify_certificate.py`). By symmetry $u \mapsto 3 - u$, the same holds on $[2, 3]$. On $[1, 2]$, $\ell_1, \ell_2 \ge 0$ and $\ell_0, \ell_3 \le 0$ with $\ell_0(u) + \ell_3(u) = -\frac{1}{2}(u-1)(2-u) \ge -\frac{1}{8}$, so $\Lambda(u) = 1 + (u-1)(2-u) \le \frac{5}{4} < \frac{33}{20}$. The same bound holds on $[-1, 2]$ for $\ell_i^{\text{cent}}(u) = \ell_{i+1}^{\text{fwd}}(u+1)$.

Consequently, for any grid point $q \in z + [0, 3t]^2$ (forward) or $q \in z + [-t, 2t]^2$ (centered), interpolating first along the row through $q$ (error $\le \frac{M t^4}{24}$) and then replacing each of the 4 row nodes by its column interpolant (error $\le \Lambda \cdot \frac{M t^4}{24}$) gives
$$
|f(q) - P_t(q)| \le \frac{1 + 33/20}{24}\, M t^4 = \frac{53}{480}\, M t^4.
$$

**Lemma 2 (Exact Weight-Sum Bounds on $[0, 1]$).**  
- *Forward stencil $\{0,1,2,3\}$:* On $[0, 1]$, $w_0(u) = -\frac{11}{6} + u - \frac{1}{6}u^2 \le 0$, $w_1(u) = 3 - \frac{5}{2}u + \frac{1}{2}u^2 \ge 0$, $w_2(u) = -\frac{1}{2}(1-u)(3-u) \le 0$, and $w_3(u) = \frac{1}{6}(1-u)(2-u) \ge 0$. Since $\sum w_i(u) = 0$,
  $$
  \sum_{i=0}^3 |w_i^{\text{fwd}}(u)| = 2(w_1(u) + w_3(u)) = \frac{20}{3} - 6u + \frac{4}{3}u^2 \le \frac{20}{3} \qquad (u \in [0, 1]).
  $$
- *Centered stencil $\{-1,0,1,2\}$:* On $[0, 1]$, $w_{-1}(u) = -\frac{1}{6}(u-1)(u-2) \le 0$, $w_0(u) = -\frac{1}{2} - u + \frac{1}{2}u^2 \le 0$, $w_1(u) = 1 + \frac{1}{2}u - \frac{1}{2}u^2 \ge 0$, and $w_2(u) = \frac{1}{6}(u+1)(u-1) \le 0$. Since $\sum w_i(u) = 0$,
  $$
  \sum_{i=-1}^2 |w_i^{\text{cent}}(u)| = 2 w_1(u) = 2 + u - u^2 = \frac{9}{4} - \left(u - \frac{1}{2}\right)^2 \le \frac{9}{4} \qquad (u \in [0, 1]).
  $$
  At $u = 0$, $\sum_{i=-1}^2 |w_i^{\text{cent}}(0)| = \frac{1}{3} + \frac{1}{2} + 1 + \frac{1}{6} = 2$.

**Lemma 3 (Constructive Optimal Integer Step-Schedule).**  
For every integer $N \ge 1$, define the descending integer chain $N = s_k > s_{k-1} > \dots > s_0 = 1$ by the deterministic rule $s_{j-1} = \lfloor 3 s_j / 4 \rfloor$ if $s_j \ge 4$ and $s_{j-1} = s_j - 1$ if $s_j \in \{2, 3\}$. Then
$$
S(N) := \sum_{j=0}^{k-1} \frac{s_{j+1}^4}{s_j^2} \le \frac{17}{4}\, N^2.
$$
*Proof.* Strong induction on $N \ge 1$. For $N \in \{1, 2, 3, 4, 5, 6, 7\}$, exact rational evaluation gives $S(N)/N^2 \in \{0,\, 4,\, \frac{145}{36},\, \frac{2329}{576},\, \frac{761}{180},\, \frac{2489}{648},\, \frac{18157}{4410}\}$, all strictly less than $\frac{17}{4} = 4.25$. For every $N \ge 8$, $s := \lfloor 3N/4 \rfloor$ satisfies $\frac{5}{8} N \le \frac{3N - 3}{4} \le s \le \frac{3}{4} N$. Setting $\theta := s/N \in \big[\frac{5}{8}, \frac{3}{4}\big]$, the concave-in-$\theta^2$ product $\theta^2(1 - \theta^2)$ attains its minimum on $\big[\frac{5}{8}, \frac{3}{4}\big]$ at $\theta = \frac{5}{8}$, where $\theta^2(1 - \theta^2) = \frac{975}{4096} > \frac{4}{17}$ (since $975 \times 17 = 16575 > 16384 = 4096 \times 4$). By the induction hypothesis $S(s) \le \frac{17}{4} s^2$,
$$
S(N) = \frac{N^4}{s^2} + S(s) \le \left(\frac{1}{\theta^2} + \frac{17}{4}\theta^2\right) N^2 \le \frac{17}{4} N^2 \iff \frac{1}{\theta^2(1 - \theta^2)} \le \frac{17}{4},
$$
which holds for all $\theta \in [\frac{5}{8}, \frac{3}{4}]$.

**Step 4 (Telescoping).**  
For any step $s < t$ (both integer multiples of $a$), every one of the 16 points of the $s$-stencil lies inside the $t$-stencil square (for the centered stencil, $-t < -s < 0 < s < 2s < 2t$). Because $P_t - P_s$ is a tensor cubic, it equals its own tensor cubic interpolant on the $s$-stencil, where $P_s(q) = f(q)$ and $|P_t(q) - P_s(q)| \le \frac{53}{480} M t^4$ by Lemma 1. Hence by Lemma 2,
$$
|\mathcal{D}_a(P_t - P_s)(z)| \le \frac{W_{\max}^2}{s^2} \cdot \frac{53}{480} M t^4.
$$
For BOTH stencils, the 4 corners $z + \{0, a\}^2$ belong to the $a$-stencil, so $\mathcal{D}_a P_a(z) = \mathcal{D}_a f(z)$. Summing along the Lemma 3 chain $s_0 = a < s_1 < \dots < s_k = h$ ($s_j = \tilde{s}_j a$, $\tilde{s}_k = N = h/a$) yields
$$
|\mathcal{D}_a f(z) - \mathcal{D}_a P_h(z)| \le W_{\max}^2 \cdot \frac{53}{480} \cdot \frac{17}{4}\, M h^2.
$$
Substituting $W_{\max} = \frac{20}{3}$ (forward) gives $\frac{400}{9} \cdot \frac{53}{480} \cdot \frac{17}{4} = \frac{4505}{216}$, and $W_{\max} = \frac{9}{4}$ (centered) gives $\frac{81}{16} \cdot \frac{53}{480} \cdot \frac{17}{4} = \frac{24327}{10240}$. The noise bounds follow immediately from $\sum_{i,j} |w_i(a/h) w_j(a/h)| = (\sum_i |w_i(a/h)|)^2 \le W_{\max}^2$. $\square$

---

## 3. Theorem 2 — Affine-Invariant Quantitative Zero-Force Criterion (Extending #6817 Corollary 2)

### Theorem 2 (Affine-Invariant Vanishing of the Lattice Creutz Force)

Let $W_{a,L}(m, n) > 0$ be a lattice table on mesh $a > 0$ with separate positive exponential spectra in each coordinate (for example, 4D $SU(3)$ Wilson loop expectations on a periodic hypercube of side $N \ge 5$). Fix a grid base $z = (ma, na)$ and positive mesh multiples $h, d$ such that the enlarged box $z + [-h - d, 2h + d]^2$ lies inside the domain of $W_{a,L}$. Suppose there exists **any** affine function $\Phi(x, y) = \alpha x + \beta y + \gamma$ such that
$$
\mathcal{E} := \sup_{q \in \text{grid lines} \cap (z + [-h-d, 2h+d]^2)} \big|\log W_{a,L}(q) - \Phi(q)\big| < \infty.
$$
(If the bound holds only at grid points on the enlarged box $z + [-h-2d, 2h+2d]^2$, replace $e^{2\mathcal{E}} - 1$ by $e^{4\mathcal{E}} - 1$ below via [#4733, §3.1].) Then:
$$
|C_{a,L}(m, n)| \le \frac{81}{16}\,\frac{\mathcal{E}}{h^2} + \frac{24327}{10240} \cdot \frac{98}{5}\,\big(e^{2\mathcal{E}} - 1\big)\,\frac{h^2}{d^4}.
$$

**Corollary 2A (Extension Beyond $\liminf a b > 0$).**  
Along any cutoff/volume trajectory $(a, L, b)$ on which there exist (possibly diverging) affine perimeter functions $\Phi_{a,L}(m, n) = \alpha_{a,L} m + \beta_{a,L} n + \gamma_{a,L}$ such that the non-affine remainder $\mathcal{E}_{a,L} \to 0$ on a fixed physical neighborhood of $(R, T)$, we have
$$
C_{a,L}(m, n) \longrightarrow 0 \qquad \text{at explicit rate } O(\mathcal{E}_{a,L}),
$$
**without requiring $W_{a,L}(m, n)$ to stay bounded away from $0$**. In particular, this extends [#6817, Corollary 2] beyond $\liminf a b > 0$: even along trajectories with $a b(a) \to 0$ where $W_{a,L}(m, n) \to 0$ exponentially fast, the one-cell Creutz force still vanishes whenever $\log W_{a,L}(m, n) + \frac{\kappa(m+n)}{b} \to 0$ uniformly on a physical neighborhood of $(R, T)$.

#### Proof of Theorem 2

Let $f := \log W_{a,L}$ and $\tilde{f} := f - \Phi$. Adding $-\Phi$ preserves separate positive exponential spectra (multiplying each representing measure by a linear exponential tilts the variable without losing positivity) and leaves $\mathcal{D}_a f = \mathcal{D}_a \tilde{f}$, $B_d(f) = B_d(\tilde{f})$, and $f^{(4)} = \tilde{f}^{(4)}$ identically unchanged.  
On every grid line through $z + [-h, 2h]^2$, every point $x$ has $[x-d, x+d]$ inside the enlarged box, so
$$
B_d(f; x) = \tilde{f}(x+d) + \tilde{f}(x-d) - 2\tilde{f}(x) \le 4\mathcal{E}.
$$
By Theorem 1A, every pure fourth derivative on $z + [-h, 2h]^2$ is bounded by
$$
M \le \frac{98}{5}\big(e^{2\mathcal{E}} - 1\big) d^{-4}.
$$
For the centered stencil $P_h^{\text{cent}}$ of $\tilde{f}$ at $z$, $|\tilde{f}| \le \mathcal{E}$ on all 16 stencil points, so Lemma 2 of Theorem 1B gives $|\mathcal{D}_a P_h^{\text{cent}}(z)| \le \frac{81}{16}\frac{\mathcal{E}}{h^2}$. Combining this with Theorem 1B(2) yields
$$
|C_{a,L}(m, n)| = |\mathcal{D}_a \tilde{f}(z)| \le |\mathcal{D}_a P_h^{\text{cent}}(z)| + \frac{24327}{10240}\, M h^2 \le \frac{81}{16}\,\frac{\mathcal{E}}{h^2} + \frac{24327}{10240}\cdot\frac{98}{5}\big(e^{2\mathcal{E}} - 1\big)\frac{h^2}{d^4}.
$$
(For the grid-only check on $z + [-h-2d, 2h+2d]^2$, the convex tangent-subtraction argument of [#4733, §3.1] gives $B_d \le 2 B_{2d} \le 8\mathcal{E}$, replacing $e^{2\mathcal{E}} - 1$ by $e^{4\mathcal{E}} - 1$.) $\square$

---

## 4. Theorem 3 — Explicit-Constant Sub-Borderline Static-Force Bound and Quantitative Three-Time Borderline Theorem (Upgrading #6817 Theorem 3)

We adopt the exact continuum-rectangle hypotheses of [#6817, Part V]: let $Z(s, u) = e^{g(s, u)} > 0$ on $(0, \infty)^2$ have separate positive exponential spectra in $s$ and $u$, let $V(s) := -\lim_{u \to \infty} g(s, u)/u$ be finite (hence concave) on $[r - r_0, r + r_0]$ ($0 < r_0 < r$), and assume contact of order $1 + \alpha$ ($0 < \alpha \le 1$) at $r$:
$$
0 \le V(r) + V'(r) z - V(r + z) \le A |z|^{1+\alpha} \qquad (|z| \le r_0).
$$
Set $H(s, u) := g(s, u) + u V(s)$ (convex and nonincreasing in $u$), $B := \sup_{|s-r| \le r_0} H(s, 1) < \infty$, and for $t \ge 4$,
$$
E := 1 + B - H(r, 2t) \ge 1.
$$

### Theorem 3A (Explicit Certified Constant for #6817 Eq. (13))

Suppose $A > 0$, $t \ge 4$, and $\ell := \big(\frac{E}{A t}\big)^{1/(1+\alpha)} \le r_0$ (if $A = 0$, take $\ell := r_0$). Then
$$
|-g_{rt}(r, t) - V'(r)| \le 440\,\frac{E^2}{t \ell} = 440\, A^{1/(1+\alpha)} \left(\frac{E^{1+2\alpha}}{t^\alpha}\right)^{1/(1+\alpha)}.
$$
(Exact certified rational constant from our proof: $\frac{335945}{768} \approx 437.4284 < 440$.)

#### Proof of Theorem 3A

For $u \in [3t/4, 5t/4]$ (note $3t/4 \ge 3 > 1$ since $t \ge 4$), define the convex function
$$
A_u(z) := g(r + z, u) + u(V(r) + V'(r) z) = H(r + z, u) + u(V(r) + V'(r) z - V(r + z)).
$$
At $z = 0$, $H(r, 2t) \le A_u(0) = H(r, u) \le B$. At $z = \pm\ell$, $A_u(\pm\ell) \le B + \frac{5}{4} t A \ell^{1+\alpha} \le B + \frac{5}{4} E$, so
$$
A_u(\pm\ell) - A_u(0) \le B - H(r, 2t) + \frac{5}{4} E \le \frac{9}{4} E.
$$
By convexity of $A_u$ on $[-\ell, \ell]$ (secants to $\pm\ell$ for upper and lower bounds),
$$
|A_u(z) - A_u(0)| \le \frac{9}{4} E\,\frac{|z|}{\ell} \qquad (|z| \le \ell,\; u \in [3t/4, 5t/4]).
$$
For $u \in [3t/4, 5t/4]$, since $H(r, \cdot)$ is convex and nonincreasing on $[t/2, 2t]$ (with $t/2 \ge 2 > 1$), its left derivative on $[3t/4, 5t/4]$ lies in $\big[-\frac{H(r, t/2) - H(r, 3t/4)}{t/4}, 0\big] \subset \big[-\frac{4E}{t}, 0\big]$.

Set $h_1 := \frac{\ell}{4 E}$, $w_1 := \frac{t}{4 E}$, and
$$
P_t(X, Y) := A_{t + w_1 Y}(h_1 X) - H(r, t) \qquad (X, Y \in [-1, 1]).
$$
Since $E \ge 1$, $|h_1 X| \le \ell/4 < \ell$ and $|w_1 Y| \le t/4$, so $P_t$ is well-defined on $[-1, 1]^2$, retains separate positive exponential spectra, and satisfies $(P_t)_{XY}(0, 0) = h_1 w_1 (g_{rt}(r, t) + V'(r)) = \frac{t \ell}{16 E^2}(g_{rt}(r, t) + V'(r))$.

Apply Theorem 1B(3) on the centered stencil with $\eta = \frac{1}{5}$ and margin $d = \frac{3}{5}$ (so $[-\eta - d, 2\eta + d] = [-\frac{4}{5}, 1] \subset [-1, 1]$):
1. **Coarse operator $J_{1/5}^{\text{cent}} P_t(0, 0)$:** Since $\sum_{i=-1}^2 w_i^{\text{cent}}(0) = 0$, subtracting $P_t(0, j\eta)$ leaves $J_{1/5}^{\text{cent}} P_t(0, 0)$ unchanged. For $i \in \{-1, 0, 1, 2\}$, $|P_t(i\eta, j\eta) - P_t(0, j\eta)| \le \frac{9}{16} |i| \eta$. Using $\sum_{i=-1}^2 |w_i^{\text{cent}}(0)|\,|i| = \frac{1}{3} + 0 + 1 + \frac{2}{6} = \frac{5}{3}$ and $\sum_{j=-1}^2 |w_j^{\text{cent}}(0)| = 2$,
   $$
   |J_{1/5}^{\text{cent}} P_t(0, 0)| \le \frac{1}{\eta^2} \cdot \frac{5}{3} \cdot 2 \cdot \frac{9}{16}\eta = \frac{15}{8 \eta} = \frac{75}{8}.
   $$
2. **Pure fourth derivatives on $[-\frac{1}{5}, \frac{2}{5}]^2$:**
   - *Horizontal:* For $x \in [-\frac{1}{5}, \frac{2}{5}]$, $x \pm \frac{3}{5} \in [-\frac{4}{5}, 1]$, so
     $$
     B_{3/5}^X(P_t; x, y) \le \frac{9}{16}\left(1 + \frac{4}{5} + 2 \cdot \frac{2}{5}\right) = \frac{117}{80} < \frac{8}{5}.
     $$
   - *Vertical:* Write $P_t(x, y) = [P_t(x, y) - P_t(0, y)] + P_t(0, y)$. For $x \in [-\frac{1}{5}, \frac{2}{5}]$, the first term has magnitude $\le \frac{9}{16} \cdot \frac{2}{5} = \frac{9}{40}$, contributing at most $4 \cdot \frac{9}{40} = \frac{9}{10}$ to $B_{3/5}^Y$. Because $P_t(0, y) = H(r, t + w_1 y) - H(r, t)$ is nonincreasing in $y$ with slope in $[-1, 0]$, we have $P_t(0, y + \frac{3}{5}) - P_t(0, y) \le 0$ and $P_t(0, y - \frac{3}{5}) - P_t(0, y) \le \frac{3}{5}$, so
     $$
     B_{3/5}^Y(P_t; x, y) \le \frac{9}{10} + \frac{3}{5} = \frac{3}{2} < \frac{8}{5}.
     $$
   Since $e^{4/5} < \frac{9}{4}$ (exact Taylor-series bound certified in `verify_certificate.py`), Theorem 1A gives
   $$
   M \le \frac{98}{5}\left(\frac{9}{4} - 1\right)\left(\frac{5}{3}\right)^4 = \frac{30625}{162}.
   $$
3. **Conclusion:** By Theorem 1B(3),
   $$
   |(P_t)_{XY}(0, 0)| \le \frac{75}{8} + \frac{24327}{10240} \cdot \frac{30625}{162} \cdot \frac{1}{25} = \frac{335945}{12288}.
   $$
   Multiplying by $(h_1 w_1)^{-1} = 16 E^2 / (t \ell)$ yields $|g_{rt}(r, t) + V'(r)| \le \frac{335945}{768}\,\frac{E^2}{t \ell} < 440\,\frac{E^2}{t \ell}$. $\square$

---

### Theorem 3B (Quantitative Three-Time Borderline Theorem — Replacing #6817's Compactness Proof)

Let $p := \frac{\alpha}{1 + 2\alpha} \in (0, \frac{1}{3}]$, $w := t^{1-p}$, and $\ell := t^{2p-1}$. Assume at the critical borderline that $E \le C_E\, t^p$ for a constant $C_E \ge 1$, that $t \ge 4$ satisfies $t^p \ge 8$ and $\ell \le r_0$, and that the three-time second difference
$$
\Delta_w(t) := g(r, t + w) + g(r, t - w) - 2 g(r, t) \ge 0
$$
satisfies $0 < 2\big(e^{\Delta_w(t)/2} - 1\big) \le e^{-24 C_E}$. Set $K_X := C_E + \frac{5}{4} A$ and $B_K := \frac{21}{5} + \frac{14}{5} K_X$. Then:
$$
|-g_{rt}(r, t) - V'(r)| \le \frac{\Phi(K_X)}{\min\!\left(\frac{1}{8}\, t^p,\; \frac{1}{24 C_E} \log\!\frac{1}{2(e^{\Delta_w(t)/2} - 1)}\right)},
$$
where
$$
\Phi(K_X) := \frac{50}{3}\, K_X + \frac{44149}{3072}\,\big(e^{B_K/2} - 1\big).
$$
In particular, whenever $\Delta_w(t) \to 0^+$ as $t \to \infty$, we obtain the explicit quantitative convergence rate $O\big(1 / \min(\log(1/\Delta_w(t)),\, t^p)\big)$, replacing the non-quantitative subsequential compactness proof of [#6817, Part V, Eq. (14)].

#### Proof of Theorem 3B

Set $h := t^{p-1}$ and $w := t^{1-p}$, so $h w = 1$ and $h / \ell = t^{-p}$. Define $P_t(X, Y) := A_{t + w Y}(h X) - H(r, t)$ for $|X| \le 1$ and $|Y| \le R_{\max} := \frac{t}{4w} = \frac{1}{4} t^p$. Then $t + w Y \in [3t/4, 5t/4]$, $|h X| \le \ell$, and $(P_t)_{XY}(0, 0) = g_{rt}(r, t) + V'(r)$.

**Step 1 (Global linear bound on $P_t(0, Y)$ and horizontal increment).**  
Since $H(r, \cdot)$ has slope in $[-4E/t, 0]$ on $[3t/4, 5t/4]$,
$$
|P_t(0, Y)| = |H(r, t + w Y) - H(r, t)| \le \frac{4 E}{t}\, w |Y| = \frac{4 E}{t^p} |Y| \le 4 C_E |Y| \qquad (|Y| \le R_{\max}).
$$
For the horizontal increment, $A_u(\pm\ell) - A_u(0) \le E + \frac{5}{4} t A \ell^{1+\alpha} \le (C_E + \frac{5}{4} A) t^p = K_X t^p$ (since $t \ell^{1+\alpha} = t^{1 + (2p-1)(1+\alpha)} = t^p$). By convexity in $z$,
$$
|P_t(X, Y) - P_t(0, Y)| \le K_X t^p \cdot \frac{h |X|}{\ell} = K_X |X| \qquad (|X| \le 1,\; |Y| \le R_{\max}).
$$

**Step 2 (Two-scale tail splitting on the tilted vertical MGF).**  
Set $m_0 := \frac{P_t(0, 1) - P_t(0, -1)}{2}$ and $\tilde{P}_t(X, Y) := P_t(X, Y) - m_0 Y$. Then $|m_0| \le 4 C_E$, so $|\tilde{P}_t(0, Y)| \le 8 C_E |Y|$ for all $|Y| \le R_{\max}$.  
Write $\tilde{P}_t(0, Y) = \log \mathbb{E}[e^{Y U}]$, where $U$ is the tilted vertical random variable shifted by $m_0$. With $\delta := \Delta_w(t)$, we have $\mathbb{E}[e^U] = \mathbb{E}[e^{-U}] = e^{\delta/2}$, hence $\mathbb{E}[\cosh U - 1] = e^{\delta/2} - 1$.

Define
$$
M := \min\!\left(\frac{1}{8}\, t^p,\; \frac{1}{24 C_E} \log\!\frac{1}{2(e^{\delta/2} - 1)}\right).
$$
By our hypotheses ($t^p \ge 8$ and $2(e^{\delta/2} - 1) \le e^{-24 C_E}$), we have $1 \le M \le \frac{1}{2} R_{\max}$. For $s \in \{-1, +1\}$ and $\varepsilon := \frac{1}{4M}$, split the expectation at $|U| = \varepsilon$ and apply Cauchy–Schwarz to the tail:
$$
\mathbb{E}[e^{s M U}] = \mathbb{E}[e^{s M U}\mathbf{1}_{|U|\le\varepsilon}] + \mathbb{E}[e^{s M U}\mathbf{1}_{|U|>\varepsilon}] \le e^{M\varepsilon} + \mathbb{P}(|U| > \varepsilon)^{1/2}\big(\mathbb{E}[e^{2 s M U}]\big)^{1/2}.
$$
Since $\frac{1}{2} u^2 \le \cosh u - 1$, Markov's inequality gives $\mathbb{P}(|U| > \varepsilon) \le \frac{2(e^{\delta/2}-1)}{\varepsilon^2}$. Since $2M \le R_{\max}$, $\mathbb{E}[e^{2 s M U}] = e^{\tilde{P}_t(0, 2 s M)} \le e^{16 C_E M}$. Using $4M \le e^{4M} \le e^{4 C_E M}$ (as $C_E \ge 1$) and $2(e^{\delta/2}-1) \le e^{-24 C_E M}$,
$$
\mathbb{E}[e^{s M U}] \le e^{1/4} + 4M \sqrt{2(e^{\delta/2}-1)}\, e^{8 C_E M} \le e^{1/4} + \sqrt{2(e^{\delta/2}-1)}\, e^{12 C_E M} \le e^{1/4} + 1 < 3 < e^{11/10}.
$$
By convexity of $\tilde{P}_t(0, \cdot)$, $\tilde{P}_t(0, Y) \le \frac{11}{10}$ for all $|Y| \le M$. For the lower bound, Jensen's inequality gives $\tilde{P}_t(0, Y) \ge Y \mathbb{E}[U]$, where
$$
|\mathbb{E}[U]| \le (\mathbb{E}[U^2])^{1/2} \le \sqrt{2(e^{\delta/2} - 1)} \le e^{-12 C_E M} \le \frac{1}{M},
$$
so $\tilde{P}_t(0, Y) \ge -1$ for all $|Y| \le M$.

**Step 3 (Rescaling and centered-stencil regularity).**  
Set $Q(X, \tilde{Y}) := \tilde{P}_t(X, M \tilde{Y})$ on $[-1, 1]^2$. Then $Q$ has separate positive exponential spectra, $Q_{X\tilde{Y}}(0, 0) = M (g_{rt}(r, t) + V'(r))$, $|Q(X, \tilde{Y}) - Q(0, \tilde{Y})| \le K_X |X|$, and $-1 \le Q(0, \tilde{Y}) \le \frac{11}{10}$ on $[-1, 1]^2$. Applying Theorem 1B(3) with $\eta = \frac{1}{5}$ and $d = \frac{3}{5}$:
- $|J_{1/5}^{\text{cent}} Q(0, 0)| \le \frac{1}{\eta^2} \cdot \frac{5}{3} \cdot 2 \cdot K_X \eta = \frac{50}{3} K_X$.
- On $[-\frac{1}{5}, \frac{2}{5}]^2$, $B_{3/5}^X(Q) \le K_X(1 + \frac{4}{5} + \frac{4}{5}) = \frac{13}{5} K_X$ and $B_{3/5}^{\tilde{Y}}(Q) \le 2\big(\frac{11}{10} - (-1)\big) + 4 \cdot \frac{2}{5} K_X = \frac{21}{5} + \frac{8}{5} K_X \le B_K := \frac{21}{5} + \frac{14}{5} K_X$.
- By Theorem 1A, $M_Q \le \frac{98}{5}(e^{B_K/2} - 1)(\frac{5}{3})^4 = \frac{12250}{81}(e^{B_K/2} - 1)$, so the interpolation remainder is $\frac{24327}{10240} \cdot \frac{12250}{81} \cdot \frac{1}{25} (e^{B_K/2} - 1) = \frac{44149}{3072}(e^{B_K/2} - 1)$.

Hence $|Q_{X\tilde{Y}}(0, 0)| \le \Phi(K_X)$, and dividing by $M$ completes the proof. $\square$

---

### Theorem 3C (Explicit Lower-Bound Witness for the Three-Time Test)

For every $\mu \in (0, 1]$, the two-exponential function $Z_\mu(X, Y) := 1 + e^{X + \mu Y}$ ($P_\mu = \log Z_\mu$) has separate (in fact joint) positive exponential spectra, satisfies $|P_\mu(X, Y) - P_\mu(0, Y)| \le |X|$ for all $(X, Y) \in \mathbb{R}^2$, has vertical second difference
$$
\delta(\mu) := P_\mu(0, 1) + P_\mu(0, -1) - 2 P_\mu(0, 0) = 2\log\cosh(\mu/2) \in \left(0,\, \frac{\mu^2}{4}\right],
$$
and mixed derivative
$$
(P_\mu)_{XY}(0, 0) = \frac{\mu}{4} \ge \frac{1}{2}\sqrt{\delta(\mu)}.
$$
Therefore, within the separate-positive-spectra class, no quantitative rate faster than $\Omega(\sqrt{\Delta_w(t)})$ is possible for the three-time borderline test. (Closing the gap between our certified $O(1/\log(1/\Delta_w(t)))$ upper bound and this $\Omega(\sqrt{\Delta_w(t)})$ lower bound remains an open question.)

*Proof.* Since $0 \le \partial_X P_\mu(X, Y) = \frac{e^{X + \mu Y}}{1 + e^{X + \mu Y}} \le 1$, $|P_\mu(X, Y) - P_\mu(0, Y)| \le |X|$. At $X = 0$, $Z_\mu(0, 1) Z_\mu(0, -1) / Z_\mu(0, 0)^2 = \frac{(1 + e^\mu)(1 + e^{-\mu})}{4} = \cosh^2(\mu/2)$. For all $u \ge 0$, $\log\cosh u \le \frac{1}{2} u^2$ (since $(\log\cosh u)' = \tanh u \le u$), so $\delta(\mu) = 2\log\cosh(\mu/2) \le \frac{\mu^2}{4}$, whence $\frac{\mu}{4} \ge \frac{1}{2}\sqrt{\delta(\mu)}$. Direct differentiation gives $(P_\mu)_{XY}(0, 0) = \mu \frac{e^0}{(1+e^0)^2} = \frac{\mu}{4}$. $\square$

---

## 5. Relation to Prior Work and Remaining Open Problem

- **Compared to Yu [#4733]:** Theorem 1A cuts the fourth-cumulant prefactor from $768$ to $\frac{98}{5} = 19.6$ ($39.18\times$ smaller) and achieves exact linear vanishing as $B_d \to 0^+$. Theorem 1B cuts the 16-rectangle Creutz interpolation constant from $300 M h^2$ to $\frac{4505}{216} M h^2 \approx 20.86 M h^2$ ($14.38\times$ sharper) on the same forward stencil and to $\frac{24327}{10240} M h^2 \approx 2.38 M h^2$ ($126.28\times$ sharper) on the centered stencil, yielding a combined $> 4,940\times$ sharper end-to-end enclosure on interior rectangles.
- **Compared to Titov [#6817]:** Theorem 2 extends Corollary 2's zero-force criterion beyond $\liminf a b > 0$ to arbitrary exponentially decaying loop families whose non-affine log-remainder vanishes. Theorem 3A replaces the unspecified constant $C$ in [#6817, Eq. (13)] by the certified constant $440$ (exact $\frac{335945}{768}$). Theorem 3B replaces the non-quantitative compactness proof of [#6817, Eq. (14)] by an explicit quantitative convergence rate $O\big(1/\min(\log(1/\Delta_w(t)),\, t^p)\big)$, complemented by Theorem 3C's $\Omega(\sqrt{\Delta_w(t)})$ lower-bound witness.
- **Compared to Kim [#6377]:** Kim's fixed-spacing Polyakov-pair Coulomb force uses spatial-transfer concavity (invariant under $m/b$ rescaling) rather than log-MGF fourth cumulants, clarifying why log-MGF bounds apply directly to bounded-oscillation continuum-normalized rectangles (Theorems 1–3) while fixed-coupling large-$m/b$ lattice ratios rely on concavity.
- **What remains open in YM-E4:** Constructing a non-perturbative 4D $SU(3)$ Wilson scaling trajectory $(a, L, b(a))$ with $a b(a) \to 0$ on which the renormalized loop ratios converge with a non-vanishing non-affine remainder and positive asymptotic static force $\liminf_{R\to\infty} F(R) > 0$.
