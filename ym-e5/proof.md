# PC-141 Block YM-E5: Sharp Bessel-Shell Effective-Mass Bounds, Noise-Tolerant Short-Time Probes, Free-Scalar Ratio Confinement, and a Quantitative Transfer-Route Bridge

**Block:** PC-141 · Track E · `YM-E5` (*Full physical continuum gap for $SU(2)$ in 4D*)  
**Predecessors:** Accepted partial results [#5218](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218) (G. I. Rubtsov, Dec 22, 2026) and [#6396](https://github.com/OpenRSI-Foundation/physics-commons/issues/6396) (D. Titov, Dec 24, 2026), together with certified Layer E blocks `YM-E2` (#7266), `YM-E8`, `YM-E9` (#7253), and `YM-E10`.  
**Verification:** Pure Python 3 standard library exact-rational certificate `verify_certificate.py` (`fractions.Fraction` only, zero floating-point operations, rejects `python3 -O`, 7/7 negative controls; `ALL_CHECKS_PASSED` in `0.1667s`).

---

## Scope and Honest Open-Problem Boundary

This work establishes **conditional partial results** for `YM-E5` across both routes named in the `YM-E5` block statement:
1. **Direct continuum stress-tensor route** (Theorems 1–3): assumes the 4D bosonic Wightman / Osterwalder–Schrader hypotheses of `#5218` (unique translation-invariant vacuum, symmetric conserved stress tensor, compact Euclidean translation Ward identity, positive spin-two spectral measure $\theta_2$ with edge $D_* = \inf\operatorname{supp}\theta_2 \in [m, 2m]$) and the positive-measure Laplace representation of `#6396`.
2. **Transfer route** (Theorem 4): assumes a scaling sequence $a_k \downarrow 0$ supplying physical-unit transfer-gap, replica-trace (`YM-E8`), and common-phase pairing (`YM-E9`) inputs on a dense subspace $D \subset \Omega^\perp$.

**What remains open:** Neither an unconditional construction of the physically identified 4D $SU(2)$ continuum phase (`YM-D15`) nor an unconditional proof that $D_* > 0$ or $m > 0$ in 4D $SU(2)$ Yang–Mills is claimed or proved here.

---

## 1. Theorem 1: Exact Bessel-Shell Representation, Riccati Barriers, and Unimprovable Finite-Time Upper Certificates (Sharpening `#5218` Corollary 12 & Eq. (35))

### 1.1 Setting
Under the hypotheses of `#5218` (§1 and §9.6), for Euclidean separation $u = t + 2 > 0$ at zero spatial displacement, the two-component stress observable
$$
Y(u) := 15 G_{12,12}(u) - G_{00,00}(u), qquad G_{ab,ab}(u) := \langle T_{ab}(u, \mathbf{0}) T_{ab}(0) \rangle_{\mathrm{conn}},
$$
cancels all spin-$0$ and null weight and admits the positive-measure representation (`#5218` Eq. (34)):
$$
Y(u) = \int_{(0,\infty)} \int_{\mathbb{R}^3} e^{M - u E} \frac{15 M^4 / 2 + 5 M^2 |k|^2}{2 E} \, d^3k \, d\theta_2(M), \qquad E = \sqrt{M^2 + |k|^2}, \tag{1.1}
$$
where $\theta_2$ is a nonzero positive Radon measure on $(0,\infty)$ with edge $D_* := \inf\operatorname{supp}\theta_2$ satisfying $m \le D_* \le 2m$ (where $m := \inf\sigma(H|_{\Omega^\perp})$).

In `#5218` Eq. (35), Rubtsov defines the corrected effective mass for $h > 0$:
$$
L_h(u) := -\frac{1}{h}\log\frac{Y(u+h)}{Y(u)} - \frac{3}{2h}\log\frac{u+h}{u},
$$
and proves $m \le D_* \le L_h(u)$ with $L_h(u) \downarrow D_*$ as $u \to \infty$.

### 1.2 Statement of Theorem 1
Let $g(x) := \frac{K_1(x)}{x} + \frac{2 K_2(x)}{x^2}$ for $x > 0$, where $K_\nu$ is the modified Bessel function of the second kind, and define the shell logarithmic derivative $\Psi(x) := -x g'(x)/g(x)$ and Bessel ratio $q(x) := K_1(x)/K_0(x)$.

1. **(Exact Bessel-shell identity.)** For every $u > 0$,
   $$
   Y(u) = 15\pi \int_{(0,\infty)} M^6 g(Mu) \, e^M d\theta_2(M). \tag{1.2}
   $$
2. **(Exact rational Riccati barriers and strict monotonicity of $\Psi$.)** For every $x > 0$,
   $$
   v(x) := 1 + \frac{1}{2(x+1)} < q(x) < w(x) := 1 + \frac{1}{2x} - \frac{1}{8x(x+1)} < w_0(x) := 1 + \frac{1}{2x}. \tag{1.3}
   $$
   Consequently $q'(x) < 0$ for all $x > 0$, and
   $$
   \Psi(x) = 4 + \frac{x^2}{2 + (x + 4/x) q(x)} \tag{1.4}
   $$
   is **strictly increasing** on $(0,\infty)$ with $\lim_{x \to 0^+} \Psi(x) = 4$, $\Psi(x) = x + \frac{3}{2} + \frac{19}{8x} + O(x^{-2})$ as $x \to \infty$, and satisfies the exact rational lower bound
   $$
   \Psi(x) > \Psi_{w_0}(x) := 4 + \frac{2x^4}{2x^3 + 5x^2 + 8x + 4} > \Psi_{\mathrm{elem}}(x) := x + \frac{3}{2} + \frac{10}{4 + 5x} \qquad \forall x > 0. \tag{1.5}
   $$
3. **(Unimprovable finite-time upper certificates and positivity falsification test.)** For every $u > 0$ and $h > 0$:
   - *(a) Universal positivity test:* $u^4 Y(u)$ is strictly decreasing on $(0,\infty)$; in particular,
     $$
     \frac{Y(u+h)}{Y(u)} < \left(\frac{u}{u+h}\right)^4. \tag{1.6}
     $$
   - *(b) Exact Bessel-shell upper bound:* For fixed $u, h > 0$, the map $D \mapsto g(D(u+h))/g(Du)$ is strictly decreasing from $(u/(u+h))^4$ (at $D \to 0^+$) to $0$ (at $D \to \infty$). Its unique solution $D_{\mathrm{Bes}}(u,h) > 0$ to
     $$
     \frac{g\bigl(D(u+h)\bigr)}{g(Du)} = \frac{Y(u+h)}{Y(u)} \tag{1.7}
     $$
     satisfies $m \le D_* \le D_{\mathrm{Bes}}(u,h) < L_h(u)$ for every $u, h > 0$, with **exact equality** $D_{\mathrm{Bes}}(u,h) = D_*$ on every single-shell spin-two theory at every finite $(u, h)$.
   - *(c) Closed-form elementary improved effective mass:* The unique solution $D_{\mathrm{elem}}(u,h) > 0$ to
     $$
     D h + 4\log\frac{u+h}{u} - \frac{5}{2}\log\frac{4 + 5 D(u+h)}{4 + 5 D u} = -\log\frac{Y(u+h)}{Y(u)} \tag{1.8}
     $$
     satisfies $m \le D_* \le D_{\mathrm{Bes}}(u,h) < D_{\mathrm{elem}}(u,h) < L_h(u)$ for every $u, h > 0$.

### 1.3 Proof of Theorem 1
**Part 1 (Exact Bessel-shell identity).** In spherical coordinates $d^3k = 4\pi |k|^2 d|k|$, substitute $|k| = M\sinh\eta$, $E = M\cosh\eta$, $d|k| = E\,d\eta$, and $x = Mu > 0$:
$$
\int_{\mathbb{R}^3} e^{-uE} \frac{d^3k}{2E} = 2\pi M^2 \int_0^\infty e^{-x\cosh\eta}\sinh^2\eta\,d\eta.
$$
Integrating by parts with $u_1 = \sinh\eta$, $dv_1 = e^{-x\cosh\eta}\sinh\eta\,d\eta$ gives $\frac{1}{x}\int_0^\infty e^{-x\cosh\eta}\cosh\eta\,d\eta = \frac{K_1(x)}{x}$, so $\frac{15}{2} M^4 \int e^{-uE}\frac{d^3k}{2E} = 15\pi M^6 \frac{K_1(Mu)}{Mu}$.
Similarly,
$$
\int_{\mathbb{R}^3} e^{-uE} \frac{|k|^2\,d^3k}{2E} = 2\pi M^4 \int_0^\infty e^{-x\cosh\eta}\sinh^4\eta\,d\eta = 2\pi M^4 \cdot \frac{3}{x} \int_0^\infty e^{-x\cosh\eta}\sinh^2\eta\cosh\eta\,d\eta.
$$
Using $\sinh^2\eta\cosh\eta = \frac{1}{4}(\cosh 3\eta - \cosh\eta)$ and the Bessel recurrence $K_3(x) - K_1(x) = \frac{4}{x}K_2(x)$, the last integral equals $\frac{K_3(x) - K_1(x)}{4} = \frac{K_2(x)}{x}$. Hence $5 M^2 \int e^{-uE}\frac{|k|^2\,d^3k}{2E} = 30\pi M^6 \frac{K_2(Mu)}{(Mu)^2}$. Adding both terms yields (1.2).

**Part 2 (Riccati barriers and monotonicity of $\Psi$).** From $K_0'(x) = -K_1(x)$ and $K_1'(x) = -K_0(x) - \frac{1}{x}K_1(x)$, the ratio $q(x) = K_1(x)/K_0(x)$ satisfies the Riccati ODE
$$
q'(x) = q(x)^2 - \frac{1}{x} q(x) - 1, \qquad q(x) > 1, \qquad \lim_{x\to\infty} q(x) = 1. \tag{1.9}
$$
Direct polynomial expansion (certified over $\mathbb{Q}[x]$ in `verify_certificate.py`) gives three exact identities for all $x > 0$:
$$
\bigl(w_0(x)^2 - \tfrac{1}{x}w_0(x) - 1\bigr) - w_0'(x) = \frac{1}{4x^2} > 0,
$$
$$
\bigl(w(x)^2 - \tfrac{1}{x}w(x) - 1\bigr) - w'(x) = \frac{9}{64x^2(x+1)^2} > 0,
$$
$$
v'(x) - \bigl(v(x)^2 - \tfrac{1}{x}v(x) - 1\bigr) = \frac{6 + 3x}{4x(x+1)^2} > 0.
$$
*Barrier comparison:* Suppose $q(x_0) \ge w(x_0)$ for some $x_0 > 0$. At any point $x > 0$ where $q(x) = w(x)$, we have $(q - w)'(x) = (w^2 - w/x - 1) - w'(x) > 0$. Hence $q - w$ cannot cross from $\ge 0$ to $\le 0$ as $x$ increases, so $q(x) > w(x)$ for all $x > x_0$. Set $x_2 := \max(x_0, 1)$. For all $x \ge x_2$, $q(x) + w(x) - \frac{1}{x} > 2 w(x) - \frac{1}{x} = 2 - \frac{1}{4x(x+1)} \ge \frac{15}{8} > 0$, whence
$$
(q - w)'(x) = (q - w)(q + w - \tfrac{1}{x}) + \bigl[(w^2 - \tfrac{1}{x}w - 1) - w'\bigr] > 0 \qquad \forall x \ge x_2.
$$
Thus $q(x) - w(x) \ge q(x_2) - w(x_2) > 0$ for all $x \ge x_2$, contradicting $\lim_{x\to\infty}(q(x) - w(x)) = 0$. Hence $q(x) < w(x)$ for all $x > 0$. The same two-step argument gives $q(x) > v(x)$ (using $q(x) + v(x) - 1/x > 2 - 1 = 1 > 0$ on $[\max(x_0, 1), \infty)$), and $w(x) < w_0(x)$ is immediate.

Since $w_0(x) = 1 + \frac{1}{2x} < \frac{1}{2x} + \sqrt{1 + \frac{1}{4x^2}} =: u_+(x)$ (the positive root of $u^2 - u/x - 1 = 0$), we have $q(x) \in (1, u_+(x))$, hence $q'(x) = q(x)^2 - \frac{1}{x}q(x) - 1 < 0$ for all $x > 0$.

Now differentiate $g(x) = x^{-1}K_1(x) + 2 x^{-2}K_2(x)$ using $(x^{-\nu}K_\nu(x))' = -x^{-\nu}K_{\nu+1}(x)$:
$$
-g'(x) = \frac{K_2(x)}{x} + \frac{2 K_3(x)}{x^2}.
$$
Substitute $K_3(x) = K_1(x) + \frac{4}{x}K_2(x)$ and $K_2(x) = K_0(x) + \frac{2}{x}K_1(x)$:
$$
\Psi(x) = \frac{x^2 K_2(x) + 2x K_3(x)}{x K_1(x) + 2 K_2(x)} = 4 + \frac{x^2 K_0(x)}{x K_1(x) + 2 K_2(x)} = 4 + \frac{x^2}{2 + (x + 4/x) q(x)}.
$$
Write $D(x) := \frac{2}{x^2} + (\frac{1}{x} + \frac{4}{x^3}) q(x)$, so $\Psi(x) = 4 + 1/D(x)$. Since $q(x) > 0$ and $q'(x) < 0$, $D(x)$ is a sum of products of positive strictly decreasing functions, hence $D'(x) < 0$ and $\Psi'(x) > 0$ for all $x > 0$. As $x \to 0^+$, $q(x) \sim (x\log(2/x))^{-1} \to \infty$, so $D(x) \to \infty$ and $\Psi(x) \to 4$. Substituting $q(x) < w_0(x) = \frac{2x+1}{2x}$ into (1.4) gives $\Psi(x) > \Psi_{w_0}(x) = 4 + \frac{2x^4}{2x^3 + 5x^2 + 8x + 4}$, and direct polynomial expansion (certified in `verify_certificate.py`) yields
$$
\bigl(\Psi_{w_0}(x) - \Psi_{\mathrm{elem}}(x)\bigr) \cdot 2(4 + 5x)(2x^3 + 5x^2 + 8x + 4) = 68x + 96x^2 + 5x^3 > 0 \qquad \forall x > 0,
$$
proving (1.5).

**Part 3 (Finite-time certificates).** For every $M > 0$ and $u, h > 0$:
$$
-\log\frac{g(M(u+h))}{g(Mu)} = \int_{Mu}^{M(u+h)} \frac{\Psi(x)}{x}\,dx. \tag{1.10}
$$
Since $\Psi(x) > 4$ for all $x > 0$, the integral exceeds $4\log\frac{u+h}{u}$, so $g(M(u+h))/g(Mu) < (u/(u+h))^4$ for every $M > 0$; integrating against $M^6 e^M d\theta_2(M)$ gives (1.6).
Differentiating (1.10) with respect to $M$ gives $\frac{d}{dM}\bigl(-\log\frac{g(M(u+h))}{g(Mu)}\bigr) = \frac{\Psi(M(u+h)) - \Psi(Mu)}{M} > 0$ by strict monotonicity of $\Psi$. Hence $M \mapsto g(M(u+h))/g(Mu)$ is strictly decreasing, so for every $M \ge D_*$:
$$
g\bigl(M(u+h)\bigr) \le \frac{g(D_*(u+h))}{g(D_* u)} g(Mu).
$$
Integrating against $15\pi M^6 e^M d\theta_2(M)$ gives $Y(u+h)/Y(u) \le g(D_*(u+h))/g(D_* u)$, proving $D_* \le D_{\mathrm{Bes}}(u,h)$ (with exact equality when $\theta_2$ is a single atom at $D_*$).
Finally, integrating (1.5) via $\frac{\Psi_{\mathrm{elem}}(x)}{x} = 1 + \frac{4}{x} - \frac{25}{2(4+5x)}$ gives
$$
F_{\mathrm{elem}}(D) := D h + 4\log\frac{u+h}{u} - \frac{5}{2}\log\frac{4 + 5 D(u+h)}{4 + 5 D u} < \int_{Du}^{D(u+h)} \frac{\Psi(x)}{x}\,dx = -\log\frac{g(D(u+h))}{g(Du)}.
$$
Since $F_{\mathrm{elem}}'(D) = h + \frac{50 h}{(4+5Du)(4+5D(u+h))} > 0$ and $\frac{4+5D(u+h)}{4+5Du} < \frac{u+h}{u}$, we have
$$
D h + \frac{3}{2}\log\frac{u+h}{u} < F_{\mathrm{elem}}(D) < -\log\frac{g(D(u+h))}{g(Du)} \qquad \forall D > 0,
$$
which implies $D_* \le D_{\mathrm{Bes}}(u,h) < D_{\mathrm{elem}}(u,h) < L_h(u)$. $\square$

---

## 2. Theorem 2: Exact Noise-Tolerant Chebyshev Probe, Efficiency Deficit, and Explicit Rational $a$-Aware Blaschke Probe (Sharpening `#6396` Parts 2 & 3)

### 2.1 Setting
Let $F(s) = \int_{[D,\infty)} e^{-sE}\,d\lambda(E)$ be a nonzero positive Laplace law finite on $[a, b]$ ($0 < a < b$), with $h := (b-a)/2$, $k := a/b \in (0,1)$, and tilted probability measure $d\mu_a(E) := e^{-aE} d\lambda(E) / F(a)$. In `#6396` Part 2, Titov defines
$$
R_n(x) := T_n(2x - 1)^2 = \sum_{j=0}^{2n} b_{nj} x^j, \qquad Q_n(d) := \sum_{j=0}^{2n} b_{nj} e^{dhj/n} F(a + hj/n),
$$
proving $\mu_a([0, d-\eta]) \le 4\frac{Q_n(d)}{F(a)} e^{-4\sqrt{nh\eta}}$ for exact data (`#6396` Part 2 Eq. (3)), and in Part 3 proves the optimal asymptotic precision exponent $\lim_{A\to\infty} \frac{-\log\Phi(A)}{\sqrt{\log A}} = 2\sqrt{\frac{bD}{\mathcal{K}(a/b)}}$.

### 2.2 Statement of Theorem 2
1. **(Exact TV identity and finite-$n$ noise-tolerant certificate.)** For every $n \ge 1$ and $0 \le j \le 2n$, $(-1)^j b_{nj} > 0$. Consequently, for every $d > 0$, the exact total variation of $Q_n(d)$ and of its $u(0)=1$-normalized version $u_{\mathrm{Cheb},n}(E) := e^{-aE} R_n(e^{h(d-E)/n}) / R_n(e^{hd/n})$ are
   $$
   A_n(d) := \sum_{j=0}^{2n} |b_{nj}| e^{dhj/n} = T_n\bigl(2 e^{dh/n} + 1\bigr)^2, \qquad \widetilde{A}_n(d) = \left(\frac{T_n(2e^{dh/n} + 1)}{T_n(2e^{dh/n} - 1)}\right)^2. \tag{2.1}
   $$
   If noisy measurements satisfy $|\widehat{F}(a + hj/n) - F(a + hj/n)| \le \delta F(a)$ for $0 \le j \le 2n$, then for every $0 < \eta \le d$:
   $$
   \mu_a\bigl([0, d - \eta]\bigr) \le \frac{\widehat{Q}_n(d)/F(a) + \delta\, T_n(2e^{dh/n} + 1)^2}{T_n(2e^{h\eta/n} - 1)^2}, \tag{2.2}
   $$
   where the denominator $T_n(2e^{h\eta/n} - 1)^2$ is strictly larger than `#6396` Eq. (3)'s $\frac{1}{4} e^{4\sqrt{nh\eta}}$ for every $n \ge 1, h\eta > 0$.
2. **(Exact efficiency ratio of `#6396`'s Chebyshev probe.)** As $n \to \infty$, the normalized Chebyshev probe achieves
   $$
   \lim_{n\to\infty} \frac{-\log\sup_{E \ge D} u_{\mathrm{Cheb},n}(E)}{\sqrt{\log \widetilde{A}_n(D)}} = \frac{2\sqrt{h D}}{\sqrt{\log(1 + \sqrt{2})}}, \tag{2.3}
   $$
   whose exact ratio to `#6396` Part 3's optimal elliptic-integral exponent $2\sqrt{bD/\mathcal{K}(k)}$ is
   $$
   \mathcal{R}_{\mathrm{Cheb}}(k) := \sqrt{\frac{(1 - k)\mathcal{K}(k)}{2\log(1 + \sqrt{2})}}, \qquad k = \frac{a}{b} \in (0, 1). \tag{2.4}
   $$
   In particular, $\mathcal{R}_{\mathrm{Cheb}}(0^+) = \sqrt{\frac{\pi}{4\log(1+\sqrt{2})}} \in (0.9440, 0.9441)$, while $\mathcal{R}_{\mathrm{Cheb}}(k) \to 0$ polynomially ($O(\sqrt{(1-k)\log(1/(1-k))})$) as $k \to 1^-$ (certified $< 0.360$ at $k = 9/10$).
3. **(Explicit pure-rational $a$-aware Blaschke probe and certified AGM bounds.)** For any $n$ distinct rational half-times $a/2 \le v_1 < \cdots < v_n \le b/2$, define the pure-rational residues
   $$
   \tilde{c}_i := \prod_{j \neq i} \frac{v_i + v_j}{v_i - v_j} \cdot \begin{cases} \dfrac{2 v_i}{v_i + v_n} & (i < n), \\ 1 & (i = n), \end{cases} \qquad \tilde{f}_n(x) := \sum_{i=1}^n \tilde{c}_i e^{-v_i x}. \tag{2.5}
   $$
   Then $\|\tilde{f}_n\|_{L^2(0,\infty)}^2 = \frac{1}{2 v_n}$ identically, $\sup_{x \ge 0} \tilde{f}_n(x)^2 \le 2 \|\tilde{f}_n\|_2 \|\tilde{f}_n'\|_2$ (with both $L^2$ norms exact rational numbers), and $u_n(E) := (\tilde{f}_n(E - d)/\tilde{f}_n(-d))^2$ is an admissible nonnegative probe supported on $[a, b]$ with $u_n(0) = 1$ and exact TV cost $A_{\mathrm{Bl}} = (\sum_i |\tilde{c}_i| e^{v_i d} / |\tilde{f}_n(-d)|)^2$. On narrow windows, $u_n$ strictly outperforms `#6396`'s Chebyshev probe at finite $n$ (certified in exact rationals at $[a,b] = [3,4], d=1, n=4$: $\mathrm{eff}_{\mathrm{Bl}} \ge 2.5896 > 2.4323 \ge \mathrm{eff}_{\mathrm{Cheb}}$ using the zero-grid Sobolev bound alone).

### 2.3 Proof of Theorem 2
**Part 1.** The polynomial $P_n(x) = T_n(2x - 1)$ has leading coefficient $2^{2n-1} > 0$ and $n$ distinct simple roots $x_k = \frac{1}{2}(1 + \cos\frac{(2k-1)\pi}{2n}) \in (0, 1)$. Thus $P_n(-x) = (-1)^n 2^{2n-1}\prod_{k=1}^n (x + x_k)$ has strictly positive coefficients times $(-1)^n$, so $P_n(x) = \sum_{m=0}^n a_{nm} x^m$ satisfies $(-1)^{n-m} a_{nm} > 0$. Squaring gives $b_{nj} = \sum_{m+m'=j} a_{nm} a_{nm'}$, so $(-1)^j b_{nj} = \sum_{m+m'=j} ((-1)^{n-m}a_{nm})((-1)^{n-m'}a_{nm'}) > 0$. For any $y > 0$,
$$
\sum_{j=0}^{2n} |b_{nj}| y^j = \sum_{j=0}^{2n} (-1)^j b_{nj} y^j = R_n(-y) = T_n(-2y - 1)^2 = T_n(2y + 1)^2.
$$
Setting $y = e^{dh/n}$ gives (2.1). Under $|\widehat{F}(t_j) - F(t_j)| \le \delta F(a)$, triangle inequality yields $Q_n(d) \le \widehat{Q}_n(d) + \delta F(a) A_n(d)$. Since $R_n(e^{h(d-E)/n}) \ge R_n(e^{h\eta/n}) = T_n(2e^{h\eta/n}-1)^2$ for $E \in [0, d-\eta]$ and $R_n \ge 0$ everywhere, Markov's inequality yields (2.2). Strict sharpening over `#6396` Eq. (3) follows from $\cosh^2(u) = \frac{1}{4}e^{2u}(1 + e^{-2u})^2 > \frac{1}{4}e^{2u}$ and $\operatorname{arcosh}(2e^y - 1) = 2\operatorname{arcosh}(e^{y/2}) > 2\sqrt{y}$ for $y > 0$.

**Part 2.** As $n \to \infty$ with $d = D$ fixed, $2e^{Dh/n} + 1 = 3 + O(1/n)$ and $\operatorname{arcosh}(3) = 2\log(1 + \sqrt{2})$, so $\log T_n(2e^{Dh/n}+1)^2 = 4n\log(1+\sqrt{2}) + O(\sqrt{n})$ while $\log T_n(2e^{Dh/n}-1)^2 = 4\sqrt{nhD} + O(1)$. Hence $\log \widetilde{A}_n(D) = 4n\log(1+\sqrt{2}) + O(\sqrt{n})$ and $-\log\sup_{E\ge D} u_{\mathrm{Cheb},n}(E) = aD + 4\sqrt{nhD} + O(1)$, giving (2.3). Dividing by $2\sqrt{bD/\mathcal{K}(k)}$ and substituting $h/b = (1-k)/2$ gives (2.4).

**Part 3.** The Laplace transform of $\tilde{f}_n$ is $\widehat{\tilde{f}}_n(z) = \frac{1}{z + v_n}\prod_{j=1}^{n-1}\frac{z - v_j}{z + v_j}$. Each Blaschke factor is unimodular on $i\mathbb{R}$, so by Plancherel's theorem $\|\tilde{f}_n\|_2^2 = \frac{1}{2\pi}\int_{-\infty}^\infty \frac{d\omega}{\omega^2 + v_n^2} = \frac{1}{2v_n}$. Partial-fraction expansion gives the residues (2.5). For any $f \in H^1(0,\infty)$, $f(x)^2 = -2\int_x^\infty f(t)f'(t)\,dt \le 2\|f\|_2\|f'\|_2$, and $\|\tilde{f}_n'\|_2^2 = \sum_{i,j} \frac{\tilde{c}_i \tilde{c}_j v_i v_j}{v_i + v_j} \in \mathbb{Q}$. Every time appearing in $u_n(E)$ has the form $v_i + v_j \in [a, b]$. Exact rational verification on $[3,4]$ is certified in `verify_certificate.py`. $\square$

---

## 3. Theorem 3: Universal Canonical Free-Scalar Stress-Ratio Confinement (Sharpening `#6396` Part 3 Control)

### 3.1 Statement of Theorem 3
For a canonically normalized 4D real free Klein–Gordon field of mass $M \ge 0$ with canonical stress tensor $T_{ab} = :\partial_a\phi\partial_b\phi: - \frac{1}{2}g_{ab}:(\partial^c\phi\partial_c\phi - M^2\phi^2):$, write $S_M(t) := G_{12,12}^{(M)}(t)$ and $B_M(t) := G_{00,00}^{(M)}(t)$ at Euclidean separation $t > 0$ and zero spatial displacement.

1. **(Universal ratio confinement.)** For every $M \ge 0$ and every $t > 0$,
   $$
   6 \le \frac{B_M(t)}{S_M(t)} < \frac{15}{2}, \qquad \frac{15}{2} < \frac{Y_M(t)}{S_M(t)} \le 9, \tag{3.1}
   $$
   with equality at $M = 0$ and strict inequalities for every $M > 0$. Consequently, for **every** finite or continuous positive mixture of independent canonical free scalar fields (including every finite-data ambiguity witness constructed in `#6396` `3-control.md`),
   $$
   6 \le \frac{G_{00,00}(t)}{G_{12,12}(t)} < \frac{15}{2} \qquad \text{and} \qquad \frac{15}{2} < \frac{Y(t)}{G_{12,12}(t)} \le 9 \qquad \forall t > 0. \tag{3.2}
   $$
2. **(Physical exclusion diagnostic.)** In any 4D theory satisfying `#5218`'s stress representation, a pure spin-$0$ shell has $B_{\mathrm{sc}}/S_{\mathrm{sc}} = 15 > 15/2$, while a pure massive spin-$2$ shell has $B_2(t)/S_2(t) = O((Mt)^{-2}) \to 0 < 6$ as $Mt \to \infty$. Thus any theory whose stress correlators satisfy $G_{00,00}(t)/G_{12,12}(t) \notin [6, 15/2)$ at even a single time $t > 0$ is **rigorously excluded** from `#6396`'s canonical free-scalar ambiguity class.
3. **(Explicit $N=1$ linear matching without multi-dimensional IFT.)** For a single separation $t_1 > 0$ and any $\mu > 0$, any two distinct masses $M_1, M_2 > \mu$ with $R(M_1 t_1) \neq R(M_2 t_1)$ yield an explicit invertible $2\times 2$ Cramer system matching $(S(t_1), B(t_1))$ between gap $\mu$ and gap $0$; whenever the resulting Cramer shifts $(\Delta_1, \Delta_2)$ are rational (certified explicitly in `verify_certificate.py`), clearing denominators gives explicit positive integer multiplicities directly.

### 3.2 Proof of Theorem 3
From `#6396` `3-control.md`, $B_0(t)/S_0(t) = 6$, and for $M > 0$ with $z = Mt > 0$:
$$
\frac{B_M(t)}{S_M(t)} = 6 + x^2 + 3x - z^2, \qquad x := \frac{z K_1(z)}{K_2(z)} = \frac{z^2 q(z)}{2 q(z) + z},
$$
where $q(z) = K_1(z)/K_0(z)$ and we used $K_2(z) = K_0(z) + \frac{2}{z} K_1(z)$. Since $\frac{\partial x}{\partial q} = \frac{z^3}{(2q+z)^2} > 0$ and $x > 0$, the ratio $6 + x^2 + 3x - z^2$ is strictly increasing in $q$. Applying Theorem 1's Riccati barriers $v(z) = \frac{2z+3}{2z+2} < q(z) < w(z) = \frac{8z^2+12z+3}{8z(z+1)}$ gives two exact polynomial identities over $\mathbb{Q}[z]$ (certified in `verify_certificate.py`):
$$
\left(\frac{B_M(t)}{S_M(t)} - 6\right) > \frac{18 z^2 + 18 z^3 + 3 z^4}{(2z^2 + 6z + 6)^2} > 0 \qquad \forall z > 0,
$$
$$
\left(\frac{15}{2} - \frac{B_M(t)}{S_M(t)}\right) > \frac{108 + 864 z + 2556 z^2 + 3456 z^3 + 2142 z^4 + 480 z^5}{2(8z^3 + 24z^2 + 24z + 6)^2} > 0 \qquad \forall z > 0.
$$
Since $Y_M/S_M = 15 - B_M/S_M$, this proves (3.1). For any positive mixture $S = \int S_M\,d\nu(M)$, $B = \int B_M\,d\nu(M)$ with $S_M > 0$, $B/S$ is a convex average of $B_M/S_M \in [6, 15/2)$, proving (3.2). Parts 2 and 3 follow immediately from `#5218` Eq. (34) and $2\times 2$ Cramer's rule with determinant $S_{M_1} S_{M_2}(R_2 - R_1) \neq 0$. $\square$

---

## 4. Theorem 4: Quantitative Transfer-Route Continuum-Gap Bridge (Perturbed `YM-A7` + `YM-E8`/`YM-E9`)

### 4.1 Statement of Theorem 4
Let $H \ge 0$ be a self-adjoint Hamiltonian on $\mathcal{H}$ with $\ker H = \mathbb{C}\Omega$, and let $E_I(H)$ denote its spectral projection onto $I \subset [0,\infty)$.

1. **(Finite-time perturbed `YM-A7` bound.)** Let $\psi \in \Omega^\perp$ with $\|\psi\| = 1$, and suppose there exist $\phi \in \Omega^\perp$ with $\|\psi - \phi\| \le \eta$, constants $C_\phi > 0, m > 0, \varepsilon \ge 0$, and a time $t > 0$ such that
   $$
   \langle \phi, e^{-tH} \phi \rangle \le C_\phi e^{-mt} + \varepsilon. \tag{4.1}
   $$
   Then for every $\delta \in (0, m)$:
   $$
   \|E_{(0, m - \delta]}(H) \psi\| \le \eta + \sqrt{C_\phi e^{-\delta t} + \varepsilon e^{(m-\delta)t}}. \tag{4.2}
   $$
2. **(Exact optimal certification time.)** If $\varepsilon \in (0, \frac{\delta}{m-\delta} C_\phi)$ and (4.1) holds at the optimal time
   $$
   t^*(\varepsilon) := \frac{1}{m}\log\frac{\delta C_\phi}{(m-\delta)\varepsilon} > 0, \tag{4.3}
   $$
   then
   $$
   \|E_{(0, m - \delta]}(H) \psi\| \le \eta + \sqrt{\frac{m}{\delta^{\delta/m}(m-\delta)^{1-\delta/m}}\, C_\phi^{1-\delta/m} \varepsilon^{\delta/m}}. \tag{4.4}
   $$
   In particular, for $\delta = m/2$, $\|E_{(0, m/2]}(H)\psi\| \le \eta + \sqrt{2}(C_\phi \varepsilon)^{1/4}$.
3. **(Scaling-sequence transfer-route bridge for `YM-E5`.)** Suppose $D \subset \Omega^\perp$ is dense and for every $\psi \in D$ with $\|\psi\| = 1$ there exist $C_\psi < \infty$ and a sequence $\phi_k \in \Omega^\perp$ with $\|\psi - \phi_k\| \le \eta_k \to 0$ satisfying $\langle \phi_k, e^{-t_k H} \phi_k \rangle \le C_\psi e^{-m t_k} + \varepsilon_k$ along times $t_k \to \infty$ with $\varepsilon_k e^{(m-\delta)t_k} \to 0$ for every $\delta \in (0, m)$ (in particular, if (4.1) holds uniformly on $[0, t^*(\varepsilon_k)]$ with $\varepsilon_k := \varepsilon_{\mathrm{E8},k} + \varepsilon_{\mathrm{E9},k} \to 0$, where $\varepsilon_{\mathrm{E8},k} = \frac{1-p_0}{T_n(2/\theta - 1)^2}$ from `YM-E8` and $\varepsilon_{\mathrm{E9},k} = \min(\sqrt{1-p_{0,b}} + 1 - p_{0,b}^2, \sqrt{1-p_{0,b}^3})$ with period-$\ell$ boost $p_0^{(\ell)} \ge \frac{c_0}{c_0 + (1-c_0)\theta_0^{\ell-1}} > 1/2$ from `YM-E9`). Then $\sigma(H|_{\Omega^\perp}) \subset [m, \infty)$.

### 4.2 Proof of Theorem 4
By the triangle inequality and $\|E_{(0, m-\delta]}(H)\| \le 1$,
$$
\|E_{(0, m-\delta]}(H)\psi\| \le \eta + \|E_{(0, m-\delta]}(H)\phi\|.
$$
Since $\phi \in \Omega^\perp$ and $\ker H = \mathbb{C}\Omega$, the spectral measure $\nu_\phi$ of $H|_{\Omega^\perp}$ is supported on $(0,\infty)$, so
$$
e^{-(m-\delta)t} \|E_{(0, m-\delta]}(H)\phi\|^2 \le \int_{(0, m-\delta]} e^{-tE}\,d\nu_\phi(E) \le \langle \phi, e^{-tH}\phi \rangle \le C_\phi e^{-mt} + \varepsilon.
$$
Multiplying by $e^{(m-\delta)t}$ and taking square roots proves (4.2). Differentiating $f(t) = C_\phi e^{-\delta t} + \varepsilon e^{(m-\delta)t}$ gives $f'(t) = 0 \iff t = t^*(\varepsilon)$, which is strictly positive iff $\varepsilon < \frac{\delta}{m-\delta}C_\phi$; substituting $t^*(\varepsilon)$ yields (4.4). Passing to $k \to \infty$ in (4.2) forces $E_{(0, m-\delta]}(H)\psi = 0$ for every $\psi \in D$ and every $\delta \in (0, m)$, hence $E_{(0, m-\delta]}(H)|_{\Omega^\perp} = 0$ by density of $D$, and taking $\delta \downarrow 0$ yields $\sigma(H|_{\Omega^\perp}) \subset [m, \infty)$. $\square$
