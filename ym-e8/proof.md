# YM-E8: Exponential Replica Rates, Finite-Degree Residual-Variance Certificates, $C$-Free Reflected-Product Bounds, and Arbitrary-Multiplicity Cluster Correspondence

**Block:** PC-141 · Track E · `YM-E8` (*Periodic-time trace to spatial-ground-state correspondence*)
**Builds on:** Accepted submissions [`#4762`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762) (Yu–Qian) and [`#6436`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6436) (Titov)
**Claim:** Partial result (conditional spectral/moment/reflection-positivity bounds at any coupling and regulator; full YM-D15 continuum control remains open)

---

## 0. Setup, Conventions, and Scope

We work in the exact finite-regulator transfer-matrix setting of Borgs–Seiler (1983, §II.2–3), `#4762` (Section 9), and `#6436` (Sections 1–4). At a fixed gauge group $G$, spatial torus, lattice spacing, coupling, and temporal period $M \ge 1$, let $S$ be a positive self-adjoint compact transfer operator on the gauge-invariant Hilbert space with eigenvalues
$$
\Lambda_0 \ge \Lambda_1 \ge \Lambda_2 \ge \cdots > 0
$$
counted with multiplicity, and finite traces $Z_l := \operatorname{Tr}(S^l) < \infty$ for all $l \ge M$. (Null modes drop out of all traces and pairings.) Set
$$
p_i := \frac{\Lambda_i^M}{Z_M}, \qquad \sum_{i \ge 0} p_i = 1, \qquad R_j := \frac{Z_{(j+1)M}}{Z_M^{j+1}} = \sum_{i \ge 0} p_i^{j+1} \quad (j \ge 0),
$$
with $R_0 = 1$. In the replica spectral variable $X(i) := x_i := 1 - p_i \in [0, 1)$, let $\mu := \sum_{i \ge 0} p_i \delta_{x_i}$ be the unmarked probability measure on $[0, 1)$, and write $E[f] := \sum_{i \ge 0} p_i f(i)$ for expectation in $\ell^2(\mathbb{N}, p)$. The unmarked replica moments are
$$
s_l := E[X^l] = \sum_{j=0}^l (-1)^j \binom{l}{j} R_j \qquad (l \ge 0), \qquad s_0 = 1.
$$

Let $A$ be a bounded raw operator of an $r$-step lattice word (including all prescribed intervening transfers, orientations, normalizations, and centering constants). Define
$$
d_i := \frac{\langle i | A | i \rangle}{\Lambda_i^r}, \qquad m := \frac{\operatorname{Tr}(S^{M-r} A)}{Z_M} = \sum_{i \ge 0} p_i d_i, \qquad b_i := d_i - m, \qquad \delta := d_0 - m = b_0.
$$
At replica periods $(j+1)M$ (adding $jM$ empty transfer steps to the temporal cylinder while keeping $A$ unchanged), define
$$
m^{[j]} := \frac{\operatorname{Tr}(S^{(j+1)M - r} A)}{Z_{(j+1)M}} = \frac{\sum_{i \ge 0} p_i^{j+1} d_i}{R_j}, \qquad U_j := R_j(m^{[j]} - m) = E[p^j b],
$$
and the centered marked moments
$$
w_l := E[X^l b] = \sum_{j=0}^l (-1)^j \binom{l}{j} U_j \qquad (l \ge 0), \qquad w_0 = 0.
$$
When a separated reflected second-moment bound is available (as in `#4762` Eq. (26) and `#6436` Eq. (1)), write $C \ge \sum_{i \ge 0} p_i |b_i|^2 = \|b\|_{\ell^2(p)}^2$ (supplied e.g. by $C = Z_M^{-1}\operatorname{Tr}(S^{M-2r-u} B^* S^u B)$ with $B = A - m S^r$ and $0 < u < M - 2r$).

**Honest scope statement.** All four theorems below are exact, unconditional inequalities for every positive self-adjoint compact transfer operator $S$ and bounded $r$-step insertion $A$ satisfying their stated hypotheses. They do **not** derive the physical-scale spectral gap $\gamma$, uniform isolation, or continuum moment limits for 4D Yang–Mills on the YM-D15 trajectory, and no physical mass gap is claimed.

---

## 1. Theorem 1: True Exponential, $p_0$-Independent Replica Rate & Finite-Degree Residual-Variance Sharpening

Assume $S$ has a simple top eigenvalue $\Lambda_0 > \Lambda_1$ and define the relative spectral gap
$$
\theta := \frac{p_1}{p_0} = \left(\frac{\Lambda_1}{\Lambda_0}\right)^M \in [0, 1), \qquad \gamma := 1 - \theta \in (0, 1].
$$
(If $\theta = 0$, the transfer matrix has rank $1$, $p_0 = 1$, $z_0 = x_0 = 0$, $q_0 = V_0 = 1$, and $\delta = 0$ immediately; below assume $\theta \in (0, 1)$.)

For any degree $n \ge 0$ such that the unmarked Gram matrix $\mathbf{G}_n := (s_{i+j})_{0 \le i,j \le n}$ is positive definite (which holds for all $n < |\operatorname{supp}(\mu)|$), let $\mathcal{P}_n = \operatorname{span}\{1, X, \dots, X^n\} \subset \ell^2(\mathbb{N}, p)$, let $z_n$ be the smallest eigenvalue of the compressed multiplication operator $\Pi_n M_X \Pi_n$ on $\mathcal{P}_n$, let $P_n \in \mathcal{P}_n$ be the corresponding Gauss cardinal polynomial normalized by $P_n(z_n) = 1$, and set
$$
q_n := 1 - z_n, \qquad V_n := E[P_n^2], \qquad W_n := E[P_n b], \qquad K_n(x, y) := \mathbf{v}_n(x)^T \mathbf{G}_n^{-1} \mathbf{v}_n(y),
$$
where $\mathbf{v}_n(x) := (1, x, \dots, x^n)^T$. Write $\lambda_n(x) := 1 / K_n(x, x) = \min\{E[P^2] : P \in \mathcal{P}_n,\; P(x) = 1\}$ for the Christoffel function, and let $T_n$ be the degree-$n$ Chebyshev polynomial of the first kind ($T_n(\cos\varphi) = \cos(n\varphi)$, $T_n(\cosh t) = \cosh(nt)$).

### Theorem 1
Let $\theta \in (0, 1)$, $\gamma = 1 - \theta$, $u_0 := \frac{2}{\theta} - 1 = \frac{1+\gamma}{1-\gamma} > 1$, and for each $n \ge 1$ define
$$
\epsilon_n := \frac{1 - p_0}{T_n(u_0)^2}.
$$
Then:
1. **(True exponential, $p_0$-independent spectral convergence.)** For every $n \ge 1$,
   $$
   0 \le z_n - x_0 = p_0 - q_n \le \epsilon_n \le 4(1 - p_0)\left(\frac{1 - \sqrt{\gamma}}{1 + \sqrt{\gamma}}\right)^{2n},
   \qquad
   0 \le \lambda_n(x_0) - p_0 \le \epsilon_n.
   \tag{1.1}
   $$
2. **(Linear-in-$\epsilon_n$ bound on $V_n - p_0$ and $1/q_n - 1/V_n$.)** Whenever $\epsilon_n \le \frac{1}{2} p_0 \gamma$ and $2\eta_n := \frac{4 n \epsilon_n}{p_0 \sqrt{\gamma}} < 1$,
   $$
   0 \le V_n - p_0 \le \frac{\epsilon_n + 2\eta_n p_0}{1 - 2\eta_n},
   \qquad
   0 \le \frac{1}{q_n} - \frac{1}{V_n} \le \frac{2\epsilon_n\bigl(1 + 2n/\sqrt{\gamma}\bigr)}{p_0^2 - \epsilon_n^2}.
   \tag{1.2}
   $$
3. **(Finite-degree residual-variance / Schur-complement certificate.)** Let $\mathbf{w}_n := (w_0, \dots, w_n)^T$, let $(\Pi_n b)(x) := \mathbf{v}_n(x)^T \mathbf{G}_n^{-1} \mathbf{w}_n$ be the orthogonal projection of $b$ onto $\mathcal{P}_n$ in $\ell^2(\mathbb{N}, p)$, and set
   $$
   C_{\mathrm{res},n} := C - \mathbf{w}_n^T \mathbf{G}_n^{-1} \mathbf{w}_n \in [0, C].
   $$
   Then $x_0 \in I_n := [1 - V_n, z_n]$, $K_n(x, x)$ is non-increasing on $(-\infty, z_n]$ (strictly decreasing for $n \ge 1$) with $K_n(z_n, z_n) = 1/V_n$, $(\Pi_n b)(z_n) = W_n / V_n$, and
   $$
   |\delta - (\Pi_n b)(x_0)|^2 \le C_{\mathrm{res},n}\left(\frac{1}{p_0} - K_n(x_0, x_0)\right) \le C_{\mathrm{res},n}\left(\frac{1}{q_n} - \frac{1}{V_n}\right).
   \tag{1.3}
   $$
   Consequently, setting $\rho_{\mathrm{res},n} := \sqrt{C_{\mathrm{res},n}(1/q_n - 1/V_n)}$,
   $$
   \delta \in \left[\min_{x \in I_n}(\Pi_n b)(x) - \rho_{\mathrm{res},n},\;\; \max_{x \in I_n}(\Pi_n b)(x) + \rho_{\mathrm{res},n}\right].
   \tag{1.4}
   $$

*(Remark on single-step stride.)* Part 3 holds verbatim for any stride $1 \le h \le M$ ($\tau = h/M$) upon replacing $q_n = q_\tau(z_n) = (1 - \tau z_n)^{1/\tau}$ and $I_n = [(1 - V_n^\tau)/\tau, z_n]$.

### Proof of Theorem 1

**Part 1.** Define the affine map $u(x) := \frac{2(1 - x) - p_1}{p_1}$. At $x_0 = 1 - p_0$, we have $u(x_0) = \frac{2p_0 - p_1}{p_1} = \frac{2}{\theta} - 1 = u_0 > 1$. For every $i \ge 1$, $p_i \in (0, p_1]$, so $u(x_i) = \frac{2p_i - p_1}{p_1} \in (-1, 1]$ and hence $|T_n(u(x_i))| \le 1$. Set
$$
H_n(x) := \frac{T_n(u(x))}{T_n(u_0)} \in \mathcal{P}_n.
$$
Then $H_n(x_0) = 1$, so $E[H_n^2] \ge p_0 H_n(x_0)^2 = p_0$, and for every $i \ge 1$, $H_n(x_i)^2 \le T_n(u_0)^{-2}$ and $x_i - x_0 = p_0 - p_i < p_0$. By the variational characterization of the smallest compressed eigenvalue $z_n$,
$$
0 \le z_n - x_0 \le \frac{E[(X - x_0) H_n(X)^2]}{E[H_n(X)^2]} = \frac{\sum_{i \ge 1} p_i (p_0 - p_i) H_n(x_i)^2}{E[H_n(X)^2]} \le \frac{p_0 \sum_{i \ge 1} p_i}{p_0 T_n(u_0)^2} = \frac{1 - p_0}{T_n(u_0)^2} = \epsilon_n.
$$
Notice $p_0$ cancels identically. Similarly,
$$
p_0 \le \lambda_n(x_0) \le E[H_n(X)^2] = p_0 + \sum_{i \ge 1} p_i H_n(x_i)^2 \le p_0 + \frac{1 - p_0}{T_n(u_0)^2} = p_0 + \epsilon_n.
$$
For the exponential upper bound, write $u_0 = \cosh t$ ($t > 0$). Since $u_0^2 - 1 = \frac{4\gamma}{(1-\gamma)^2}$,
$$
e^t = u_0 + \sqrt{u_0^2 - 1} = \frac{1 + \gamma + 2\sqrt{\gamma}}{1 - \gamma} = \frac{(1 + \sqrt{\gamma})^2}{(1 - \sqrt{\gamma})(1 + \sqrt{\gamma})} = \frac{1 + \sqrt{\gamma}}{1 - \sqrt{\gamma}}.
$$
Therefore $T_n(u_0) = \cosh(nt) \ge \frac{1}{2} e^{nt} = \frac{1}{2}\bigl(\frac{1+\sqrt{\gamma}}{1-\sqrt{\gamma}}\bigr)^n$, yielding $T_n(u_0)^{-2} \le 4\bigl(\frac{1-\sqrt{\gamma}}{1+\sqrt{\gamma}}\bigr)^{2n}$.

**Part 2.** First we verify $V_n = \lambda_n(z_n)$. Let $z_n = z^{(0)} < z^{(1)} < \dots < z^{(n)}$ be the distinct eigenvalues of $\Pi_n M_X \Pi_n$ and $P_n(x) = \prod_{j=1}^n \frac{z^{(j)} - x}{z^{(j)} - z_n}$ the cardinal polynomial. By Gauss quadrature exactness on $\mathcal{P}_{2n+1}$, for every $P \in \mathcal{P}_n$ we have $E[P \cdot P_n] = V_n P(z_n)$ (since $P(z^{(j)}) P_n(z^{(j)}) = 0$ for $j \ge 1$ and $P_n(z_n) = 1$, and $E[P_n^2] = V_n$). Thus $K_n(x, z_n) = P_n(x) / V_n$ and $K_n(z_n, z_n) = P_n(z_n)/V_n = 1/V_n$, so $\lambda_n(z_n) = 1/K_n(z_n, z_n) = V_n$.

Now assume $\epsilon_n \le \frac{1}{2} p_0 \gamma$ and $2\eta_n = \frac{4n\epsilon_n}{p_0\sqrt{\gamma}} < 1$. Since $z_n \le x_0 + \epsilon_n \le x_0 + \frac{1}{2} p_0 \gamma$, we have
$$
u_z := u(z_n) = u_0 - \frac{2(z_n - x_0)}{p_1} \ge \frac{1+\gamma}{1-\gamma} - \frac{p_0\gamma}{p_0(1-\gamma)} = 1 + \frac{\gamma}{1-\gamma} > 1.
$$
Hence $u_z^2 - 1 = (u_z - 1)(u_z + 1) \ge \frac{\gamma}{1-\gamma}\bigl(2 + \frac{\gamma}{1-\gamma}\bigr) = \frac{\gamma(2-\gamma)}{(1-\gamma)^2} \ge \frac{\gamma}{(1-\gamma)^2}$, so $\sqrt{u_z^2 - 1} \ge \frac{\sqrt{\gamma}}{1-\gamma}$. For any $u > 1$, writing $u = \cosh t$ gives
$$
0 < \frac{T_n'(u)}{T_n(u)} = \frac{n \sinh(nt)}{\cosh(nt)\sinh t} = \frac{n \tanh(nt)}{\sqrt{u^2 - 1}} < \frac{n}{\sqrt{u^2 - 1}}.
$$
Integrating from $u_z$ to $u_0$ (noting $u_0 - u_z = \frac{2(z_n - x_0)}{p_0(1-\gamma)} \le \frac{2\epsilon_n}{p_0(1-\gamma)}$) yields
$$
\log\frac{1}{H_n(z_n)} = \log\frac{T_n(u_0)}{T_n(u_z)} = \int_{u_z}^{u_0} \frac{T_n'(u)}{T_n(u)}\,du \le \frac{n(1-\gamma)}{\sqrt{\gamma}} \cdot \frac{2\epsilon_n}{p_0(1-\gamma)} = \frac{2n\epsilon_n}{p_0\sqrt{\gamma}} = \eta_n.
$$
Since $e^{-t} \ge 1 - t$ for all $t \in \mathbb{R}$ and $2\eta_n < 1$, we have $H_n(z_n)^{-2} \le e^{2\eta_n} \le \frac{1}{1 - 2\eta_n}$. Testing $P(x) = H_n(x)/H_n(z_n) \in \mathcal{P}_n$ (which satisfies $P(z_n) = 1$) in $V_n = \lambda_n(z_n)$ gives
$$
V_n \le \frac{E[H_n^2]}{H_n(z_n)^2} \le \frac{p_0 + \epsilon_n}{1 - 2\eta_n},
$$
so $V_n - p_0 \le \frac{\epsilon_n + 2\eta_n p_0}{1 - 2\eta_n}$. Finally, since $q_n = 1 - z_n \ge p_0 - \epsilon_n > 0$ (as $\epsilon_n \le \frac{1}{2} p_0 \gamma < p_0$),
$$
\frac{1}{q_n} - \frac{1}{V_n} \le \frac{1}{p_0 - \epsilon_n} - \frac{1 - 2\eta_n}{p_0 + \epsilon_n} = \frac{2\epsilon_n + 2\eta_n(p_0 - \epsilon_n)}{p_0^2 - \epsilon_n^2} \le \frac{2\epsilon_n + 2\eta_n p_0}{p_0^2 - \epsilon_n^2} = \frac{2\epsilon_n(1 + 2n/\sqrt{\gamma})}{p_0^2 - \epsilon_n^2}.
$$

**Part 3.** Since $q_n \le p_0 \le V_n$, we have $1 - V_n \le x_0 = 1 - p_0 \le 1 - q_n = z_n$, i.e. $x_0 \in I_n$. In $\ell^2(\mathbb{N}, p)$, $\Pi_n b \in \mathcal{P}_n$ satisfies $\langle X^k, \Pi_n b \rangle = \langle X^k, b \rangle = w_k$ for $0 \le k \le n$, so its monomial coefficient vector is $\mathbf{G}_n^{-1} \mathbf{w}_n$, its squared norm is $\|\Pi_n b\|^2 = \mathbf{w}_n^T \mathbf{G}_n^{-1} \mathbf{w}_n$, and $b^\perp := b - \Pi_n b \perp \mathcal{P}_n$ satisfies $\|b^\perp\|^2 = \|b\|^2 - \|\Pi_n b\|^2 \le C - \mathbf{w}_n^T \mathbf{G}_n^{-1} \mathbf{w}_n = C_{\mathrm{res},n}$. Also, since $P_n/V_n = K_n(\cdot, z_n)$ is the reproducing kernel at $z_n$,
$$
\frac{W_n}{V_n} = \langle b, K_n(\cdot, z_n) \rangle = \langle \Pi_n b, K_n(\cdot, z_n) \rangle = (\Pi_n b)(z_n).
$$
At index $i = 0$ (where $X(0) = x_0$), since $b^\perp \perp K_n(X, x_0) \in \mathcal{P}_n$,
$$
\delta - (\Pi_n b)(x_0) = b_0^\perp = \left\langle b^\perp,\; \frac{\mathbf{1}_{\{i=0\}}}{p_0} - K_n(X, x_0) \right\rangle_{\ell^2(p)}.
$$
Computing the squared norm of the second vector using $\langle \mathbf{1}_{\{i=0\}}/p_0, K_n(X, x_0) \rangle = K_n(x_0, x_0)$ and $\|K_n(X, x_0)\|^2 = \mathbf{v}_n(x_0)^T \mathbf{G}_n^{-1} \mathbf{G}_n \mathbf{G}_n^{-1} \mathbf{v}_n(x_0) = K_n(x_0, x_0)$ gives
$$
\left\|\frac{\mathbf{1}_{\{i=0\}}}{p_0} - K_n(X, x_0)\right\|_{\ell^2(p)}^2 = \frac{1}{p_0} - 2 K_n(x_0, x_0) + K_n(x_0, x_0) = \frac{1}{p_0} - K_n(x_0, x_0).
$$
Cauchy–Schwarz gives the first inequality in (1.3).

To prove $K_n(x_0, x_0) \ge 1/V_n$, let $\phi_0, \phi_1, \dots, \phi_n$ be the orthonormal polynomials in $L^2(\mu)$ ($\deg \phi_k = k$), so $K_n(x, x) = \sum_{k=0}^n \phi_k(x)^2$. In this basis, $\Pi_n M_X \Pi_n$ is represented by the $(n+1)\times(n+1)$ symmetric tridiagonal Jacobi matrix $J_n$ with strictly positive off-diagonal entries $\beta_j > 0$. For each $1 \le k \le n$, the $k$ zeros $\xi_{k,1} < \cdots < \xi_{k,k}$ of $\phi_k$ are the eigenvalues of the leading $k \times k$ principal submatrix $J_{k-1}$ of $J_n$. By strict Cauchy interlacing for irreducible symmetric tridiagonal matrices, $\xi_{k,1} > z_n$ for every $1 \le k \le n$. Writing $\phi_k(x) = c_k \prod_{r=1}^k (x - \xi_{k,r})$, for every $x \le z_n$ each factor $x - \xi_{k,r} < 0$, so
$$
\frac{d}{dx}\bigl[\phi_k(x)^2\bigr] = 2\phi_k(x)^2 \sum_{r=1}^k \frac{1}{x - \xi_{k,r}} < 0 \qquad (1 \le k \le n).
$$
Since $\phi_0^2 \equiv 1$, $K_n(x, x)$ is non-increasing on $(-\infty, z_n]$ (strictly decreasing for $n \ge 1$). As $x_0 \le z_n$, $K_n(x_0, x_0) \ge K_n(z_n, z_n) = 1/V_n$. Combined with $1/p_0 \le 1/q_n$, this proves the second inequality in (1.3) and hence (1.4). $\square$

---

## 2. Theorem 2: Sharp Two-Ratio Isolation Bound (Eliminating the $c^{-3/2}$ Blowup)

Assume $S$ has a simple top $\Lambda_0 > \Lambda_1$. For each integer $l \ge 0$, define the replica tail sum
$$
e_l := \frac{R_l}{p_0^{l+1}} - 1 = \sum_{i \ge 1} \left(\frac{p_i}{p_0}\right)^{l+1} \ge 0,
\qquad
Q_l := \frac{R_{l+1}}{R_l}, \qquad D_l := \frac{R_l}{Q_l^{l+1}} - 1.
$$

### Theorem 2
1. **(Exact replica norm identity and sharpness.)** For every integer $l \ge 0$,
   $$
   |m^{[l]} - d_0|^2 \le \frac{C}{p_0} \cdot \frac{e_{2l} + e_l^2}{(1 + e_l)^2}.
   \tag{2.1}
   $$
   Moreover, for **every** spectrum $(p_i)_{i \ge 0}$ and **every** $l \ge 0$, equality in (2.1) is attained by the centered diagonal insertion $b_i = \frac{p_i^l}{R_l} - \frac{\delta_{i,0}}{p_0}$ with $C = \|b\|_{\ell^2(p)}^2$.
2. **(Sharp $c^{-1/2}$ bound from the two-ratio diagnostic.)** Suppose that for some integer $j \ge 1$,
   $$
   Q_j \ge c > 0, \qquad D_j \le b < 1,
   $$
   and set $\theta := b^{1/(j+1)} \in [0, 1)$. Then $p_0 \ge c$, $p_1 / p_0 \le \theta$, $e_j \le b = \theta^{j+1}$, and:
   - For **every** integer $l \ge j$,
     $$
     |m^{[l]} - d_0| \le \sqrt{\frac{C \,\theta(1 + \theta)}{c}}\; \theta^l.
     \tag{2.2}
     $$
   - For **every** integer $l \ge 0$,
     $$
     |m^{[l]} - d_0| \le \sqrt{C}\,\frac{\sqrt{1 - c}}{c^{3/2}}\,\theta^l.
     \tag{2.3}
     $$
3. **(Parameter-free three-ratio measurable bound.)** For every integer $l \ge 0$, using only $(R_l, R_{l+1}, R_{2l})$ (without $b$ or $\theta$),
   $$
   |m^{[l]} - d_0|^2 \le C\left(\frac{R_{2l}}{R_l^2} - \frac{2 Q_l^l}{R_l} + \frac{1}{Q_l}\right).
   \tag{2.4}
   $$

### Proof of Theorem 2

**Part 1.** Observe that $m^{[l]} - d_0 = \frac{\sum_{i \ge 0} p_i^{l+1} b_i}{R_l} - b_0 = \langle b, v^{(l)} \rangle_{\ell^2(p)}$, where $v^{(l)}_i := \frac{p_i^l}{R_l} - \frac{\delta_{i,0}}{p_0}$. Computing its exact squared norm in $\ell^2(\mathbb{N}, p)$:
$$
\|v^{(l)}\|_{\ell^2(p)}^2 = \sum_{i \ge 0} p_i \frac{p_i^{2l}}{R_l^2} - 2 p_0 \frac{p_0^l}{R_l} \frac{1}{p_0} + \frac{1}{p_0} = \frac{R_{2l}}{R_l^2} - \frac{2 p_0^l}{R_l} + \frac{1}{p_0}.
$$
Substituting $R_l = p_0^{l+1}(1 + e_l)$ and $R_{2l} = p_0^{2l+1}(1 + e_{2l})$ yields the exact algebraic identity
$$
\|v^{(l)}\|_{\ell^2(p)}^2 = \frac{1}{p_0}\left[\frac{1 + e_{2l}}{(1 + e_l)^2} - \frac{2}{1 + e_l} + 1\right] = \frac{1}{p_0} \cdot \frac{e_{2l} + e_l^2}{(1 + e_l)^2}.
$$
Cauchy–Schwarz gives (2.1). Since $E[v^{(l)}] = \frac{R_l}{R_l} - 1 = 0$, choosing $b = v^{(l)}$ satisfies $E[b] = 0$ and attains exact equality in Cauchy–Schwarz.

**Part 2.** Since $Q_j = \frac{\sum_i p_i^{j+2}}{\sum_i p_i^{j+1}}$ is a weighted average of $p_i \le p_0$, we have $p_0 \ge Q_j \ge c$. Therefore
$$
\left(\frac{p_1}{p_0}\right)^{j+1} \le e_j = \frac{R_j}{p_0^{j+1}} - 1 \le \frac{R_j}{Q_j^{j+1}} - 1 = D_j \le b = \theta^{j+1},
$$
so $p_1 / p_0 \le \theta$ and $e_j \le \theta^{j+1}$.
- For $l \ge j$: each term in $e_l = \sum_{i \ge 1}(p_i/p_0)^{l+1}$ satisfies $(p_i/p_0)^{l+1} \le \theta^{l-j}(p_i/p_0)^{j+1}$, so $e_l \le \theta^{l-j} e_j \le \theta^{l+1}$. Similarly $e_{2l} \le \theta^{2l-j} e_j \le \theta^{2l+1}$. Since $(1 + e_l)^2 \ge 1$ and $p_0 \ge c$, (2.1) yields
  $$
  |m^{[l]} - d_0|^2 \le \frac{C}{c}(e_{2l} + e_l^2) \le \frac{C}{c}(\theta^{2l+1} + \theta^{2l+2}) = \frac{C\,\theta(1 + \theta)}{c}\,\theta^{2l},
  $$
  proving (2.2).
- For any $l \ge 0$: $e_l = \frac{1}{p_0}\sum_{i \ge 1} p_i (p_i/p_0)^l \le \frac{1-p_0}{p_0}\theta^l$ and $e_{2l} \le \frac{1-p_0}{p_0}\theta^{2l}$. Hence
  $$
  e_{2l} + e_l^2 \le \left(\frac{1-p_0}{p_0} + \frac{(1-p_0)^2}{p_0^2}\right)\theta^{2l} = \frac{1 - p_0}{p_0^2}\,\theta^{2l}.
  $$
  Since $p_0 \ge c$ and $(1 - p_0)/p_0^3$ is decreasing on $(0, 1]$, (2.1) yields (2.3).

**Part 3.** Consider $f(p) := \frac{1}{p} - \frac{2 p^l}{R_l}$ for $p > 0$. Its derivative is $f'(p) = -\frac{1}{p^2} - \frac{2l p^{l-1}}{R_l} < 0$, so $f$ is strictly decreasing on $(0, \infty)$. Since $p_0 \ge Q_l$, we obtain $\|v^{(l)}\|_{\ell^2(p)}^2 = \frac{R_{2l}}{R_l^2} + f(p_0) \le \frac{R_{2l}}{R_l^2} + f(Q_l)$, proving (2.4). $\square$

---

## 3. Theorem 3: $C$-Free Two-Sided Exponential Correspondence for Reflected Products ($A = F^* S^u F$)

In YM-E8, the Osterwalder–Schrader reflection-positivity pairings are reflected products $A = F^* S^u F$ ($u \ge 0$, $v = M - 2r_F - u > 0$). For every such operator,
$$
d_i = \frac{\langle i | F^* S^u F | i \rangle}{\Lambda_i^{2r_F + u}} = \sum_{j \ge 0} \frac{\Lambda_j^u}{\Lambda_i^{2r_F + u}} |\langle j | F | i \rangle|^2 \ge 0 \qquad (\forall\, i \ge 0).
$$
More generally, let $A$ be any bounded $r$-step insertion with $d_i \ge 0$ for all $i \ge 0$. Then the marked measure $\nu_A := \sum_{i \ge 0} p_i d_i \delta_{x_i}$ is **non-negative**, with total mass $\nu_A([0, 1)) = m \ge 0$ and uncentered replica moments
$$
\tilde{w}_r := \int x^r\, d\nu_A(x) = \sum_{j=0}^r (-1)^j \binom{r}{j} R_j m^{[j]} \qquad (r \ge 0), \qquad \tilde{w}_0 = m.
$$

### Theorem 3
Assume $d_i \ge 0$ for all $i \ge 0$ and $S$ has a simple top.
1. **(Unconditional $C$-free upper bounds.)** For every integer $l \ge 0$,
   $$
   0 \le d_0 \le \frac{R_l}{p_0^{l+1}} m^{[l]} \le (1 + D_l) m^{[l]}.
   \tag{3.1}
   $$
2. **(Finite-regulator $C$-free two-sided Chebyshev enclosure.)** Suppose $0 < q \le p_0 \le V \le 1$ (so $x_0 \in [x_-, z]$ where $x_- := 1 - V$ and $z := 1 - q$) and $\xi \in (z, 1)$ satisfies $p_1 \le 1 - \xi$ (e.g., $\xi = 1 - \theta V$ whenever $q > \theta V$). Define the affine map $u(x) := \frac{1 + \xi - 2x}{1 - \xi}$, set $u_z := u(z) > 1$ and $u_- := u(x_-) \ge u_z$, and for each integer $k \ge 1$ define the degree-$2k$ polynomials
   $$
   U_k(x) := \frac{T_k(u(x))^2}{T_k(u_z)^2}, \qquad L_k(x) := \frac{T_k(u(x))^2 - 1}{T_k(u_-)^2 - 1}.
   $$
   Then, using only the replica readings $m^{[0]}, \dots, m^{[2k]}$ of $A$ (and **zero** separated fourth-moment input $C$),
   $$
   \mathcal{L}_k := \frac{1}{V}\max\!\left(0,\; \int L_k(x)\, d\nu_A(x)\right) \le d_0 \le \frac{1}{q} \int U_k(x)\, d\nu_A(x) =: \mathcal{U}_k.
   \tag{3.2}
   $$
3. **(Non-asymptotic width and exponential convergence.)** Setting $r_k := T_k(u_-) / T_k(u_z) \ge 1$, we have
   $$
   r_k \le \exp\!\left(\frac{2 k (V - q)}{(1 - \xi)\sqrt{u_z^2 - 1}}\right),
   \tag{3.3}
   $$
   $$
   d_0 \le \mathcal{U}_k \le \frac{V}{q} r_k^2\, d_0 + \frac{m}{q\, T_k(u_z)^2},
   \qquad
   \mathcal{L}_k \ge \frac{q}{V} \cdot \frac{T_k(u_z)^2 - 1}{T_k(u_-)^2 - 1}\, d_0 - \frac{m}{V(T_k(u_-)^2 - 1)}.
   \tag{3.4}
   $$
   In particular, pairing $k = n$ with the degree-$n$ unmarked Gauss bracket $(q_n, V_n)$ from Theorem 1 and $\xi_n = 1 - \theta V_n$ (for all $n$ large enough that $q_n > \theta V_n$), both $n(V_n - q_n) = O(n^2 \rho_\gamma^{-4n}) \to 0$ and $T_n(u_z)^{-2} \to 0$ exponentially in $n$, so $\mathcal{U}_n - \mathcal{L}_n \to 0$ **exponentially in $n$** with no $C < \infty$ hypothesis.

### Proof of Theorem 3

**Part 1.** Since $p_i d_i \ge 0$ for all $i \ge 1$, $R_l m^{[l]} = p_0^{l+1} d_0 + \sum_{i \ge 1} p_i^{l+1} d_i \ge p_0^{l+1} d_0$. Dividing by $p_0^{l+1}$ and using $p_0 \ge Q_l$ gives (3.1).

**Part 2.** Since $u(x)$ is strictly decreasing with $u(\xi) = 1$ and $u(1) = -1$:
- For every $i \ge 1$, $x_i = 1 - p_i \in [\xi, 1)$, so $u(x_i) \in (-1, 1]$ and $0 \le T_k(u(x_i))^2 \le 1$. Thus $U_k(x_i) \ge 0$ and $L_k(x_i) \le 0$.
- For $i = 0$, $x_0 \in [x_-, z]$, so $1 < u_z \le u(x_0) \le u_-$. Since $T_k$ is strictly increasing and positive on $[1, \infty)$ with $T_k(1) = 1$, we have $1 < T_k(u_z) \le T_k(u(x_0)) \le T_k(u_-)$. Thus $U_k(x_0) \ge 1$ and $L_k(x_0) \le 1$.

Because $p_i d_i \ge 0$ for every $i \ge 0$,
$$
\int U_k\, d\nu_A = p_0 d_0 U_k(x_0) + \sum_{i \ge 1} p_i d_i U_k(x_i) \ge p_0 d_0 \ge q d_0,
$$
$$
\int L_k\, d\nu_A = p_0 d_0 L_k(x_0) + \sum_{i \ge 1} p_i d_i L_k(x_i) \le p_0 d_0 \le V d_0.
$$
Dividing by $q$ and $V$ (and using $d_0 \ge 0$) gives (3.2).

**Part 3.** Since $\frac{d}{du}\log T_k(u) < \frac{k}{\sqrt{u^2 - 1}} \le \frac{k}{\sqrt{u_z^2 - 1}}$ on $[u_z, u_-]$ and $u_- - u_z = \frac{2(z - x_-)}{1 - \xi} = \frac{2(V - q)}{1 - \xi}$, integrating gives (3.3). For (3.4):
- Since $U_k(x_0) \le r_k^2$ and $U_k(x_i) \le T_k(u_z)^{-2}$ for $i \ge 1$,
  $$
  \int U_k\, d\nu_A \le p_0 d_0 r_k^2 + \frac{\sum_{i \ge 1} p_i d_i}{T_k(u_z)^2} \le V r_k^2 d_0 + \frac{m}{T_k(u_z)^2}.
  $$
- Since $L_k(x_0) \ge \frac{T_k(u_z)^2 - 1}{T_k(u_-)^2 - 1}$ and $L_k(x_i) \ge -\frac{1}{T_k(u_-)^2 - 1}$ for $i \ge 1$,
  $$
  \int L_k\, d\nu_A \ge p_0 d_0 \frac{T_k(u_z)^2 - 1}{T_k(u_-)^2 - 1} - \frac{\sum_{i \ge 1} p_i d_i}{T_k(u_-)^2 - 1} \ge q \frac{T_k(u_z)^2 - 1}{T_k(u_-)^2 - 1} d_0 - \frac{m}{T_k(u_-)^2 - 1}.
  $$
Dividing by $q$ and $V$ gives (3.4). When $(q_n, V_n)$ come from Theorem 1 and $k = n$, $V_n - q_n = O(n \rho_\gamma^{-4n})$, so $n(V_n - q_n) = O(n^2 \rho_\gamma^{-4n}) \to 0$ exponentially, whence $r_n \to 1$, $V_n / q_n \to 1$, and $T_n(u_z)^{-2} \to 0$ exponentially, proving $\mathcal{U}_n - \mathcal{L}_n \to 0$ exponentially in $n$. $\square$

---

## 4. Theorem 4: Arbitrary-Multiplicity ($d \ge 1$) Ground-Subspace Cluster Correspondence

Suppose the top $d \ge 1$ eigenvalues of $S$ form a cluster $p_0 \ge p_1 \ge \dots \ge p_{d-1} > p_d \ge \cdots$ (which may be exactly degenerate or near-degenerate, e.g. tunneling-split center/translation sectors on a finite spatial torus). Define the cluster weight, cluster-weighted observable average, and cluster trace error:
$$
P_{\mathrm{cl}} := \sum_{i=0}^{d-1} p_i, \qquad \bar{d}_{\mathrm{cl}} := \frac{1}{P_{\mathrm{cl}}} \sum_{i=0}^{d-1} p_i d_i, \qquad \delta_{\mathrm{cl}} := \bar{d}_{\mathrm{cl}} - m.
$$
Set the effective two-ratio multiplicity $M_j := R_j / Q_j^{j+1}$ for $j \ge 1$.

### Theorem 4
1. **(Exact $d$-fold degenerate two-ratio characterization and sharp cluster rate.)** Suppose $p_0 = \dots = p_{d-1} > p_d \ge \cdots$ (exact top multiplicity $d \ge 1$, so $P_{\mathrm{cl}} = d p_0$ and $\bar{d}_{\mathrm{cl}} = \frac{1}{d}\sum_{i=0}^{d-1} d_i$). Then:
   - For every $j \ge 1$,
     $$
     M_j = \frac{R_j}{Q_j^{j+1}} \ge d + \left(\frac{p_d}{p_0}\right)^{j+1} \ge d.
     \tag{4.1}
     $$
   - *(Uniform isolation equivalence.)* On any family of spectra with exact top multiplicity $d$, the condition ${p_0 \ge c > 0,\; p_d / p_0 \le \theta_d < 1}$ holds uniformly **if and only if** there exists $j \ge 1$ such that ${Q_j \ge c' > 0,\; M_j - d \le b < 1}$ holds uniformly (constants allowed to change).
   - *(Sharp $d$-cluster rate.)* Whenever $Q_j \ge c > 0$ and $M_j - d \le b < 1$, setting $\theta_d := b^{1/(j+1)} \in [0, 1)$, we have $p_0 \ge c$, $p_d / p_0 \le \theta_d$, and for **every** integer $l \ge j$,
     $$
     |m^{[l]} - \bar{d}_{\mathrm{cl}}| \le \frac{1}{d} \sqrt{\frac{C\,\theta_d(1 + \theta_d / d)}{c}}\; \theta_d^l.
     \tag{4.2}
     $$
2. **(Arbitrary near-degenerate cluster certificate and removal of the $(d-1)/(dp_*)$ obstruction for symmetry-invariant observables.)** Let $p_0 \ge \dots \ge p_{d-1} > p_d \ge \cdots$ be **any** cluster (not necessarily degenerate) with $x_0 \le \dots \le x_{d-1} \le z_{\mathrm{cl}} < \xi \le x_d$. For any real polynomials $P, L$ satisfying
   $$
   P(x) \ge 1 \quad (0 \le x \le z_{\mathrm{cl}}), \qquad L(x) \le 1 \quad (0 \le x \le z_{\mathrm{cl}}), \qquad L(x) \le 0 \quad (\xi \le x \le 1),
   $$
   set $q_{\mathrm{cl}} := E[L(X)]$, $V := E[P(X)^2]$, $W := E[P(X) b]$, and $\bar{P}_{\mathrm{cl}} := P_{\mathrm{cl}}^{-1}\sum_{i=0}^{d-1} p_i P(x_i) \ge 1$. Then
   $$
   q_{\mathrm{cl}} \le P_{\mathrm{cl}} \le V,
   \tag{4.3}
   $$
   and whenever $q_{\mathrm{cl}} > 0$,
   $$
   |\delta_{\mathrm{cl}} - W / V|^2 \le C\left(\frac{1}{P_{\mathrm{cl}}} - \frac{2\bar{P}_{\mathrm{cl}}}{V} + \frac{1}{V}\right) \le C\left(\frac{1}{q_{\mathrm{cl}}} - \frac{1}{V}\right).
   \tag{4.4}
   $$
   In particular, on any coalescing $d$-fold cluster ($x_0, \dots, x_{d-1} \to x_* < \xi$), choosing Chebyshev filters $P = U_k$ and $L = L_k$ on $[\xi, 1]$ yields $q_{\mathrm{cl}} \to d p_*$ and $V \to d p_*$ exponentially in $k$, so $1/q_{\mathrm{cl}} - 1/V \to 0$ exponentially. Whenever a symmetry group $G_{\mathrm{sym}}$ commutes with $S$ and $A$ and acts transitively on the $d$ cluster states ($d_0 = \dots = d_{d-1}$), we have $\delta = \delta_{\mathrm{cl}}$ identically, so the single-state multiplicity obstruction $(d-1)/(d p_*)$ of `#6436` Eqs. (5) & (8) vanishes completely even when $C_* > \|f\|_2^2$.

### Proof of Theorem 4

**Part 1.** Since $Q_j = R_{j+1}/R_j \le p_0$, we have
$$
M_j = \frac{R_j}{Q_j^{j+1}} \ge \frac{R_j}{p_0^{j+1}} = d + \sum_{i \ge d} \left(\frac{p_i}{p_0}\right)^{j+1} \ge d + \left(\frac{p_d}{p_0}\right)^{j+1} \ge d,
$$
proving (4.1). If $Q_j \ge c > 0$ and $M_j - d \le b < 1$, then $p_0 \ge Q_j \ge c$ and $(p_d/p_0)^{j+1} \le M_j - d \le b$, so $p_d/p_0 \le b^{1/(j+1)} = \theta_d < 1$. Conversely, if $p_0 \ge c > 0$ and $p_d / p_0 \le \theta_d < 1$, define $e_j^{(d)} := \frac{1}{d}\sum_{i \ge d}(p_i/p_0)^{j+1} \le \frac{1 - d p_0}{d p_0} \theta_d^j \le \frac{\theta_d^j}{d c}$. Then $R_j = d p_0^{j+1}(1 + e_j^{(d)})$, $Q_j = p_0 \frac{1 + e_{j+1}^{(d)}}{1 + e_j^{(d)}} \ge \frac{p_0}{1 + e_j^{(d)}}$, and
$$
M_j = \frac{R_j}{Q_j^{j+1}} \le d (1 + e_j^{(d)})^{j+2} \le d\left(1 + \frac{\theta_d^j}{d c}\right)^{j+2} \longrightarrow d \qquad (j \to \infty),
$$
since $(j+2)\theta_d^j \to 0$ exponentially. Choosing $j$ sufficiently large makes $Q_j \ge c/2 > 0$ and $M_j - d \le 1/2 < 1$ uniformly, proving the equivalence.

For (4.2), write $m^{[l]} - \bar{d}_{\mathrm{cl}} = \langle b, v^{(l,d)} \rangle_{\ell^2(p)}$ where $v^{(l,d)}_i := \frac{p_i^l}{R_l} - \frac{\mathbf{1}_{\{i < d\}}}{d p_0}$. Since $R_l = d p_0^{l+1}(1 + e_l^{(d)})$ and $R_{2l} = d p_0^{2l+1}(1 + e_{2l}^{(d)})$,
$$
\|v^{(l,d)}\|_{\ell^2(p)}^2 = \frac{R_{2l}}{R_l^2} - \frac{2}{d p_0}\cdot\frac{d p_0^{l+1}}{R_l} + \frac{1}{d p_0} = \frac{1}{d p_0} \cdot \frac{e_{2l}^{(d)} + (e_l^{(d)})^2}{(1 + e_l^{(d)})^2}.
$$
From (4.1), $d e_j^{(d)} \le M_j - d \le b = \theta_d^{j+1}$, so $e_j^{(d)} \le \theta_d^{j+1}/d$. For $l \ge j$, $e_l^{(d)} \le \theta_d^{l-j} e_j^{(d)} \le \theta_d^{l+1}/d$ and $e_{2l}^{(d)} \le \theta_d^{2l-j} e_j^{(d)} \le \theta_d^{2l+1}/d$. Hence
$$
|m^{[l]} - \bar{d}_{\mathrm{cl}}|^2 \le \frac{C}{d c}\bigl(e_{2l}^{(d)} + (e_l^{(d)})^2\bigr) \le \frac{C}{d c}\left(\frac{\theta_d^{2l+1}}{d} + \frac{\theta_d^{2l+2}}{d^2}\right) = \frac{C\,\theta_d(1 + \theta_d/d)}{d^2 c}\,\theta_d^{2l},
$$
proving (4.2).

**Part 2.** Since $L(x_i) \le 1$ for $0 \le i < d$ and $L(x_i) \le 0$ for $i \ge d$,
$$
q_{\mathrm{cl}} = E[L(X)] = \sum_{i=0}^{d-1} p_i L(x_i) + \sum_{i \ge d} p_i L(x_i) \le \sum_{i=0}^{d-1} p_i = P_{\mathrm{cl}}.
$$
Since $P(x_i) \ge 1$ for $0 \le i < d$, we have $\bar{P}_{\mathrm{cl}} \ge 1$, and by Cauchy–Schwarz / Jensen on the cluster,
$$
V = E[P(X)^2] \ge \sum_{i=0}^{d-1} p_i P(x_i)^2 \ge P_{\mathrm{cl}} \bar{P}_{\mathrm{cl}}^2 \ge P_{\mathrm{cl}},
$$
proving (4.3). Finally, $\delta_{\mathrm{cl}} - W/V = \langle b, \frac{\mathbf{1}_{\{i < d\}}}{P_{\mathrm{cl}}} - \frac{P(X)}{V} \rangle_{\ell^2(p)}$, and
$$
\left\|\frac{\mathbf{1}_{\{i < d\}}}{P_{\mathrm{cl}}} - \frac{P(X)}{V}\right\|_{\ell^2(p)}^2 = \frac{1}{P_{\mathrm{cl}}} - \frac{2}{V P_{\mathrm{cl}}} \sum_{i=0}^{d-1} p_i P(x_i) + \frac{E[P^2]}{V^2} = \frac{1}{P_{\mathrm{cl}}} - \frac{2\bar{P}_{\mathrm{cl}}}{V} + \frac{1}{V} \le \frac{1}{q_{\mathrm{cl}}} - \frac{1}{V},
$$
since $\bar{P}_{\mathrm{cl}} \ge 1$ and $P_{\mathrm{cl}} \ge q_{\mathrm{cl}} > 0$. Cauchy–Schwarz gives (4.4). If $G_{\mathrm{sym}}$ commutes with $S$ and $A$ and acts transitively on the $d$ cluster eigenvectors, then $\langle i | A | i \rangle = \langle 0 | A | 0 \rangle$ and $\Lambda_i = \Lambda_0$ (or $d_i = d_0$ for all $0 \le i < d$), so $\bar{d}_{\mathrm{cl}} = d_0$ and $\delta_{\mathrm{cl}} = \delta$. $\square$

---

## 5. Exact Rational Verification

All four theorems, all sharpness witnesses, all quantitative comparisons against `#4762` and `#6436`, and 6 failing negative controls are verified deterministically in exact rational arithmetic (`fractions.Fraction`, zero floats) by `verify_certificate.py` (which rejects `python3 -O` with exit code `2`).
