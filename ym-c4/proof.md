# YM-C4: Sharpened Mixed-Boundary Test, Explicit-Constant Generalized 3D Rectangle Bounds, Linear-Scale & $O(b^{-2})$ Wide-Cylinder Winding Spectra, and All-$b$ Necessary Scale for 3D $SU(2)$ and $SU(3)$ Wilson Theory

**Target:** [PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C4 · 3D $SU(2)$ and $SU(3)$ weak-coupling plaquette decay](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/)
**Predecessors:** Accepted solutions [`#6601`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6601) and [`#6883`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6883) (Denis Titov).
**Scope:** Partial result advancing both the sufficient mixed-boundary criterion of `#6601` and the unconditional rectangle, winding-spectrum, finite-time center-sector, and periodic-limit bounds of `#6883`, with every constant derived from first principles and certified in exact rational arithmetic. Unconditional weak-coupling exponential decay of the neutral spatial plaquette in every free-box limit remains open.

---

## 1. Model, Conventions, and Notation

We match the exact conventions of `YM-C4`, `#6601`, and `#6883`:

- **Lattice & Group:** Three-dimensional hypercubic lattice at unit spacing; compact Lie group $G = SU(N)$ with $N \in \{2, 3\}$ in the defining $N$-dimensional unitary representation, equipped with product probability Haar measure $\prod_e dU_e$ (one oriented link variable $U_e \in SU(N)$ per unoriented edge, with $U_{e^{-1}} = U_e^*$).
- **Isotropic Wilson Action:** Weight $\exp\bigl(b \sum_p \operatorname{Re}\operatorname{Tr} U_p\bigr)$ with coupling $b \ge 1$, counting each unoriented elementary square (plaquette) $p$ once, using the real unnormalized defining trace $\operatorname{Re}\operatorname{Tr} U_p \in [-N, N]$. Boundary plaquettes on free faces carry full weight $b$.
- **Boundary Types & Lengths:** A coordinate of length $d$ (counted in edges) is either a free interval $F$ ($d + 1$ vertices) or a periodic circle $P$ ($d$ vertices, $d \ge 3$).
- **Transfer Operator:** For a fixed transfer axis and transverse section $\Sigma$ (type $\mathrm{FF}, \mathrm{FP}, \mathrm{PF},$ or $\mathrm{PP}$), let $V(X)$ be the spatial Boltzmann weight on $\Sigma$, $a = \sqrt{V}$, and define the raw transfer operator $R$ on $L^2(SU(N)^{E(\Sigma)})$ with kernel
  $$R(X, Y) = a(X)a(Y)\exp\Bigl(b \sum_e \operatorname{Re}\operatorname{Tr}(X_e Y_e^*)\Bigr).$$
  Let $\Pi$ be the Haar projection onto vertex-gauge-invariant functions (the physical subspace) and $T = \Pi R \Pi$. As established in `#6601` and `#6883`, $R$ and $T$ are positive semidefinite, compact, and trace class; $T$ has a simple strictly positive top eigenvalue $\lambda > 0$ with normalized positive physical eigenfunction $\Omega$. In temporal gauge,
  $$Z_F(t) = \langle a, T^t a \rangle = \lambda^t \langle \Omega, a \rangle^2 (1 + B_t), \qquad Z_P(t) = \operatorname{Tr}(T^t) = \lambda^t (1 + R_t),$$
  where $K = T / \lambda$, $u = a / \langle \Omega, a \rangle$, $r_i \in [0, 1)$ are the physical excited eigenvalues of $K$, $R_t = \sum_i r_i^t$, and $B_t = \sum_i |\langle v_i, u \rangle|^2 r_i^t$.
- **Mixed-Boundary Ratio:** For integer $t \ge 1$ and transverse section $\Sigma$,
  $$p(t; \Sigma) := \frac{Z_F(t) Z_P(t)}{Z_F(2t)} - 1 = \frac{(1 + B_t)(1 + R_t)}{1 + B_{2t}} - 1 \ge 0.$$
- **Normalized Spatial Plaquette:** $P = \operatorname{Re}\operatorname{Tr} U_p / N \in [-1, 1]$ at a fixed spatial plaquette $p$.
- **Natural Logarithm:** $\log$ denotes the natural logarithm throughout.

---

## 2. Main Theorems and Comparison vs. `#6601` and `#6883`

### Summary Comparison Table

| Quantity / Result | `#6601` (accepted) | `#6883` (accepted) | **This work** | Advance |
|---|---|---|---|---|
| Sufficient test threshold $\rho_{\max}$ | $1/25 = 0.04000$ | *(reuses `#6601`)* | **$83/2000 = 0.04150$** (crit. $0.04160$) | **+3.75% wider** threshold |
| Sufficient test contraction $q(\rho)$ | $24\rho$ | *(reuses `#6601`)* | **$g(g(\rho))^2 / \rho$** ($16\rho + O(\rho^2)$) | **33.3% smaller** as $\rho \to 0^+$; **1.375×** larger gap at $\rho = 1/25$ |
| 3D rectangle side restriction ($D_{m,x}(n)$) | $O(u^{3/2}/b)$ | $\min(D_x, D_t) \ge m/2$, $m \le b$, unquantified $C_N$ | **Unrestricted $m \ge 1$** ($1 \le n < D_x$, $D_t \ge \max(3, \lceil n/1024\rceil+1)$); **$C_2 = 72\,000$, $C_3 = 162\,000$** | Removes $m \le 2\min(D_x,D_t)$ and $m \le b$; **explicit** $C_N$ |
| Winding eigenvalue $r_{\mathrm{w}}$ range | $6 \le L \le c_0\sqrt{b}$ ($1 - C/\sqrt{b}$) | $6 \le L \le c' b/\log(2+b)$ ($1 - C/b$) | **Up to linear scale $L \le c_0(N)\, b$** ($c_0(2) = \frac{1}{316\,800}$, $c_0(3) = \frac{1}{1\,069\,200}$) | Extends beyond $b/\log b$ to **linear in $b$** |
| Wide-cylinder winding gap $1 - r_{\mathrm{w}}(L, d_y)$ | $O(1/\sqrt{b})$ | $O(1/b)$ (square $d_y = L$) | **$O\bigl(L\log(2+L/2)/b^2\bigr)$** ($28 N^4 C_N L \log(2+L/2) / b^2$) | **Full extra power of $1/b$** ($O(b^{-2})$ at fixed $L$) |
| Finite-time $\theta_{\ne 0}$ error (wide cylinder) | — | $O(L\log(2+L)/b + \sqrt{L/b})$ | **$O\bigl((s^2\log(2+s)/b^2)^{1/3}\bigr)$** | **$O(b^{-2/3})$ vs. $O(b^{-1/2})$** at fixed $s$ |
| Necessary-scale tolerance range $\rho < \rho_{\mathrm{crit}}(N)$ | $\rho \le 1/25$, $s \ge c_1\sqrt{b}$ | $\rho \le 1/25$, large $b$, unquantified $c$ | **$\rho < 1/7$ ($SU(2)$), $\rho < 2/25$ ($SU(3)$)**; **all $b \ge 1$**, explicit $c(N,\rho)$ | **3.57× / 2× wider** $\rho$; removes "large $b$" |
| Periodic-limit Wilson loop upper bound | — | Unquantified $C, c$ | **Explicit $25\,200$ ($SU(2)$), $37\,800$ ($SU(3)$)** and explicit $a_b$ | Fully quantitative |

---

### Theorem 1 (Sharpened Mixed-Boundary Sufficient Test)
Let $g(x) := [(1 + x)(1 + x^2)]^2 - 1 = 2x + 3x^2 + 4x^3 + 3x^4 + 2x^5 + x^6$, and define the adaptive contraction factor
$$q(\rho) := \frac{g(g(\rho))^2}{\rho} \qquad (\rho > 0).$$
Then for every $0 < \rho \le \rho_{\max} := \frac{83}{2000} = 0.0415$ (in particular $\rho = \frac{10}{241}$ and every $\rho \le \frac{1}{25}$), we have $3\,g(g(\rho))^2 < 1$ and $q(\rho) < 1$. Suppose that at some integer $s \ge 3$ and coupling $b > 0$ for $G = SU(2)$ or $SU(3)$, all three $2s \times 2s$ sections $\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PP}\}$ satisfy
$$\max_{\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PP}\}} p(s; \Sigma) \le \rho.$$
Then:
1. All rectangular free-box exhaustions converge to the same local limit state $\mu$, which agrees with the periodic-cube limit.
2. Every physical excited eigenvalue $r_i$ on every rectangular section of type $\mathrm{FF}, \mathrm{FP}, \mathrm{PF}, \mathrm{PP}$ with both side lengths at least $2s$ satisfies $r_i \le e^{-m(\rho)}$, where
   $$m(\rho) := \frac{1}{s} \log\frac{1}{q(\rho)} = \frac{1}{s} \log\frac{\rho}{g(g(\rho))^2} > 0.$$
3. For the normalized real spatial plaquette $P = \operatorname{Re}\operatorname{Tr} U_p / N$ and every integer $t \ge 1$,
   $$0 \le \operatorname{Cov}_\mu(P(0), P(t e_0)) \le e^{-m(\rho) t}.$$
4. For every $\rho \in (0, 1/25]$, $q(\rho) < 24\rho$ strictly, so $m(\rho) > \frac{1}{s}\log\frac{1}{24\rho}$ strictly (at $\rho = 1/25$, $q(1/25) \approx 0.945404 < 24/25 = 0.96$, giving a $1.375\times$ larger mass gap; as $\rho \to 0^+$, $q(\rho)/\rho \to 16$, reducing the contraction factor by $33.3\%$).

---

### Theorem 2 (Explicit-Constant Generalized 3D Rectangle Estimate)
Let $G = SU(N)$ ($N \in \{2, 3\}$) and $b \ge 1$ on a 3D lattice with two periodic axes $x, t$ of periods $D_x, D_t \ge 3$ and a third axis $y$ (free or periodic). Fix any $y$-interval of length $m \ge 1$ (non-wrapping if $y$ is periodic) and any $x$-lag $n$ satisfying
$$1 \le n < D_x, \qquad D_t \ge \max\bigl(3,\; \lceil n / 1024 \rceil + 1\bigr).$$
(In particular, there is **no** upper bound on $m$ relative to $D_x, D_t,$ or $b$, and the condition on $D_t$ holds automatically whenever $D_t \ge n$.) Let $D_{m,x}(n) := \mathbb{E}\|I - U_{m \times n}\|_F^2$ be the expected squared Frobenius defect of the $m \times n$ rectangle. Then
$$D_{m,x}(n) \le C_N \frac{\max(m, n)\,\log\bigl(2 + \min(m, n)\bigr)}{b}, \qquad C_2 = 72\,000,\quad C_3 = 162\,000.$$
The same holds on exchanging $x$ and $t$.

---

### Theorem 3 (Linear-Scale & $O(b^{-2})$ Wide-Cylinder Winding Bounds, $O(b^{-2/3})$ Trace Fraction, and All-$b$ Necessary Scale)
Let $G = SU(N)$ ($N \in \{2, 3\}$), $b \ge 1$, and consider the spatial cylinder $\Sigma_{L, d_y} = S^1_L \times [0, d_y]_y$ with even circumference $L \ge 6$ and free width $d_y \ge L$. Let $r_{\mathrm{w}}(L, d_y) \in [0, 1)$ denote the largest physical eigenvalue ratio $T / \lambda$ in the fundamental ($q = 1 \pmod N$) spatial center-charge sector. For any integer $W \in \{1, \dots, d_y + 1\}$, define the band-averaged winding observable $f_W := W^{-1} \sum_{y=0}^{W-1} \operatorname{Tr} H_y$, where $H_y$ is the straight $x$-winding holonomy at row $y$.

1. **Linear-Scale Infinite-Time Winding Bound (extending beyond $b/\log(2+b)$ up to linear scale $L \le c_0(N) b$):**
   Let $c_0(N) := \frac{5}{11 N C_N}$ ($c_0(2) = \frac{1}{316\,800}$, $c_0(3) = \frac{1}{1\,069\,200}$). For **every** even $L$ with $6 \le L \le c_0(N) b$ and **every** $d_y \ge L$, setting $W_* := \min\bigl(d_y + 1,\; \lfloor \exp(b / (2 N C_N L)) \rfloor - 1\bigr)$ when $W_* \le L/2 + 1$ gives $W_* \ge 2$, $\mathbb{E}|f_{W_*}|^2 \ge 1/2$, and
   $$1 - r_{\mathrm{w}}(L, d_y) \le \frac{7 N^3 L}{2 W_* b}, \qquad C_h^\infty(f_{W_*}) \ge \frac{1}{2}\,r_{\mathrm{w}}(L, d_y)^h \quad (\forall h \ge 1).$$
   In particular, at any fixed linear ratio $L = \alpha b$ ($0 < \alpha \le c_0(N)$), $1 - r_{\mathrm{w}}(L, d_y) \le \frac{7 N^3 \alpha}{2 (\lfloor e^{1/(2 N C_N \alpha)}\rfloor - 1)} < 1$ uniformly as $b \to \infty$.

2. **Wide-Cylinder $O(L\log(2+L/2)/b^2)$ Winding Gap:**
   For every even $6 \le L \le \frac{b}{4 N C_N \log(2 + L/2)}$ and every $d_y \ge L$, choosing $W := \min\bigl(d_y + 1,\; \lfloor \frac{b}{4 N C_N \log(2 + L/2)} \rfloor\bigr)$ gives
   $$1 - r_{\mathrm{w}}(L, d_y) \le \frac{7 N^3 L}{2 W b}.$$
   Whenever $d_y + 1 \ge \lfloor \frac{b}{4 N C_N \log(2 + L/2)} \rfloor$ (including the infinite-width strip limit $d_y \to \infty$), this simplifies to
   $$1 - r_{\mathrm{w}}(L, d_y) \le \frac{28 N^4 C_N \, L \log(2 + L/2)}{b^2},$$
   with explicit constants $28 \cdot 2^4 \cdot 72\,000 = 32\,256\,000$ ($SU(2)$) and $28 \cdot 3^4 \cdot 162\,000 = 367\,416\,000$ ($SU(3)$).

3. **Finite-Time Center-Charge Trace Fraction (Square and Wide Cylinders):**
   At finite periodic time $M = s \ge 3$ with $L = 2s \le \frac{b}{2N}$, let $\theta_{\ne 0} := \sum_{q=1}^{N-1} \operatorname{Tr}(P_q T^s) / Z_P(s)$.
   - On the square cylinder ($d_y = L$, choosing $W = L + 1$):
     $$\theta_{\ne 0} \ge \frac{N - 1}{N^3} - \frac{4(N - 1) C_N}{N^2} \frac{s \log(2 + s)}{b} - \frac{(N - 1)\sqrt{21}}{4\sqrt{N}} \sqrt{\frac{2s}{b}}.$$
   - On a wide cylinder with $d_y + 1 \ge W_{\mathrm{opt}} := \lceil (s^2 b / \log^2(2 + s))^{1/3} \rceil \ge s + 2$:
     $$\theta_{\ne 0} \ge \frac{N - 1}{N^3} - \left(\frac{4(N - 1) C_N}{N^2} + \frac{(N - 1)\sqrt{21}}{2\sqrt{N}}\right) \left(\frac{s^2 \log(2 + s)}{b^2}\right)^{1/3}.$$

4. **Unconditional All-$b \ge 1$ Necessary Scale for Every $\rho < \rho_{\mathrm{crit}}(N)$:**
   Set $\rho_{\mathrm{crit}}(2) := \frac{1}{7}$ and $\rho_{\mathrm{crit}}(3) := \frac{2}{25}$. For **every** $\rho \in (0, \rho_{\mathrm{crit}}(N))$, define $\Delta(N, \rho) := \frac{N - 1}{N^3} - \frac{\rho}{1 + \rho} > 0$ and
   $$c(N, \rho) := \min\left(\frac{N^2 \Delta(N, \rho)}{8(N - 1) C_N},\; \frac{2 N \Delta(N, \rho)^2}{21(N - 1)^2}\right) > 0.$$
   Then for **every** $b \ge 1$ and **every** integer $s \ge 3$ (with **no** "sufficiently large $b$" hypothesis), on the square cylinder $\Sigma = \mathrm{FP}$ of side $L = 2s$,
   $$\frac{Z_F(s) Z_P(s)}{Z_F(2s)} - 1 \le \rho \quad \Longrightarrow \quad s > c(N, \rho)\,\frac{b}{\log(2 + b)}.$$
   Explicitly, at $\rho = \frac{1}{25}$ we have $c(2, \frac{1}{25}) = \frac{1}{1\,664\,000}$ and $c(3, \frac{1}{25}) = \frac{1}{8\,087\,040}$; at our widened threshold $\rho = \frac{83}{2000}$ we have $c(2, \frac{83}{2000}) = \frac{473}{799\,872\,000}$ and $c(3, \frac{83}{2000}) = \frac{77}{647\,896\,320}$.

---

### Theorem 4 (Explicit-Constant Periodic-Limit Wilson Loop Upper Bound)
Let $\mu_{\mathrm{per}}$ be any subsequential local limit of 3D periodic Wilson tori at coupling $b \ge 1$ for $G = SU(N)$ ($N \in \{2, 3\}$), and let $w(R, T) := \mathbb{E}_{\mu_{\mathrm{per}}}[\operatorname{Re}\operatorname{Tr} U_{R \times T}] / N$ with $m = \min(R, T)$, $n = \max(R, T)$. Set $a_b := \left\lfloor \frac{N b}{C_N \log(2 + b)} \right\rfloor$. Whenever $a_b \ge 1$, $0 < w(R, T) \le 1$ for all $R, T \ge 1$, and
$$-\log w(R, T) \le \begin{cases} \dfrac{7 C_N}{10 N} \dfrac{n \log(2 + m)}{b}, & 1 \le m \le a_b, \\[10pt] \dfrac{7 C_N}{10 N} \dfrac{m n \log(2 + a_b)}{a_b\, b}, & m > a_b, \end{cases}$$
with explicit prefactors $\frac{7 C_2}{20} = 25\,200$ ($SU(2)$) and $\frac{7 C_3}{30} = 37\,800$ ($SU(3)$).

---

## 3. Proofs

### 3.1 Proof of Theorem 1
We retain the transfer-matrix setup and enlargement inequality (1)–(5) of `#6601` (`1-test.md`).

1. **Doubling Bound ($p(2t) \le p(t)^2$ for $p(t) \le 1/\sqrt{3}$):**
   Drop the subscript $t$. Since $0 \le r_i < 1$, we have $R_{2t} \le R^2$, $B_{2t} \le R B$, and $R \le p$. From $1 + p = \frac{(1+B)(1+R)}{1+B_{2t}} \ge \frac{(1+B)(1+R)}{1+RB}$, rearranging yields $B(1 - pR) \le p - R$, hence $B \le \frac{p - R}{1 - pR}$ for $p < 1$. Therefore
   $$p(2t) = \frac{(1+B_{2t})(1+R_{2t})}{1+B_{4t}} - 1 \le R^2 + (1 + R^2) R B \le R^2 + (1 + R^2) R \frac{p - R}{1 - pR}.$$
   Subtracting from $p^2$:
   $$p^2 - R^2 - (1 + R^2) R \frac{p - R}{1 - pR} = \frac{p - R}{1 - pR}\Bigl[(p + R)(1 - pR) - R(1 + R^2)\Bigr] = \frac{p - R}{1 - pR}\bigl(p - p^2 R - p R^2 - R^3\bigr).$$
   Since $0 \le R \le p$, we have $p^2 R + p R^2 + R^3 \le 3 p^3 \le p$ whenever $3 p^2 \le 1$ (i.e., $p \le 1/\sqrt{3}$). Thus $p(2t) \le p^2$.

2. **Adaptive Dyadic Induction:**
   Suppose $p(n; \Sigma) \le x$ for all transverse sides $d_1, d_2 \in [2s, 2n]$ and all boundary types $\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PF}, \mathrm{PP}\}$. By `#6601` eq. (5) applied with $q = d / (2n) \le 2$ first to $d_1 \in [2s, 4n]$ and then to $d_2 \in [2s, 4n]$, we obtain $p(n; \Sigma) \le g(g(x))$ for all $d_1, d_2 \in [2s, 4n]$ and all boundary types.
   Let $h(x) := g(g(x))^2$. Because $g(x) = 2x + 3x^2 + 4x^3 + 3x^4 + 2x^5 + x^6$ has all nonnegative coefficients and $g(0) = 0$, $g(g(x)) = 4x + O(x^2)$ also has nonnegative coefficients, so $q(x) = h(x)/x = (g(g(x))/x)^2 \cdot x$ is strictly increasing on $(0, \infty)$.
   Fix any $\rho \in (0, \rho_{\max}]$ with $\rho_{\max} = \frac{83}{2000}$. Exact rational arithmetic verifies $3 g(g(\rho_{\max}))^2 < 1$ and $q(\rho_{\max}) < 1$; by monotonicity, $3 g(g(\rho))^2 < 1$ and $q(\rho) < 1$ hold for all $\rho \in (0, \rho_{\max}]$.
   Define $x_k := \rho \cdot q(\rho)^{2^k - 1}$ for $k \ge 0$, and $n_k := 2^k s$. For $k = 0$, $x_0 = \rho$. Assuming $p(n_k; \Sigma) \le x_k$ for $d_1, d_2 \in [2s, 2n_k]$, since $x_k \le \rho$ we have $g(g(x_k)) \le g(g(\rho)) < 1/\sqrt{3}$, so the doubling bound applies at time $n_k$ on $[2s, 4n_k]^2$:
   $$p(n_{k+1}; \Sigma) \le g(g(x_k))^2 = x_k \cdot q(x_k) \le x_k \cdot q(\rho) \cdot \frac{x_k}{\rho} = \rho \cdot q(\rho)^{2(2^k - 1) + 1} = x_{k+1},$$
   where we used that $q(x)/x = (g(g(x))/x)^2$ is increasing on $(0, \infty)$, so $q(x_k)/x_k \le q(\rho)/\rho$, i.e. $q(x_k) \le \frac{x_k}{\rho} q(\rho)$.
   With $m(\rho) := \frac{1}{s}\log\frac{1}{q(\rho)}$, this gives $x_k = \frac{\rho}{q(\rho)} e^{-m(\rho) n_k}$.
   Taking $k \to \infty$ at any fixed section with sides $\ge 2s$ gives $r_i^{n_k} \le R_{n_k} \le p(n_k; \Sigma) \le \frac{\rho}{q(\rho)} e^{-m(\rho) n_k}$, so $r_i \le e^{-m(\rho)}$.
   The uniform bound (7) of `#6601` and the free-box convergence and covariance arguments of `#6601` (`2-limits.md`) then apply verbatim with $m = m(\rho)$, yielding claims 1–3.
   Finally, since $q(x)/x$ is strictly increasing and exact rational arithmetic checks $q(1/25) < \frac{946}{1000} < \frac{24}{25} = 24 \cdot \frac{1}{25}$, we have $q(\rho) < 24\rho$ for every $\rho \in (0, 1/25]$, and $\lim_{\rho \to 0^+} q(\rho)/\rho = (g'(0)^2)^2 = 4^2 = 16$. $\square$

---

### 3.2 Proof of Theorem 2

#### Lemma 2.1 (Explicit One-Step Gaussian Perturbation Bound)
*Let $A$ be a probability average of edge-simple path products on a single time slice, each of length at most $\frac{b}{2N}$, with edge-use probabilities $p_e$. Then for $b \ge 1$ and $G = SU(N)$,*
$$D_A(1) \le K_N \frac{\sum_e p_e^2}{b}, \qquad K_N := \frac{7}{2} N^2 \quad (K_2 = 14,\; K_3 = \tfrac{63}{2}).$$
*Similarly, if $f$ is a probability average of unnormalized traces $\operatorname{Tr}(P)$ of edge-simple closed paths of length at most $\frac{b}{2N}$ (possibly with different base points), then*
$$D_f(1) := \mathbb{E}|f(0) - f(1)|^2 \le \frac{7}{2} \frac{N^3}{b} \sum_e p_e^2.$$

*Proof.* On a periodic axis of period $D \ge 3$, the adjacent-slice density with $\exp(b X \cdot Y)$ factored out has positive semidefinite kernel $M(X, Y) = a(X)(R^{D-1}\Pi)(Y, X) a(Y)$ (where $X \cdot Y = \sum_e \operatorname{Re}\operatorname{Tr}(X_e Y_e^*)$ is the real Euclidean inner product on $\mathbb{R}^{2N^2 |E|}$). Introducing independent standard real Gaussian matrices $\xi_e$ (i.e. $2N^2$ i.i.d. $\mathcal{N}(0, 1)$ real/imaginary entries per edge) and setting $\Phi(X, z) := e^{\sqrt{b} X \cdot z - b|X|^2/2}[A(z/\sqrt{b} - X) - A(X)]$, integrating $\operatorname{Re}\operatorname{Tr}(\Phi(X, z)\Phi(Y, z)^*)$ against $M(X, Y)\,dX\,dY\,d\gamma(z) \ge 0$ shifts $z = \sqrt{b}(X + Y) + \xi$ and uses edge multilinearity of $A$ (so $\mathbb{E}_\xi[A(Y + \xi/\sqrt{b}) - A(Y)] = 0$) plus Cauchy–Schwarz and translation invariance to give
$$D_A(1) \le \mathbb{E}_{X, \xi}\|A(X + \xi/\sqrt{b}) - A(X)\|_F^2.$$
For any two edge-simple paths $P_1, P_2$ sharing $k \le \frac{b}{2N}$ unoriented edges, integrating out non-shared noises first leaves only the $k$ shared edges perturbed. Since $\mathbb{E}[\xi_e \xi_e^*] = \mathbb{E}[\xi_e^* \xi_e] = 2N I_N$, each noisy unitary $W_e = U_e + \xi_e/\sqrt{b}$ satisfies $\mathbb{E}[W_e W_e^*] = (1 + 2N/b) I_N$. By independence and Cauchy–Schwarz, the covariance of $P_1(X + \xi/\sqrt{b}) - P_1(X)$ and $P_2(X + \xi/\sqrt{b}) - P_2(X)$ is at most
$$N\Bigl[\Bigl(1 + \frac{2N}{b}\Bigr)^k - 1\Bigr] \le N\bigl(e^{2Nk/b} - 1\bigr).$$
Because $0 \le \frac{2Nk}{b} \le 1$ and $u \mapsto e^u - 1$ is convex on $[0, 1]$, we have $e^u - 1 \le (e - 1) u$. Since $e < \sum_{j=0}^7 \frac{1}{j!} + \frac{1}{7 \cdot 7!} < \frac{11}{4}$, we have $2(e - 1) < \frac{7}{2}$, giving
$$N\bigl(e^{2Nk/b} - 1\bigr) \le 2(e - 1) N^2 \frac{k}{b} \le \frac{7}{2} N^2 \frac{k}{b}.$$
Averaging over independent draws of $P_1, P_2$ replaces $k$ by $\sum_e p_e^2$. For the scalar trace version, $|\operatorname{Tr} M|^2 \le N \|M\|_F^2$ multiplies the bound by $N$. $\square$

#### Proof of Theorem 2 (Strong Induction on $m$ with Explicit $J = 1024$ and $C_N$)
Set $J := 1024 = 32^2$, $C_2 := 72\,000$, and $C_3 := 162\,000$. We prove $D_{m,x}(n) \le C_N \frac{\max(m, n)\log(2 + \min(m, n))}{b}$ simultaneously in $x$ and $t$ by strong induction on $m \ge 1$.

- **Case 1 ($m > \frac{b}{4N}$):** Since $\|I - U\|_F \le 2\sqrt{N}$, we always have $D_{m,x}(n) \le 4N$. Using $\log(2 + \min(m, n)) \ge \log 3 > 1$ (as $e < 3$) and $m > \frac{b}{4N}$,
  $$D_{m,x}(n) \le 4N < 16 N^2 \frac{m \log(2 + \min(m, n))}{b} \le C_N \frac{\max(m, n)\log(2 + \min(m, n))}{b},$$
  since $16 \cdot 4 = 64 < 72\,000$ and $16 \cdot 9 = 144 < 162\,000$.
- **Case 2 ($m \le \frac{b}{4N}$ and $n > m$):** Since $n < D_x$, concavity of $\ell \mapsto D_{m,x}(\ell)$ on $[0, D_x - 1]$ with $D_{m,x}(0) = 0$ (from the nonnegative raw transfer expansion in `#6883` Part 2) gives $D_{m,x}(n) \le \frac{n}{m} D_{m,x}(m)$. Applying Case 3/4 to $(m, m)$ (noting $m < n < D_x$ and $D_t \ge \max(3, \lceil n/J \rceil + 1) \ge \max(3, \lceil m/J \rceil + 1)$) yields $D_{m,x}(n) \le C_N \frac{n \log(2 + m)}{b}$.
- **Case 3 ($m \le \frac{b}{4N}$ and $1 \le n \le \min(m, 2J - 1)$):** The straight $y$-path of length $m \le \frac{b}{4N} < \frac{b}{2N}$ has $\sum_e p_e^2 = m$. Lemma 2.1 and concavity give
  $$D_{m,x}(n) \le n D_{m,x}(1) \le K_N \frac{m n}{b} \le \left(K_N \frac{2J - 1}{\log(2J + 1)}\right) \frac{m \log(2 + n)}{b},$$
  since $n / \log(2 + n)$ is increasing for $n \ge 1$. With $\log(2J + 1) = \log 2049 > 11 \log 2 > 11 \cdot \frac{693}{1000} > \frac{76}{10}$, exact rational arithmetic certifies $K_N \frac{2J - 1}{76/10} \le C_N$ ($3770.79 < 72\,000$ for $SU(2)$; $8484.28 < 162\,000$ for $SU(3)$).
- **Case 4 ($m \le \frac{b}{4N}$ and $2J \le n \le m$):**
  Start at $h_0 := \lfloor n / 2 \rfloor \ge J = 1024$. Note that $h_0 + 1 < n < D_x$. By concavity of $D_{m,x}$, $\overline{D}_{m,x}(h_0) := h_0^{-1} \sum_{\ell=0}^{h_0 - 1} D_{m,x}(\ell) \ge \frac{h_0 - 1}{2n} D_{m,x}(n)$, so
  $$D_{m,x}(n) \le \frac{2n}{h_0 - 1} \overline{D}_{m,x}(h_0) \le \frac{4n}{n - 3} \overline{D}_{m,x}(h_0) \le c_{\mathrm{conc}}\,\overline{D}_{m,x}(h_0), \qquad c_{\mathrm{conc}} := \frac{4 \cdot 2J}{2J - 3} = \frac{8192}{2045} < \frac{401}{100}.$$
  For any integer $h \ge J$ with $h + 1 < D_x$, let $r = 2^\ell$ be the largest power of two with $r \le h / J$, so $h / (2J) < r \le h / J$. Then:
  - $r + 1 \le \lfloor h/J \rfloor + 1 \le \lceil n / (2J) \rceil + 1 \le D_t$ (so no transverse arc wraps around $t$);
  - $2(r - 1) < 2 h / J \le n / J \le m / J < m$ (so the near and far dyadic fans in $y$ are strictly disjoint);
  - every fan path $B_a$ has length $m + 2j \le m + 2(r - 1) < 2m \le \frac{b}{2N}$ (so Lemma 2.1 applies).
  By the inverse-weight inequality (2) of `#6883` (verified in `verify_certificate.py`), the anchor-mixture identity $2\mathbb{E}_a\mathbb{E}\|U - A_a\|_F^2 = \overline{D}_{m,t}(r)$, and the dyadic fan construction $B_a$ of `#6883` Part 2:
  1. **Exact fan congestion:** In each of the $\ell = \log_2 r$ dyadic stages $k \in \{1, 2, \dots, r/2\}$, each path uses at most $2k$ edges and each edge has probability $p_e \le 2/k$, so $\sum_{e \in \text{stage } k} p_e^2 \le \frac{2}{k} \cdot 2k = 4$. Summing over both fans and the $r$-lane middle segment gives
     $$\sum_e p_e^2 \le \frac{m}{r} + 8 \log_2 r \le \frac{m}{r} + 12 \log(2r) \qquad \Bigl(\text{since } \frac{8}{\log 2} < \frac{8}{693/1000} < 12\Bigr).$$
  2. **Exact swap-rectangle error:** In stage $k \ge 2$ (for $k = 1$, $m' = 0$ costs zero), moving the $k$-step jump crosses a straight $y$-segment of length $m' = k - 1 + (j \bmod k) \le 2k - 2 < r < \min(m, D_x, D_t)$. By the strong induction hypothesis (and concavity if $k > m'$), $D_{m', t}(k) \le C_N \frac{2k \log(2 + k)}{b}$. Summing $\sqrt{D_{m', t}(k)}$ over $k = 2, 4, \dots, r/2$ and multiplying by $2$ for both fans gives
     $$\bigl(\mathbb{E}_a\mathbb{E}\|A_a - B_a\|_F^2\bigr)^{1/2} \le 2\sqrt{2}\sum_{j=1}^{\ell-1} 2^{j/2} \sqrt{\frac{C_N \log(2 + r/2)}{b}} < 2(\sqrt{2} + 1)\sqrt{\frac{2 C_N r \log(2r)}{b}}.$$
     Multiplying by $\sqrt{2}$ for the factor $2$ in (2) gives $\sqrt{2} \cdot 2(\sqrt{2} + 1)\sqrt{2} = 4 + 4\sqrt{2} < 10$ (since $32 < 36$).
  Setting $Y_x(h) := \sqrt{b\,\overline{D}_{m,x}(h)}$, Minkowski's inequality yields the explicit recursion
  $$Y_x(h) \le 10 \sqrt{C_N r \log(2r)} + \sqrt{Y_t(r)^2 + K_N h\Bigl(\frac{m}{r} + 12 \log(2r)\Bigr)}.$$
  Iterating $h_{i+1} = r_i$ (alternating $x$ and $t$) for $k$ steps until $h_k < J$, 1-Lipschitzness of $z \mapsto \sqrt{z^2 + d}$ gives:
  - **Outside sum:** Since $r_i \le (n / (2J)) J^{-i}$ and $2 r_i < 2 + n$,
    $$\sum_{i=0}^{k-1} 10\sqrt{C_N r_i \log(2 r_i)} \le \frac{10}{\sqrt{2}(\sqrt{J} - 1)}\sqrt{C_N\, n \log(2 + n)}.$$
    Multiplying by $\sqrt{c_{\mathrm{conc}}}$ gives coefficient $\alpha := \frac{10}{\sqrt{J} - 1}\sqrt{\frac{c_{\mathrm{conc}}}{2}} < \frac{10}{31}\cdot\frac{142}{100} = \frac{71}{155} < \frac{1}{2}$ on $\sqrt{C_N\, m \log(2 + n)}$.
  - **Inside sum:** Since $k \le \frac{\log h_0}{\log J} \le \frac{\log(2 + n)}{\log J}$, $h_i / r_i < 2J$, $\sum_{i=0}^{k-1} h_i \le \frac{J}{2(J-1)} n \le \frac{J}{2(J-1)} m$, and the terminal term satisfies $Y(h_k)^2 \le K_N m (h_k - 1)/2 \le \frac{K_N (J - 2)}{2 \log(2J + 2)} m \log(2 + n)$ (as $n \ge 2J$), the sum inside the square root is at most $c_{\mathrm{in}}\, m \log(2 + n)$ where
    $$c_{\mathrm{in}} := K_N\left(\frac{2J}{\log J} + \frac{6J}{J - 1} + \frac{J - 2}{2 \log(2J + 2)}\right).$$
  Therefore $\sqrt{b D_{m,x}(n)} \le \bigl(\alpha \sqrt{C_N} + \sqrt{c_{\mathrm{conc}} c_{\mathrm{in}}}\bigr)\sqrt{m \log(2 + n)}$. Exact rational arithmetic with $\log 2 > \frac{693}{1000}$ verifies $B_{\mathrm{ind}} := \frac{c_{\mathrm{conc}} c_{\mathrm{in}}}{(1 - \alpha)^2} \le C_N$ ($70\,379.37 < 72\,000$ for $SU(2)$; $158\,353.59 < 162\,000$ for $SU(3)$), so $\alpha\sqrt{C_N} + \sqrt{c_{\mathrm{conc}} c_{\mathrm{in}}} \le \sqrt{C_N}$, closing the induction. $\square$

---

### 3.3 Proof of Theorem 3

Let $\Sigma_{L, d_y} = S^1_L \times [0, d_y]_y$ with even $L \ge 6$, $d_y \ge L$, and periodic time $M \ge L/2$ (including $M = s = L/2$ and $M \to \infty$). Let $f_W = W^{-1} \sum_{y=0}^{W-1} \operatorname{Tr} H_y$ ($1 \le W \le d_y + 1$), $A_W := \mathbb{E}|f_W|^2$, and $C_h(f_W) := \mathbb{E}[\overline{f_W(0)} f_W(h)]$.

1. **Band-Averaged Norm Lower Bound:**
   By `#6883` eq. (8) ($x$-transfer with adjoint character projection), $\mathbb{E}|\operatorname{Tr} H_y|^2 \ge 1$ for every row $y$. For any two rows $y \ne y' \in \{0, \dots, W-1\}$, set $m = |y - y'| \le W - 1$. Splitting the $x$-circle of length $L$ into two half-arcs of length $n = L/2$ and inserting connecting $y$-segments at $x = 0$ and $x = L/2$ gives $\|H_y - V_0 H_{y'} V_0^*\|_F \le \|I - U_{m \times (L/2)}^{(1)}\|_F + \|I - U_{m \times (L/2)}^{(2)}\|_F$. Since $|\operatorname{Tr} M|^2 \le N \|M\|_F^2$ and $(a + b)^2 \le 2a^2 + 2b^2$, Theorem 2 (valid since $n = L/2 < L = D_x$ and $M \ge L/2 = n$) yields
   $$\mathbb{E}|\operatorname{Tr} H_y - \operatorname{Tr} H_{y'}|^2 \le 4 N D_{m, x}(L/2) \le 4 N C_N \frac{\max(W - 1, L/2)\,\log\bigl(2 + \min(W - 1, L/2)\bigr)}{b}.$$
   By $|f_W|^2 = W^{-1}\sum_y |\operatorname{Tr} H_y|^2 - \frac{1}{2 W^2} \sum_{y, y'} |\operatorname{Tr} H_y - \operatorname{Tr} H_{y'}|^2$,
   $$A_W \ge 1 - 2 N C_N \frac{\max(W - 1, L/2)\,\log\bigl(2 + \min(W - 1, L/2)\bigr)}{b} \qquad (W \ge 2).$$
2. **One-Step Time Difference:**
   The $W$ straight windings $H_0, \dots, H_{W-1}$ have mutually disjoint edges, so $\sum_e p_e^2 = W L \cdot W^{-2} = L / W$. Whenever $L \le \frac{b}{2N}$, Lemma 2.1 gives $2(A_W - C_1(f_W)) = D_{f_W}(1) \le \frac{7 N^3 L}{2 W b}$, hence by concavity in time,
   $$0 \le A_W - C_h(f_W) \le \frac{7 N^3 L h}{4 W b} \qquad (0 \le h < M).$$
3. **Proof of Claims 1 and 2 (Infinite-Time Winding Spectra):**
   Let $M \to \infty$ at fixed $\Sigma_{L, d_y}$. Since $f_W$ carries center charge $1 \pmod N$, $f_W \Omega$ lies in the $q = 1$ sector, and its normalized spectral measure on $[0, r_{\mathrm{w}}(L, d_y)]$ has first moment $C_1^\infty / C_0^\infty = 1 - (C_0^\infty - C_1^\infty)/C_0^\infty \le r_{\mathrm{w}}(L, d_y)$.
   - *Linear-scale regime ($6 \le L \le c_0(N) b = \frac{5}{11 N C_N} b$):* Since $\log 3 < \frac{11}{10}$, we have $\frac{b}{2 N C_N L} > \log 3$, so $\lfloor \exp(b/(2 N C_N L))\rfloor - 1 \ge 2$. Taking $W_* = \min(d_y + 1, \lfloor \exp(b/(2 N C_N L))\rfloor - 1)$ when $W_* \le L/2 + 1$ gives $\max(W_* - 1, L/2) = L/2$ and $\log(2 + W_* - 1) = \log(1 + W_*) \le \frac{b}{2 N C_N L}$, hence $A_{W_*} \ge 1 - \frac{1}{2} = \frac{1}{2}$. Thus $1 - r_{\mathrm{w}}(L, d_y) \le \frac{7 N^3 L / (4 W_* b)}{1/2} = \frac{7 N^3 L}{2 W_* b}$. Jensen's inequality gives $C_h^\infty(f_{W_*}) \ge A_{W_*} r_{\mathrm{w}}^h \ge \frac{1}{2} r_{\mathrm{w}}^h$.
   - *Wide-cylinder $O(b^{-2})$ regime ($6 \le L \le \frac{b}{4 N C_N \log(2 + L/2)}$):* Choosing $W = \min\bigl(d_y + 1, \lfloor \frac{b}{4 N C_N \log(2 + L/2)} \rfloor\bigr)$ gives $2 N C_N \frac{W \log(2 + L/2)}{b} \le \frac{1}{2}$, so $A_W \ge \frac{1}{2}$ and $1 - r_{\mathrm{w}}(L, d_y) \le \frac{7 N^3 L}{2 W b}$. If $d_y + 1 \ge \lfloor \frac{b}{4 N C_N \log(2 + L/2)} \rfloor \ge 2$, then $W \ge \frac{b}{8 N C_N \log(2 + L/2)}$, giving $1 - r_{\mathrm{w}}(L, d_y) \le \frac{28 N^4 C_N L \log(2 + L/2)}{b^2}$.
4. **Proof of Claims 3 and 4 (Finite-Time $\theta_{\ne 0}$ and All-$b$ Necessary Scale):**
   Take $M = s \ge 3$, $L = 2s \le \frac{b}{2N}$, $h = \lfloor s/2 \rfloor$, and $\tau = h/s \in [1/3, 1/2]$. With $X_q := \operatorname{Tr}(P_q T^s |f_W|^2) / Z_P(s)$, we have $\sum_{q=0}^{N-1} X_q = A_W \le N^2$ and $0 \le X_q \le N^2 \theta_q$. By Hölder and weighted AM–GM $(1-\tau)x + \tau y - x^{1-\tau}y^\tau \ge \tau(\sqrt{x} - \sqrt{y})^2$ (as in `#6883` Part 3),
   $$\sum_{q=0}^{N-1} (\sqrt{X_q} - \sqrt{X_{q+1}})^2 \le \frac{A_W - C_h}{\tau} \le 3 \cdot \frac{7 N^3 L (s/2)}{4 W b} = \frac{21 N^3 L^2}{16 W b} =: \varepsilon^2.$$
   - For $N = 2$: $2(\sqrt{X_0} - \sqrt{X_1})^2 = \varepsilon^2$, so $|X_0 - X_1| = |\sqrt{X_0} - \sqrt{X_1}|(\sqrt{X_0} + \sqrt{X_1}) \le \frac{\varepsilon}{\sqrt{2}}\sqrt{2 A_W} \le 2\varepsilon$, hence $X_1 \ge \frac{A_W}{2} - \varepsilon$ and $\theta_1 \ge \frac{X_1}{4} \ge \frac{A_W}{8} - \frac{\varepsilon}{4}$.
   - For $N = 3$: writing $a = \sqrt{X_0}, b' = \sqrt{X_1}, c' = \sqrt{X_2}$, Cauchy–Schwarz gives
     $$3 X_0 - A_W = (X_0 - X_1) + (X_0 - X_2) \le \sqrt{(a - b')^2 + (a - c')^2}\sqrt{(a + b')^2 + (a + c')^2} \le \varepsilon \cdot 2\sqrt{A_W} \le 6\varepsilon,$$
     hence $X_1 + X_2 \ge \frac{2 A_W}{3} - 2\varepsilon$ and $\theta_{\ne 0} \ge \frac{X_1 + X_2}{9} \ge \frac{2 A_W}{27} - \frac{2\varepsilon}{9}$.
   In both cases, $\theta_{\ne 0} \ge \frac{N-1}{N^3} A_W - \frac{N-1}{N^2}\varepsilon$. Substituting $W = L + 1$ ($> L$, $W - 1 = 2s$) gives the square-cylinder bound; substituting $W = W_{\mathrm{opt}} = \lceil (s^2 b / \log^2(2 + s))^{1/3} \rceil$ (using $\lceil u \rceil \le 2u$ for $u \ge 1$) gives the wide-cylinder $O((s^2 \log(2+s)/b^2)^{1/3})$ bound.
   Finally, for any $b \ge 1$, any integer $s \ge 3$, and any $\rho \in (0, \rho_{\mathrm{crit}}(N))$, suppose $p(s; \mathrm{FP}) \le \rho$ and $s \le c(N, \rho) \frac{b}{\log(2+b)}$. Since $\log(2+b) > \log 3 > 1$, we have $2s \le 2 c(N, \rho) b < \frac{b}{2N}$ and $\log(2+s) \le \log(2+b)$. By definition of $c(N, \rho)$, the first error term in $\theta_{\ne 0}$ is $\le \frac{1}{2}\Delta(N, \rho)$ and the second is $< \frac{1}{2}\Delta(N, \rho)$, yielding $\theta_{\ne 0} > \frac{N-1}{N^3} - \Delta(N, \rho) = \frac{\rho}{1+\rho} \ge \frac{p}{1+p} = \delta$, contradicting the seam projection lower bound $\delta \ge \theta_{\ne 0}$ of `#6883` Part 1. $\square$

---

### 3.4 Proof of Theorem 4
By Theorem 2 on periodic tori of sides tending to infinity, $1 - w(R, T) = \frac{D_{m, x}(n)}{2N} \le \frac{C_N}{2N} \frac{n \log(2 + m)}{b}$ for all $R, T \ge 1$. For $1 \le m, n \le a_b = \lfloor \frac{N b}{C_N \log(2 + b)} \rfloor$, this gives $1 - w(R, T) \le \frac{1}{2}$. By convexity of $u \mapsto -\log(1 - u)$ on $[0, 1/2]$ and $\log 2 < \frac{7}{10}$, we have $-\log(1 - u) \le (2 \log 2) u < \frac{7}{5} u$, so
$$-\log w(R, T) \le \frac{7 C_N}{10 N} \frac{n \log(2 + m)}{b} \qquad (1 \le m, n \le a_b).$$
Positivity $w(R, T) > 0$ and the extension to $n > a_b$ (factor $n / a_b$) and $m, n > a_b$ (factor $mn / a_b^2$) follow identically from the two-axis log-convexity $w(R, T)^2 \le w(R, T-1) w(R, T+1)$ of `#6883` Part 4. $\square$

---

## 4. Exact Rational Verification & Reproducibility

Every rational certificate, combinatorial path enumeration, algebraic identity, and negative control in Theorems 1–4 is verified in pure Python 3 standard library (`fractions.Fraction`, zero external dependencies):

```bash
python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c4/verify_certificate.py
```

Expected final line: `ALL_CHECKS_PASSED in <t>s` (exit code `0`, runtime $\approx 0.024\text{ s}$). Running with `-O` (`python3 -O -I -B ...`) is explicitly rejected with exit code `2`. Six independent negative controls confirm the sharpness of $\rho_{\max}$, the necessity of the $r^{h+1}$ term in the inverse-weight bound, the tightness of the $J = 1024$ bootstrap constant $C_2$, the exact critical tolerances $\rho_{\mathrm{crit}}(2) = 1/7$ and $\rho_{\mathrm{crit}}(3) = 2/25$, the necessity of the random anchor mixture, and the necessity of the $\frac{b}{2N}$ path-length cap.
