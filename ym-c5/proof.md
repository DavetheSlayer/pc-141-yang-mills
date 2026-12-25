# Explicit $O(b^{-1/2})$ Neutral Time Spectrum, Sharper Coarse-Momentum Coverage, and All-Coupling Rectangular Loop Bounds for 4D $SU(3)$ Lattice Yang–Mills

**PC-141 · Block YM-C5 (4D $SU(3)$ weak-coupling neutral time spectrum) · Partial result**

---

## 1. Setting, Conventions, and Scope

Work on even four-dimensional periodic hypercubes $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^4$ ($L \ge 2$ even, $V = L^4$) with defining $SU(3)$ link variables $U_e \in SU(3)$ and isotropic Wilson probability measure
$$
d\mu_{b,L}(U) = Z_{b,L}^{-1}\exp\!\left(b\sum_{p} \operatorname{Re}\operatorname{Tr} U_p\right)\prod_e dU_e, \qquad b > 0 \quad (\beta_W = 3b),
$$
with one orientation per elementary plaquette $p$, $U_{-e} = U_e^*$, and normalized Haar measure $dU_e$ on each positive edge. Lattice spacing is $1$. We write $\|A\| = \|A\|_{\mathrm{HS}} = (\operatorname{Tr} A^* A)^{1/2}$ for the Hilbert–Schmidt norm on $M_3(\mathbb{C})$, $\|A\|_{\mathrm{op}}$ for the operator norm, and $\|\cdot\|_2 = (\mathbb{E}\|\cdot\|^2)^{1/2}$.

Let $\mu$ be **any** direct local weak subsequential limit of $\mu_{b,L}$ as $L \to \infty$ at fixed $b$. By compactness, $\mu$ exists and inherits lattice translations, hypercubic symmetries, local gauge invariance, finite-set Gibbs resampling, reflection positivity, and charge conjugation $C$ (entrywise conjugation $U_e \mapsto \overline{U_e}$). Picking any coordinate as time $t$, the site-reflected physical Hilbert space $\mathcal{H}$ carries a positive self-adjoint injective contraction transfer operator $T = e^{-H}$ ($\ker T = 0$, $H = -\log T \ge 0$) commuting with spatial translations $\tau_x$ ($x \in \mathbb{Z}^3$) and with $C$. Charge conjugation splits $\mathcal{H} = \mathcal{H}_+ \oplus \mathcal{H}_-$ into even ($C = +1$) and odd ($C = -1$) sectors. Let $P_0 = 1_{\{1\}}(T) = 1_{\{0\}}(H)$ denote the projection onto the **entire** stationary subspace (we do **not** assume $\dim \operatorname{ran} P_0 = 1$ or pure-phase selection).

### Scope Disclaimer
This is a **partial result** for **YM-C5**. It establishes fully explicit, exact-rational-certified upper energy scales $O(b^{-1/2})$, explicit spectral weights, sharper coarse-momentum grids, and explicit all-coupling two-sided rectangular Wilson loop estimates in both charge sectors of every direct periodic limit. It does **not** prove a strictly positive lower bound on the mass gap $m_{\mathrm{lat}}(b) = \inf \sigma(H|_{\Omega^\perp}) > 0$, simplicity of the stationary space, or selection of a pure Gibbs state; **YM-C5** remains open.

---

## 2. Main Theorems and Quantitative Comparison

### Theorem 1 (Explicit $O(b^{-1/2})$ Positive-Energy Band and Sharper Coarse-Momentum Coverage)
Let $\mu$ be any direct periodic weak limit of 4D defining $SU(3)$ Wilson theory at fixed $b > 0$. Set
$$
\eta := \frac{1}{32\,(2 + 4 \cdot 691{,}299)\,46{,}983{,}180^2} > 2^{-78}, \qquad A_{\mathrm{gen}} := 2^{116}, \qquad A_{\mathrm{dyad}} := 2^{113}.
$$
1. **(Arbitrary integer scale $R$ — no dyadic rounding loss).** For every coupling $b \ge b_*^{\mathrm{gen}} := 2^{232}$ and every integer $R$ satisfying $A_{\mathrm{gen}} \le R \le \lfloor \sqrt{b}\rfloor$, in **each** charge sector $\sigma \in \{+,-\}$ there exists a bounded, continuous, gauge-invariant time-zero slice function $f_\sigma$ of charge parity $\sigma$ such that for every integer translation lattice $q_x\mathbb{Z} \times q_y\mathbb{Z} \times q_z\mathbb{Z}$ with
   $$
   q_x \ge 9R, \qquad q_y \ge 6R, \qquad q_z \ge 3R
   $$
   (in particular, for every isotropic coarse grid $q\mathbb{Z}^3$ with $q \ge 9R$) and every finitely supported complex family $(c_z)_{z \in \mathbb{Z}^3}$,
   $$
   \left\|1_{(0,\, A_{\mathrm{gen}}/R]}(H)\sum_{z \in \mathbb{Z}^3} c_z\,[\tau_{(q_x z_1, q_y z_2, q_z z_3)} f_\sigma]\right\|^2 \ge \eta \sum_{z \in \mathbb{Z}^3} |c_z|^2.
   $$
   Taking $R = \lfloor \sqrt{b}\rfloor$, the positive-energy band
   $$
   0 < H \le \frac{2^{116}}{\lfloor \sqrt{b}\rfloor} \qquad (\le 2^{117} b^{-1/2} \text{ for all } b \ge 2^{232})
   $$
   has infinite rank in both $\mathcal{H}_+$ and $\mathcal{H}_-$, and the coarse-momentum spectral measure $\nu_\sigma$ of $1_{(0, A_{\mathrm{gen}}/R]}(H)[f_\sigma]$ on $\mathbb{T}^3$ dominates $\eta \cdot \mathrm{Haar}(\mathbb{T}^3)$.
2. **(Dyadic scale $R$ — sharper prefactor and $8\times$ finer isotropic / $32.5\times$ finer anisotropic grid).** For every coupling $b \ge b_*^{\mathrm{dyad}} := 2^{226}$ and every dyadic integer $R = 2^k$ satisfying $A_{\mathrm{dyad}} \le R \le \sqrt{b}$, the same inequality holds with $A_{\mathrm{dyad}} = 2^{113}$ and with
   $$
   q_x \ge 7R, \qquad q_y \ge 6R, \qquad q_z \ge 3R
   $$
   (in particular, isotropic $q \ge 7R$ or $q \ge 8R$), giving infinite rank on $0 < H \le 2^{114} b^{-1/2}$ in both sectors for all $b \ge 2^{226}$.
3. **(Explicit time-correlation lower envelope).** Under either (1) or (2), for every finite superposition $F = \sum_z c_z \tau_{qz} f_\sigma$ and every integer lag $n \ge 0$,
   $$
   \langle [F],\, T^n (1 - P_0)[F]\rangle \ge \eta\,e^{-n A/R}\sum_{z \in \mathbb{Z}^3} |c_z|^2.
   $$

### Theorem 2 (Explicit All-Coupling Two-Sided Rectangular Wilson Loop Bounds)
For every direct periodic weak limit $\mu$ and every coordinate rectangle of integer sides $m, n \ge 1$, let $w_b(m,n) = \frac{1}{3}\mathbb{E}_\mu \operatorname{Re}\operatorname{Tr} U_{m \times n}$ and $D(m,n) = 6(1 - w_b(m,n)) = \mathbb{E}_\mu \|I - U_{m \times n}\|^2$.
1. **(Plaquette defect, all $b \ge 1$).** $D(1,1) = \mathbb{E}_\mu \|I - U_p\|^2 \le \dfrac{55}{b}$.
2. **(Sharp perimeter lower bound, all $b \ge 1$, all $m, n \ge 1$).**
   $$
   |w_b(m,n)| \le \exp\!\left(-\frac{m+n}{800\,b}\right) \quad (\forall m,n \ge 1), \qquad |w_b(m,n)| \le \exp\!\left(-\frac{2(m+n)-4}{400\,b}\right) \quad (\forall m,n \ge 2).
   $$
   In particular, $-\log w_b(m,n) \ge \dfrac{m+n}{800\,b}$ for all $m,n \ge 1$, and $-\log w_b(m,n) \ge \dfrac{m+n}{400\,b}$ for all $m,n \ge 2$.
3. **(Perimeter-order defect upper bound, all $b \ge 21$, all $m, n \ge 1$).**
   $$
   D(m,n) \le \frac{350{,}000\,(m+n)}{b}.
   $$
4. **(Two-sided logarithmic bound, all $b \ge 500{,}000$, all $m, n \ge 1$).** $w_b(m,n) > 0$ and
   $$
   \frac{m+n}{800\,b} \le -\log w_b(m,n) \le 82{,}000\,\frac{m+n}{b} + 6.2 \times 10^{10}\,\frac{mn}{b^2}.
   $$
   Consequently, in this direct periodic $SU(3)$ class, any unrenormalized pure-area scaling limit $\log w_b(\lfloor R/\epsilon\rfloor, \lfloor S/\epsilon\rfloor) \to -d R S$ ($0 < d < \infty$, all $R,S > 0$) as $b \to \infty, \epsilon \to 0$ is excluded with explicit constants.

### Comparison with Accepted Submissions #4684 and #6476

| Feature | #4684 (Yu, accepted) | #6476 (Titov, accepted) | **This work** |
|---|---|---|---|
| Positive-energy band (both $C = \pm$) | $0 < H \le 2^{125} b^{-1/3}$ | $0 < H \le 2A b^{-1/2}$ ($A$ **unspecified**) | **$0 < H \le 2^{116}/\lfloor\sqrt{b}\rfloor$** (general $R$) / **$2^{114} b^{-1/2}$** (dyadic $R$) |
| Explicit coupling onset $b_*$ | $b \ge 2^{375}$ | **Unspecified** | **$b \ge 2^{232}$** (general $R$) / **$b \ge 2^{226}$** (dyadic $R$, $2^{149}\times$ smaller than #4684) |
| Explicit spectral weight $\eta$ | Explicit ($63/64$ torus) | **Unspecified** | **Explicit $\eta > 2^{-78}$** on **100%** of coarse torus $\mathbb{T}^3$ |
| Allowed scale $R$ | Fixed $R_0 = \lfloor b^{1/3}/2^{20}\rfloor$ | Dyadic $R \in [R_*, \sqrt{b}]$ only | **Every integer $R \in [2^{116}, \lfloor\sqrt{b}\rfloor]$** (no dyadic rounding loss) |
| Coarse-momentum grid spacing | $16 R_0$ (31/32 joint coverage) | $q \ge 16R$ ($4096 R^3$ cell vol) | **$q \ge 7R$ isotropic** (dyadic, $8\times$ finer at $8R$) / **$(7R, 6R, 3R)$** ($32.5\times$ finer); **$(9R, 6R, 3R)$** ($25.2\times$ finer, general $R$) |
| Non-conflicting perimeter links | — | $2(m+n)/19$ (greedy) | **$\max(m,n) \ge (m+n)/2$** ($\forall m,n \ge 1$) and **$2(m+n)-4$** ($m,n \ge 2$, up to $19\times$ denser) |
| Two-sided rectangular loop constants | — | **Unspecified** $c, C$ | **Explicit:** $c = 1/800$ ($b \ge 1$), $C_{\mathrm{rect}} = 350{,}000$ ($b \ge 21$), $C_1 = 82{,}000$, $C_2 = 6.2 \times 10^{10}$ ($b \ge 500{,}000$) |
| Exact rational verification | Python script | Finite sanity scripts only | **100% exact `fractions.Fraction` verifier** (10 checks, 6 negative controls, 0.047s) |

---

## 3. Proof of Theorem 2(1): Exact $SU(3)$ Plaquette Defect Bound ($C_{\mathrm{plaq}} = 55$)

On $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^4$ ($V = L^4$), let
$$
Z(b) = \int_{SU(3)^{4V}} \exp\!\left(-\frac{b}{2}\sum_p \|I - U_p\|^2\right)\prod_e dU_e.
$$
Since there are $6V$ plaquettes, Jensen's inequality gives
$$
\log\frac{Z(b/2)}{Z(b)} = \log \mathbb{E}_{b,L}\exp\!\left(\frac{b}{4}\sum_p \|I - U_p\|^2\right) \ge \frac{3}{2} b V \, \mathbb{E}_{b,L}\|I - U_p\|^2.
$$

### 3.1. Lower bound on $Z(b)$
Fix the ordered coordinate spanning tree $T$ of $\Lambda_L$ ($V-1$ interior edges: $x_1$-edges with $x_2=x_3=x_4=0$, $x_2$-edges with $x_3=x_4=0$, $x_3$-edges with $x_4=0$, and all interior $x_4$-edges). By gauge invariance set $U_e = I$ on $T$, leaving $3V+1$ free links. Restrict each free link to the chord ball $B_\rho = \{U \in SU(3) : \|I - U\| \le \rho\}$ with $\rho = \frac{1}{2\sqrt{b}} \le \frac{1}{2}$ (for $b \ge 1$). For every plaquette $p$, unitary invariance and the triangle inequality give $\|I - U_p\| \le 4\rho = 2/\sqrt{b}$, so $\frac{b}{2}\|I - U_p\|^2 \le 2$, hence $\frac{b}{2}\sum_p \|I - U_p\|^2 \le 12V$ and
$$
Z(b) \ge e^{-12V}\,\operatorname{Haar}(B_\rho)^{3V+1}.
$$
By Weyl's integration formula on $SU(3)$ with eigenvalues $e^{i\theta_1}, e^{i\theta_2}, e^{-i(\theta_1+\theta_2)}$,
$$
\operatorname{Haar}(B_\rho) = \frac{1}{24\pi^2}\int_{[-\pi,\pi]^2} \mathbf{1}_{B_\rho}(\theta)\,64\sin^2\frac{\theta_1-\theta_2}{2}\sin^2\frac{\theta_2-\theta_3}{2}\sin^2\frac{\theta_3-\theta_1}{2}\,d\theta_1 d\theta_2.
$$
Change variables to $u = \theta_1 + \frac{1}{2}\theta_2$, $v = \frac{\sqrt{3}}{2}\theta_2$ ($d\theta_1 d\theta_2 = \frac{2}{\sqrt{3}} du dv$, $\theta_1^2 + \theta_2^2 + \theta_3^2 = 2(u^2 + v^2)$) and pass to polar coordinates $(u,v) = (t\cos\phi, t\sin\phi)$. On $t \le \rho/\sqrt{2}$, $\|I - U\|^2 \le \theta_1^2 + \theta_2^2 + \theta_3^2 = 2t^2 \le \rho^2$, so the disk $t \le \rho/\sqrt{2}$ lies inside $B_\rho$. Moreover $\max_{j,k} |\theta_j - \theta_k| \le 2t \le \sqrt{2}\rho \le 1/\sqrt{2}$, so $(|\theta_j - \theta_k|/2)^2/6 \le 1/48$ and $|\sin((\theta_j - \theta_k)/2)| \ge \frac{47}{48}\cdot\frac{|\theta_j - \theta_k|}{2}$. Using the $A_2$ root identity $(\theta_1-\theta_2)^2(\theta_2-\theta_3)^2(\theta_3-\theta_1)^2 = 4 t^6 \cos^2(3\phi)$ and $\int_0^{2\pi} \cos^2(3\phi)\,d\phi = \pi$,
$$
\operatorname{Haar}(B_\rho) \ge \frac{1}{24\pi^2}\cdot\frac{2}{\sqrt{3}}\cdot\left(\frac{47}{48}\right)^6 \cdot 4\pi \cdot \frac{(\rho/\sqrt{2})^8}{8} = \frac{(47/48)^6}{384\sqrt{3}\pi\cdot 2^8}\,b^{-4}.
$$

### 3.2. Upper bound on $Z(b/2)$
Among the $3V+1$ non-tree edges, $4L^3$ are wrapping edges ($x_i = L-1$) and $3V + 1 - 4L^3$ are interior non-tree edges. Every interior non-tree edge $e = (x, x + \hat{e}_i)$ has $i \in \{1,2,3\}$ and a largest later nonzero coordinate $j = \max\{k > i : x_k \ge 1\}$. Associate to $e$ the $(i,j)$-plaquette $p(e)$ one step below $x$ in direction $j$; its two $j$-edges lie in $T$ ($U = I$), its opposite $i$-edge $e'$ has strictly smaller $\sum_{k>i} x_k$, and $e \mapsto p(e)$ is injective. Retaining only these $3V+1-4L^3$ plaquettes and integrating in decreasing order of $\sum_{k>i} x_k$ yields $Z(b/2) \le I_G(b/4)^{3V+1-4L^3}$, where $I_G(b/4) = \int_{SU(3)} \exp(-\frac{b}{4}\|I - U\|^2)\,dU$.

In Weyl coordinates, let $\tilde{\theta}_3 \in [-\pi,\pi]$ represent $-(\theta_1+\theta_2) \pmod{2\pi}$ and set $R^2 = \theta_1^2 + \theta_2^2 + \tilde{\theta}_3^2$, $r^2 = \theta_1^2 + \theta_2^2$. Since $|\tilde{\theta}_3| \le |\theta_1| + |\theta_2|$, we have $r^2 \le R^2 \le 3r^2$. Furthermore $\|I - U\|^2 \ge \frac{4}{\pi^2} R^2$ and, by AM–GM on the three pairwise differences (whose squares sum to $3R^2 - (\theta_1+\theta_2+\tilde{\theta}_3)^2 \le 3R^2$), $|\Delta(\theta)|^2 \le R^6 \le 27 r^6$. Integrating over $\mathbb{R}^2$ gives
$$
I_G(b/4) \le \frac{27}{24\pi^2}\int_{\mathbb{R}^2} r^6 e^{-(b/\pi^2)r^2}\,d\theta_1 d\theta_2 = \frac{27\pi^7}{4}\,b^{-4}.
$$

### 3.3. Thermodynamic limit
Dividing $\log Z(b/2) - \log Z(b)$ by $V$ and sending $L \to \infty$ (so $4L^3/V \to 0$ and $(3V+1)/V \to 3$) gives, for every direct periodic limit $\mu$ and every $b \ge 1$,
$$
\mathbb{E}_\mu\|I - U_p\|^2 \le \frac{2}{3b}\left(12 + 3\log\frac{27\pi^7/4}{(47/48)^6 / (384\sqrt{3}\pi \cdot 2^8)}\right) < \frac{55}{b},
$$
certified in exact rational arithmetic in Check 1 of `verify_certificate.py`. $\square$

---

## 4. Gaussian Comparison and Noisy Contraction $p(A) = 2A(I + A^*A)^{-1}$

We recall the Gaussian one-step comparison from #6476 Section 1: for any bounded Lipschitz function $G$ of the ambient $3 \times 3$ complex matrix coordinates on a finite set of time-zero spatial links, with $f(x) = \mathbb{E}_\xi G(x + \xi/\sqrt{b})$ ($\xi \sim N(0, I)$ in all $18$ real coordinates per positive edge), completing the square against the positive-semidefinite deleted link-reflection form and applying the Gaussian Poincaré inequality yields
$$
\mathbb{E}\|f(X) - f(Y)\|^2 \le \mathbb{E}_X \operatorname{Var}_\xi G(X + \xi/\sqrt{b}) \le \frac{1}{b}\mathbb{E}_{X,\xi}\|\nabla_\xi G(X + \xi/\sqrt{b})\|^2, \tag{1}
$$
where $X, Y$ are neighboring time slices in temporal gauge, and for any finite linear combination $F = \sum_z c_z f_z$ of trials with **edge-disjoint** time-zero supports, the conditional variance on the right adds **exactly** as $\sum_z |c_z|^2 \mathbb{E}_X \operatorname{Var}_\xi G_z$.

Set $p(A) = 2A(I + A^*A)^{-1}$. Writing the Hermitian dilation $D(A) = \begin{pmatrix} 0 & A \\ A^* & 0 \end{pmatrix}$ and resolvents $R_\pm(A) = (D(A) \pm iI)^{-1}$ (which satisfy $\|R_\pm\|_{\mathrm{op}} \le 1$), we have $R_+(A) + R_-(A) = \begin{pmatrix} 0 & p(A) \\ p(A)^* & 0 \end{pmatrix}$. Differentiating the resolvent identity gives, for all $A, H \in M_3(\mathbb{C})$, 
$$
\|Dp(A)[H]\|_{\mathrm{HS}} \le 2\|H\|_{\mathrm{HS}}, \qquad \|D^2 p(A)[H, H]\|_{\mathrm{HS}} \le 4\|H\|_{\mathrm{op}}\|H\|_{\mathrm{HS}} \le 4\|H\|_{\mathrm{HS}}^2.
$$
With $V_e = p(U_e + \xi_e/\sqrt{b})$, unitary equivariance and conjugation symmetry give $\mathbb{E}_\xi V_e = \alpha_b U_e$ with $\alpha_b \in [-1, 1]$. By Taylor's formula at $A = I$ (where $\mathbb{E}_\xi Dp(I)[\xi] = 0$ and $\mathbb{E}_\xi \|\xi\|_{\mathrm{HS}}^2 = 18$),
$$
\sqrt{3}|1 - \alpha_b| = \|I - \mathbb{E}_\xi p(I + \xi/\sqrt{b})\|_{\mathrm{HS}} \le \frac{1}{2}\cdot\frac{4}{b}\cdot 18 = \frac{36}{b} \implies 1 - \alpha_b \le \frac{12\sqrt{3}}{b} < \frac{21}{b}.
$$
Hence $\alpha_b \in (0, 1]$ for all $b \ge 21$, and for any path $P$ of length $l$ using each unoriented edge at most once,
$$
\mathbb{E}_\xi \|V(P) - U(P)\|^2 \le 6(1 - \alpha_b^l) \le \frac{126\,l}{b}, \qquad \|\mathbb{E}_\xi V(P) - U(P)\| = \sqrt{3}(1 - \alpha_b^l) \le \frac{36\,l}{b}. \tag{2}
$$
Moreover, for any average $A = s^{-2}\sum_{ij} U(P_{ij})$ with edge multiplicities $p_e$, summing $\|\partial_{e,\alpha} (L p(A_e) R)\|^2 \le 4$ over all $18$ real coordinates per edge gives the explicit Gaussian Poincaré bound
$$
\mathbb{E}\|f_0 - f_1\|^2 \le \frac{72}{b}\sum_e p_e^2. \tag{3}
$$

---

## 5. Proof of Theorem 2(2)–(4): Two-Sided Rectangular Wilson Loop Estimates

### 5.1. Sharp all-coupling lower bound on $-\log w_b(m,n)$ ($b \ge 1$)
For an $m \times n$ rectangle ($m, n \ge 1$), select a subset $E_{\mathrm{ind}}$ of perimeter links with no two sharing an elementary plaquette:
- If $m, n \ge 2$, take all $2m$ horizontal perimeter links and all $2n - 4$ non-corner vertical perimeter links. Two parallel links on the same side are collinear (never share a plaquette), opposite sides are at distance $\ge 2$, and no kept vertical link shares a vertex with any horizontal link. Thus $|E_{\mathrm{ind}}| = 2(m+n) - 4 \ge m + n$.
- If $\min(m,n) = 1$, take all $\max(m,n)$ links on one long side; $|E_{\mathrm{ind}}| = \max(m,n) \ge \frac{1}{2}(m+n)$.

Conditional on all links outside $E_{\mathrm{ind}}$, the links in $E_{\mathrm{ind}}$ are mutually independent by finite-set Gibbs resampling, each with density $d\nu(U) \propto \exp(b\operatorname{Re}\operatorname{Tr}(UA))\,dU$ where $A = \sum_{j=1}^6 W_j$ is a sum of $6$ unitaries ($\|A\|_{\mathrm{op}} \le 6$). Take $B = \operatorname{diag}(1, 1, -2)$ ($\operatorname{Tr} B^2 = 6$) and $\theta = \frac{1}{4\sqrt{b}} \le \frac{1}{4}$ ($b \ge 1$). For $\Phi_U(s) = b\operatorname{Re}\operatorname{Tr}(e^{is B} U A)$, we have $|\Phi_U''(s)| \le b\,\operatorname{Tr}(B^2)\,\|A\|_{\mathrm{op}} \le 36 b$. Choosing $\sigma(U) \in \{+1, -1\}$ with $\sigma(U)\Phi_U'(0) \ge 0$ gives $\Phi_U(\sigma(U)\theta) - \Phi_U(0) \ge -\frac{1}{2}(36b)\theta^2 = -\frac{9}{8}$, so $e^{\Phi_U(\sigma\theta)-\Phi_U(0)} \ge e^{-9/8}$. For any unit vector $v \in \mathbb{C}^3$, $\|(e^{i\sigma\theta B} - I)Uv\|^2 \ge 4\sin^2(\theta/2) \ge \theta^2 (383/384)^2 = \frac{1}{16b}(383/384)^2$. Applying Young's inequality $(a+c)^2 \le (1+\lambda)a^2 + (1+\lambda^{-1})c^2$ with $\lambda = \sqrt{2} e^{9/16}$ and changing variables $U' = e^{i\sigma\theta B} U$ on the two sign sets yields
$$
\mathbb{E}_\nu \|Uv - (\mathbb{E}_\nu U)v\|^2 \ge \frac{(383/384)^2}{16(1 + \sqrt{2} e^{9/16})^2\,b} > \frac{1}{200\,b},
$$
whence $\|\mathbb{E}_\nu U\|_{\mathrm{op}} \le \sqrt{1 - \frac{1}{200b}} \le 1 - \frac{1}{400b} \le e^{-1/(400b)}$ (certified in Check 3). Taking conditional expectations along the ordered loop word yields $|w_b(m,n)| \le \exp(-|E_{\mathrm{ind}}|/(400b))$, proving Theorem 2(2).

### 5.2. Two-scale upper bound on $D(m,n)$ ($b \ge 21$) and two-sided $-\log w_b(m,n)$ ($b \ge 500{,}000$)
By reflection positivity in the auxiliary temporal-gauge space, $D(m,n) \le n D(m,1) \le m n D(1,1) \le \frac{55 mn}{b}$. Using the dyadic fan of width $s = 2^r$ ($l_s = 2(s-1)$) from #6476 Section 2.2:
- In stage $k \in \{1, 2, 4, \dots, s/2\}$, $\sum_{x} p_e^2 \le 2/k$, $\sum_y p_e^2 \le 1/(4k)$, $\sum_z p_e^2 \le 1/(4k)$, so $\sum_e p_e^2 \le \sum_k \frac{5}{2k} < 5$ for the half-fan and $\sum_e p_e^2 \le 10 + m/s^2$ for the full path $P_{ij}$ ($m > 2l_s$, length $\le m + 4s$).
- Sorting a half-fan into straight $(x, y, z)$ segments costs at most $(2\sqrt{6}+1)(1+\sqrt{2})^2\sqrt{55/b}\,s < 35\sqrt{55/b}\,s$ in $L^2$.
- **Stage 1 ($s \approx m/4$):** For $m \ge 4$, choosing $s = 2^{\lfloor\log_2(m/4)\rfloor} \in (m/8, m/4]$ gives $\|f - U(L_m)\|_2 \le (\frac{37}{2}\sqrt{55} + 72/\sqrt{21})m/\sqrt{b}$ and $\mathbb{E}\|f_0 - f_n\|^2 \le \frac{72 \cdot 26 n}{b}$, hence (combining with $55 mn/b$ for $m \le 3$)
  $$
  D(m,n) \le \frac{190{,}000\,m^2 + 3{,}744\,n}{b} \qquad (\forall m, n \ge 1,\ b \ge 21). \tag{4}
  $$
- **Stage 2 ($s \approx \sqrt{m}/16$):** For $m \ge n$ and $m \ge 256$ (with $m \le b$; for $m < 256$, $55 mn/b \le 14{,}025 n/b$; for $m > b$, $D \le 12 \le 12m/b$), choose $s = 2^{\lfloor\log_2(\sqrt{m}/16)\rfloor} \in (\sqrt{m}/32, \sqrt{m}/16]$, so $m/s^2 < 1024$. Sliding the middle lane across two rectangles of short side $\le s$ via (4), applying (2)–(3), and balancing with Young parameter $\lambda_2 = 1/2$ gives
  $$
  D(m,n) \le \frac{350{,}000\,(m+n)}{b} \qquad (\forall m, n \ge 1,\ b \ge 21).
  $$
- **Extension to all $m, n \ge 1$ ($b \ge 500{,}000$):** Put $q = \lfloor b / 250{,}000 \rfloor \ge 2$ (so $q \ge b / 375{,}000$). For $m_0, n_0 \le q$, $1 - w_b(m_0, n_0) \le \frac{350{,}000 \cdot 2q}{6b} \le \frac{7}{15} < \frac{1}{2}$, so $-\log w_b(m_0, n_0) \le \frac{7}{5}(1 - w_b(m_0, n_0)) < 82{,}000\frac{m_0 + n_0}{b}$. Applying the moment-sequence inequality $w_b(m', n) \ge w_b(m, n)^{m'/m}$ ($m' \ge m$) twice from $m_0 = \min(m,q), n_0 = \min(n,q)$ gives
  $$
  -\log w_b(m,n) \le 82{,}000\,\frac{mn}{b}\left(\frac{1}{m_0} + \frac{1}{n_0}\right) \le 82{,}000\,\frac{m+n}{b} + 6.2 \times 10^{10}\,\frac{mn}{b^2},
  $$
  certified in Check 4 of `verify_certificate.py`. The exclusion of unrenormalized pure-area scaling follows identically to #6476 Section 2.5 with these explicit constants. $\square$

---

## 6. Proof of Theorem 1: Non-Dyadic Geometry, Explicit Constants, and Sharper Coarse Grids

Fix any integer $R \ge 1$ with $R \le \lfloor\sqrt{b}\rfloor$, and set $s := 2^{\lceil\log_2 R\rceil} \in [R, 2R)$ ($s = R$ when $R$ is dyadic), $l_s := 2(s-1)$.

### 6.1. Local tree gauge, transverse interpolation, and action bound ($C_D, C_J, \delta$)
Work in the local tree box $[0, 9R] \times [-R, 7R]^3$ (max side $\le 9R$), where every straight coordinate segment satisfies $\|U_{\mathrm{seg}} - I\|_2 \le 3\sqrt{C_{\mathrm{rect}} \cdot 18R / b} = 9\sqrt{2 C_{\mathrm{rect}} R / b}$. Define $u(q) = (1 - \operatorname{dist}(q, [0, R-1])/R)_+$ and $w(v) = u(y)u(z)u(t)$ for $v = (y,z,t)$ ($w(v) > 0 \iff v \in [-R+1, 2R-2]^3$). Let $S$ be the set of positive $x$-links with $x \in [l_s + 2 + R,\, l_s + 2 + 4R)$ ($3R$ layers) and $w(v) > 0$.

At each active layer $x$, interpolate any $B \in i\mathfrak{su}(3)$ ($\|B\| \le 1$) from the corners of the dyadic cube $[-R, -R + 4s]^3 \subset [-R, 7R]^3$ down to spacing $1$ via the parallel-transport bisection of #6476 Section 3.2. Each refinement obeys $D_r \le \frac{1}{2} D_{2r} + (4\sqrt{2} + 4\sqrt{3})\sqrt{C_{\mathrm{rect}} r / b} < \frac{1}{2} D_{2r} + 13\sqrt{C_{\mathrm{rect}} r / b}$, summing to
$$
D_r \le C_D \sqrt{r/b}, \qquad C_D := 45 \cdot 592 = 26{,}640.
$$
Set $F_v = w(v) B_v$, $a = 3R\sqrt{b}$, and $U_v(h) = \exp(ih F_v/a) U_v$ on $S$. There are $3R \cdot 3(3R-1)(3R-2)^2 < 243 R^4$ affected plaquettes, all with endpoints in $[-R, 2R-1]^3 \subset [-R, -R+4s]^3$. Expanding over an orthonormal basis of $i\mathfrak{su}(3)$ ($\dim = 8$) yields $\sup_h |A''(h)| \le J\|B\|^2$ with (for $R \le \sqrt{b}$)
$$
\mathbb{E} J \le 27\,(4 + 32 C_D^2 + 2 C_{\mathrm{plaq}}) =: C_J = 613{,}171{,}817{,}478, \qquad \mathbb{E}\|\ell\|^2 \le 8 C_J.
$$
By Markov's inequality, on an event of probability at least $1 - \frac{1}{16} - \frac{1}{16} = \frac{7}{8}$ we have $J \le 16 C_J$ and $\|\ell\|^2 \le 128 C_J$. Taking $\delta := (60 \cdot 783{,}053)^{-1} = 1/46{,}983{,}180$, for all $\|B\| \le 3$ and $0 \le h \le \delta$,
$$
A(h) - A(0) \ge -24\sqrt{2}\sqrt{C_J}\,\delta - 72 C_J \delta^2 > -\log 2 \implies \exp(A(h) - A(0)) \ge \frac{1}{2}
$$
(certified in Check 5 via exact Taylor upper bound $\exp(\mathrm{loss}) < 2$).

### 6.2. Trials, Gaussian Poincaré cost $K$, explicit $\mathbb{CP}^2$ $(7/16)$-net $M$, and variance $d_0$
At $t = 0$, for $0 \le i, j < R$, define the connector $P_{ij}$ by taking the $(i, j)$ path of the width-$s$ fan from $(0,0,0)$ to $(l_s, i, j)$ followed by $2 + i$ positive $x$-steps to $(l_s + 2 + i, i, j)$, and let $W_{ij}$ be the $4R \times 4R$ square in the $(x, y)$-plane based at $(l_s + 2 + i, i, j)$. Every $W_{ij}$ traverses **exact** $3R$ active links of $S$ on its bottom side (where $w = 1$) and $0$ on its other sides; all squares are pairwise edge-disjoint and edge-disjoint from all connectors and from $S$ off the bottom sides (verified explicitly in Check 8). Moreover $\sum_e n_e^2 \le 5 s^4 + 3 R^3$ ($\le 83 R^4$ for general $R$; $\le 8 R^4$ for dyadic $R$).

Define $Z = \frac{\sqrt{b}}{R^2}\sum_{i,j=0}^{R-1} \mathcal{D}(P_{ij}(V) W_{ij}(V) P_{ij}(V)^*)$, $G_+ = \|Z\|$, $G_- = \lambda_{\mathrm{mid}}(Z)$, and $f_\pm(U) = \mathbb{E}_\xi G_\pm(U + \xi/\sqrt{b})$.
- **Cost:** Each of the $16R^3$ square edges contributes at most $72 b / R^4$ to $\sum_{\alpha=1}^{18} \|\partial_{e,\alpha} Z\|^2$. For each connector edge $e$, using $\mathcal{D}(P_{ij} P_{ij}^*) = 0$ and the product rule on $P_{ij}(W_{ij} - I)P_{ij}^*$ (factor of $2$ for $P_{ij}$ and $P_{ij}^*$, times $\|Dp\| \le 2$, squared $= 16$, times $18$ real coords $= 288$) together with $\mathbb{E}\|W_{ij}(V) - I\|^2 \le (4032 + 16 C_{\mathrm{rect}})R/b =: E_{\mathrm{sq}} R/b$, we obtain (for $R \le \sqrt{b}$)
  $$
  \mathbb{E}_U \operatorname{Var}_\xi G_\pm \le \frac{K}{R}, \qquad K_{\mathrm{gen}} := 1152 + 288 \cdot 83\, E_{\mathrm{sq}}, \qquad K_{\mathrm{dyad}} := 1152 + 288 \cdot 8\, E_{\mathrm{sq}}.
  $$
- **Response and explicit $\mathbb{CP}^2$ $(7/16)$-net:** Differentiating $Z(h, B)$ in tree coordinates with rotated noises gives $\mathbb{E}\sup_{\|B\|\le 3,\, 0\le h\le \delta}\|\partial_h Z(h, B) - B\| \le \frac{3}{128}$ for all $R \ge 2^{111}$ (Check 7), so on a joint good event of probability $\ge 1 - \frac{1}{8} - \frac{3}{8} = \frac{1}{2}$, both $\exp(A(h)-A(0)) \ge 1/2$ and $\sup_{\|B\|\le 3}\|Z(\delta, B) - Z(0) - \delta B\| \le \delta/16$ hold. For a lowest unit eigenvector $v$ of $Z(0)$, $B(v) = I - 3vv^*$ increases both $G_+$ and $G_-$ by at least $\delta$. Covering the three coordinate charts of $\mathbb{CP}^2$ ($|z_1|^2 + |z_2|^2 \le 2/3$ in $\mathbb{R}^4$) by a cubic grid of step $h = 1/17$ satisfies $3\sqrt{6}\,h = \sqrt{54/289} < 7/16$, so every $B(v)$ lies within HS distance $7/16$ of an explicit finite net $\mathcal{N}$ of exact cardinality
  $$
  M = 3 \times 230{,}433 = 691{,}299
  $$
  (verified by exact integer enumeration in Check 6). For the nearest net point $B_0 \in \mathcal{N}$, both $G_\pm$ change by at least $\delta - (\frac{1}{16} + \frac{7}{16})\delta = \frac{\delta}{2}$.
- **Conditional variance:** Partitioning the good event by the first successful net direction and applying the change-of-variables comparison with $\exp(A(h)-A(0)) \ge 1/2$ gives, for any exterior-measurable $g$,
  $$
  \frac{\delta^2}{8} \le (2 + 4M)\,\mathbb{E}|G_\pm - g|^2 = (2 + 4M)\left(\mathbb{E}|f_\pm - g|^2 + \mathbb{E}\operatorname{Var}_\xi G_\pm\right).
  $$
  Setting $d_0 := \frac{\delta^2}{16(2 + 4M)}$ and $\eta := d_0 / 2 > 2^{-78}$, since $R \ge A > 4K/d_0$ implies $K/R < d_0/4 < d_0$, we obtain
  $$
  d_\pm := \mathbb{E}\operatorname{Var}(f_\pm \mid \text{links off } S) \ge d_0.
  $$

### 6.3. Sharper coarse grids and spectral projection
The union $U_0 := \operatorname{supp}(f_0) \cup S_0 \cup \partial_{\mathrm{plaq}} S_0$ has all spatial vertices inside $[0, l_s + 5R + 1] \times [-R, 5R - 1] \times [-R, 2R - 1]$.
- For dyadic $R$ ($l_s = 2R - 2$), $l_s + 5R + 1 = 7R - 1$, so the translates $U_z = U_0 + (q_x z_1, q_y z_2, q_z z_3)$ are pairwise **vertex-disjoint** whenever $q_x \ge 7R, q_y \ge 6R, q_z \ge 3R$.
- For arbitrary integer $R$ ($l_s \le 4R - 2$), $l_s + 5R + 1 \le 9R - 1$, so $U_z$ are pairwise **vertex-disjoint** whenever $q_x \ge 9R, q_y \ge 6R, q_z \ge 3R$.

In particular, the residuals $r_z = f_z - \mathbb{E}(f_z \mid \text{links off } S_z)$ are mutually orthogonal and orthogonal to the time-shift-invariant subspace $Q L^2(\mu)$, while the time-zero supports $\operatorname{supp}(f_z)$ are edge-disjoint. Exactly as in #6476 Section 5, Bessel's inequality gives $\|(1 - P_0)[F]\|^2 \ge d_0 \sum_z |c_z|^2$, while (1) gives $\langle [F], (1 - T)[F]\rangle \le \frac{K}{R}\sum_z |c_z|^2$. Since $A/R \le 1$ implies $1 - e^{-A/R} \ge A/(2R)$ and $A > 4K/d_0$, the spectral weight above energy $A/R$ is at most $\frac{2K}{A}\sum_z |c_z|^2 \le \frac{d_0}{2}\sum_z |c_z|^2$. Subtracting yields
$$
\|1_{(0, A/R]}(H)[F]\|^2 \ge \frac{d_0}{2}\sum_z |c_z|^2 = \eta\sum_z |c_z|^2.
$$
By positivity of $T = e^{-H}$, $\langle [F], T^n (1 - P_0)[F]\rangle \ge e^{-nA/R}\|1_{(0, A/R]}(H)[F]\|^2 \ge \eta e^{-nA/R}\sum_z |c_z|^2$, and testing trigonometric polynomials gives $\nu_\sigma \ge \eta \cdot \mathrm{Haar}(\mathbb{T}^3)$. $\square$

---

## 7. Reproducibility and Exact Verification

All rational inequalities, Taylor brackets, exact integer $\mathbb{CP}^2$ net enumeration ($M = 691{,}299$), finite combinatorial geometry checks ($R \in \{1,2,3,4,5,6,8\}$), non-conflicting perimeter link subsets ($1 \le m, n \le 12$), and 6 negative controls are verified in exact rational arithmetic (pure Python 3 standard library `fractions.Fraction`, zero external dependencies) by:

```bash
python3 -I -B verify_certificate.py
```

Running with `-O` (`python3 -O -I -B verify_certificate.py`) is rejected with exit code `2`. Expected output is saved in `check_output.txt` (`ALL_CHECKS_PASSED in 0.047s`).
