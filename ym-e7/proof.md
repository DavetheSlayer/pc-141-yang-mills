# PC-141 YM-E7: Sharp Charge Reduction, Universal Equivariant Partition Bounds, General-Center Low-Band Classification, and Quotient Spectral Readouts

**Block:** PC-141 · Track E · `YM-E7` (*Physical-scale transfer bound for the remaining compact simple groups*)  
**Predecessor:** Accepted Physics Commons issue [`#6471`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6471) (D. Titov, *Electric flux reduction, a 27-level alternative on SU(3) cubes and tests for local decay*).  
**Scope & Honesty Statement:** This work establishes four rigorous, strictly stronger partial results on `YM-E7` covering all compact connected simple Lie groups $G$ (classical families $SU(N)$, $Spin(2N+1)$, $Sp(N)$, $Spin(2N)$, exceptional groups $G_2, F_4, E_6, E_7, E_8$, and central quotients $G/Gamma$). **No unconditional uniform physical-scale transfer bound, continuum mass gap, or Millennium Prize resolution is claimed; `YM-E7` remains open.** Every theorem below states its exact finite-regulator or conditional hypotheses.

---

## 0. Finite-Regulator Setup and Notation

Let $G$ be a compact connected simple Lie group of arbitrary global form, equipped with a faithful continuous unitary representation $\rho : G \to U(D)$ of dimension $D \ge 2$ and positive isotropic Wilson coupling $b > 0$ on a periodic spatial torus $\Lambda = (\mathbb{Z}/L_1\mathbb{Z}) \times (\mathbb{Z}/L_2\mathbb{Z}) \times (\mathbb{Z}/L_3\mathbb{Z})$ with $L_1, L_2, L_3 \ge 2$ and $V = L_1 L_2 L_3$ spatial sites, at lattice spacing $a > 0$ (as in YM-A1 and YM-D15).

In the shifted plaquette weight convention
$$
k_b(u) = \exp\!\bigl[-b\bigl(D - \operatorname{Re}\operatorname{Tr}\rho(u)\bigr)\bigr],
$$
let $X = G^{3V}$ be the spatial link configuration space with product Haar probability measure, $\Pi$ the vertex-gauge averaging projection ($G^V$), $W$ the spatial plaquette product weight, and $C$ the tensor product of link convolutions by $k_b$. As verified in Borgs–Seiler (1983, §II) and `#6471` §1:

1. The physical one-step transfer operator $S = \Pi W^{1/2} C W^{1/2} \Pi$ on $\Pi L^2(X)$ is positive, trace class, and injective, with strictly positive continuous kernel and a simple top eigenvalue $\lambda_0 > 0$ with strictly positive unit eigenfunction $\Omega$.
2. The vacuum-normalized transfer $T = S/\lambda_0$ satisfies $0 \le T \le I$ with $\ker(T) = \{0\}$, $\ker(I - T) = \mathbb{C}\Omega$, and self-adjoint spectral logarithm $H = -a^{-1}\log T \ge 0$ on $\{\psi : \int (\log x)^2 d\mu_\psi(x) < \infty\}$.
3. Ground-state conjugation yields the stationary probability measure $d\pi = \Omega^2\,dx$ on the gauge orbit space and the positive, reversible Markov operator $Pf = T(\Omega f)/\Omega$ on $L^2(\pi)$.
4. The center seam group $A = Z(G)^3$ acts freely almost everywhere on the gauge orbit space, preserves $\pi$, commutes with $P$, and fixes $\Omega$. Write its character group additively as $\widehat{A} = B^3$, where $B = \widehat{Z(G)}$ has exponent $r \ge 1$ ($r = 1$ if $Z(G)$ is trivial). Reflections invert single coordinates of $\chi \in B^3$; on a spatial cube ($L_1 = L_2 = L_3$), all coordinate permutations $S_3$ act as well.
5. For an integer stride $n \ge 1$, set $Q = P^n$ and
   $$
   \mathcal{E}(f) = \langle f, (I - Q)f\rangle_{L^2(\pi)} = \tfrac{1}{2}\,\mathbb{E}_{\pi Q}|f(X) - f(Y)|^2.
   $$
   Let $g$ be the spectral gap of $Q$ on neutral ($A$-invariant) functions orthogonal to constants, $d_\chi$ the least eigenvalue of $I - Q$ in charge sector $\chi \in B^3 \setminus \{0\}$, and
   $$
   D_* = \min\!\Bigl(g,\; \min_{\chi \in B^3 \setminus \{0\}} d_\chi\Bigr).
   $$
   The full physical-scale transfer gap at stride $n$ is $-\log(1 - D_*)/(na)$.

---

## 1. Theorem 1 — Sharp Threshold-Free Charge-Reduction Inequality & Reduced Multipliers

### Statement

For any finite abelian group $B = \widehat{Z(G)}$ of exponent $r \ge 1$, define for each divisor $l \mid r$ ($l \ge 2$) the optimal prime-reduction multiplier
$$
\sigma(l) := \min_{p \mid l\text{ prime}} \left(\frac{l}{p}\max\!\left(1, \frac{p-1}{2}\right)\right),
\qquad
s_*(B) := \begin{cases} 0 & (r = 1), \\ \displaystyle\max_{\substack{l \mid r \\ l \ge 2}} \sigma(l) & (r \ge 2). \end{cases}
$$
Let $\mathcal{F}_{\mathrm{cube}}$ be the cube test list of `#6471` §1 (for each prime $p \mid |B|$ and each 1D $\mathbb{F}_p$-subspace $\langle u \rangle \subset B[p]$: $(u,0,0)$ for odd $p$, and $(u,u,0), (u,u,u)$ for $p=2$), $\mathcal{F}_{\mathrm{refl}}$ the reflection-reduced rectangular list (replacing $(u,0,0)$ by all three axial generators for odd $p$, keeping the binary prime lines), and $\mathcal{F}_{\mathrm{rect}}$ the full rectangular list (one generator per prime-order subgroup of $B^3$).

**(1A) Universal and Group-Classified Multiplier Bounds.** For every $r \ge 2$, $s_*(B) \le \lfloor r/2 \rfloor$ (hence $s_*(B)^2 \le r^2/4$). Across all compact connected simple Lie groups:

| Compact simple $G$ | Center $Z(G)$ | Exponent $r$ | `#6471` factor $r^2$ | **This work $s_*(B)^2$** | Multiplier gain |
|---|---|---:|---:|---:|---:|
| $G_2, F_4, E_8$, adjoint forms | $\{1\}$ | $1$ | — | $0$ ($D_* = g$) | exact |
| $Spin(2N+1), Sp(N), Spin(4k), E_7$ | $\mathbb{Z}_2$ or $\mathbb{Z}_2^2$ | $2$ | $4$ | **$1$** | **$4\times$** |
| $SU(3), E_6$ | $\mathbb{Z}_3$ | $3$ | $9$ (special-cased $1$) | **$1$** | unified |
| $SU(4), Spin(4k+2)$ | $\mathbb{Z}_4$ | $4$ | $16$ | **$4$** | **$4\times$** |
| $SU(5)$ | $\mathbb{Z}_5$ | $5$ | $25$ | **$4$** | **$6.25\times$** |
| $SU(6)$ | $\mathbb{Z}_6$ | $6$ | $36$ | **$4$** | **$9\times$** |
| $SU(7)$ | $\mathbb{Z}_7$ | $7$ | $49$ | **$9$** | **$5.44\times$** |
| $SU(9), SU(12)$ | $\mathbb{Z}_9, \mathbb{Z}_{12}$ | $9, 12$ | $81, 144$ | **$9, 16$** | **$9\times$** |

**(1B) Sharp Threshold-Free Quadratic Lower Bound (Cube & Reflection-Reduced Rectangle).** Let $\mathcal{F} = \mathcal{F}_{\mathrm{cube}}$ on a cube (or $\mathcal{F}_{\mathrm{refl}}$ on a rectangle), $d_{\mathcal{F}} := \min_{\eta \in \mathcal{F}} d_\eta$ (with $\min\emptyset = +\infty$), and $u := \frac{d_{\mathcal{F}}}{4 s_*(B)^2 g}$ when $r \ge 2$. Let $\Phi(t) := \frac{t}{1 - 2\sqrt{t(1-t)}}$ on $[0, 1/2)$, which is strictly increasing and bijective onto $[0, \infty)$. Then for **all** $g > 0$ and $d_{\mathcal{F}} > 0$:
$$
\min\!\bigl(g,\; d_{\mathcal{F}}\bigr)
\;\ge\; D_*
\;\ge\; \min\!\bigl(g,\; g\,\Phi^{-1}(u)\bigr)
\;>\; g\!\left(\sqrt{u^2 + u} - u\right)^2
\;=\; \frac{d_{\mathcal{F}}}{4 s_*(B)^2 \bigl(\sqrt{1+u} + \sqrt{u}\bigr)^2}.
$$
In particular, $D_*$ strictly dominates `#6471` Eqs. (1)–(2) at every $(g, d_{\mathcal{F}}) \in (0, 1]^2$:
- as $d_{\mathcal{F}}/g \to 0$ (slow-flux regime): $D_* \ge \frac{d_{\mathcal{F}}}{4 s_*(B)^2}(1 - o(1))$ (**$2\times$** sharper than `#6471` Eq. (2) on $SU(3)$, **$8\times$** sharper than `#6471` Eq. (1) on $Spin, Sp, E_7, SU(2m)$, and **$18\times$** sharper on $SU(6), SU(9), SU(12)$);
- as $d_{\mathcal{F}}/g \to \infty$ (neutral-bottleneck regime): $g\Phi^{-1}(u) \to g/2$ and $g(\sqrt{u^2+u}-u)^2 \to g/4$ (**$4\times$–$8\times$** sharper than `#6471`'s $g/16$).

**(1C) Subtraction-Free Rectangular Bound.** On any periodic rectangle with the full prime-line list $\mathcal{F}_{\mathrm{rect}}$ ($r \ge 2$), no two-function product is needed and the neutral gap does not enter the charged reduction:
$$
\min\!\left(g,\; \frac{\min_{\eta \in \mathcal{F}_{\mathrm{rect}}} d_\eta}{s_*(B)^2}\right)
\;\le\; D_*
\;\le\; \min\!\left(g,\; \min_{\eta \in \mathcal{F}_{\mathrm{rect}}} d_\eta\right),
$$
improving `#6471` Eq. (1)'s $8 r^2$ denominator by at least **$32\times$** for every $r \ge 2$ (and **$72\times$** for $SU(3), E_6, SU(6), SU(9), SU(12)$).

### Proof

**Lemma 1.1 (Homogeneous Power Map).** For any integer $m \neq 0$, $R_m(z) := |z|(z/|z|)^m$ (with $R_m(0) = 0$) is $|m|$-Lipschitz on $\mathbb{C}$ and satisfies $|R_m(z)| = |z|$.

*Proof of Lemma 1.1.* Write $z = r_1 e^{i\theta_1}, w = r_2 e^{i\theta_2}$ with $\Delta = |\theta_1 - \theta_2| \in [0, \pi]$. Using $|\sin(m\alpha)| \le |m||\sin\alpha|$ and $1 \le m^2$:
$$
|R_m(z) - R_m(w)|^2 = (r_1 - r_2)^2 + 4 r_1 r_2 \sin^2\!\left(\frac{m\Delta}{2}\right)
\le m^2\left((r_1 - r_2)^2 + 4 r_1 r_2 \sin^2\!\left(\frac{\Delta}{2}\right)\right) = m^2 |z - w|^2.
$$
The boundary case $r_1 = 0$ or $r_2 = 0$ is immediate. $\square$

**Lemma 1.2 (Sharp Two-Function Product Norm Bound).** Let $W(z_1, z_2) := \min(|z_1|, |z_2|)\frac{z_1}{|z_1|}\frac{z_2}{|z_2|}$ (with $W = 0$ if $z_1 z_2 = 0$). Then $W$ is separately $1$-Lipschitz in each argument. Moreover, if $f_1, f_2 \in L^2(\pi)$ are unit vectors whose moduli $u_i = |f_i|$ are neutral with equal mean $m = \mathbb{E}[u_1] = \mathbb{E}[u_2]$ and $\operatorname{Var}_\pi(u_1) = \operatorname{Var}_\pi(u_2) \le t$ for some $t \in [0, 1/2)$, then
$$
\|W(f_1, f_2)\|_2^2 \ge 1 - 2\sqrt{t(1 - t)} > 0,
$$
and this bound is **sharp** on a two-point uniform space with $u_1 = (a, b), u_2 = (b, a)$, $a = \sqrt{1-t} + \sqrt{t}$, $b = \sqrt{1-t} - \sqrt{t}$.

*Proof of Lemma 1.2.* For fixed $z_2 \neq 0$, $z_1 \mapsto W(z_1, z_2)$ is a rotation times orthogonal projection onto the closed convex disk $\overline{B(0, |z_2|)}$, hence $1$-Lipschitz; for $z_2 = 0$ it is $0$-Lipschitz. Symmetry gives separate $1$-Lipschitzness. For the norm, set $x := \|u_1 - u_2\|_2^2 = \operatorname{Var}_\pi(u_1 - u_2) \le 2(\operatorname{Var}_\pi(u_1) + \operatorname{Var}_\pi(u_2)) \le 4t$. By the parallelogram law, $\|u_1 + u_2\|_2^2 = 2(\|u_1\|_2^2 + \|u_2\|_2^2) - x = 4 - x$. Since $u_1^2 + u_2^2 - 2\min(u_1, u_2)^2 = |u_1^2 - u_2^2| = |u_1 - u_2|(u_1 + u_2)$, Cauchy–Schwarz gives
$$
\|W(f_1, f_2)\|_2^2 = \int \min(u_1, u_2)^2\,d\pi = 1 - \frac{1}{2}\int |u_1 - u_2|(u_1 + u_2)\,d\pi \ge 1 - \frac{1}{2}\sqrt{x(4 - x)}.
$$
Because $x \mapsto x(4 - x)$ is strictly increasing on $[0, 2]$ and $x \le 4t \le 2$ for $t \le 1/2$, we obtain $\frac{1}{2}\sqrt{x(4 - x)} \le \frac{1}{2}\sqrt{4t(4 - 4t)} = 2\sqrt{t(1 - t)}$. Direct substitution on the two-point witness verifies equality. $\square$

**Proof of (1A)–(1C).** If $r = 1$, $B^3 = \{0\}$ so $D_* = g$. Assume $r \ge 2$ and let $f \in L^2(\pi)$ be a unit vector of nontrivial charge $\chi \in B^3$ with $\delta = \mathcal{E}(f) = d_\chi$. Suppose $\chi$ has order $l \ge 2$ ($l \mid r$), and choose a prime $p \mid l$ minimizing $\frac{l}{p}\max(1, \frac{p-1}{2})$, achieving $\sigma(l) \le s_*(B)$. Set $f_1 = R_{l/p}(f)$. By Lemma 1.1, $f_1$ has charge $\chi' = (l/p)\chi$ of order $p$, unit norm, modulus $|f_1| = |f|$ (hence $\operatorname{Var}_\pi(|f_1|) = \operatorname{Var}_\pi(|f|) \le \mathcal{E}(|f|)/g \le \delta/g$), and energy $\mathcal{E}(f_1) \le (l/p)^2 \delta$.

- *Proof of (1C) (full list $\mathcal{F}_{\mathrm{rect}}$):* $\chi'$ generates a unique order-$p$ subgroup of $B^3$ with chosen generator $\eta \in \mathcal{F}_{\mathrm{rect}}$. If $p = 2$, $\chi' = \eta$ and $d_\eta \le (l/2)^2 \delta \le s_*(B)^2 \delta$. If $p$ is odd, there is $k \in \{1, \dots, (p-1)/2\}$ such that $\pm k\chi' = \eta$. Applying $R_k$ (and complex conjugation if $-k\chi' = \eta$, which is an isometry preserving $\mathcal{E}$) yields a unit vector of charge $\eta$ with energy at most $k^2(l/p)^2 \delta \le \sigma(l)^2 \delta \le s_*(B)^2 \delta$. Taking the minimum over $\chi$ gives (1C).
- *Proof of (1B) (cube $\mathcal{F}_{\mathrm{cube}}$ and reflection-reduced rectangle $\mathcal{F}_{\mathrm{refl}}$):* Set $t := \delta/g$. If $t \ge 1/2$, then $\delta \ge g/2 > g\Phi^{-1}(u)$ holds automatically because $\Phi^{-1}(u) < 1/2$ for all $u > 0$. Assume $t < 1/2$.
  - If $p = 2$ on a cube: either all three coordinates of $\chi'$ coincide, giving $\chi' = (v, v, v) \in \mathcal{F}_{\mathrm{cube}}$ directly ($d_\eta \le (l/2)^2 \delta < 4 s_*(B)^2 \delta / (1 - 2\sqrt{t(1-t)})$); or two coordinates differ, so letting $f_2 = \overline{\tau(f_1)}$ where $\tau$ transposes those two coordinates, $W(f_1, f_2)$ has charge $(v, v, 0)$ (after a coordinate permutation if needed) in $\mathcal{F}_{\mathrm{cube}}$, energy at most $(\sqrt{\mathcal{E}(f_1)} + \sqrt{\mathcal{E}(f_2)})^2 \le 4(l/2)^2 \delta \le 4 s_*(B)^2 \delta$, and squared norm $\ge 1 - 2\sqrt{t(1-t)}$ by Lemma 1.2.
  - If $p$ is odd: pick a nonzero coordinate $u_i$ of $\chi'$, let $f_2 = \overline{\rho_i(f_1)}$ where $\rho_i$ reflects axis $i$, so $W(f_1, f_2)$ has charge $(0, \dots, 2 u_i, \dots, 0)$ (permuted to axis $1$ on a cube). Since $2 u_i$ is nonzero in the 1D $\mathbb{F}_p$-subspace $\langle u_i \rangle$ with chosen generator $u$, there exists $k \in \{1, \dots, (p-1)/2\}$ such that $k(2 u_i) = \pm u$. Applying $R_k$ (and conjugation if needed) preserves the modulus $|R_k(W)| = |W|$ (hence the norm bound $1 - 2\sqrt{t(1-t)}$) and multiplies the energy by at most $k^2$, yielding
    $$
    d_\eta \le \frac{4 k^2 (l/p)^2 \delta}{1 - 2\sqrt{t(1-t)}} \le \frac{4 s_*(B)^2 \delta}{1 - 2\sqrt{t(1-t)}}.
    $$
  Dividing by $4 s_*(B)^2 g$ gives $u \le \Phi(t)$. Since $\Phi'(t) = \frac{\sqrt{t(1-t)} - t}{\sqrt{t(1-t)}(1 - 2\sqrt{t(1-t)})^2} > 0$ on $(0, 1/2)$, $\Phi$ is strictly increasing, so $t \ge \Phi^{-1}(u)$. Finally, for $t \in (0, 1/4)$, $\Phi(t) < \frac{t}{1 - 2\sqrt{t}}$, whose inverse is $(\sqrt{u^2 + u} - u)^2$ (solving $x^2 + 2 u x - u = 0$ for $x = \sqrt{t}$), proving $\Phi^{-1}(u) > (\sqrt{u^2 + u} - u)^2$ for all $u > 0$. This establishes (1B). $\square$

---

## 2. Theorem 2 — Sharp Angular–Radial Equivariant Partition Inequality & Representation-Aware Return-Slab Criterion

### Statement

**(2A) Universal $O(p^{-2})$ Equivariant Partition Constant.** For any character $\chi \in B^3$ of prime order $p \ge 2$, let $\eta_\chi := \inf_F \Pr_{\pi Q}\{F(X) \neq F(Y)\}$ over measurable $\chi$-equivariant functions $F$ on the gauge orbit space taking values in the $p$-th roots of unity. Define
$$
K_p := 2\cos^2\!\left(\frac{\pi}{2p}\right) + 2 p^2 \sin^2\!\left(\frac{\pi}{2p}\right),
\qquad
c_p^{\mathrm{sharp}} := \frac{1 - \cos(2\pi/p)}{\bigl(1 + \sqrt{K_p}\bigr)^2},
\qquad
U_p := \begin{cases} 2 & (p = 2), \\ 1 + \cos(\pi/p) & (p \ge 3\text{ odd}). \end{cases}
$$
Then
$$
c_p^{\mathrm{sharp}}\, g\,\eta_\chi \;\le\; \frac{1 - \cos(2\pi/p)}{\bigl(\sqrt{g} + \sqrt{K_p}\bigr)^2}\,g\,\eta_\chi \;\le\; d_\chi \;\le\; U_p\,\eta_\chi.
$$
In particular, $K_2 = 5$, $K_3 = 6$, and $K_p < 2 + \frac{\pi^2}{2} < 7$ for **every** prime $p \ge 2$. Consequently $c_p^{\mathrm{sharp}} = \Theta(p^{-2})$ as $p \to \infty$, strictly improving `#6471` Eq. (3)'s $c_p = \frac{1 - \cos(2\pi/p)}{(1 + \sqrt{2}p)^2} = \Theta(p^{-4})$ by a factor of **$1.40\times$** ($p=2$), **$2.31\times$** ($p=3$), **$5.12\times$** ($p=5$), **$20.9\times$** ($p=11$), and asymptotically $\sim \frac{2}{\bigl(1 + \sqrt{2 + \pi^2/2}\bigr)^2}\,p^2 \approx 0.1515\,p^2$.

**(2B) Representation-Aware Kernel Bound $A_*(G, \rho)$ & $4\times$-Sharper Neutral Purity Test.** Define the character oscillation
$$
M_\rho := \max_{u \in G}\bigl(D - \operatorname{Re}\operatorname{Tr}\rho(u)\bigr) \le 2D,
\qquad
A_*(G, \rho) := 6 b M_\rho V \le 12 b D V.
$$
Then the one-step transition density $p_1(x, y)$ of $P$ relative to $\pi$ satisfies
$$
e^{-A_*(G, \rho)} \le p_1(x, y) \le e^{A_*(G, \rho)}, \qquad \operatorname{Tr} P \le e^{A_*(G, \rho)}.
$$
Exact values include:
- $SU(3)$ defining ($D = 3$): $M_\rho = \frac{9}{2}$, $A_* = 27 b V$ (**$4/3\times$** smaller than `#6471`'s $36 b V$);
- $PSU(N)$ adjoint ($D = N^2 - 1$): $M_{\mathrm{ad}} = N^2$, $A_* = 6 b N^2 V$ (up to **$2\times$** smaller than $12 b (N^2 - 1) V$);
- $SO(2k+1)$ defining ($D = 2k+1$): $M_\rho = 4k$, $A_* = 24 b k V < 12 b (2k+1) V$.

Moreover, for the neutral purity $P_0(\ell) = Z_0(2\ell)/Z_0(\ell)^2$ at $\ell = nJ$ and $\gamma = -\log(1 - g)$,
$$
\frac{2 e^{-\gamma J}}{(1 + e^{-\gamma J})^2} \;\le\; 1 - P_0(\ell) \;\le\; 2 e^{A_*(G, \rho) - \gamma(J - 1)}.
$$
Thus the widened test $1 - P_0(\ell) \le \frac{2 e^{-sJ}}{(1 + e^{-sJ})^2}$ (**$4\times$** asymptotically wider than `#6471` Eq. (5)'s $\frac{1}{2} e^{-sJ}$) implies $\gamma \ge s$, and is implied by $\gamma \ge 2s$ whenever $J \ge 2 + \lceil(A_*(G, \rho) + \log 4)/s\rceil$ (and $J = 2 + \lceil(A_*(G, \rho) + \log 8)/s\rceil$ additionally guarantees $\sup_{x,y}|p_L^0(x,y) - 1| \le 1/8$ and $\frac{7}{9}\pi Q \le \nu \le \frac{9}{7}\pi Q$ for the return-slab law of `#6471` Eq. (6)).

### Proof

**Lemma 2.1 (Sharp Angular Contraction).** For every integer $p \ge 2$ and every $\phi \in [0, \pi/p]$,
$$
\sin\!\left(\frac{\phi}{2}\right) \le \sin\!\left(\frac{\pi}{2p}\right)\sin\!\left(\frac{p\phi}{2}\right).
$$

*Proof of Lemma 2.1.* Set $x = \phi/2 \in [0, \frac{\pi}{2p}]$. At $x = 0$ equality holds. On $(0, \frac{\pi}{2p}]$, $\sin(px) > 0$, and $h(x) := \log\frac{\sin x}{\sin(px)}$ has derivative
$$
h'(x) = \cot x - p\cot(px) = \frac{1}{x}\bigl(x\cot x - (px)\cot(px)\bigr) > 0,
$$
because $u \mapsto u\cot u$ has derivative $\frac{\sin(2u) - 2u}{2\sin^2 u} < 0$ on $(0, \pi/2)$ and $0 < x < px \le \pi/2$. Hence $h(x) \le h(\frac{\pi}{2p}) = \log\sin(\frac{\pi}{2p})$. $\square$

**Proof of (2A).** Let $f$ be a unit lowest-energy vector of charge $\chi$ ($\mathcal{E}(f) = d_\chi$). By Lemma 1.1, $R_p(f)$ is neutral with unit norm and $\operatorname{Var}_\pi(R_p(f)) \le p^2 d_\chi / g$. Rotating $f$ by a constant phase so that $\mathbb{E}[R_p(f)] \ge 0$ gives
$$
\|R_p(f) - 1\|_2^2 = 2\bigl(1 - \sqrt{1 - \operatorname{Var}_\pi(R_p(f))}\bigr) \le 2\operatorname{Var}_\pi(R_p(f)) \le \frac{2 p^2 d_\chi}{g},
$$
and similarly $\||f| - 1\|_2^2 \le 2\operatorname{Var}_\pi(|f|) \le \frac{2 d_\chi}{g}$. Round the phase of $f(x)$ to the nearest $p$-th root of unity $F(x)$ (breaking angular ties consistently in the positive direction, and using a Borel transversal equivariantly on $\{f = 0\}$). At any point with $r = |f(x)|$ and angular error $\phi \in [0, \pi/p]$,
$$
|f(x) - F(x)|^2 = (r - 1)^2 + 4 r \sin^2(\phi/2),
\qquad
|R_p(f(x)) - 1|^2 = (r - 1)^2 + 4 r \sin^2(p\phi/2).
$$
Applying Lemma 2.1 squared gives
$$
|f(x) - F(x)|^2 \le (r - 1)^2 + \sin^2\!\left(\frac{\pi}{2p}\right) \cdot 4 r \sin^2(p\phi/2)
= \cos^2\!\left(\frac{\pi}{2p}\right)(r - 1)^2 + \sin^2\!\left(\frac{\pi}{2p}\right)|R_p(f(x)) - 1|^2.
$$
Integrating against $\pi$ yields $\|f - F\|_2^2 \le K_p\,\frac{d_\chi}{g}$. Since $0 \le I - Q \le I$,
$$
\sqrt{\mathcal{E}(F)} \le \sqrt{\mathcal{E}(f)} + \sqrt{\mathcal{E}(F - f)} \le \sqrt{d_\chi} + \|F - f\|_2 \le \bigl(\sqrt{g} + \sqrt{K_p}\bigr)\sqrt{\frac{d_\chi}{g}}.
$$
Whenever $F(X) \neq F(Y)$, $|F(X) - F(Y)|^2 \ge 2(1 - \cos(2\pi/p))$, so $\mathcal{E}(F) \ge (1 - \cos(2\pi/p))\eta_\chi$, proving the lower bound. For the upper bound, $|F(X) - F(Y)|^2 \le 2 U_p$ for all $p$-th roots of unity (attained at $\Delta k = 1$ for $p=2$ and $\Delta k = (p-1)/2$ for odd $p$), so $d_\chi \le \mathcal{E}(F) \le U_p\Pr_{\pi Q}\{F(X) \neq F(Y)\}$. Finally, $\sin(\frac{\pi}{2p}) < \frac{\pi}{2p}$ and $\cos^2(\frac{\pi}{2p}) < 1$ give $K_p < 2 + \frac{\pi^2}{2} < 7$ for all $p \ge 2$. $\square$

**Proof of (2B).** Across the $3V$ temporal plaquettes of one step, the product of $k_b(u)$ lies in $[\kappa_\rho, 1]$ where $\kappa_\rho = e^{-3 b M_\rho V}$. Repeating the Harnack ratio argument of `#6471` §2 with $\kappa_\rho$ in place of $e^{-6bDV}$ yields $\kappa_\rho^2 \le p_1(x,y) \le \kappa_\rho^{-2}$, i.e. $A_*(G, \rho) = 6 b M_\rho V$. For the explicit values of $M_\rho$:
- *$SU(3)$ defining:* For eigenvalues $e^{i\theta_1}, e^{i\theta_2}, e^{-i(\theta_1+\theta_2)}$ with $\theta_1 + \theta_2 = 2\alpha$, $\operatorname{Re}\operatorname{Tr}(u) = 2\cos\alpha\cos\frac{\theta_1-\theta_2}{2} + \cos(2\alpha) \ge 2\cos^2\alpha - 2|\cos\alpha| - 1 = 2(|\cos\alpha| - \frac{1}{2})^2 - \frac{3}{2} \ge -\frac{3}{2}$ (attained at $u = e^{2\pi i/3}I_3$), so $M_\rho = 3 - (-3/2) = 9/2$.
- *$PSU(N)$ adjoint:* $\operatorname{Tr}_{\mathrm{ad}}(u) = |\operatorname{Tr}_{\mathrm{def}}(u)|^2 - 1 \ge -1$ (attained whenever $\operatorname{Tr}_{\mathrm{def}}(u) = 0$), so $M_{\mathrm{ad}} = (N^2 - 1) - (-1) = N^2$.
- *$SO(2k+1)$ defining:* Since $\det u = 1$ and non-real eigenvalues occur in conjugate pairs, the eigenvalue $-1$ has even multiplicity at most $2k$ and $+1$ occurs at least once, so $\operatorname{Tr}(u) \ge 1 - 2k$ (attained at $\mathrm{diag}(1, -1, \dots, -1)$), giving $M_\rho = (2k+1) - (1-2k) = 4k$.

For the neutral purity lower bound, let $1 = \mu_0 > \mu_1 \ge \mu_2 \ge \dots > 0$ be the eigenvalues of $\Pi_0 P^\ell$ with $\mu_1 = e^{-\gamma J}$, and put $R = \sum_{i \ge 1} \mu_i \ge \mu_1$, $S_2 = \sum_{i \ge 1} \mu_i^2 \le \mu_1 R$. Then
$$
1 - P_0(\ell) = 1 - \frac{1 + S_2}{(1 + R)^2} \ge 1 - \frac{1 + \mu_1 R}{(1 + R)^2} =: h(R).
$$
Since $h'(R) = \frac{2 + \mu_1 R - \mu_1}{(1 + R)^3} > 0$ for all $R \ge 0$ and $\mu_1 \in (0, 1]$, we have $1 - P_0(\ell) \ge h(\mu_1) = \frac{2\mu_1}{(1 + \mu_1)^2} = \frac{2 e^{-\gamma J}}{(1 + e^{-\gamma J})^2}$. The upper bound $1 - P_0(\ell) \le 2R \le 2 e^{A_*(G,\rho) - \gamma(J-1)}$ and return-density estimate follow identically to `#6471` §2 with $A_*(G, \rho)$. $\square$

---

## 3. Theorem 3 — Sharpened 27-Level $SU(3)/E_6$ Bounds & Sub-$\varepsilon g$ 2/4/8-Level Trichotomy for $Z(G) = \mathbb{Z}_2$

### Statement

**(3A) Sharpened 27-Level Low-Band Bounds for $Z(G) = \mathbb{Z}_3$ ($SU(3)$ and $E_6$).** Let $G$ have $Z(G) = \mathbb{Z}_3$ (so $G = SU(3)$ or $E_6$) on a spatial cube, with axial deficit $d_1$ and $r_* = d_1/g$. Whenever $r_* \le \frac{1}{324}$ (relaxing `#6471` §3's $r_* \le \frac{1}{1024}$ by **$3.16\times$**):
1. Precisely $27$ eigenvalues of $I - Q$ (counting the vacuum and multiplicities) lie below $g/9$: $0$ (once), $d_1$ (6 times), $d_2$ (12 times), $d_3$ (8 times), with $d_j \le 12 d_1 \le g/27 < g/9$.
2. Rounding the three axial ground states $f_i$ to equivariant third-root labels $U_i$ via Theorem 2A gives $\|f_i - U_i\|_2^2 \le 6 r_*$ (**$3\times$** sharper than `#6471`'s $18 r_*$), and for every character $\chi \in \mathbb{F}_3^3$ of weight $j \in \{1, 2, 3\}$ with low-band projection $B_\chi$ onto $[0, g/9)$ and every integer $l \ge 0$:
   $$
   \|(I - B_\chi) U_\chi\|_2 \le j(3 + \sqrt{6})\sqrt{r_*} < \frac{33}{2}\sqrt{r_*},
   \qquad
   0 \le (1 - d_j)^l - \langle U_\chi, Q^l U_\chi \rangle \le 268 r_*
   $$
   (**$1.81\times$** sharper than `#6471` Eq. (9)'s $484 r_*$ and $22\sqrt{r_*}$).
3. The finite-$r_*$ Krawtchouk triangle defect sharpens from `#6471` Eq. (10)'s $26(\frac{484 r_*}{l} + \frac{169}{2} l d_1^2)$ to
   $$
   S_h := \sum_{j=1}^3 [z^j](1+2z)^{3-h}(1-z)^h d_j \;\le\; 26\!\left(\frac{268 r_*}{l} + 72 l d_1^2\right) \qquad (h = 1, 2, 3, \; l \ge 1).
   $$

**(3B) Sub-$\varepsilon g$ 2/4/8-Level Trichotomy & Sharp Krawtchouk Triangle for $Z(G) = \mathbb{Z}_2$ ($Spin(2N+1), Sp(N), E_7$, and $SU(2)$).** Let $G$ have $Z(G) = \mathbb{Z}_2$ on a spatial cube, so $\widehat{A} = \mathbb{F}_2^3$ splits under $S_3$ into three nontrivial Hamming-weight shells of multiplicities $(3, 3, 1)$ and deficits $(d_1, d_2, d_3)$. Assume $D_*/g \to 0$ along a subsequence on which each $d_j/g$ either tends to $0$ or stays bounded away from $0$, and set
$
H := \bigl\{\chi \in \mathbb{F}_2^3 : d_\chi/g \to 0\bigr\},
\qquad
c_{\mathrm{sep}} := \min_{\chi \in \mathbb{F}_2^3 \setminus H} \liminf \frac{d_\chi}{g} \in (0, \infty]
$
(with $c_{\mathrm{sep}} = \infty$ when $H = \mathbb{F}_2^3$). Then $H$ is a nontrivial $S_3$-invariant subgroup of $\mathbb{F}_2^3$, so **precisely one of three regimes occurs**, and for every fixed $\varepsilon \in \bigl(0, \min(\tfrac{1}{9}, c_{\mathrm{sep}})\bigr)$, eventually **precisely $|H|$** eigenvalues of $I - Q$ (counting the vacuum and multiplicities) lie strictly below $\varepsilon g$:
1. **2-level diagonal collapse ($H = \{(0,0,0), (1,1,1)\}$):** $d_3/g \to 0$ while $d_1/g, d_2/g$ stay bounded away from $0$. For every fixed $\varepsilon \in \bigl(0, \min(\tfrac{1}{9}, c_{\mathrm{sep}})\bigr)$, eventually **precisely $2$** eigenvalues of $I - Q$ lie strictly below $\varepsilon g$: $0$ (once) and $d_3$ (once). If in addition $d_1, d_2 \ge g/9$ eventually, then eventually precisely $2$ eigenvalues lie strictly below $g/9$.
2. **4-level even-parity collapse ($H = \{\chi_1 + \chi_2 + \chi_3 = 0\}$):** $d_2/g \to 0$ while $d_1/g, d_3/g$ stay bounded away from $0$. For every fixed $\varepsilon \in \bigl(0, \min(\tfrac{1}{9}, c_{\mathrm{sep}})\bigr)$, eventually **precisely $4$** eigenvalues of $I - Q$ lie strictly below $\varepsilon g$: $0$ (once) and $d_2$ (thrice). If in addition $d_1, d_3 \ge g/9$ eventually, then eventually precisely $4$ eigenvalues lie strictly below $g/9$.
3. **8-level full collapse ($H = \mathbb{F}_2^3$):** $d_1/g, d_2/g, d_3/g \to 0$ ($c_{\mathrm{sep}} = \infty$). Eventually **precisely $8$** eigenvalues of $I - Q$ lie strictly below **$g/9$** (and below $\varepsilon g$ for any fixed $\varepsilon \in (0, 1/9]$): $0$ (once), $d_1$ (thrice), $d_2$ (thrice), $d_3$ (once). Whenever $r_* = d_1/g \le \frac{1}{324}$, this exact $8$-level count below $g/9$ already holds (with $d_j \le 12 d_1 \le g/27 < g/9$), and Theorem 2A ($K_2 = 5$) yields $\|f_i - U_i\|_2^2 \le 5 r_*$,
   $$
   \|(I - B_\chi) U_\chi\|_2 \le j(3 + \sqrt{5})\sqrt{r_*} < 16\sqrt{r_*},
   \qquad
   0 \le (1 - d_j)^l - \langle U_\chi, Q^l U_\chi \rangle \le 247 r_*,
   $$
   and for $h = 1, 2, 3$ and every $l \ge 1$,
   $$
   S_h^{(2)} := \sum_{j=1}^3 [z^j](1+z)^{3-h}(1-z)^h d_j \;\le\; 7\!\left(\frac{247 r_*}{l} + 72 l d_1^2\right).
   $$
   Consequently, every subsequential limit $(x, y) = \lim(d_2/d_1, d_3/d_1)$ lies in the **sharp $\mathbb{F}_2^3$ Krawtchouk triangle**
   $$
   x + y \ge 1, \qquad y \le 1 + x, \qquad 3x \le 3 + y,
   $$
   whose vertices $(2, 3), (1, 0), (0, 1)$ correspond to pure weight-$1$, weight-$2$, and weight-$3$ jumps on $\mathbb{F}_2^3$. Every interior point $(x, y)$ (and every boundary point in the $\epsilon \downarrow 0$ limit) is realized by a strictly positive reversible transfer with full cube symmetries.

### Proof

**Proof of (3A).** By `#6471` §3 ("at most one slow eigenvector per character", which holds for every 1D character), each sector has at most one eigenvalue strictly below $g/9$. By Theorem 2A with $p = 3$ ($K_3 = 6$), rounding the axial unit ground states $f_i$ yields equivariant third-root labels $U_i$ with $\|f_i - U_i\|_2^2 \le 6 r_*$. For any $\chi \in \mathbb{F}_3^3 \setminus \{0\}$ of weight $j \in \{1, 2, 3\}$, form $W_\chi = \Phi_j(f_{i_1}^{\pm 1}, \dots, f_{i_j}^{\pm 1})$ where $\Phi_j(z_1, \dots, z_j) = \min_a |z_a| \prod_{a=1}^j (z_a/|z_a|)$ is separately $1$-Lipschitz and satisfies $\Phi_j(U_{i_1}^{\pm 1}, \dots, U_{i_j}^{\pm 1}) = U_\chi$. Thus $\mathcal{E}(W_\chi) \le j^2 d_1$ and $\|W_\chi - U_\chi\|_2 \le j\sqrt{6 r_*}$. For the norm, since $\int |f_i|^2 = 1$,
$$
\int (1 - |f_i|^2)_+\,d\pi = \frac{1}{2}\int \bigl|1 - |f_i|^2\bigr|\,d\pi \le \frac{1}{2}\||f_i| - 1\|_2 \||f_i| + 1\|_2 \le \frac{1}{2}\sqrt{2 r_*}\cdot 2 = \sqrt{2 r_*},
$$
so $\|W_\chi\|_2^2 \ge 1 - j\sqrt{2 r_*}$. For $r_* \le 1/324$ and $j \le 3$, $1 - j\sqrt{2 r_*} \ge 1 - \frac{\sqrt{2}}{6} > \frac{3}{4}$, giving $d_j \le \frac{9}{3/4} d_1 = 12 d_1 \le g/27 < g/9$. Hence $B_\chi$ is rank $1$, $\|(I - B_\chi) W_\chi\|_2 \le \sqrt{\mathcal{E}(W_\chi)/(g/9)} \le 3j\sqrt{r_*}$, and by the triangle inequality $\|(I - B_\chi) U_\chi\|_2 \le j(3 + \sqrt{6})\sqrt{r_*} \le (9 + 3\sqrt{6})\sqrt{r_*} < \frac{33}{2}\sqrt{r_*}$, with $(9 + 3\sqrt{6})^2 = 135 + 54\sqrt{6} < 268$ (exact integer check: $54^2 \cdot 6 = 17496 < 17689 = 133^2$). The spectral bound for $Q^l$ and Fourier inversion on $\mathbb{F}_3^3$ with $d_j^2 \le 144 d_1^2$ give the stated Eq. (10) refinement. $\square$

**Proof of (3B).** Let $H := \{\chi \in \mathbb{F}_2^3 : d_\chi/g \to 0\}$ along the subsequence. Then $0 \in H$, $H \neq \{0\}$, and $H$ is $S_3$-invariant. Moreover $H$ is a subgroup of $\mathbb{F}_2^3$: if $\chi_1, \chi_2 \in H$ with unit ground states $f_1, f_2$ and $t_i = d_{\chi_i}/g \to 0$, then $W(f_1, f_2)$ has charge $\chi_1 + \chi_2$, energy $\le (\sqrt{d_{\chi_1}} + \sqrt{d_{\chi_2}})^2$, and squared norm $\ge 1 - \sqrt{2 t_1} - \sqrt{2 t_2} \to 1$, so $d_{\chi_1 + \chi_2}/g \to 0$. Among the $16$ subgroups of $\mathbb{F}_2^3$, exhaustive inspection (and direct generation by weight shells: $W_1$ generates $\mathbb{F}_2^3$, $W_2$ generates the even-parity plane $E$ with $W_2 + W_3 = W_1$, and $W_3$ generates $\{0, (1,1,1)\}$) shows that **precisely three** nontrivial subgroups are $S_3$-invariant, of orders $2, 4, 8$. Fix any $\varepsilon \in \bigl(0, \min(\tfrac{1}{9}, c_{\mathrm{sep}})\bigr)$. Since $\varepsilon \le \tfrac{1}{9}$, the $g/9$ lemma (`#6471` §3) ensures that each $1$-dimensional character sector $\chi \in \mathbb{F}_2^3$ has at most one eigenvalue of $I - Q$ strictly below $\varepsilon g$ (on the neutral sector $\chi = 0$, the eigenvalues are $0$ and $\ge g > \varepsilon g$). For every $\chi \in H$, $d_\chi/g \to 0$ implies $d_\chi < \varepsilon g$ eventually, so each $\chi \in H$ contributes **precisely one** eigenvalue strictly below $\varepsilon g$. For every $\chi \in \mathbb{F}_2^3 \setminus H$, $\liminf(d_\chi/g) \ge c_{\mathrm{sep}} > \varepsilon$ implies $d_\chi > \varepsilon g$ eventually, so $\chi \notin H$ contributes **zero** eigenvalues strictly below $\varepsilon g$. Hence eventually precisely $|H|$ eigenvalues of $I - Q$ lie strictly below $\varepsilon g$. If moreover $d_\chi \ge g/9$ eventually for every $\chi \notin H$ (vacuously true in Regime 3, where $H = \mathbb{F}_2^3$), the same sector-by-sector argument applies at $\varepsilon = 1/9$, giving eventually precisely $|H|$ eigenvalues strictly below $g/9$.

*Remark (Necessity of $\varepsilon < c_{\mathrm{sep}}$ or $d_\chi \ge g/9$ in Regimes 1 and 2).* Without assuming $d_\chi \ge g/9$ for $\chi \notin H$, the $g/9$ cutoff alone does not exclude non-collapsing sectors with $0 < \liminf(d_\chi/g) < 1/9$. Explicitly, let $P_{\mathrm{walk}} = e^{-L}$ be the time-$1$ kernel of the symmetric continuous-time random walk on $\mathbb{F}_2^3$ with weight-$j$ jump rate $q_j$, tensored with an independent symmetric two-state chain of eigenvalues $\{1, 1/2\}$ (so $g = 1/2$ and $d_j = 1 - e^{-\lambda_j}$). Taking $q_1 = q_3 = \epsilon$ and $4 q_2 = -\log(1 - g/20)$ yields $d_3/g = (1 - e^{-8\epsilon})/g \to 0$ while $d_1/g, d_2/g \to 1/20 \in (0, 1/9)$, so $H = \{(0,0,0), (1,1,1)\}$ (Regime 1) yet all $8$ sectors have an eigenvalue strictly below $g/9$. Similarly, taking $q_1 = q_2 = \epsilon$ and $2 q_3 = -\log(1 - g/20)$ yields $d_2/g \to 0$ while $d_1/g, d_3/g \to 1/20 \in (0, 1/9)$, so $H = \{\chi_1 + \chi_2 + \chi_3 = 0\}$ (Regime 2) yet all $8$ sectors have an eigenvalue strictly below $g/9$.

In the $8$-level case, repeating the proof of (3A) with $K_2 = 5$ gives $\|f_i - U_i\|_2^2 \le 5 r_*$, $\|(I - B_\chi) U_\chi\|_2 \le (9 + 3\sqrt{5})\sqrt{r_*} < 16\sqrt{r_*}$, and $(9 + 3\sqrt{5})^2 = 126 + 54\sqrt{5} < 247$ (exact integer check: $54^2 \cdot 5 = 14580 < 14641 = 121^2$). For a nonzero displacement $v \in \mathbb{F}_2^3$ of Hamming weight $h \in \{1, 2, 3\}$, $\sum_{\text{wt}(\chi)=j} \chi(v) = [z^j](1+z)^{3-h}(1-z)^h$, giving the finite-$r_*$ bound on $S_h^{(2)}$ with $7$ nontrivial characters. Taking $l = \lceil \sqrt{r_*}/d_1 \rceil$ and dividing by $d_1$ yields $S_1^{(2)}/d_1 = 1 - x - y \le 0$, $S_2^{(2)}/d_1 = -1 - x + y \le 0$, $S_3^{(2)}/d_1 = -3 + 3x - y \le 0$. Conversely, for any $(x, y)$ in the triangle with $x, y > 0$, the nonnegative jump rates $q_1 = \frac{1}{8}(x + y - 1)$, $q_2 = \frac{1}{8}(1 + x - y)$, $q_3 = \frac{1}{8}(3 - 3x + y)$ define a symmetric continuous-time random walk on $\mathbb{F}_2^3$ whose generator has eigenvalues $2q_1 + 4q_2 + 2q_3 = 1$, $4q_1 + 4q_2 = x$, $6q_1 + 2q_3 = y$; tensoring its time-$\epsilon$ kernel with an independent symmetric two-state chain of second eigenvalue $1/2$ realizes $(x, y)$ as $\epsilon \downarrow 0$. $\square$

---

## 4. Theorem 4 — Sharp Quotient Local-Decay Tail Constant & Refined Adjacent-Ratio Readout

### Statement

**(4A) Sharp Spectral Tail Constant for Non-Simply-Connected Quotients $G/\Gamma$.** Under the exact hypotheses of `#6471` §6, let $\mu$ be the spectral measure of $T^n$ on $[0, 1]$ for a normalized ($M = c_0 = 1$) centered local vector $\psi$, with $c_k = \int_0^1 x^k\,d\mu(x)$, $\rho = e^{-\Delta\tau} \in (0, 1)$, $s \in (\rho, 1)$, $h = -\log\rho > 0$, $\theta = \frac{\log s}{\log\rho} \in (0, 1)$, and $\ell = \log(1/\epsilon) \ge 2$.
1. On `#6471`'s exact even-index test $L_J = \max_{0 \le j \le J}(c_{2j+1} - \rho c_{2j})_+ \le \epsilon$ with $J = \lceil (\ell - \log\ell)/(2h) \rceil$:
   $$
   \mu([s, 1]) \;\le\; \frac{1 + \frac{h\rho}{e - 1}}{s^2(s - \rho)}\,\epsilon^{1-\theta}\ell^{-\theta}
   \;<\; \frac{1 + \frac{59}{100} h\rho}{s^2(s - \rho)}\,\epsilon^{1-\theta}\ell^{-\theta},
   $$
   cutting the $h\rho$ coefficient in `#6471` Eq. (19) from $2$ to $\frac{1}{e-1} \approx 0.582$ (**$3.44\times$** reduction) for **all** $0 < \rho < s < 1$ and **all** $\ell \ge 2$.
2. Because $T \ge 0$ has spectrum in $[0, 1]$, the consecutive-step test $D_K = \max_{0 \le k \le K}(c_{k+1} - \rho c_k)_+ \le \epsilon$ with $K = \lceil (\ell - \log\ell)/h \rceil$ simultaneously halves the integer-rounding exponent from $s^{-2}$ to $s^{-1}$:
   $$
   \mu([s, 1]) \;\le\; \frac{1 + \frac{h\rho}{e - 1}}{s(s - \rho)}\,\epsilon^{1-\theta}\ell^{-\theta}
   \;<\; \frac{1 + \frac{59}{100} h\rho}{s(s - \rho)}\,\epsilon^{1-\theta}\ell^{-\theta},
   $$
   improving `#6471` Eq. (19) by a factor of $\frac{1 + 2 h\rho}{s(1 + \frac{h\rho}{e-1})} > \frac{1}{s}$ across the entire parameter range (e.g., **$1.98\times$** at $\rho=0.5, s=0.7$ and **$4.29\times$** at $\rho=0.1, s=0.3$).

**(4B) Refined Adjacent-Period Ratio Readout.** In `#6471` §7, let $A_j = \operatorname{Tr}(\Pi_0 S^{nj})$, $B_j = \frac{1}{2}(A_j^2 - A_{2j})$, $C_j = \operatorname{Tr}((1 - \Pi_1) S^{nj})$ at even stride $n = 2\lceil\tau/(2a)\rceil$, with $r_B = 2, r_C = 1$, $t_B = 1 - g$, $t_C = 1 - \min_{\chi \neq 0} d_\chi$, and $h_F = -\log\bigl[\frac{F_{J+1}}{F_J}(\frac{A_J}{A_{J+1}})^{r_F}\bigr]$. Using $A_*(G, \rho) = 6 b M_\rho V$ from Theorem 2B and $b_1 = B_1 / \lambda_0^{2n} \le \frac{1}{2} e^{2 A_*(G, \rho)}$:
$$
\left(1 - \frac{1}{J}\right) h_B - \frac{2 A_*(G, \rho) - \log 2}{J} \;\le\; -\log t_B \;\le\; h_B + \frac{2 A_*(G, \rho)}{J - 1},
$$
$$
\left(1 - \frac{1}{J}\right) h_C - \frac{A_*(G, \rho)}{J} \;\le\; -\log t_C \;\le\; h_C + \frac{A_*(G, \rho)}{J - 1}.
$$
Consequently, testing $h_B \ge s$ and $h_C \ge s$ separates a full physical gap $\ge 2s/(na)$ from one $< s/(2na)$ at the exact periods
$$
J_B = 2 + \left\lceil \frac{4 A_*(G, \rho)}{s} \right\rceil,
\qquad
J_C = 2 + \left\lceil \frac{2 A_*(G, \rho)}{s} \right\rceil,
$$
eliminating `#6471`'s $+4/s$ slack, halving the charged-sector period ($J_C$ vs $J_B$), and scaling both down by $M_\rho / (2D)$.

### Proof

**Proof of (4A).** For any integer $k \ge 1$, the maximum of $(\rho - x) x^k$ on $[0, \rho]$ is attained at $x = \frac{k}{k+1}\rho$ and equals $b_k^{\mathrm{all}} = \rho^{k+1}\frac{k^k}{(k+1)^{k+1}} = \frac{\rho^{k+1}}{k(1 + 1/k)^{k+1}}$. Since $e^u > 1 + u$ for $u = -\frac{1}{k+1} \neq 0$, we have $(1 - \frac{1}{k+1})^{k+1} < e^{-1}$, hence $(1 + \frac{1}{k})^{k+1} > e$ and
$$
b_k^{\mathrm{all}} < \frac{\rho}{e k}\,\rho^k \qquad (k \ge 1).
$$
Next, for $\ell \ge 2$, the function $\psi(\ell) := 1 - \frac{\log\ell}{\ell}$ has $\psi'(\ell) = \frac{\log\ell - 1}{\ell^2}$, so its global minimum on $[2, \infty)$ is attained at $\ell = e$, where $\psi(e) = 1 - \frac{1}{e} = \frac{e-1}{e}$. Thus $\ell - \log\ell \ge \frac{e-1}{e}\ell > 0$ for all $\ell \ge 2$.
- For $J = \lceil (\ell - \log\ell)/(2h) \rceil \ge 1$: we have $2hJ \ge \ell - \log\ell$, so $\rho^{2J} \le \epsilon\ell$, $2J \ge \frac{e-1}{e}\frac{\ell}{h}$, and $s^{-2J} \le s^{-2}(\epsilon\ell)^{-\theta}$. Hence $b_{2J}^{\mathrm{all}} < \frac{\rho}{2eJ}\rho^{2J} \le \frac{h\rho}{e-1}\epsilon$. Substituting into $\mu([s, 1]) \le \frac{L_J + b_{2J}^{\mathrm{all}}}{(s-\rho)s^{2J}}$ gives (1).
- For $K = \lceil (\ell - \log\ell)/h \rceil \ge 1$: since $\operatorname{spec}(T^n) \subset [0, 1]$, $x^K \ge 0$ on $[0, 1]$, so $\mu([s, 1]) \le \frac{D_K + b_K^{\mathrm{all}}}{(s-\rho)s^K}$. Here $hK \ge \ell - \log\ell$ gives $\rho^K \le \epsilon\ell$, $K \ge \frac{e-1}{e}\frac{\ell}{h}$, $b_K^{\mathrm{all}} < \frac{h\rho}{e-1}\epsilon$, and $s^{-K} \le s^{-1}(\epsilon\ell)^{-\theta}$, giving (2). $\square$

**Proof of (4B).** Write $a_j = A_j / \lambda_0^{nj}$ and $f_j = F_j / \lambda_0^{nj r_F}$. By Theorem 2B, $a_1 \le e^{A_*(G,\rho)}$, $c_1 \le e^{A_*(G,\rho)}$, and $b_1 = \frac{1}{2}(a_1^2 - a_2) < \frac{1}{2} a_1^2 \le \frac{1}{2} e^{2 A_*(G,\rho)}$. Applying log-convexity $(f_J/f_1)^{1/(J-1)} \le f_{J+1}/f_J \le t_F$ and $f_J \ge t_F^J$ with $\log b_1 \le 2 A_*(G,\rho) - \log 2$ gives the stated two-sided bounds. For separation with $J = 2 + \lceil 2 r_F A_*/s \rceil$:
- if $-\log t_F \ge 2s$, then $h_F \ge 2s - \frac{r_F A_*}{J-1} \ge 2s - \frac{s}{2} > s$;
- if $-\log t_F < s/2$, then $h_F < \frac{s/2 + r_F A_*/J}{1 - 1/J} \le s$, because $\frac{s}{2} + \frac{r_F A_*}{J} \le s(1 - \frac{1}{J}) \iff \frac{r_F A_*}{J} + \frac{s}{J} \le \frac{s}{2} \iff J \ge 2 + \frac{2 r_F A_*}{s}$. $\square$

---

## 5. Verification

All exact rational inequalities, multiplier tables, subgroup enumerations, Krawtchouk Fourier inversions, and $11/11$ negative controls are independently certified in pure Python 3 standard library exact rational arithmetic (`fractions.Fraction`, zero floats, `-O` rejected with exit code `2`) by `verify_certificate.py`; see `check_output.txt` and `RESULTS.md`.
