# Sharp Exact-Rational Local Regularity, Centered Local Trace Budgets, and Finite-$\beta$ Gibbs Bounds for 4D $SU(2)$ Wilson Gradient Flow (PC-141 · Block YM-D11)

**Roadmap target:** [PC-141](https://openrsi.foundation/openrsi-physics/#yang-mills) · Track D · **Block YM-D11** (*4D positive-flow-time Wilson observables*).  
**Builds on:** Huai-Ming Yu [#4736](https://github.com/OpenRSI-Foundation/physics-commons/issues/4736) (accepted), Jinchen He [#5946](https://github.com/OpenRSI-Foundation/physics-commons/issues/5946) (accepted), and Denis Titov [#6832](https://github.com/OpenRSI-Foundation/physics-commons/issues/6832) (accepted).  
**Scope and honesty notice:** This is a **strictly sharper partial result** on YM-D11. It sharpens the deterministic local regularity engine of #4736 (used directly in #6832 §3), strengthens the local trace-budget geometry of #6832 Theorem B/C, provides an explicit exact-rational finite-$N$ Vandermonde quantized-flux obstruction complementing #5946, and strictly tightens the finite-$\beta$ $SU(2)$ Wilson Gibbs MGF and energy bounds of #4736 Eq. (26)–(27). **Convergence of a fixed physical-size Wilson circle on the YM-D6 logarithmic trajectory ($\beta \sim \log(1/a)$) and the 4D Yang–Mills mass gap remain open.**

---

## 1. Setup and Notation

Let $\mathbb{T}_N^4 = (\mathbb{Z}/N\mathbb{Z})^4$ be the periodic four-torus of lattice side $N \ge 1$, mesh $a = 1/N$, and dimensionless lattice flow time $s = t/a^2$. Identify $SU(2)$ with the group of unit quaternions $U = c + u$ ($c = \mathrm{sc}\, U = \frac{1}{2}\mathrm{Tr}\, U \in [-1,1]$, $u = \mathrm{Im}\, U \in \mathbb{R}^3$, $c^2 + |u|^2 = 1$). On purely imaginary quaternions, $\mathrm{sc}(A B) = -A \cdot B$ and $\mathrm{Ad}_U A = U A U^{-1}$ is an orthogonal transformation.

For each unoriented elementary plaquette $p$ with ordered holonomy $H_p$, define the Euclidean chord norm and total defining Wilson energy:
$$
f_p = |1 - H_p| = \sqrt{2(1 - \mathrm{sc}\, H_p)} \in [0, 2], \qquad E(s) = \sum_p (1 - \mathrm{sc}\, H_p(s)) = \frac{1}{2} \sum_p f_p(s)^2.
$$
For each oriented link $e$, let $H_{p,e}$ denote the holonomy of an incident plaquette $p \ni e$ starting with $e$. The left gradient of $E$ is
$$
G_e = \sum_{p \ni e} \mathrm{Im}\, H_{p,e}, \qquad g_e = |G_e| \in [0, 6], \qquad \sum_{e:\,\mathrm{tail}(e)=x} G_e = 0,
$$
and the defining-action Wilson gradient flow is $\dot U_e = -G_e U_e$, which satisfies $\dot E = -\sum_{e>0} g_e^2 \le 0$.

For any lattice cell based at $x \in \mathbb{T}_N^4$, write $\Delta v(x) = \sum_{\nu = \pm 1, \dots, \pm 4} (v(x + \hat\nu) - v(x))$ for the scalar nearest-neighbor Laplacian, and $f_*(x,s)$, $g_*(x,s)$ for the maxima of $f_p$, $g_e$ over all positive cell types with bases within $\ell^\infty$ distance $2$ of $x$ at time $s$. For $128 \le R \le N/16$, $z \in \mathbb{T}_N^4$, and $s_* \ge R^2$, set
$$
B_R(z) = \{x \in \mathbb{T}_N^4 : |x - z|_\infty \le R\}, \qquad Q_R = B_R(z) \times [s_* - R^2, s_*],
$$
and write $E_{B_R(z)}(s)$ for the sum of $(1 - \mathrm{sc}\, H_p(s))$ over positive plaquettes with base in $B_R(z)$.

---

## 2. Theorem 1: Sharp Exact-Rational Plaquette and Link-Force Differential Inequalities

**Theorem 1 (Upgrading #4736 Eq. (8)).** *Along the 4D $SU(2)$ defining-action Wilson gradient flow on any finite periodic torus $\mathbb{T}_N^4$, every positive plaquette chord $f_p$ and every positive link force $g_e$ satisfy (with upper right time derivative at zeros):*
$$
(\partial_s - \Delta) f_p \le 24 f_*^2 + f_p^3 + 5 f_p f_*^2 \le 24 f_*^2 + 6 f_p f_*^2 \le 36 f_*^2, \tag{1a}
$$
$$
(\partial_s - \Delta) g_e \le 18 f_* g_* + 12 f_*^2 g_* \le 42 f_* g_*. \tag{1b}
$$
*In particular, the leading quadratic plaquette nonlinearity drops from $64$ (#4736 Eq. (8)) to $24$ ($2.67\times$ sharper; global bound $36$ vs $64$), and the leading bilinear link-force nonlinearity drops from $48$ (#4736 Eq. (8)) to $18$ ($2.67\times$ sharper; global bound $42$ vs $48$).*

### Proof of (1a)

Write $H = U_1 U_2 U_3 U_4 = c + v$ with $c = \mathrm{sc}\, H$, $v = \mathrm{Im}\, H$, $1 - c = \frac{1}{2} f_p^2$, and $|v|^2 = f_p^2 - \frac{1}{4} f_p^4$, so $|v| \le f_p$. With prefixes $P_i = U_1 \cdots U_{i-1}$ and $S = \sum_{i=1}^4 \mathrm{Ad}_{P_i} G_i$ (purely imaginary), we have $\dot H = -S H$.

**Case 1 ($0 < f_p < 2$).** Differentiating $\frac{1}{2} f_p^2 = 1 - \mathrm{sc}\, H$ directly yields the exact identity
$$
f_p \dot f_p = -\partial_s (\mathrm{sc}\, H) = \mathrm{sc}(S H) = -S \cdot v.
$$
Decompose $S$ into the own-face term ($4v$), four coplanar neighboring plaquettes, and four normal 3-cubes (as in #4736 §2.2):

1. *Own face:* $-(4v) \cdot v = -4|v|^2 = -4 f_p^2 + f_p^4$.
2. *Four coplanar neighbors:* Each contributes an imaginary vector $-w_j$ with $|w_j| = |\mathrm{Im}\, H_j| \le f_j$, hence $w_j \cdot v \le f_j |v| \le f_j f_p$ with zero quadratic error.
3. *Four normal 3-cubes:* For each normal cube, the transported side holonomies $S_1, S_2, S_3, S_4$ and transported normal-neighbor plaquette $V$ obey the exact ordered identity $S_4 S_3 S_2 S_1 = H V^{-1}$ (#4736 Eq. (9)). Write
   $$
   \sum_{i=1}^4 \mathrm{Im}\, S_i = \mathrm{Im}(H V^{-1}) - E_{\mathrm{cube}}, \qquad E_{\mathrm{cube}} = \mathrm{Im}\!\left(S_4 S_3 S_2 S_1 - 1 - \sum_{i=1}^4 (S_i - 1)\right).
   $$
   By exact telescoping,
   $$
   S_4 S_3 S_2 S_1 - 1 - \sum_{i=1}^4 (S_i - 1) = (S_4 - 1)(S_3 S_2 S_1 - 1) + (S_3 - 1)(S_2 S_1 - 1) + (S_2 - 1)(S_1 - 1),
   $$
   whose norm (and hence $|E_{\mathrm{cube}}|$) is at most $\sum_{1 \le a < b \le 4} |S_a - 1||S_b - 1| \le 6 f_*^2$. Thus $E_{\mathrm{cube}} \cdot v \le 6 f_*^2 f_p$.
   For $-\mathrm{Im}(H V^{-1}) \cdot v$, expand $\mathrm{Im}(H V^{-1}) = \mathrm{sc}(V) v - \mathrm{sc}(H)\,\mathrm{Im}\, V - v \times \mathrm{Im}\, V$. Because $(v \times \mathrm{Im}\, V) \cdot v = 0$ identically, the quadratic cross-product term **annihilates completely**:
   $$
   -\mathrm{Im}(H V^{-1}) \cdot v = -\mathrm{sc}(V)|v|^2 + \mathrm{sc}(H)(\mathrm{Im}\, V \cdot v)
   = -f_p^2 + \frac{1}{4} f_p^4 + \frac{1}{2} f_V^2 |v|^2 + \mathrm{Im}\, V \cdot v - \frac{1}{2} f_p^2 (\mathrm{Im}\, V \cdot v).
   $$
   Using $|v|^2 \le f_p^2$, $|\mathrm{Im}\, V \cdot v| \le f_V f_p$, and $f_p, f_V \le f_*$:
   $$
   -\mathrm{Im}(H V^{-1}) \cdot v \le -f_p^2 + f_V f_p + \frac{5}{4} f_p^2 f_*^2.
   $$

Summing the own-face term, four coplanar neighbors, and four normal cubes gives
$$
f_p \dot f_p \le -8 f_p^2 + \sum_{8\,\text{nbrs}} f_{\mathrm{nbr}} f_p + 24 f_*^2 f_p + (f_p^4 + 5 f_p^2 f_*^2) = f_p \Delta f_p + 24 f_*^2 f_p + f_p^4 + 5 f_p^2 f_*^2.
$$
Dividing by $f_p > 0$ yields (1a), and $f_p \le f_* \le 2$ gives $24 f_*^2 + 6 f_p f_*^2 \le 36 f_*^2$.

**Boundary cases ($f_p = 0$ and $f_p = 2$).** At $f_p = 0$ ($H = 1$), $D_s^+ f_p \le |\dot H| = |S| \le \sum_{8\,\text{nbrs}} f_{\mathrm{nbr}} + 24 f_*^2 = \Delta f_p + 24 f_*^2$. At $f_p = 2$ ($H = -1$), $f_p$ is at its global maximum $2$, so $D_s^+ f_p \le 0$, while $\Delta f_p \ge -16$ and $24 f_*^2 + 6 f_p f_*^2 = 144 \ge 16$, so $(D_s^+ - \Delta) f_p \le 16 \le 144$. $\square$

### Proof of (1b)

Fix a positive link $e = (x, \mu)$ to $y = x + \hat\mu$. For each of the six signed transverse directions $\nu$, let $H = U_e U_d U_{e'}^{-1} U_b^{-1} = c + u$ be the plaquette starting with $e$. By #4736 Eq. (10),
$$
-\dot H = \left(G_e + \mathrm{Ad}_{U_e} G_d - \mathrm{Ad}_{H U_b} G_{e'} - \mathrm{Ad}_H G_b\right) H.
$$
Factor $H$ symmetrically to the left on the last two terms: setting the purely imaginary quaternions $A = G_e + \mathrm{Ad}_{U_e} G_d$ and $B = \mathrm{Ad}_{U_b} G_{e'} + G_b$, we obtain the exact identity
$$
-\dot H = A H - H B.
$$
Taking imaginary parts eliminates both $\mathrm{Ad}_H$ conjugations completely:
$$
\mathrm{Im}(-\dot H) = \mathrm{Im}(A H) - \mathrm{Im}(H B) = (c A + A \times u) - (c B - B \times u) = (A - B) - (1 - c)(A - B) + (A + B) \times u.
$$
Sum over the six signed transverse plaquettes $p \ni e$. By the vertex divergence identity $\sum_{\mathrm{tail}(e')=v} G_{e'} = 0$ (#4736 Eq. (7)),
$$
\sum_{p \ni e} (A_p - B_p) = 8 G_e - \sum_{8\,\text{nbrs}} (\text{orthogonally transported } G_{\mathrm{nbr}}).
$$
For $g_e > 0$, dot $\dot G_e = \sum_{p \ni e} \mathrm{Im}(\dot H_p)$ with $G_e$:
1. The linear term gives $\le -8 g_e^2 + \sum_{8\,\text{nbrs}} g_{\mathrm{nbr}} g_e = g_e \Delta g_e$.
2. Because $(G_e \times u_p) \cdot G_e = 0$ identically, only the three non-$G_e$ terms in $A_p + B_p$ survive in the cross product, contributing at most $3 g_* |u_p| g_e \le 3 f_* g_* g_e$ per plaquette ($18 f_* g_* g_e$ over all six).
3. Since $1 - c_p = \frac{1}{2} f_p^2$ and $|A_p - B_p| \le 4 g_*$, the scalar-deficit term contributes at most $2 f_*^2 g_* g_e$ per plaquette ($12 f_*^2 g_* g_e$ over all six).

Dividing by $g_e > 0$ yields (1b). At $g_e = 0$, $G_e = 0$ implies $|A_p \pm B_p| \le 3 g_*$, so $D_s^+ g_e \le |\dot G_e| \le \Delta g_e + 18 f_* g_* + 9 f_*^2 g_*$. $\square$

---

## 3. Theorem 2: Sharp Deterministic Local Regularity Cylinder Theorem

**Lemma 2.1 (Sharp 4D heat-kernel $\ell^2$ and 4th-moment stopped-walk bounds).** *Let $X_v$ be the continuous-time simple random walk on $\mathbb{Z}^4$ with generator $\Delta$ (jump rate $1$ in each of the $8$ signed directions), free kernel $p_u$, and first exit time $\sigma_d = \inf\{v \ge 0 : |X_v - X_0|_\infty \ge d\}$ ($d \in \mathbb{Z}_{\ge 1}$). For every $u > 0$:*
$$
\|p_u\|_{\ell^2(\mathbb{Z}^4)} \le \frac{\pi}{32 u} < \frac{1}{10 u}, \qquad \Pr(\sigma_d \le u) \le \min\!\left(\frac{8u}{d^2},\; \frac{48 u^2 + 8 u}{d^4}\right). \tag{2}
$$

*Proof.* In 1D, symmetry and the semigroup property give $\sum_{x\in\mathbb{Z}} p_u^{(1)}(x)^2 = p_{2u}^{(1)}(0) = \frac{1}{2\pi}\int_{-\pi}^\pi e^{-4u(1-\cos\theta)}\,d\theta$. Using $1 - \cos\theta \ge \frac{2}{\pi^2}\theta^2$ on $[-\pi,\pi]$ yields $p_{2u}^{(1)}(0) \le \frac{1}{2\pi}\int_{-\infty}^\infty e^{-8u\theta^2/\pi^2}\,d\theta = \sqrt{\frac{\pi}{32u}}$. In 4D, $\|p_u\|_{\ell^2(\mathbb{Z}^4)} = (p_{2u}^{(1)}(0))^2 \le \frac{\pi}{32u} < \frac{22/7}{32u} = \frac{11}{112u} < \frac{1}{10u}$ (a $40\times$ improvement over #4736 Eq. (11)'s $4/u$).

For the exit bound, each 1D coordinate $Y_v = X_v^{(j)} - X_0^{(j)}$ has generator $\Delta_1 f(y) = f(y+1) + f(y-1) - 2f(y)$, obeying $\Delta_1(y^2) = 2$ and $\Delta_1(y^4) = 12 y^2 + 2 \ge 0$. Thus $Y_v^4$ is a nonnegative submartingale with $\mathbb{E}[Y_u^4] = \int_0^u (12(2v) + 2)\,dv = 12 u^2 + 2 u$. Optional stopping at $\tau_d^{(j)} \wedge u$ gives $\Pr(\tau_d^{(j)} \le u) \le (12 u^2 + 2u)/d^4$, and a union bound over $j=1,2,3,4$ yields $\Pr(\sigma_d \le u) \le (48 u^2 + 8u)/d^4$. $\square$

**Theorem 2 (Sharp Local Regularity on $Q_R$, upgrading #4736 Eq. (2) and #6832 §3).** *For every integer $128 \le R \le N/16$, lattice center $z \in \mathbb{T}_N^4$, $s_* \ge R^2$, and every initial configuration on $\mathbb{T}_N^4$:*
$$
\sup_{s_* - R^2 \le s \le s_*} E_{B_R(z)}(s) \le \epsilon_*^{\mathrm{new}} = 2^{-15}
\quad\Longrightarrow\quad
\begin{cases}
f_p \le 2^{10} / R^2 = 1024 / R^2 & \text{in } Q_{R/2}, \\[4pt]
|G_e| \le 2^{24} / R^3 = 16{,}777{,}216 / R^3 & \text{in } Q_{R/4}.
\end{cases} \tag{3}
$$
*Compared with #4736 Eq. (2) ($\epsilon_* = 2^{-44}$, $C_f = 2^{14}$, $C_g = 2^{56}$), Theorem 2 widens the energy threshold by $2^{29} = 536{,}870{,}912\times$, sharpens interior plaquette-chord control by $16\times$, and sharpens interior link-force control by $2^{32} = 4{,}294{,}967{,}296\times$.*

### Proof of Theorem 2

**Step 1 (Curvature on $Q_{R/2}$).** Define $\rho(x,s) = \min(R - |x-z|_\infty, \sqrt{s - (s_* - R^2)})$ on $Q_R$. Suppose for contradiction that $\max_{Q_R} \rho^2 f_p > M_f = 256$. At a maximizer $(x,s)$ with chord $h = f_p(x,s) \le 2$, we have $\rho^2 > 128 > 11^2$, so $\rho > \rho_0 = 11$. Set
$$
\alpha = \frac{1}{8}, \qquad \beta_m = \frac{1}{3}, \qquad \eta = \frac{1}{512}, \qquad d = \lfloor \alpha \rho \rfloor \ge 1, \qquad u = \frac{\eta}{h}.
$$
Then $d + 2 \le (\frac{1}{8} + \frac{2}{11})\rho = \frac{27}{88}\rho < \frac{1}{3}\rho = \beta_m \rho$, and $u < \frac{\eta}{M_f}\rho^2 = \frac{1}{131072}\rho^2 \le (2\beta_m - \beta_m^2)\rho^2 = \frac{5}{9}\rho^2$. Hence throughout the stopped box of spatial radius $d$ (plus $2$-step neighborhood) and backward duration $u$, every point satisfies $\rho' \ge (1 - \beta_m)\rho = \frac{2}{3}\rho$, so $f_* \le K_f h$ with $K_f = \frac{9}{4}$. By Theorem 1 (1a), $(\partial_s - \Delta) f_p \le 36 K_f^2 h^2$.

Applying the stopped-walk inequality (#4736 Eq. (12)) with Lemma 2.1 and $d \ge (\frac{1}{8} - \frac{1}{11})\rho = \frac{3}{88}\rho$, then dividing by $h$:
$$
1 \le K_f \Pr(\sigma_d \le u) + \frac{\sqrt{2\epsilon_*^{\mathrm{new}}}}{10\eta} + 36 K_f^2 \eta.
$$
With $r_{ud^2} = (\eta / M_f)/(3/88)^2$, exact rational arithmetic (verified in `verify_certificate.py`) confirms
$$
\mathrm{rem}_f := 1 - K_f \min\!\left(8 r_{ud^2},\; 48 r_{ud^2}^2 + \frac{8 r_{ud^2}}{(3/88)^2 \cdot 11^2}\right) - 36 \cdot \frac{81}{16} \cdot \frac{1}{512} > 0
$$
and $2 \cdot 2^{-15} < 100 \eta^2 \mathrm{rem}_f^2$, yielding the strict contradiction $1 < 1$. Thus $\rho^2 f_p \le 256$ on $Q_R$; on $Q_{R/2}$ we have $\rho \ge R/2$, so $f_p \le 1024 / R^2$.

**Step 2 (Localized dissipation on $Q_{R/2}$ and link force on $Q_{R/4}$).** Take the linear cutoff $\chi = 1$ on $B_{R/2}(z)$, $\chi = 0$ outside $B_{3R/4}(z)$ (step $D = 4/R$; all touched plaquettes lie in $B_R(z)$ since $R \ge 128$). Integrating the localized energy-dissipation identity (#4736 Eq. (15)) over the $Q_{R/2}$ time window $[s_* - R^2/4, s_*]$ (duration $R^2/4$ rather than $R^2$) gives
$$
I_{\mathrm{diss}} := \int_{s_* - R^2/4}^{s_*} \sum_{e:\,\mathrm{base}(e) \in B_{R/2}(z),\, e>0} g_e(s)^2\,ds \le 2\left(1 + 3 \cdot \frac{16}{R^2} \cdot 48 \cdot \frac{R^2}{4}\right)\epsilon_*^{\mathrm{new}} = 1154\,\epsilon_*^{\mathrm{new}}.
$$
Now let $\rho_{R/2}$ be the parabolic distance to the parabolic boundary of $Q_{R/2}$, and maximize $\rho_{R/2}^3 g_e$ on $Q_{R/2}$ with value $M_g^{\mathrm{act}} = \rho^3 h$. If $\rho < \rho_{\mathrm{cut}} = 32$, then $\rho^3 h \le 6 \cdot 32^3 = 196{,}608 < 2^{18}$. Otherwise set
$$
\alpha_g = \frac{3}{16}, \qquad \beta_g = \frac{1}{4}, \qquad \theta = 2^{-14}, \qquad d = \lfloor \alpha_g \rho \rfloor \ge 6, \qquad u = \theta \rho^2.
$$
Then $d + 2 \le (\frac{3}{16} + \frac{2}{32})\rho = \frac{1}{4}\rho = \beta_g \rho$, $u \le \frac{7}{16}\rho^2$, $g_* \le K_g h$ with $K_g = (4/3)^3 = 64/27$, and on $Q_{R/2}$ we have $R \ge 2\rho$ and $R \ge 128$, so $f_* \le 1024/(4\rho^2) = 256/\rho^2$ and $f_* \le 1024/128^2 = 1/16$. By Theorem 1 (1b), $(\partial_s - \Delta) g_e \le (18 + 12 \cdot \frac{1}{16}) f_* g_* = \frac{75}{4} f_* g_*$.

Averaging the stopped-walk inequality over $v \in [u/2, u]$ and applying Cauchy–Schwarz with Lemma 2.1:
$$
\frac{2}{u} \int_{u/2}^u \frac{1}{10v} \|g(s-v)\|_{\ell^2(B_{R/2})}\,dv \le \frac{2}{u} \sqrt{\int_{u/2}^u \frac{dv}{100 v^2}} \sqrt{I_{\mathrm{diss}}} = \frac{\sqrt{I_{\mathrm{diss}}}}{5 u^{3/2}}.
$$
Using the 4th-moment exit bound of Lemma 2.1 with $d \ge (\frac{3}{16} - \frac{1}{32})\rho = \frac{5}{32}\rho$, we obtain $h \le \mathrm{bracket}_g \cdot h + \frac{\sqrt{I_{\mathrm{diss}}}}{5 u^{3/2}}$ with $\mathrm{bracket}_g = K_g p_{\mathrm{exit},g} + \frac{75}{4} \cdot 256 \cdot K_g \theta < 1$, and exact rational arithmetic certifies
$$
(2^{18})^2 > \frac{1154 \cdot 2^{-15}}{25 (1 - \mathrm{bracket}_g)^2 \theta^3}.
$$
Hence $\rho_{R/2}^3 g_e \le 2^{18}$ on $Q_{R/2}$. On $Q_{R/4}$ we have $\rho_{R/2} \ge R/4$, so $|G_e| \le 64 \cdot 2^{18} / R^3 = 2^{24} / R^3$. $\square$

**Corollary 2.2 (Quantitative Tube & Loop-Comparison Sharpening for #4736 and #6832 §3).** *In the moving-scale tube covering of #4736 §5–§7.4 and #6832 §3 (with $B = \beta^{5/14}$), replacing #4736 Eq. (2) by Theorem 2 increases the admissible box-energy threshold in Markov's inequality by $2^{29}\times$, reduces the spatial ribbon-comparison constant by $16\times$, and reduces the temporal link-speed constant by $2^{32}\times$.*

---

## 4. Theorem 3: Centered Commutator Local Trace Budget and Exact-Rational Finite-$N$ Stationary Flux Obstruction

**Theorem 3 (Upgrading #6832 Theorem B/C & `6-tests.md`, and complementing #5946).**

1. *(Centered commutator words and $2^{k+1}\times$ finite-$N$ trace budget reduction.)* For any integer stride $m \ge 1$, signed coordinate plane $(i,j)$, and derivative word $I = (i_1, \dots, i_k)$ of order $k \ge 0$, let $C_I(x)$ be the recursive order-$k$ commutator loop of #6832 `6-tests.md` §1 (length $c_k m$ with $c_k = 6 \cdot 2^k - 2$). Translating the base vertex to $x_{\mathrm{ctr}} = -\sum_{\mu=1}^4 \lfloor \frac{c_\mu m}{2} \rfloor \hat e_\mu$ (where $c_\mu$ counts occurrences of axis $\mu$ in $I$ plus $\mathbf{1}_{\mu \in \{|i|,|j|\}}$) and conjugating back to $0$ by a shortest lattice path $\gamma$ of length $\le \frac{k+2}{2} m$ produces a based loop $C_I^{\mathrm{ctr}}(0) = \gamma C_I(x_{\mathrm{ctr}}) \gamma^{-1}$ with:
   - exact $\ell^\infty$ support radius at most $\lceil \frac{(k+1)m}{2} \rceil \le \frac{k+2}{2} m$ (strictly half of #6832's $(k+2)m$), and
   - word length at most $(c_k + k + 2)m$.
   Consequently, inside a fixed shrinking box $B_R(0)$ of radius $R$, the maximal admissible stride $m = \lfloor \frac{2R}{k+2} \rfloor$ is at least twice #6832's $\lfloor \frac{R}{k+2} \rfloor$, reducing the leading finite-$N$ word-length budget $d(N, R, k, u) \asymp c_k |u| N^{k+2} / m^{k+1}$ for recovering $\exp(u X_I)$ by at least $2^{k+1}\times$ at every derivative order $k \ge 0$.

2. *(Exact-rational finite-$N$ stationary quantized-flux obstruction.)* Let $N$ be even and $K \ge 1$ with $N \ge 2(K+2)$, and let $C$ be a contractible coordinate loop in the $(1,2)$-plane enclosing signed area $A = N^2/4$ (physical area $1/4$). Using the $K+2$ exact stationary quantized-flux configurations $m_r = 2r$ ($0 \le r \le K+1$) with plaquette energies $0 = x_0 < x_1 < \cdots < x_{K+1} \le 2$ and alternating circle traces $W_{2r}(C) = (-1)^r$, the normalized Vandermonde null vector $v_r = \prod_{s \ne r} (x_r - x_s)^{-1}$ strictly alternates in sign and splits into two exact stationary probability laws $\mu_+, \mu_-$ on $\mathbb{T}_N^4$ satisfying:
   - $G_e \equiv 0$ on every link (exact fixed points of the nonlinear 4D $SU(2)$ Wilson gradient flow for all $s \ge 0$),
   - $\mathbb{E}_{\mu_+}[E_p^j] = \mathbb{E}_{\mu_-}[E_p^j]$ identically for all $0 \le j \le K$, and
   - $|\mathbb{E}_{\mu_+}[W(C, s)] - \mathbb{E}_{\mu_-}[W(C, s)]| = 2$ (opposite expectations $+1$ and $-1$) at every flow time $s \ge 0$.
   In particular, for every $N = 6L$ ($L$ odd) and $K = 2$, the purely rational-cosine fluxes $m \in \{0, N^2/6, N^2/3, N^2/2\}$ yield plaquette energies $x_r \in \{0, \frac{1}{2}, \frac{3}{2}, 2\}$ and exact rational measures
   $$
   \mu_- = \frac{1}{3}\delta_{0} + \frac{2}{3}\delta_{N^2/3}, \qquad \mu_+ = \frac{2}{3}\delta_{N^2/6} + \frac{1}{3}\delta_{N^2/2},
   $$
   matching $\mathbb{E}[E_p] = 1$ and $\mathbb{E}[E_p^2] = \frac{3}{2}$ identically while separating $\mathbb{E}_{\mu_-}[W(C,s)] = +1$ and $\mathbb{E}_{\mu_+}[W(C,s)] = -1$ for all $s \ge 0$.

### Proof of Theorem 3

For Part 1, the union of the $2^k$ translated $m \times m$ squares in $C_I(0)$ spans $[0, c_\mu m]$ along each axis $\mu$, where $\sum_{\mu=1}^4 c_\mu = k + 2$ and $\max_\mu c_\mu \le k + 1$. Shifting by $-\lfloor c_\mu m / 2 \rfloor$ places every vertex in $[-\lfloor c_\mu m / 2 \rfloor, \lceil c_\mu m / 2 \rceil]$, whose maximum absolute coordinate is $\lceil \frac{c_\mu m}{2} \rceil \le \lceil \frac{(k+1)m}{2} \rceil \le \frac{k+2}{2} m$. The monotone lattice path $\gamma$ from $0$ to $x_{\mathrm{ctr}}$ stays inside the same centered box and has length $\sum_\mu \lfloor c_\mu m/2 \rfloor \le \frac{k+2}{2} m$. Since $C_I^{\mathrm{ctr}}(0)$ is a fixed-base conjugate of $C_I(x_{\mathrm{ctr}})$ and $X_I$ transforms covariantly by conjugation, the jet expansion $Z_I = (C_I^{\mathrm{ctr}} - 1)/h^{k+2} = X_I(0) + O(h)$ holds identically on every good tube of #6832 IV, while doubling $m$ cuts $(N/m)^{k+2} m = N^{k+2}/m^{k+1}$ by $2^{k+1}$.

For Part 2, on a uniform $(1,2)$-plane flux $H_p = \exp(J \theta)$ ($J^2 = -1$), every $(1,2)$-link belongs to two $(1,2)$-plaquettes of opposite orientation, so $G_e = (\sin\theta + \sin(-\theta))J = 0$; links in directions $3,4$ only touch trivial plaquettes, so $G_e = 0$ everywhere. For $x_0 < x_1 < \cdots < x_{K+1}$, Lagrange interpolation of $x^j$ ($0 \le j \le K$) gives $\sum_{r=0}^{K+1} v_r x_r^j = 0$, and $v_r$ has sign $(-1)^{K+1-r}$ (strictly alternating). Because $W_{2r}(C) = \cos(2\pi (2r)(N^2/4)/N^2) = \cos(\pi r) = (-1)^r$ also strictly alternates in sign, splitting $v = v_+ - v_-$ and normalizing by $Z = \sum_{v_r > 0} v_r = \sum_{v_r < 0} (-v_r)$ (since $\sum v_r = 0$) puts all mass of $\mu_+$ on one sign of $W(C)$ and all mass of $\mu_-$ on the opposite sign. For $N = 6L$ ($L$ odd), $A = 9 L^2$ is odd, so $m_j = 3 j L^2$ ($j \in \{0,2,4,6\}$) gives $\cos\theta \in \{1, \frac{1}{2}, -\frac{1}{2}, -1\}$, $x_r \in \{0, \frac{1}{2}, \frac{3}{2}, 2\}$, and $W(C) = \cos(3 j L^2 \pi / 2) \in \{+1, -1, +1, -1\}$, with $v = (-\frac{2}{3}, \frac{4}{3}, -\frac{4}{3}, \frac{2}{3})$. $\square$

---

## 5. Theorem 4: Exact Finite-$\beta$ $SU(2)$ Wilson Gibbs Plaquette MGF and Energy Bound

**Theorem 4 (Upgrading #4736 Eq. (26)–(27)).** *Let $I(b) = \int_{SU(2)} e^{-b(1 - \mathrm{sc}\, U)}\,dU$ for $b > 0$. Then:*
1. *For every $b > 0$,*
   $$
   -\frac{I'(b)}{I(b)} = \mathbb{E}_b[1 - \mathrm{sc}\, U] < \min\!\left(1,\; \frac{6}{4b + 1}\right) < \frac{3}{2b}, \tag{4a}
   $$
   *matching the exact large-$b$ asymptotic $\frac{3}{2b} - \frac{3}{8b^2} + O(b^{-3})$ through both $O(b^{-1})$ and $O(b^{-2})$.*
2. *Under the 4D $SU(2)$ Wilson Gibbs measure at any $\beta > 0$, for all deterministic $0 \le \lambda_p < \beta/2$:*
   $$
   \mathbb{E}_\beta \exp\!\left(\sum_p \lambda_p (1 - \mathrm{sc}\, H_p)\right) \le \prod_p \left[\frac{I(\beta - 2\lambda_p)}{I(\beta)}\right]^{1/2} \le \prod_p \left(1 - \frac{8\lambda_p}{4\beta + 1}\right)^{-3/4}, \tag{4b}
   $$
   *which is strictly sharper than #4736 Eq. (26)'s $\prod_p (1 - 2\lambda_p/\beta)^{-3/4}$ for every $\beta > 0$, $0 < \lambda_p < \beta/2$, and remains finite at the endpoint $\lambda_p \uparrow \beta/2$ (limit $(4\beta+1)^{3/4}$).*
3. *At every lattice flow time $s \ge 0$ and every $\beta > 0$:*
   $$
   N^{-4}\,\mathbb{E}_\beta E(s) \le \min\!\left(6,\; \frac{36}{4\beta + 1}\right) < \frac{9}{\beta}, \tag{4c}
   $$
   *and for every $K > 0$,*
   $$
   \Pr_\beta(E(s) > K) \le \inf_{0 < u < 1} \exp\!\left(-\frac{u \beta K}{2} - \frac{9 N^4}{2} \log\!\left(1 - \frac{4\beta u}{4\beta + 1}\right)\right). \tag{4d}
   $$

### Proof of Theorem 4

Under $SU(2)$ Haar measure, $v = 1 - \mathrm{sc}\, U \in [0, 2]$ has density $\frac{2}{\pi}\sqrt{v(2-v)}\,dv$, symmetric about $v = 1$. Since $e^{-bv}$ is strictly decreasing on $[0, 2]$ for $b > 0$, $\mathbb{E}_b[v] < 1$. Next, integrate by parts on $v\sqrt{v(2-v)}$ (which vanishes at both endpoints $v = 0$ and $v = 2$):
$$
b \int_0^2 e^{-bv} v\sqrt{v(2-v)}\,dv = \int_0^2 e^{-bv} \frac{d}{dv}\!\left(v\sqrt{v(2-v)}\right) dv = \int_0^2 e^{-bv} \frac{3 - 2v}{2 - v}\sqrt{v(2-v)}\,dv.
$$
Use the exact rational partial-fraction identity
$$
\frac{3 - 2v}{2 - v} = \frac{3}{2} - \frac{v}{4} - \frac{v^2}{4(2 - v)} \qquad (v \in [0, 2)).
$$
Dividing by $I(b)$ yields
$$
\left(b + \frac{1}{4}\right) \mathbb{E}_b[v] = \frac{3}{2} - \frac{1}{4}\mathbb{E}_b\!\left[\frac{v^2}{2 - v}\right] < \frac{3}{2}
\quad\Longrightarrow\quad
-\frac{I'(b)}{I(b)} = \mathbb{E}_b[v] < \frac{6}{4b + 1}.
$$
Integrating $-\frac{I'(b)}{I(b)} < \frac{6}{4b+1}$ over $b \in [\beta - 2\lambda_p, \beta]$ gives
$$
\log\!\left(\frac{I(\beta - 2\lambda_p)}{I(\beta)}\right) < \int_{\beta - 2\lambda_p}^\beta \frac{6}{4b + 1}\,db = -\frac{3}{2}\log\!\left(1 - \frac{8\lambda_p}{4\beta + 1}\right).
$$
Combining this with the transfer-matrix inequality of #4736 Eq. (26) proves (4b). Differentiating (4b) at $\lambda_p = 0$ (and using $\mathbb{E}_\beta E(s) \le \mathbb{E}_\beta E(0)$ by flow dissipation, plus $6 N^4$ plaquettes) yields (4c), and Markov's inequality with $\lambda_p = u\beta/2$ yields (4d). $\square$

---

## 6. Verification Map and Scope Summary

All algebraic identities, exact-rational inequalities, finite-lattice commutator radius checks, Vandermonde flux obstructions ($K=1,\dots,6$), and **8 hypothesis-perturbation negative controls (NC1–NC8)** are certified deterministically in pure Python 3 exact rational arithmetic (`fractions.Fraction`, zero floats, zero `math.*`, refusing `-O` with exit code `2`) by `verify_certificate.py` (output captured in `check_output.txt`).

**What remains open for YM-D11:** Neither these sharper local regularity/Gibbs bounds nor #6832's $\beta^{-10/7}$ dissipation bound implies uniform-in-$a$ physical-scale tightness of $E(t_*/a^2)$ along the YM-D6 logarithmic trajectory $\beta \sim \log(1/a)$, nor convergence of a reference physical-size Wilson circle expectation.
