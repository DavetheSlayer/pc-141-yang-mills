# YM-D10 · Sharp Purity-Defect Contraction, Scale-Homogeneous Linearization, Localized Adaptive-Cut Response, and Exact Phase-Spread Characterization

**Roadmap node:** [PC-141 · YM-D10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D10/) (*4D scalar moment uniqueness on the chosen Wilson trajectory*)  
**Baseline:** Physics Commons [#6358](https://github.com/OpenRSI-Foundation/physics-commons/issues/6358) (Denis Titov, accepted 2026-12-25)  
**Machine verification:** `verify_certificate.py` (pure Python 3 stdlib, exact `fractions.Fraction`, zero floats, `-O` rejected, 8/8 negative controls)

---

## 0. Scope and Honest Status

This note establishes four rigorous, self-contained theorems that strictly sharpen and repair the finite-volume covariance stability, action/probe response, and phase-mixture uniqueness machinery of [#6358](https://github.com/OpenRSI-Foundation/physics-commons/issues/6358) for 4D isotropic Wilson lattice gauge theory (and general reflection-positive lattice systems):

1. **Theorem 1** sharpens the fixed-regulator two-volume pressure-excess and non-dyadic replication bounds of `#6358` (`proof.md`, Eqs. (1)–(4)): it widens the purity-defect seed threshold by **$13.52\times$** (from $d_s \le 1/676$ to $d_s \le 1/50$), cuts the infinite-volume pressure excess $G_s$ by **$143.1\times$** (and **$180.8\times$** on `#6358`'s domain), cuts the non-dyadic replication exponent $D$ by **$312.3\times$** (and **$391.9\times$** on `#6358`'s domain; **$12{,}165\times$** for dyadic volumes $t = 2^m s$), and proves asymptotic sharpness of the quadratic $d_s^2$ law.
2. **Theorem 2** replaces `#6358` Eq. (1)'s Bernoulli linearization with a **scale-homogeneous 16th-root bound** that strictly beats `#6358` Eq. (1) for every $D > 0$ (replacing $e^D$ by $e^{D/16}$ and eliminating the artificial floor of $1$ on $B$), proves **pair-moment dominance** (the leading $O(\sqrt{D})$ constant depends only on the 120 reflected pair covariances $M_2^+$, not on the 65,399 higher-order moments up to order 16), and uncovers an **$O(D^{2/3})$** speedup when $M_2 \le 0$.
3. **Theorem 3** proves that `#6358`'s global two-cut response bound $\mathcal{T}(A, B)$ (`transport.md`, Eq. (5)) suffers from an **unavoidable $\Omega(L^{(d-1)/2})$ area-law divergence** as $L \to \infty$ even on a massive, exponentially clustering, reflection-positive lattice model ($\Omega(L^{3/2})$ in $d = 4$), and eliminates this divergence completely via a **localized adaptive-cut response bound** $\mathcal{T}_{\mathrm{loc}}(A, B)$ that stays $O(1)$ uniformly in $L$.
4. **Theorem 4** proves an **exact Pythagorean decomposition** of `#6358`'s phase-spread zero test (`phase.md`, Eq. (9)), yielding a necessary and sufficient characterization **without** `#6358`'s continuity or full-support assumptions, and shows that zero-integral test functions ($\int f = 0$ or $\int h = 0$) admit **single-replica centering ($a = 1$)** that halves the exponents in Theorem 1 and `#6358` Eq. (8) and removes `#6358`'s constant-bit obstruction.

**What remains open (explicit scope boundary):** Just as in `#6358`, none of the continuum-limit input hypotheses — vanishing half-period purity defect $d_{N,p} \to 0$ on the chosen asymptotically free 4D $SU(2)$ Wilson trajectory of YM-D6, uniform control of reflected moments and localized action responses along that trajectory, or bounded pressure cost $M < \infty$ with vanishing phase spread — is proved here. Compatibility of the chosen scalar lift with the normalized stress trace in a selected component also remains open. We make no claim to an unconditional solution of YM-D10 or PC-141.

---

## 1. Setting and Notation

Let $G \subset U(m)$ be a compact Lie group (in particular $SU(2)$ with $m = 2$). On a four-dimensional periodic torus $\mathbb{T}_x = \prod_{\mu=1}^4 (\mathbb{Z}/x_\mu\mathbb{Z})$ with positive integer sides $x = (x_1, x_2, x_3, x_4)$, consider the isotropic Wilson measure with normalized product Haar measure and weight $\exp(-b \sum_P e_P)$, where $b \ge 0$ and $e_P = 1 - \operatorname{Re}\operatorname{Tr}(U_P)/m \in [0, 2]$. Write:
- $Z(x)$ for the unnormalized partition function, $V(x) = \prod_{\mu=1}^4 x_\mu$, $F(x) = V(x)^{-1}\log Z(x)$, and $F_s = F(s, s, s, s)$,
- $F_\infty = \lim_{s\to\infty} F_s$ (which exists since $F$ is nonincreasing in each coordinate and bounded below), and $G_s = s^4(F_s - F_\infty)$,
- for even $s \ge 8$ and a transverse triple $y = (y_1, y_2, y_3)$, the half-period log-purity defect
  $$d(y) := 2\log Z(s/2, y) - \log Z(s, y) \ge 0, \qquad d_s := d(s, s, s).$$

As established in `#6358` `proof.md` §2, the transfer operator $T_y$ in the designated axis with transverse sides $y$ is positive trace class with top eigenvalue $\Lambda(y) > 0$ (counted once) and remaining eigenvalues $\lambda_j(y) \in [0, \Lambda(y)]$. Define the spectral remainder
$$r(u; y) := \frac{Z(u, y)}{\Lambda(y)^u} - 1 = \sum_{j \ge 1} \left(\frac{\lambda_j(y)}{\Lambda(y)}\right)^u \ge 0.$$
Then $r(v; y) \le r(u; y)^{v/u}$ for $v \ge u$, and for any $v \ge u$:
$$0 \le F(u, y) - F(v, y) \le \frac{\log(1 + r(u; y))}{u \prod_{i=1}^3 y_i}. \tag{1.1}$$

For $a \ge 1$ independent replicas, let $\mu_t$ denote expectation in the $a$-fold product measure on side $t$. Let $W$ be a real bounded measurable gauge-invariant local observable supported strictly inside the half-cell $(0, s/2)^4$, let $W_1, \dots, W_{16}$ be its 16 coordinate-plane reflections in the $s$-cube, and set $X_i = W_i - \mu_s W$.

---

## 2. Theorem 1: Exact Purity Inversion, Widened Contraction, and Non-Dyadic Cancellation

### Lemma 1.1 (Exact spectral-remainder inversion)
Let $R_1 = r(s/2; y)$ and $R_2 = r(s; y)$. If $d(y) < \log 2$, then $R_1 < 1$ and
$$R_1 \le \frac{e^{d(y)} - 1}{1 + \sqrt{1 - (e^{d(y)} - 1)^2}} < 1, \qquad \log(1 + R_2) \le R_2 \le R_1^2.$$
Moreover, for all $d \in [0, 1/2]$, setting
$$E_+(d) := 1 + d + \frac{d^2}{2} + \frac{d^3}{6} + \frac{d^4}{24(1 - d/5)}, \qquad u_+(d) := E_+(d) - 1 < 1, \qquad \Phi(d) := \frac{u_+(d)}{2 - \tfrac{1}{2}u_+(d)^2 - \tfrac{1}{2}u_+(d)^4},$$
we have $R_1 \le \Phi(d(y))$, $\log(1 + R_2) \le \Phi(d(y))^2$, and $d \mapsto \Phi(d)/d$ is strictly increasing on $(0, 1/2]$.

**Proof.** Put $\theta_j = (\lambda_j/\Lambda)^{s/2} \in [0, 1]$, so $R_1 = \sum_{j\ge 1}\theta_j$ and $R_2 = \sum_{j\ge 1}\theta_j^2$. Since $\theta_j \in [0, 1]$, we have both $R_2 \le R_1$ and $R_2 \le R_1^2$. From $R_2 \le R_1$,
$$d(y) = 2\log(1 + R_1) - \log(1 + R_2) \ge \log(1 + R_1),$$
so $d(y) < \log 2$ implies $R_1 \le e^{d(y)} - 1 < 1$. Next, from $R_2 \le R_1^2$,
$$\frac{(1 + R_1)^2}{1 + R_1^2} \le e^{d(y)} =: 1 + u, \qquad u \in [0, 1).$$
Clearing the denominator gives $u R_1^2 - 2 R_1 + u \ge 0$. The two roots of $u x^2 - 2x + u = 0$ are $x_- = \frac{1 - \sqrt{1 - u^2}}{u} = \frac{u}{1 + \sqrt{1 - u^2}} \in [0, 1)$ and $x_+ = 1/x_- > 1$. Since $R_1 \in [0, 1)$, we must have $R_1 \le x_-$.

For $d \in [0, 1/2]$, $(4+k)! \ge 24 \cdot 5^k$ for all $k \ge 0$, so $e^d \le E_+(d)$ and $u \le u_+(d) < 1$ (since $E_+(1/2) < 1.65$). For all $t = u_+^2 \in [0, 1]$, the exact algebraic identity
$$\left(1 - \frac{t}{2} - \frac{t^2}{2}\right)^2 - (1 - t) = -\frac{t^2(1-t)(3+t)}{4} \le 0$$
together with $1 - t/2 - t^2/2 \ge 0$ implies $\sqrt{1 - u_+^2} \ge 1 - u_+^2/2 - u_+^4/2$, hence $R_1 \le \Phi(d(y))$. Finally, $u_+(d)/d = 1 + d/2 + d^2/6 + d^3/(24(1 - d/5))$ is strictly increasing and $2 - u_+(d)^2/2 - u_+(d)^4/2 > 0$ is strictly decreasing on $(0, 1/2]$, so $\Phi(d)/d$ is strictly increasing on $(0, 1/2]$. $\square$

---

### Theorem 1 (Sharp Purity Contraction, Pressure Excess, and Non-Dyadic Replication)
Let $s \ge 8$ be even and suppose $d_s \le d_0$ where either $d_0 = \frac{1}{50}$ (widened domain, $13.52\times$ wider than `#6358`'s $\frac{1}{676}$) or $d_0 = \frac{1}{676}$ (`#6358`'s domain). Define the certified rational constants:
- For $d_0 = \frac{1}{50}$: $(C_{2s}, \kappa, C_G, C_H) = \left(42,\, \frac{21}{25},\, \frac{24}{5},\, 187\right)$.
- For $d_0 = \frac{1}{676}$: $(C_{2s}, \kappa, C_G, C_H) = \left(33,\, \frac{1}{20},\, \frac{19}{5},\, 149\right)$.

Then:
1. **(Doubling contraction & pressure excess)** For every integer $j \ge 0$,
   $$d_{2^{j+1} s} \le C_{2s} d_{2^j s}^2 \le \kappa d_{2^j s}, \qquad G_{2^j s} := (2^j s)^4(F_{2^j s} - F_\infty) \le C_G d_{2^j s}^2 \le C_G \kappa^{2j} d_s^2.$$
2. **(Non-dyadic replication exponent)** For every integer $t \ge s$, with $k = 2^m \ge 1$ the largest power of two satisfying $ks \le t < 2ks$, the single-copy replication exponent $H$ of `#6358` Eq. (4) — which satisfies $|\mu_t Y|^{16} \le e^{a H} \mu_s \prod_{i=1}^{16} Y_i$ for every real half-cell word $Y$ — obeys:
   $$H \le \begin{cases} C_G\, d_s^2 & \text{if } t = 2^m s \text{ (dyadic)}, \\ C_H\, d_s^2 & \text{for every integer } t \ge s. \end{cases}$$
   In particular, for $a = 2$ replicas, $D := a H \le 374\, d_s^2$ on $d_s \le \frac{1}{50}$ ($D \le 298\, d_s^2$ on $d_s \le \frac{1}{676}$, and $D \le \frac{48}{5} d_s^2$ for dyadic $t = 2^m s$), compared with `#6358`'s $D = 116{,}790\, d_s^2$.
3. **(Asymptotic sharpness of the $d_s^2$ law)** In the rank-2 spectral family $Z(u) = \Lambda^u (1 + \theta^u)$ with $q = \theta^{s/2} \in (0, 1)$, $d_s = 2\log(1+q) - \log(1+q^2) \le 2q$ while $s(F_s - F_\infty) = \log(1 + q^2) \sim q^2 \sim \frac{1}{4} d_s^2$, so no exponent strictly larger than $2$ is possible in $G_s = O(d_s^2)$.

**Proof.**
*Step 1 (Three-step enlargement).* Let $y_0 = (s, s, s)$, $y_1 = (t_1, s, s)$, $y_2 = (t_1, t_2, s)$, $y_3 = (t_1, t_2, t_3)$ with $t_1, t_2, t_3 \in [s, 2s]$. At step $k \in \{0, 1, 2\}$, enlarging coordinate $k+2$ from $s$ to $t_{k+1} \le 2s$ decreases $F(s/2, \cdot)$ and changes $F(s, \cdot)$ by at most $\log(1 + r(s; y_k)) / (s \prod (y_k)_i)$ via (1.1) and axis-permutation symmetry of the isotropic action (since the enlarged axis and the designated axis both have length $s$). Multiplying by $s \prod (y_{k+1})_i \le 2 s \prod (y_k)_i$ gives
$$d(y_{k+1}) \le 2 d(y_k) + 2\log(1 + r(s; y_k)) \le 2 d(y_k) + 2\Phi(d(y_k))^2.$$
Define rational upper bounds $\bar d_0 = d_0$, $\bar r_k \ge \Phi(\bar d_k)^2$, and $\bar d_{k+1} \ge 2 \bar d_k + 2 \bar r_k$ ($k = 0, 1, 2$). By induction and monotonicity of $\Phi(d)/d$ on $(0, \bar d_3] \subset (0, 1/2]$ (verified in `verify_certificate.py`: $\bar d_3 < 0.167$ for $d_0 = 1/50$), for every $d_s \in [0, d_0]$ we have:
$$d(y_k) \le \frac{\bar d_k}{d_0} d_s, \qquad \log(1 + r(s; y_k)) \le \frac{\bar r_k}{d_0^2} d_s^2 \qquad (k = 0, 1, 2, 3).$$

*Step 2 (Doubling contraction and $G_s$).* At $y_3 = (2s, 2s, 2s)$, $d_{2s} = 2\log(1 + r(s; y_3)) - \log(1 + r(2s; y_3)) \le 2\log(1 + r(s; y_3)) \le \frac{2 \bar r_3}{d_0^2} d_s^2$. Since $\frac{2 \bar r_3}{d_0} \le \kappa < 1$, we obtain $d_{2s} \le C_{2s} d_s^2 \le \kappa d_s$, and by induction $d_{2^j s} \le \kappa^j d_s \le d_0$ for all $j \ge 0$.

For the one-step pressure drop $s^4(F_s - F_{2s})$, telescope along the four axes one by one from $(s,s,s,s)$ to $(2s,2s,2s,2s)$. At step $k \in \{0, 1, 2, 3\}$, $k$ transverse sides already have length $2s$ and $3-k$ have length $s$, so the transverse volume is $2^k s^3$. By (1.1),
$$s^4(F_s - F_{2s}) \le \sum_{k=0}^3 s^4 \cdot \frac{\log(1 + r(s; y_k^*))}{s \cdot 2^k s^3} \le \left(\frac{1}{d_0^2} \sum_{k=0}^3 2^{-k} \bar r_k\right) d_s^2 =: C_F d_s^2.$$
Summing over doubled scales $2^j s$ gives
$$G_s = \sum_{j=0}^\infty 2^{-4j} (2^j s)^4 (F_{2^j s} - F_{2^{j+1} s}) \le C_F d_s^2 \sum_{j=0}^\infty \left(\frac{\kappa^2}{16}\right)^j = \frac{C_F}{1 - \kappa^2/16}\, d_s^2 \le C_G d_s^2.$$

*Step 3 (Exact directional cancellation in $H$).* Recall `#6358` Eq. (4):
$$H = s^4(F_s - F_t) + 16\left(1 - \frac{s}{2t}\right) \sum_{j=1}^3 \frac{V_j}{(2k)^j} (F(x_j) - F_t),$$
where $x_j = (\underbrace{ks,\dots,ks}_j, \underbrace{t,\dots,t}_{4-j})$ and $V_j = (ks)^j t^{4-j}$. If $t = ks$ (dyadic), then $x_j = (t,t,t,t)$ so the sum vanishes and $H = s^4(F_s - F_t) \le G_s \le C_G d_s^2$.

For general $t \in [ks, 2ks)$, set $\rho := ks/t \in (1/2, 1]$. For each $j \in \{1, 2, 3\}$, telescope $F(x_j) - F_t$ by enlarging the $j$ sides of length $ks$ one by one to $t$. At substep $r \in \{0, \dots, j-1\}$, the current box has volume $(ks)^{j-r} t^{4-j+r}$ and transverse triple $y^{(k)}_{j,r}$ with $m_{j,r} = 4 - j + r \in \{1, 2, 3\}$ sides equal to $t \in [ks, 2ks]$ and the remaining sides equal to $ks$. By (1.1),
$$V_j(F(x_j) - F_t) \le \sum_{r=0}^{j-1} \frac{(ks)^j t^{4-j}}{(ks)^{j-r} t^{4-j+r}} \log\big(1 + r(ks; y^{(k)}_{j,r})\big) = \sum_{r=0}^{j-1} \rho^r \log\big(1 + r(ks; y^{(k)}_{j,r})\big).$$
Since $d_{ks} \le \kappa^m d_s \le d_0$, Step 1 at scale $ks$ gives $\log(1 + r(ks; y^{(k)}_{j,r})) \le \kappa^{2m} \frac{\bar r_{m_{j,r}}}{d_0^2} d_s^2$.

- **Case $k = 1$ ($m = 0$, $s \le t < 2s$):** Here $1 - \frac{s}{2t} = 1 - \frac{\rho}{2}$, so the remainder sum in $H$ is bounded by $\frac{d_s^2}{d_0^2} f(\rho)$, where
  $$f(\rho) := \left(1 - \frac{\rho}{2}\right)\Big[8 \bar r_3 + 4(\bar r_2 + \rho \bar r_3) + 2(\bar r_1 + \rho \bar r_2 + \rho^2 \bar r_3)\Big] = (8 \bar r_3 + 4 \bar r_2 + 2 \bar r_1) - \bar r_1 \rho - \bar r_2 \rho^2 - \bar r_3 \rho^3.$$
  Because every non-constant coefficient is strictly negative, $f(\rho)$ is strictly decreasing on $[1/2, 1]$ and attains its exact maximum at $\rho = 1/2$:
  $$f(\rho) \le f(1/2) = \frac{63}{8}\bar r_3 + \frac{15}{4}\bar r_2 + \frac{3}{2}\bar r_1.$$
- **Case $k = 2^m \ge 2$ ($m \ge 1$):** Using $1 - \frac{s}{2t} < 1$, $\rho \le 1$, and $k^{-j} \le 2^{-j}$, the remainder sum is bounded by
  $$\frac{d_s^2}{d_0^2} \kappa^{2m}\left[\frac{8}{2^m}\bar r_3 + \frac{4}{4^m}(\bar r_2 + \bar r_3) + \frac{2}{8^m}(\bar r_1 + \bar r_2 + \bar r_3)\right] \le \frac{d_s^2}{d_0^2} \kappa^2 \left(\frac{21}{4}\bar r_3 + \frac{5}{4}\bar r_2 + \frac{1}{4}\bar r_1\right) < \frac{d_s^2}{d_0^2} f(1/2),$$
  since $\kappa < 1$ and $\frac{21}{4} < \frac{63}{8}$, $\frac{5}{4} < \frac{15}{4}$, $\frac{1}{4} < \frac{3}{2}$ term-by-term.

Adding $s^4(F_s - F_t) \le G_s \le C_G d_s^2$ yields $H \le (C_G + f(1/2)/d_0^2) d_s^2 \le C_H d_s^2$ for every integer $t \ge s$. Exact rational verification in `verify_certificate.py` certifies all four constants $(C_{2s}, \kappa, C_G, C_H)$ for both $d_0 = 1/50$ and $d_0 = 1/676$. $\square$

---

## 3. Theorem 2: Scale-Homogeneous 16th-Root Linearization & Pair-Moment Dominance

For $X_i = W_i - \mu_s W$, define the **signed** degree-$r$ reflected moment sums
$$M_r := \sum_{\substack{J \subseteq \{1,\dots,16\} \\ |J| = r}} \mu_s \prod_{i \in J} X_i \qquad (2 \le r \le 16),$$
together with $M_2^+ := \max(0, M_2)$, $M_{\ge 3} := \sum_{r=3}^{16} |M_r|$, and for any scale $S > 0$,
$$B_S := \sum_{r=2}^{16} S^{-r} |M_r| \qquad (\text{note } B_1 \le B_{\mathrm{6358}} := \max\Big(1, \sum_{|J|\ge 2} |\mu_s \prod_{i\in J} X_i|\Big)).$$

### Theorem 2 (Scale-Homogeneous 16th-Root Bound & Pair-Moment Dominance)
Suppose $|\mu_t Y|^{16} \le e^D \mu_s \prod_{i=1}^{16} Y_i$ holds for $Y = 1 + \epsilon z X$ ($\epsilon \in \{\pm 1\}$, $z > 0$) with $D \ge 0$, and put $\eta := 1 - e^{-D/16} \in [0, 1)$. Then:
1. **(Scale-homogeneous 16th-root bound)** For any scale $S > 0$ such that $B_S \ge 16\eta$,
   $$|\mu_t W - \mu_s W| \le \frac{S}{2}\, e^{D/16} \sqrt{B_S (1 - e^{-D/16})}. \tag{2.1}$$
   This bound is strictly homogeneous of degree $1$ under $(W, S) \mapsto (\lambda W, \lambda S)$ ($\lambda > 0$). At $S = 1$ and $B_1 \le B_{\mathrm{6358}}$, it is **strictly sharper** than `#6358` Eq. (1) ($\frac{1}{8} e^D \sqrt{B_{\mathrm{6358}}(1 - e^{-D})}$) for every $D > 0$.
2. **(Pair-moment dominance)** If $M_2^+ > 0$ and $16\eta \le M_2^+$, then
   $$|\mu_t W - \mu_s W| \le e^{D/16}\left(\frac{1}{2}\sqrt{M_2^+ \eta} + \frac{\eta}{M_2^+} M_{\ge 3}\right) = \frac{1}{8}\sqrt{M_2^+ D} + O(D). \tag{2.2}$$
   Thus the leading $O(\sqrt{D})$ constant depends **only** on the 120 reflected pair covariances $M_2^+$, independent of all higher-order reflected moments $M_3, \dots, M_{16}$.
3. **(Negative-correlation $O(D^{2/3})$ speedup)** If $M_2 \le 0$, $M_{\ge 3} > 0$, and $8\eta \le M_{\ge 3}$, then
   $$|\mu_t W - \mu_s W| \le \frac{3}{4}\, e^{D/16}\, M_{\ge 3}^{1/3}\, \eta^{2/3} = O(D^{2/3}). \tag{2.3}$$

**Proof.** Put $\Delta := |\mu_t W - \mu_s W|$ and choose $\epsilon \in \{\pm 1\}$ so that $\epsilon(\mu_t W - \mu_s W) = \Delta$. For $Y = 1 + \epsilon z X$ ($z > 0$), $\mu_t Y = 1 + z\Delta > 0$, and since $\mu_s X_i = 0$ by reflection invariance,
$$\mu_s \prod_{i=1}^{16}(1 + \epsilon z X_i) = 1 + \sum_{r=2}^{16} (\epsilon z)^r M_r = 1 + z^2 M_2 + \sum_{r=3}^{16} (\epsilon z)^r M_r \ge 0.$$
Let $u \ge 0$ be any upper bound on $z^2 M_2 + \sum_{r=3}^{16}(\epsilon z)^r M_r$. Taking 16th roots and applying $(1 + u)^{1/16} \le 1 + u/16$ (equivalent to $(1 + u/16)^{16} \ge 1 + u$ by binomial expansion),
$$1 + z\Delta \le e^{D/16}(1 + u)^{1/16} \le e^{D/16}\left(1 + \frac{u}{16}\right) \implies \Delta \le e^{D/16}\left(\frac{\eta}{z} + \frac{u}{16 z}\right).$$
- For (2.1): for $0 < S z \le 1$, $u := B_S (S z)^2$ is valid; setting $S z = 4\sqrt{\eta / B_S} \le 1$ gives $\Delta \le \frac{S}{2} e^{D/16} \sqrt{B_S \eta}$. To compare with `#6358` Eq. (1) at $S = 1$, set $x = e^{D/16} > 1$:
  $$\left(\frac{1}{8} e^D \sqrt{1 - e^{-D}}\right)^2 - \left(\frac{1}{2} e^{D/16} \sqrt{1 - e^{-D/16}}\right)^2 = \frac{1}{64}\Big[x^{16}(x^{16}-1) - 16 x(x-1)\Big] = \frac{x-1}{64}\Big[x^{16}\sum_{k=0}^{15} x^k - 16x\Big] > 0$$
  for every $x > 1$ (every $D > 0$).
- For (2.2): for $0 < z \le 1$, $u := M_2^+ z^2 + M_{\ge 3} z^3$ is valid; setting $z = 4\sqrt{\eta / M_2^+} \le 1$ gives $\frac{\eta}{z} + \frac{M_2^+ z}{16} + \frac{M_{\ge 3} z^2}{16} = \frac{1}{2}\sqrt{M_2^+ \eta} + \frac{\eta}{M_2^+} M_{\ge 3}$.
- For (2.3): when $M_2 \le 0$ and $0 < z \le 1$, $u := M_{\ge 3} z^3$ is valid; setting $z = (8\eta / M_{\ge 3})^{1/3} \le 1$ gives $\frac{\eta}{z} + \frac{M_{\ge 3} z^2}{16} = \frac{3}{4} M_{\ge 3}^{1/3} \eta^{2/3}$. $\square$

---

## 4. Theorem 3: Area-Law Divergence of `#6358` Eq. (5) and Localized Adaptive-Cut Response

Recall `#6358` `transport.md` Eq. (5): on an even torus of side $L$ with two displaced site reflections $\theta_1, \theta_2$ separating $A$ and $B$, `#6358` partitions the entire torus energy $E = H_{1L} + H_{1R} + H_{2L} + H_{2R}$ and bounds $|\operatorname{Cov}_1(A,B) - \operatorname{Cov}_0(A,B)|$ by
$$\mathcal{T}_{\mathrm{6358}}(A, B) = \int_0^1 \sum_{j=1}^2 \Big\{\mathcal{N}_j(U_j)\mathcal{N}_j(B) + \mathcal{N}_j(A)\mathcal{N}_j(V_j)\Big\}\,du, \qquad U_j = \tfrac{1}{2}\dot A - \dot b\, A^\circ H_{jL}^\circ.$$

### Theorem 3 (Area-Law Divergence Obstruction & Localized Adaptive-Cut Fix)
1. **(Area-law divergence of `#6358` Eq. (5))** For every dimension $d \ge 2$ and every even $L \ge 8$, consider the reflection-positive, exponentially clustering lattice model on $\mathbb{T}_L^d = (\mathbb{Z}/L\mathbb{Z})^d$ consisting of $L^{d-1}$ independent periodic 1D Ising chains along direction $1$ in a uniform magnetic field $h = \log 2$ at coupling $b = \log(4/3)$ (exact rational transfer matrix $T = \begin{pmatrix} 8/3 & 3/4 \\ 3/4 & 2/3 \end{pmatrix}$, eigenvalues $\lambda_+ = \frac{35}{12} > \lambda_- = \frac{5}{12} > 0$, gap ratio $\theta = \frac{1}{7}$). Take localized probes $A = \sigma_{(1, 0)}$, $B = \sigma_{(4, 0)}$ on chain $y = 0$, with site reflections $\theta_1$ fixing $\{2, 2 + L/2\}$ and $\theta_2$ fixing $\{3, 3 + L/2\}$. Then for constant probes ($\dot A = \dot B = 0$) and $\dot b \ne 0$ at $b = \log(4/3)$:
   $$\mathcal{N}_2(A^\circ H_{2L}^\circ)^2 = \mathcal{N}_2(A^\circ H_{2L}^{(0)\circ})^2 + (L^{d-1} - 1)\,\mathcal{N}_2(A)^2\,\mathcal{N}_2(H_{2L}^{(y)})^2 \ge \frac{L^{d-1} - 1}{2{,}100{,}000},$$
   so `#6358`'s instantaneous response integrand satisfies
   $$\mathcal{N}_2(A^\circ H_{2L}^\circ)\,\mathcal{N}_2(B)\,|\dot b| \ge c_0\,|\dot b|\,\sqrt{L^{d-1} - 1} = \Omega\big(|\dot b|\, L^{(d-1)/2}\big) \longrightarrow +\infty \qquad (L \to \infty),$$
   even though the true derivative $|\frac{d}{db}\operatorname{Cov}(A, B)|$ is $O(1)$ uniformly in $L$. (In $d = 4$, `#6358` Eq. (5) diverges as $\Omega(L^{3/2})$.)
2. **(Localized adaptive-cut response bound)** On any even 4-torus $\mathbb{T}_L^4$ ($L \ge 8$) with reflection-positive Wilson (or general lattice) measure, suppose $\operatorname{supp}(A) \cup \operatorname{supp}(B)$ lies in a coordinate box $K \subset [0, R]^4$ with $R \le L/2 - 2$, and $\theta_1, \theta_2$ separate $A$ and $B$ as in `#6358`. Partition the plaquettes $\mathcal{P}$ into a fixed near-box $\mathcal{P}_{\mathrm{near}}$ containing all plaquettes with every coordinate projection intersecting $[0, R+1] \cup [L-2, L-1]$, and its complement $\mathcal{P}_{\mathrm{far}} = \mathcal{P} \setminus \mathcal{P}_{\mathrm{near}}$.
   - **Constructive torus separation:** For every $P \in \mathcal{P}_{\mathrm{far}}$, there is a coordinate $\mu \in \{1,2,3,4\}$ whose projection $[x_\mu, x_\mu + 1]$ (or $\{x_\mu\}$) satisfies $R + 2 \le x_\mu \le L - 3$. The site reflection $\theta_P$ in direction $\mu$ fixing $m = \lfloor (\max(R, x_\mu + 1 - L/2) + \min(x_\mu, L/2))/2 \rfloor$ and $m + L/2$ places $K$ and $P$ strictly in opposite half-tori with torus clearance at least $\lfloor \min(x_\mu - R, L - 1 - x_\mu, L/2 - R)/2 \rfloor \ge 1$.
   - **Localized bound:** Splitting $E_{\mathrm{near}} = \sum_{P \in \mathcal{P}_{\mathrm{near}}} e_P = H_{1L}^{\mathrm{near}} + H_{1R}^{\mathrm{near}} + H_{2L}^{\mathrm{near}} + H_{2R}^{\mathrm{near}}$ across $\theta_1, \theta_2$, we have
     $$|\operatorname{Cov}_1(A, B) - \operatorname{Cov}_0(A, B)| \le \mathcal{T}_{\mathrm{loc}}(A, B) := \int_0^1 \left[\sum_{j=1}^2 \Big(\mathcal{N}_j(U_j^{\mathrm{near}})\mathcal{N}_j(B) + \mathcal{N}_j(A)\mathcal{N}_j(V_j^{\mathrm{near}})\Big) + |\dot b| \sum_{P \in \mathcal{P}_{\mathrm{far}}} \mathcal{N}_{\theta_P}(A^\circ B^\circ)\,\mathcal{N}_{\theta_P}(e_P)\right] du.$$
   On the stacked-chain model of Part 1, every bond on any chain $y \ne 0$ is separated from $K$ by a transverse reflection $\theta_P$ with $\mathcal{N}_{\theta_P}(e_P) = 0$ identically, so $\mathcal{T}_{\mathrm{loc}}(A, B) = O(|\Delta b|)$ uniformly in $L$. More generally, in any 4D theory with exponential decay $\mathcal{N}_{\theta_P}(e_P) \le C e^{-m \operatorname{dist}(P, K)/2}$, $\sum_{P \in \mathcal{P}_{\mathrm{far}}} \mathcal{N}_{\theta_P}(e_P)$ is bounded uniformly in $L$.

**Proof.**
*Part 1.* Write $H_{2L} = H_{2L}^{(0)} + \tilde H$ where $\tilde H = \sum_{y \ne 0} H_{2L}^{(y)}$. Because the $L^{d-1}$ chains are mutually independent, $\tilde H$ is independent of chain $0$ (hence of $A$ and $H_{2L}^{(0)}$), so $\mathbb{E}[A^\circ \tilde H^\circ] = 0$ and $(A^\circ H_{2L}^\circ)^\circ = (A^\circ H_{2L}^{(0)\circ})^\circ + A^\circ \tilde H^\circ$. Cross terms between chain $0$ and $\tilde H$ vanish upon taking $\mathbb{E}[\cdot\,\theta_2(\cdot)]$, and distinct chains $y_1 \ne y_2$ are uncorrelated, giving the exact identity
$$\mathcal{N}_2(A^\circ H_{2L}^\circ)^2 = \mathcal{N}_2(A^\circ H_{2L}^{(0)\circ})^2 + (L^{d-1} - 1)\,\mathcal{N}_2(A)^2\,\mathcal{N}_2(H_{2L}^{(y)})^2.$$
In the orthonormal eigenbasis $v_+ = (3, 1)^T/\sqrt{10}$, $v_- = (-1, 3)^T/\sqrt{10}$ of $T$, the bond operator $B_{\mathrm{mat}} = \begin{pmatrix} 0 & 3/2 \\ 3/2 & 0 \end{pmatrix}$ has matrix elements $B_{++} = -B_{--} = \frac{9}{10}$ and $B_{+-} = \frac{6}{5} \ne 0$. Hence for any two distinct bonds $e_k, e_{k+d}$ ($1 \le d \le L-1$) on a chain of length $L$,
$$\operatorname{Cov}_L(e_k, e_{k+d}) = \frac{B_{+-}^2}{\lambda_+^2(1 + \theta^L)}(\theta^{d-1} + \theta^{L-d-1}) + \frac{B_{++}^2}{\lambda_+^2}\frac{\theta^{L-2}(1+\theta)^2}{(1 + \theta^L)^2} > 0.$$
Every pair $(k, m) \in H_{2L}^{(y)} \times \theta_2(H_{2L}^{(y)})$ contributes strictly positively. For all even $L \ge 8$, bond $k = 1$ (center $3/2$) has distance $1/2$ to $\{2, 2+L/2\}$ and distance $3/2$ to $\{3, 3+L/2\}$, so $1 \in H_{2L}^{(y)}$ and its $\theta_2$-reflection is bond $4$ ($d = 3$). Dropping all other positive terms yields $\mathcal{N}_2(H_{2L}^{(y)})^2 \ge \operatorname{Cov}_L(e_1, e_4) > \frac{1}{300}$. Similarly, $S_{+-} = -\frac{3}{5}$ gives $\mathcal{N}_2(A)^2 > \frac{1}{7000}$ and $\mathcal{N}_2(B)^2 > \frac{7}{1000}$ uniformly for all even $L \ge 8$ (all verified in exact rationals in `verify_certificate.py`).

*Part 2.* For $P \in \mathcal{P}_{\mathrm{far}}$, pick $\mu$ with $R + 2 \le x_\mu \le L - 3$ and set $\ell = \max(R, x_\mu + 1 - L/2)$, $h = \min(x_\mu, L/2)$. Then $h - \ell = \min(x_\mu - R, L - 1 - x_\mu, L/2 - R, L/2 - 1) \ge 2$, so the integer midpoint $m = \lfloor(\ell + h)/2\rfloor$ satisfies $R < m < x_\mu < x_\mu + 1 < m + L/2 < L$, placing $K$ and $P$ strictly in opposite halves of $\theta_P$ with the stated clearance. Differentiating $\operatorname{Cov}(A, B)$ gives
$$\frac{d}{du}\operatorname{Cov}(A, B) = \sum_{j=1}^2\Big(\operatorname{Cov}(U_j^{\mathrm{near}}, B) + \operatorname{Cov}(A, V_j^{\mathrm{near}})\Big) - \dot b \sum_{P \in \mathcal{P}_{\mathrm{far}}} \operatorname{Cov}(A^\circ B^\circ, e_P),$$
and applying reflection-positivity Cauchy–Schwarz $|\operatorname{Cov}(F, G)| \le \mathcal{N}_{\theta}(F)\mathcal{N}_{\theta}(G)$ to each term and integrating over $u \in [0, 1]$ yields $\mathcal{T}_{\mathrm{loc}}(A, B)$. $\square$

---

## 5. Theorem 4: Exact Pythagorean Decomposition of Phase Spread & Single-Replica Halving

Consider the phase-mixture setting of `#6358` `phase.md`: $\omega = \int (\omega_\xi \otimes \omega_\eta)\, d\nu(\xi)\, d\nu(\eta)$ with single-phase means $a_\xi = \omega_\xi(A)$, $b_\xi = \omega_\xi(B)$, single-phase connected covariance $c_\xi = \operatorname{Cov}_{\omega_\xi}(A, B)$, two-replica expectation
$$m(\xi, \eta) := \omega_{\xi\eta}(W) = \frac{1}{2}\Big[c_\xi + c_\eta + (a_\xi - a_\eta)(b_\xi - b_\eta)\Big],$$
and mean $c_* := \int m(\xi, \eta)\, d\nu(\xi)\, d\nu(\eta) = \bar c + \operatorname{Cov}_\nu(a, b)$ where $\bar a = \mathbb{E}_\nu[a]$, $\bar b = \mathbb{E}_\nu[b]$, $\bar c = \mathbb{E}_\nu[c]$.

### Theorem 4 (Exact Pythagorean Decomposition & Single-Replica Halving)
Assume $a, b \in L^4(\nu)$ and $c \in L^2(\nu)$. Write $\tilde a_\xi = a_\xi - \bar a$, $\tilde b_\xi = b_\xi - \bar b$. Then:
1. **(Exact Pythagorean identity)**
   $$\int |m(\xi, \eta) - c_*|^2\, d\nu(\xi)\, d\nu(\eta) = \frac{1}{2}\operatorname{Var}_\nu\big(c_\xi + \tilde a_\xi \tilde b_\xi\big) + \frac{1}{2}\Big(\operatorname{Var}_\nu(a)\operatorname{Var}_\nu(b) + \operatorname{Cov}_\nu(a, b)^2\Big). \tag{4.1}$$
2. **(Complete characterization of `#6358` Eq. (9) without continuity or full support)** The phase-spread zero test $\int |m(\xi, \eta) - c_*|^2\, d\nu(\xi)\, d\nu(\eta) = 0$ holds **if and only if**
   $$\big(a_\xi = \bar a \text{ } \nu\text{-a.s.} \quad\text{or}\quad b_\xi = \bar b \text{ } \nu\text{-a.s.}\big) \qquad\text{AND}\qquad c_\xi = \bar c \text{ } \nu\text{-a.s.}$$
   In particular, for a single scalar label $\tau$ smeared by $f, h$ with $\int f \ne 0, \int h \ne 0$ in translation-invariant phases ($a_\xi = \alpha_\xi \int f$, $b_\xi = \alpha_\xi \int h$), `#6358` Eq. (9) holds iff both $\alpha_\xi$ and $c_\xi$ are $\nu$-a.s. constant — with **no** continuity or full-support assumptions on $\nu$.
3. **(Single-replica halving for zero-integral tests)** If $\int f = 0$ or $\int h = 0$ (e.g. a derivative/difference test, with zero-sum lattice smearing $\sum_x f_N(x) = 0$), then translation invariance forces $\mu_t(A) = 0$ at every finite torus volume and $a_\xi = 0$ in every translation-invariant pure phase. Hence $\operatorname{Cov}_t(A, B) = \mu_t(A B)$ on a **single replica ($a = 1$)**, which:
   - halves the replication exponent $D = a H$ in Theorem 1 (from $374\, d_s^2$ to $187\, d_s^2$; dyadic from $\frac{48}{5} d_s^2$ to $\frac{24}{5} d_s^2$),
   - halves the exponential factor in `#6358` Eq. (8) from $e^{M/8}$ to $e^{M/16}$,
   - simplifies (4.1) to $\int |m - c_*|^2 = \frac{1}{2}\operatorname{Var}_\nu(c_\xi)$, and
   - eliminates `#6358` `phase.md` §4's constant-bit obstruction completely.

**Proof.** Set $g_\xi := c_\xi + \tilde a_\xi \tilde b_\xi$, whose mean is $\mathbb{E}_\nu[g] = \bar c + \operatorname{Cov}_\nu(a, b) = c_*$, and put $\tilde g_\xi := g_\xi - c_*$. Expanding $(a_\xi - a_\eta)(b_\xi - b_\eta) = (\tilde a_\xi - \tilde a_\eta)(\tilde b_\xi - \tilde b_\eta)$ gives
$$2\big(m(\xi, \eta) - c_*\big) = \tilde g_\xi + \tilde g_\eta - (\tilde a_\xi \tilde b_\eta + \tilde a_\eta \tilde b_\xi).$$
Because $\xi$ and $\eta$ are independent and $\tilde g, \tilde a, \tilde b$ all have mean zero:
- $\mathbb{E}[\tilde g_\xi \tilde g_\eta] = 0$,
- $\mathbb{E}[\tilde g_\xi (\tilde a_\xi \tilde b_\eta)] = \mathbb{E}[\tilde g_\xi \tilde a_\xi]\,\mathbb{E}[\tilde b_\eta] = 0$, and similarly all cross-terms between $\tilde g_\xi + \tilde g_\eta$ and $\tilde a_\xi \tilde b_\eta + \tilde a_\eta \tilde b_\xi$ vanish,
- $\mathbb{E}[(\tilde a_\xi \tilde b_\eta + \tilde a_\eta \tilde b_\xi)^2] = 2\operatorname{Var}_\nu(a)\operatorname{Var}_\nu(b) + 2\operatorname{Cov}_\nu(a, b)^2$.

Squaring, taking expectations, and dividing by $4$ yields (4.1).

Since every term on the right-hand side of (4.1) is nonnegative, the left-hand side vanishes iff $\operatorname{Var}_\nu(a)\operatorname{Var}_\nu(b) = 0$ (so $a_\xi = \bar a$ a.s. or $b_\xi = \bar b$ a.s., which forces $\tilde a_\xi \tilde b_\xi = 0$ a.s.) AND $\operatorname{Var}_\nu(c_\xi + \tilde a_\xi \tilde b_\xi) = \operatorname{Var}_\nu(c_\xi) = 0$ (so $c_\xi = \bar c$ a.s.). Part 3 follows immediately because $\mu_t(A) = 0$ makes $W = AB$ an exact single-replica ($a = 1$) estimator of $\operatorname{Cov}_t(A, B)$. $\square$
