# PC-141 · YM-E10 — Quantitative Mixed-Limit to Selected-Phase Spectral Transfer

**Block:** [YM-E10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E10/) (*Mixed-limit to selected-phase spectral estimate*)  
**Scope:** Rigorous partial result strictly advancing beyond accepted [#5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) (G. I. Rubtsov) and [#6429](https://github.com/OpenRSI-Foundation/physics-commons/issues/6429) (D. Titov). No claim of an unconditional positive physical Yang–Mills mass gap, finite-sample regulator construction, or YM-D15 conventional matching is made.

---

## 1. Setting and Standing Hypotheses

We work in the exact Osterwalder–Schrader phase-disintegration setting of YM-E10, [#5096], and [#6429]. Fix a compact metrizable phase space $X$ and a Borel probability measure $\nu$ on $X$. (We state explicitly where $\operatorname{supp}(\nu) = X$ is used and where only $x_* \in \operatorname{supp}(\nu)$ is required.)

For each phase $x \in X$, we are given:
- a Hilbert space $\mathcal{H}_x$ with unit vacuum vector $\Omega_x$,
- a nonnegative self-adjoint time generator $H_x \ge 0$ with $\ker H_x = \mathbb{C}\Omega_x$ and vacuum complement $\mathcal{K}_x := \Omega_x^\perp$,
- linear positive-time word vectors $V_x(A) \in \mathcal{H}_x$ for $A \in \mathcal{A}$ (the complex span of strictly time-ordered positive local words in a bounded box $O$ with time coordinates in $(h, 2h)$, $h > 0$, including the empty word $1$ with $V_x(1) = \Omega_x$), satisfying for all $t \ge 0$:
$$
  \langle V_x(A), e^{-t H_x} V_x(B) \rangle = S_x((\theta A)\tau_t B),
  \qquad V_x(\tau_t B) = e^{-t H_x} V_x(B).
$$
Here $\theta$ is the OS reflection/adjoint on words and $\tau_t$ is forward Euclidean time translation by $t \ge 0$. Decompose each vector orthogonally as
$$
  V_x(A) = m_x(A)\Omega_x + w_x(A), \qquad m_x(A) := S_x(A) = \langle \Omega_x, V_x(A) \rangle, \qquad w_x(A) \in \mathcal{K}_x.
$$
The phase and mixed reflected pairings are
$$
  K_x(A, t) := S_x((\theta A)\tau_t A) = |m_x(A)|^2 + c_x(A, t),
  \qquad c_x(A, t) := \langle w_x(A), e^{-t H_x} w_x(A) \rangle,
$$
$$
  S(W) := \int_X S_x(W)\,d\nu(x), \qquad K(A, t) := \int_X K_x(A, t)\,d\nu(x) = P(A) + c_{\mathrm{mix}}(A, t),
$$
where
$$
  P(A) := \int_X |m_x(A)|^2\,d\nu(x), \qquad c_{\mathrm{mix}}(A, t) := \int_X c_x(A, t)\,d\nu(x),
  \qquad K_\perp(A) := c_{\mathrm{mix}}(A, 0) = K(A, 0) - P(A).
$$
We assume continuity of $x \mapsto S_x(W)$ on $X$ for every separated word $W$, and local totality of $V_x(\mathcal{A})$ in $\mathcal{H}_x$ and of $V(\mathcal{A})$ in the mixed Gram completion $\mathcal{H}_{\mathrm{mix}} \cong \int_X^\oplus \mathcal{H}_x\,d\nu(x)$ (as established on the November Wilson refinement in [#5096], Theorem 2). Write $U := e^{-h H}$ on $\mathcal{H}_{\mathrm{mix}}$, $D := I - \tau_h$ (inducing $I - U$ on $\mathcal{H}_{\mathrm{mix}}$), $\gamma(x) := \inf \sigma(H_x|_{\mathcal{K}_x})$, and $\gamma_{\min} := \inf_{x \in X} \gamma(x)$.

For any $A \in \mathcal{A}$, $x \in X$, and $E > 0$, denote the low-energy spectral weight by
$$
  W_x(A; E) := \|\mathbf{1}_{(0, E]}(H_x) w_x(A)\|^2,
  \qquad W_{\mathrm{mix}}(A; E) := \int_X W_x(A; E)\,d\nu(x).
$$
Recall from [#5096] Theorem 3 that on the YM-D15 family, every finite linear combination $A$ of strictly ordered positive point words satisfies the unconditional (gap-free) low-energy spectral-density bound
$$
  W_x(A; E) \le \frac{1}{2} B_A E^2 \qquad (E > 0,\ x \in X),
  \tag{LD}
$$
with a finite constant $B_A$ independent of $x \in X$.

---

## 2. Theorem 1: First-Difference Exact Spectral Transfer and Sharp Gap-Free Inversion

Define the **first forward time-difference** of the mixed pairing:
$$
  \Delta_h(A, t) := K(A, t) - K(A, t + h), \qquad \Delta_h^{(x)}(A, t) := K_x(A, t) - K_x(A, t + h).
$$
Compare this with the second-difference (time-differenced observable) pairing used in [#5096]:
$$
  K(DA, t) = K(A, t) - 2 K(A, t + h) + K(A, t + 2h) = \Delta_h(A, t) - \Delta_h(A, t + h).
$$

**Theorem 1.**
1. *(Exact vacuum cancellation and two-sided signal gain)* For every $A \in \mathcal{A}$, $h > 0$, and $t \ge 0$,
   $$
     \Delta_h(A, t) = \int_X \langle w_x(A), (1 - e^{-h H_x}) e^{-t H_x} w_x(A) \rangle\,d\nu(x) \ge 0,
   $$
   which cancels $P(A) = \int_X |m_x(A)|^2\,d\nu(x)$ identically. Moreover, $\Delta_h(A, t) \ge K(DA, t)$ always, and whenever the spectral measure of $w_x(A)$ is supported in $[E_{\min}, E_{\max}] \subset (0, \infty)$,
   $$
     \frac{1}{1 - e^{-h E_{\max}}} K(DA, t) \le \Delta_h(A, t) \le \frac{1}{1 - e^{-h E_{\min}}} K(DA, t).
   $$
   Under additive mixed-reading noise $|\widetilde{K}(A, s) - K(A, s)| \le \varepsilon$, the noise on $\widetilde{\Delta}_h(A, t)$ is at most $2\varepsilon$, half of the $4\varepsilon$ noise on $\widetilde{K}(DA, t)$.
2. *(Exact finite-time supremum equality)* Under $\operatorname{supp}(\nu) = X$, for every $h > 0$ and every $t \ge 0$,
   $$
     \sup_{\substack{A \in \mathcal{A} \\ \Delta_h(A, 0) > 0}} \frac{\Delta_h(A, t)}{\Delta_h(A, 0)}
     = \sup_{x \in X} \big\| e^{-t H_x}|_{\mathcal{K}_x} \big\|
     = e^{-t \gamma_{\min}}.
   $$
3. *(Sharp gap-free inversion to un-differenced correlations)* Suppose $A \in \mathcal{A}$ satisfies the unconditional density bound $W_{\mathrm{mix}}(A; E) \le \frac{1}{2} B_A E^2$ for all $E > 0$ (no mass gap assumed). Then for every $h > 0$ and $t \ge 0$, writing $\Delta_1 := \Delta_h(A, t)$,
   $$
     c_{\mathrm{mix}}(A, t) \le \Delta_1 + \frac{3}{2} \left(\frac{B_A}{h^2}\right)^{1/3} \Delta_1^{2/3}.
   $$
   The exponent $2/3$ is sharp: on the single-atom family $\mu = \frac{1}{2} B_A E_0^2 \delta_{E_0}$ as $E_0 \downarrow 0$, $c_{\mathrm{mix}} / \Delta_1^{2/3} \to 2^{-1/3} (B_A / h^2)^{1/3}$. By contrast, the sharp gap-free inversion from the second difference $\Delta_2 := K(DA, t)$ of [#5096] has exponent only $1/2$: $c_{\mathrm{mix}} \le O(\Delta_2^{1/2})$.
4. *(Finite-time noisy-data spectral-weight certificate)* If a noisy mixed table $\widetilde{K}$ with $|\widetilde{K}(A, s) - K(A, s)| \le \varepsilon$ satisfies $\widetilde{\Delta}_h(A, t) \le \rho \widetilde{\Delta}_h(A, 0)$ with $\widetilde{\Delta}_h(A, 0) > 2\varepsilon$, then
   $$
     \frac{\Delta_h(A, t)}{\Delta_h(A, 0)} \le \rho_{\mathrm{eff}} := \frac{\rho \widetilde{\Delta}_h(A, 0) + 2\varepsilon}{\widetilde{\Delta}_h(A, 0) - 2\varepsilon},
   $$
   and for every $E > 0$,
   $$
     \int_X \big\|\mathbf{1}_{(0, E]}(H_x) (1 - e^{-h H_x})^{1/2} w_x(A)\big\|^2\,d\nu(x) \le e^{E t} \rho_{\mathrm{eff}}\, \Delta_h(A, 0).
   $$

### Proof of Theorem 1
*(1)* Since $K_x(A, s) = |m_x(A)|^2 + \langle w_x(A), e^{-s H_x} w_x(A) \rangle$, subtracting $s = t + h$ from $s = t$ cancels $|m_x(A)|^2$ identically and leaves $\langle w_x(A), (1 - e^{-h H_x}) e^{-t H_x} w_x(A) \rangle$. Since $0 \le 1 - e^{-h\lambda} \le 1$, we have $(1 - e^{-h\lambda}) \ge (1 - e^{-h\lambda})^2$, and on $[E_{\min}, E_{\max}]$ we have $1 - e^{-h E_{\min}} \le 1 - e^{-h\lambda} \le 1 - e^{-h E_{\max}}$, giving the two-sided ratio bound. By the triangle inequality, $|\widetilde{\Delta}_h - \Delta_h| \le 2\varepsilon$, whereas $K(DA, t) = K(A, t) - 2 K(A, t+h) + K(A, t+2h)$ accumulates $(1 + 2 + 1)\varepsilon = 4\varepsilon$.

*(2)* Let $\mathcal{D} := \int_X^\oplus \mathcal{K}_x\,d\nu(x) = (\ker(I - U))^\perp$. For any $A \in \mathcal{A}$, set $\tilde{w}_x := (1 - e^{-h H_x})^{1/2} w_x(A) \in \mathcal{K}_x$. Then $\Delta_h^{(x)}(A, t) = \langle \tilde{w}_x, e^{-t H_x} \tilde{w}_x \rangle \le \|e^{-t H_x}|_{\mathcal{K}_x}\| \Delta_h^{(x)}(A, 0)$, so integrating over $X$ yields the upper bound $\le \sup_{x \in X} \|e^{-t H_x}|_{\mathcal{K}_x}\|$. Conversely, $(I - U)^{1/2}$ is self-adjoint with $\ker((I - U)^{1/2}) = \ker(I - U) = \mathcal{D}^\perp$, so $\overline{\operatorname{ran}((I - U)^{1/2})} = \mathcal{D}$. Since $V(\mathcal{A})$ is dense in $\mathcal{H}_{\mathrm{mix}}$, $(I - U)^{1/2} V(\mathcal{A})$ is dense in $\mathcal{D}$. Hence the supremum equals $\|e^{-t H}|_{\mathcal{D}}\| = \operatorname{ess\,sup}_{x \in X} \|e^{-t H_x}|_{\mathcal{K}_x}\|$. Because $x \mapsto \|e^{-t H_x}|_{\mathcal{K}_x}\| = \sup_{A : \Delta_h^{(x)}(A,0) > 0} \Delta_h^{(x)}(A, t) / \Delta_h^{(x)}(A, 0)$ is a supremum of continuous functions on open sets, it is lower semicontinuous; full support of $\nu$ then equates the essential supremum with $\sup_{x \in X} \|e^{-t H_x}|_{\mathcal{K}_x}\|$.

*(3)* Let $\mu$ be the mixed spectral measure of $H$ on $w(A) = (w_x(A))_{x \in X}$, so $\mu((0, E]) = W_{\mathrm{mix}}(A; E) \le \frac{1}{2} B_A E^2$. If $\Delta_1 = 0$, then since $1 - e^{-h\lambda} > 0$ on $(0, \infty)$, $\mu((0, \infty)) = 0$ and $c_{\mathrm{mix}}(A, t) = 0$. For $\Delta_1 > 0$ and any $E > 0$,
$$
  c_{\mathrm{mix}}(A, t) = \int_{(0, E]} e^{-t\lambda}\,d\mu(\lambda) + \int_{(E, \infty)} e^{-t\lambda}\,d\mu(\lambda)
  \le \mu((0, E]) + \frac{1}{1 - e^{-h E}} \int_{(E, \infty)} (1 - e^{-h\lambda}) e^{-t\lambda}\,d\mu(\lambda)
  \le \frac{1}{2} B_A E^2 + \frac{\Delta_1}{1 - e^{-h E}}.
$$
For all $u > 0$, $e^u \ge 1 + u$ implies $\frac{1}{1 - e^{-u}} = 1 + \frac{1}{e^u - 1} \le 1 + \frac{1}{u}$. Applying this with $u = h E$ gives
$$
  c_{\mathrm{mix}}(A, t) \le \Delta_1 + \frac{1}{2} B_A E^2 + \frac{\Delta_1}{h E}.
$$
Minimizing over $E > 0$ at $E = (\Delta_1 / (h B_A))^{1/3}$ gives $\Delta_1 + \frac{3}{2} (B_A / h^2)^{1/3} \Delta_1^{2/3}$. For sharpness, take $\mu = m_0 \delta_{E_0}$ with $m_0 = \frac{1}{2} B_A E_0^2$ and $t = 0$: as $E_0 \downarrow 0$, $\Delta_1 = m_0 (1 - e^{-h E_0}) \sim \frac{1}{2} B_A h E_0^3$, so $c_{\mathrm{mix}}^3 / \Delta_1^2 \to \frac{1}{2} B_A / h^2$, whereas $\Delta_2 = m_0 (1 - e^{-h E_0})^2 \sim \frac{1}{2} B_A h^2 E_0^4$, so $c_{\mathrm{mix}}^2 / \Delta_2 \to \frac{1}{2} B_A / h^2$.

*(4)* From $|\widetilde{\Delta}_h(A, s) - \Delta_h(A, s)| \le 2\varepsilon$, we have $\Delta_h(A, t) \le \widetilde{\Delta}_h(A, t) + 2\varepsilon \le \rho \widetilde{\Delta}_h(A, 0) + 2\varepsilon$ and $\Delta_h(A, 0) \ge \widetilde{\Delta}_h(A, 0) - 2\varepsilon > 0$, giving $\Delta_h(A, t) / \Delta_h(A, 0) \le \rho_{\mathrm{eff}}$. Finally, $e^{-E t} \mathbf{1}_{(0, E]}(H_x) \le e^{-t H_x}$ on $\mathcal{K}_x$ implies the low-energy weight bound. $\square$

---

## 3. Theorem 2: Bounded-Region Tikhonov Stationary Regression and Finite-Precision Phase-Mean Recovery

In [#6429] §1, the stationary projection $P(Y) = \inf_{C \in \mathcal{A}} K(Y + DC) = \int_X |m_x(Y)|^2\,d\nu(x)$ uses an unregularized infimum over all $C \in \mathcal{A}$, which is ill-posed under finite-precision noise because $\|C\|$ can diverge on low-energy modes. For any $\lambda > 0$ and $Y \in \mathcal{A}$, define the **Tikhonov-regularized bounded-region stationary regression**
$$
  P_\lambda(Y) := \inf_{C \in \mathcal{A}} \big( K(Y + DC) + \lambda K(C) \big),
$$
which uses only the same bounded spacetime support $(-8h, 8h)$ as [#6429].

**Theorem 2.**
1. *(Exact spectral identity and sharp minimizer norm)* For every $\lambda > 0$ and $Y \in \mathcal{A}$,
   $$
     P_\lambda(Y) = P(Y) + \int_X \left\langle w_x(Y), \frac{\lambda}{(1 - e^{-h H_x})^2 + \lambda} w_x(Y) \right\rangle d\nu(x).
   $$
   The unique minimizer in $\mathcal{H}_{\mathrm{mix}}$ is $c_* = -(D^2 + \lambda I)^{-1} D V(Y)$, satisfying the sharp bound
   $$
     \|c_*\|^2 \le \frac{1}{4\lambda} K_\perp(Y) \le \frac{1}{4\lambda} K(Y),
   $$
   with equality whenever $1 - e^{-h H} = \sqrt{\lambda}$ on the support of $w(Y)$.
2. *(Explicit gapped and gap-free bias bounds)*
   - If $\gamma_{\min} > 0$, then
     $$
       0 \le P_\lambda(Y) - P(Y) \le \frac{\lambda}{(1 - e^{-h \gamma_{\min}})^2 + \lambda} K_\perp(Y).
     $$
   - Without assuming any mass gap, suppose $W_{\mathrm{mix}}(Y; E) \le \frac{1}{2} B_Y E^2$ for all $E > 0$ and $K_\perp(Y) > 0$. Set $E_* := \sqrt{2 K_\perp(Y) / B_Y}$ and $c_* := \frac{1 - e^{-h E_*}}{h E_*} \ge \frac{1}{1 + h E_*}$. Then
     $$
       0 \le P_\lambda(Y) - P(Y) \le \frac{B_Y \lambda}{2 c_*^2 h^2} \log\!\left(1 + \frac{2 c_*^2 h^2 K_\perp(Y)}{B_Y \lambda}\right) = O\!\left(\lambda \log \frac{1}{\lambda}\right).
     $$
3. *(Finite-precision stability and factor-of-2 polarization sharpening)*
   - Under relative Gram error $|\widetilde{K}(Z) - K(Z)| \le \eta K(Z)$ ($\eta \in [0, 1)$),
     $$
       (1 - \eta) P_\lambda(Y) \le \widetilde{P}_\lambda(Y) \le (1 + \eta) P_\lambda(Y).
     $$
   - Under additive Gram error $|\widetilde{K}(Z) - K(Z)| \le \varepsilon$ on the ball $K(Z) \le \big(1 + \frac{1}{2\sqrt{\lambda}}\big)^2 K(Y)$, the ball-constrained regression $\widetilde{P}_\lambda^{(R)}(Y) := \inf_{C \in \mathcal{A},\, K(C) \le R^2} (\widetilde{K}(Y+DC) + \lambda\widetilde{K}(C))$ with $R^2 := \frac{1}{4\lambda} K(Y)$ satisfies
     $$
       \big| \widetilde{P}_\lambda^{(R)}(Y) - P_\lambda(Y) \big| \le (1 + \lambda)\varepsilon.
     $$
   - For the regularized polarization $L_{A, \lambda}(Y) := \frac{1}{4}[P_\lambda(J(A) + Y) - P_\lambda(J(A) - Y)]$ (where $J(A) = \tau_{4h}((\theta A)A)$), writing $\beta_\pm := P_\lambda(J(A) \pm Y) - P(J(A) \pm Y) \ge 0$,
     $$
       \big| L_{A, \lambda}(Y) - L_A(Y) \big| \le \frac{1}{4} \max(\beta_+, \beta_-),
     $$
     strictly sharper than the naive triangle bound $\frac{1}{4}(\beta_+ + \beta_-)$ whenever $\beta_+, \beta_- > 0$.

### Proof of Theorem 2
*(1)* Since $V(\mathcal{A})$ is dense in $\mathcal{H}_{\mathrm{mix}}$ and $D = I - U$ is bounded self-adjoint ($0 \le D \le I$), the infimum over $C \in \mathcal{A}$ equals $\min_{c \in \mathcal{H}_{\mathrm{mix}}} (\|y + Dc\|^2 + \lambda \|c\|^2)$ where $y = V(Y)$. Completing the square with $M_\lambda := D^2 + \lambda I \ge \lambda I > 0$ gives
$$
  \|y + Dc\|^2 + \lambda\|c\|^2 = \|M_\lambda^{1/2} c + M_\lambda^{-1/2} D y\|^2 + \langle y, (I - D^2 M_\lambda^{-1}) y \rangle.
$$
Since $I - D^2 M_\lambda^{-1} = \lambda (D^2 + \lambda I)^{-1}$, the unique minimizer is $c_* = -M_\lambda^{-1} D y$, and the minimum value is $\langle y, \lambda(D^2 + \lambda I)^{-1} y \rangle$. Splitting $y = P_0 y + w$ (with $D P_0 y = 0$ and $\|P_0 y\|^2 = P(Y)$) yields the spectral identity. For the norm, $\|c_*\|^2 = \langle w, D^2 (D^2 + \lambda I)^{-2} w \rangle$; since $(d^2 - \lambda)^2 \ge 0 \iff \frac{d^2}{(d^2 + \lambda)^2} \le \frac{1}{4\lambda}$ with equality at $d = \sqrt{\lambda}$, we get $\|c_*\|^2 \le \frac{1}{4\lambda}\|w\|^2 = \frac{1}{4\lambda} K_\perp(Y)$.

*(2)* The gapped bound follows immediately from $1 - e^{-h\lambda} \ge 1 - e^{-h\gamma_{\min}}$ on $\sigma(H|_{\mathcal{D}})$. For the gap-free bound, let $\mu$ be the mixed spectral measure of $H$ on $w(Y)$ ($\mu((0, \infty)) = K_\perp(Y)$, $\mu((0, E]) \le \min(\frac{1}{2} B_Y E^2, K_\perp(Y))$), and set $f(E) := \frac{\lambda}{(1 - e^{-h E})^2 + \lambda}$. Then $f$ is smooth, strictly decreasing, $f(0) = 1$, and $f(\infty) = \frac{\lambda}{1 + \lambda}$. Writing $f(E) = f(\infty) + \int_E^\infty (-f'(s))\,ds$ and applying Tonelli's theorem gives
$$
  \int_{(0, \infty)} f(E)\,d\mu(E) = f(\infty) K_\perp + \int_0^\infty (-f'(E))\mu((0, E])\,dE
  \le f(\infty) K_\perp + \frac{1}{2} B_Y \int_0^{E_*} (-f'(E)) E^2\,dE + K_\perp \int_{E_*}^\infty (-f'(E))\,dE.
$$
Integrating the first integral by parts gives $\frac{1}{2} B_Y [-E_*^2 f(E_*) + 2 \int_0^{E_*} E f(E)\,dE]$. Since $\frac{1}{2} B_Y E_*^2 = K_\perp$, both the $K_\perp f(E_*)$ term and the $f(\infty) K_\perp$ term cancel identically, leaving
$$
  P_\lambda(Y) - P(Y) = \int_{(0, \infty)} f(E)\,d\mu(E) \le B_Y \int_0^{E_*} E f(E)\,dE.
$$
By concavity of $u \mapsto 1 - e^{-u}$ on $[0, h E_*]$, we have $1 - e^{-h E} \ge c_* h E$ for all $E \in [0, E_*]$, where $c_* = \frac{1 - e^{-h E_*}}{h E_*} \ge \frac{1}{1 + h E_*}$ (using $1 - e^{-u} \ge \frac{u}{1 + u}$). Hence
$$
  B_Y \int_0^{E_*} E f(E)\,dE \le B_Y \int_0^{E_*} \frac{\lambda E}{(c_* h E)^2 + \lambda}\,dE
  = \frac{B_Y \lambda}{2 c_*^2 h^2} \log\!\left(1 + \frac{c_*^2 h^2 E_*^2}{\lambda}\right)
  = \frac{B_Y \lambda}{2 c_*^2 h^2} \log\!\left(1 + \frac{2 c_*^2 h^2 K_\perp(Y)}{B_Y \lambda}\right).
$$

*(3)* The relative-error bound is immediate from $(1 - \eta)(K(Y+DC) + \lambda K(C)) \le \widetilde{K}(Y+DC) + \lambda \widetilde{K}(C) \le (1 + \eta)(K(Y+DC) + \lambda K(C))$. For the additive-error bound, if $K(C) \le R^2 = \frac{1}{4\lambda} K(Y)$, then $\|V(Y + DC)\| \le \|V(Y)\| + \|D\|\|V(C)\| \le (1 + \frac{1}{2\sqrt{\lambda}})\sqrt{K(Y)}$, so both $C$ and $Y + DC$ lie in the assumed error ball, giving pointwise objective error $\le (1 + \lambda)\varepsilon$; since the exact minimizer $c_*$ satisfies $\|c_*\|^2 \le R^2$ and $V(\mathcal{A})$ is dense in the closed ball $\{\|c\| \le R\}$, taking the infimum yields $|\widetilde{P}_\lambda^{(R)}(Y) - P_\lambda(Y)| \le (1 + \lambda)\varepsilon$. Finally, $L_{A,\lambda}(Y) - L_A(Y) = \frac{1}{4}(\beta_+ - \beta_-)$ with $\beta_+, \beta_- \ge 0$ immediately implies $|\beta_+ - \beta_-| \le \max(\beta_+, \beta_-)$. $\square$

---

## 4. Theorem 3: Resolution of [#6429]'s Gap Discontinuity — Upper Semicontinuity of Low-Energy Weight, Stable $\delta$-Effective Gap, and Chebyshev Majorants

In [#6429] §4, D. Titov showed that for nested outer approximations $F_n \downarrow F$ of a compatible phase set $F$, the exact gap lower endpoint $\inf_{x \in F_n} \gamma(x)$ can jump discontinuously to $0$ under arbitrarily small marker errors, exhibited by the free-field family $\Phi_x = A + x B$ ($m_A = 2$, $m_B = 0$, $x \in [0, 1]$). For $\delta \in (0, 1)$, define the **$\delta$-effective spectral gap** of $A \in \mathcal{A}$ in phase $x$:
$$
  \gamma_\delta(x; A) := \sup\big\{ E \ge 0 : W_x(A; E) \le \delta \|w_x(A)\|^2 \big\}
$$
(with $\gamma_\delta(x; A) := +\infty$ if $w_x(A) = 0$).

**Theorem 3.**
1. *(Upper semicontinuity and outer-approximation convergence)* For every $A \in \mathcal{A}$ and every $E > 0$, the map $x \mapsto W_x(A; E)$ is upper semicontinuous on $X$. Consequently, for any decreasing sequence of closed outer approximations $F_n \downarrow F$ with $F \ne \emptyset$,
   $$
     \lim_{n \to \infty} \sup_{x \in F_n} W_x(A; E) = \max_{x \in F} W_x(A; E).
   $$
2. *(Stability of the $\delta$-effective spectral gap)* If $\gamma_- := \inf_{x \in F} \gamma(x) > 0$ and $\inf_{x \in F} \|w_x(A)\|^2 > 0$, then for every $\delta \in (0, 1)$,
   $$
     \liminf_{n \to \infty} \inf_{x \in F_n} \gamma_\delta(x; A) \ge \gamma_-.
   $$
   In particular, on [#6429]'s free-field discontinuity control $\Phi_x = A + x B$ with marker $f(x) = x^2 \le \eta$, although $\inf_{F_\eta} \gamma(x) = 0$ for every $\eta > 0$, we have $\gamma_\delta(x; \Phi) = 2$ **identically** on $F_\eta$ for every
   $$
     0 \le \eta \le \frac{\delta}{1 - \delta} \frac{G_2(s)}{G_0(s)}.
   $$
3. *(Sharp Chebyshev polynomial majorant)* For any $0 < E < \gamma_0$, step $h > 0$, $r_0 := e^{-h \gamma_0} < r := e^{-h E} < 1$, and integer $d \ge 1$, define the degree-$2d$ polynomial
   $$
     Q_d(u; r_0, r) := \left( \frac{T_d\!\left(\frac{2u}{r_0} - 1\right)}{T_d\!\left(\frac{2r}{r_0} - 1\right)} \right)^2,
   $$
   where $T_d$ is the $d$-th Chebyshev polynomial of the first kind. Then $Q_d(u; r_0, r) \ge \mathbf{1}_{[r, 1]}(u)$ for all $u \in [0, 1]$, and $Q_d(u; r_0, r) \le T_d(2r/r_0 - 1)^{-2}$ for all $u \in [0, r_0]$. Hence for every phase $x \in X$,
   $$
     W_x(A; E) \le \langle w_x(A), Q_d(e^{-h H_x}; r_0, r) w_x(A) \rangle
     \le \langle w_x(A), \mathbf{1}_{(0, \gamma_0)}(H_x) Q_d(e^{-h H_x}) w_x(A) \rangle + \frac{\|w_x(A)\|^2}{T_d(2r/r_0 - 1)^2}.
   $$
   On the massive sector $H_x \ge \gamma_0$, this strictly dominates the same-degree monomial majorant $(u/r)^{2d}$ (e.g., at $r_0 = 1/4, r = 1/2$: $289/16 = 18.0625\times$ sharper at $d=2$, $9801/64 = 153.14\times$ sharper at $d=3$, and $332929/256 > 1300\times$ sharper at $d=4$).

### Proof of Theorem 3
*(1)* Since $w_x(A) \perp \Omega_x = \ker H_x$, the spectral measure $\mu_{w_x}$ has no atom at $0$, so $W_x(A; E) = \mu_{w_x}([0, E])$. Under $u = e^{-h\lambda}$, $[0, E]$ maps to $[r, 1]$ with $r = e^{-h E} \in (0, 1)$. Choose piecewise-linear continuous functions $\phi_m \in C([0, 1])$ decreasing pointwise to $\mathbf{1}_{[r, 1]}$, and by Weierstrass approximation choose polynomials $p_m$ with $\phi_m \le p_m \le \phi_m + 1/m$ on $[0, 1]$. Then $p_m \ge \mathbf{1}_{[r, 1]}$, $0 \le p_m \le 2$, and $p_m \to \mathbf{1}_{[r, 1]}$ pointwise. By Dominated Convergence, $W_x(A; E) = \lim_{m\to\infty} \langle w_x(A), p_m(e^{-h H_x}) w_x(A) \rangle = \inf_{m \ge 1} \langle w_x(A), p_m(e^{-h H_x}) w_x(A) \rangle$. Each term $\langle w_x(A), p_m(e^{-h H_x}) w_x(A) \rangle = \sum_k a_{m,k}(K_x(A, kh) - |m_x(A)|^2)$ is continuous in $x$, so $W_x(A; E)$ is upper semicontinuous. For nested compact $F_n \downarrow F$, $s_n := \sup_{x \in F_n} W_x(A; E) = W_{x_n}(A; E)$ for some $x_n \in F_n$; any cluster point $x_*$ of $(x_n)$ lies in $F$, and $\lim_n s_n \le W_{x_*}(A; E) \le \max_F W_x(A; E) \le \lim_n s_n$.

*(2)* Fix any $E \in (0, \gamma_-)$ and $\delta \in (0, 1)$. Since $E < \gamma(x)$ on $F$, $\max_{x \in F} W_x(A; E) = 0$. Since $x \mapsto \|w_x(A)\|^2 = K_x(A, 0) - |m_x(A)|^2$ is continuous on compact $X$, $c_0 := \min_{x \in F} \|w_x(A)\|^2 > 0$ implies $\inf_{x \in F_n} \|w_x(A)\|^2 \ge c_0 / 2$ for large $n$. By (1), $\sup_{x \in F_n} W_x(A; E) \le \delta c_0 / 2$ for large $n$, so $W_x(A; E) \le \delta \|w_x(A)\|^2$ and thus $\gamma_\delta(x; A) \ge E$ for all $x \in F_n$. Since $E < \gamma_-$ was arbitrary, $\liminf_n \inf_{F_n} \gamma_\delta(x; A) \ge \gamma_-$. For $\Phi_x = A + x B$, $\|w_x(\Phi)\|^2 = G_2(s) + x^2 G_0(s)$ and $W_x(\Phi; E) \le x^2 G_0(s)$ for all $E < 2$; the inequality $x^2 G_0(s) \le \delta(G_2(s) + x^2 G_0(s))$ is equivalent to $x^2 \le \frac{\delta}{1 - \delta} \frac{G_2(s)}{G_0(s)}$.

*(3)* Since $Q_d$ is a square, $Q_d(u) \ge 0$ everywhere. For $u \in [r, 1]$, $z = 2u/r_0 - 1 \ge z_r := 2r/r_0 - 1 > 1$, and $T_d$ is strictly positive and strictly increasing on $[1, \infty)$, so $T_d(z) \ge T_d(z_r) > 0$ and $Q_d(u) \ge 1$. For $u \in [0, r_0]$, $z \in [-1, 1]$, so $|T_d(z)| \le 1$ and $Q_d(u) \le T_d(z_r)^{-2}$. Integrating against $\mu_{w_x}$ yields the stated inequality. $\square$

---

## 5. Theorem 4: Support-Only Localized Spectral Transfer and Finite-Separation $O(T^{-2})$ Train Error

Both [#5096] and [#6429] assume full support $\operatorname{supp}(\nu) = X$, and [#5096]'s global supremum collapses to $\gamma_{\min} = 0$ whenever any gapless phase lies in $\operatorname{supp}(\nu)$. We show that **only $x_* \in \operatorname{supp}(\nu)$** is needed to transfer a localized mixed decay bound to $x_*$ despite gapless background phases, with an explicit $O(T^{-2})$ error at **finite** time separation $T$.

**Theorem 4.**
1. *(Support-only localized transfer)* Let $x_* \in \operatorname{supp}(\nu)$ (without assuming $\operatorname{supp}(\nu) = X$), let $U \subset X$ be any open neighborhood of $x_*$ (so $\nu(U) > 0$), and let $Z \in \mathcal{A}$ be any localizing word with $m_x(Z) \ge 0$ on $X$ (e.g., $Z = \tau_{4h}((\theta B)B)$ so $m_x(Z) = K_x(B, 0) \ge 0$). For any $A \in \mathcal{A}$, $h > 0$, $t \ge 0$, set
   $$
     \Delta_{\mathrm{in}} := \int_U m_x(Z) \Delta_h^{(x)}(A, 0)\,d\nu(x) > 0,
     \qquad \Delta_{\mathrm{out}} := \int_{X \setminus U} m_x(Z) \Delta_h^{(x)}(A, 0)\,d\nu(x) \ge 0,
   $$
   and define the $Z$-localized mixed first-difference ratio
   $$
     R_1^{(Z)}(A; t, h) := \frac{\int_X m_x(Z) \Delta_h^{(x)}(A, t)\,d\nu(x)}{\Delta_{\mathrm{in}} + \Delta_{\mathrm{out}}}.
   $$
   Then
   $$
     \frac{\int_U m_x(Z) \Delta_h^{(x)}(A, t)\,d\nu(x)}{\Delta_{\mathrm{in}}}
     \le \left(1 + \frac{\Delta_{\mathrm{out}}}{\Delta_{\mathrm{in}}}\right) R_1^{(Z)}(A; t, h).
   $$
   In particular, if a sequence of localizers $Z_n$ concentrating on $U_n \downarrow \{x_*\}$ satisfies $\Delta_{\mathrm{out}, n} / \Delta_{\mathrm{in}, n} \to 0$ and $\limsup_{n \to \infty} R_1^{(Z_n)}(A; t, h) \le \rho$, then at $x_*$ (whenever $\Delta_h^{(x_*)}(A, 0) > 0$),
   $$
     \frac{\Delta_h^{(x_*)}(A, t)}{\Delta_h^{(x_*)}(A, 0)} \le \rho.
   $$
   If this holds for all $A \in \mathcal{A}$, then $\|e^{-t H_{x_*}}|_{\mathcal{K}_{x_*}}\| \le \rho$ and $\gamma(x_*) \ge \frac{1}{t}\log\frac{1}{\rho}$, regardless of whether $X \setminus \{x_*\}$ contains gapless phases or out-of-support points.
2. *(Exact finite-separation train error)* For any two positive-time word sums $Y, Z \in \mathcal{A}$ and any finite time separation $T > 0$,
   $$
     \left| S((\theta Y)\tau_T Z) - \int_X \overline{m_x(Y)}\, m_x(Z)\,d\nu(x) \right|
     \le \sqrt{c_{\mathrm{mix}}(Y, T)\, c_{\mathrm{mix}}(Z, T)}.
   $$
   Under the unconditional [#5096] Theorem 3 bound $c_x(Y, T) \le B_Y / T^2$, $c_x(Z, T) \le B_Z / T^2$, this gives the explicit gap-free finite-separation error
   $$
     \left| S((\theta Y)\tau_T Z) - \int_X \overline{m_x(Y)}\, m_x(Z)\,d\nu(x) \right|
     \le \frac{\sqrt{B_Y B_Z}}{T^2}.
   $$

### Proof of Theorem 4
*(1)* Since $m_x(Z) \Delta_h^{(x)}(A, t) \ge 0$ on $X \setminus U$,
$$
  \int_U m_x(Z) \Delta_h^{(x)}(A, t)\,d\nu(x) \le \int_X m_x(Z) \Delta_h^{(x)}(A, t)\,d\nu(x) = (\Delta_{\mathrm{in}} + \Delta_{\mathrm{out}}) R_1^{(Z)}(A; t, h).
$$
Dividing by $\Delta_{\mathrm{in}} > 0$ gives the stated inequality. For each $n$, the weighted average over $U_n \cap \operatorname{supp}(\nu)$ is at most $(1 + \Delta_{\mathrm{out}, n}/\Delta_{\mathrm{in}, n}) R_1^{(Z_n)}(A; t, h)$, so there exists $x_n \in U_n \cap \operatorname{supp}(\nu)$ with $\Delta_h^{(x_n)}(A, t) / \Delta_h^{(x_n)}(A, 0) \le (1 + \Delta_{\mathrm{out}, n}/\Delta_{\mathrm{in}, n}) R_1^{(Z_n)}(A; t, h)$. Since $U_n \downarrow \{x_*\}$ and $x \mapsto \Delta_h^{(x)}(A, s)$ is continuous at $x_*$ with $\Delta_h^{(x_*)}(A, 0) > 0$, taking $n \to \infty$ yields $\Delta_h^{(x_*)}(A, t) / \Delta_h^{(x_*)}(A, 0) \le \rho$. By local totality of $V_{x_*}(\mathcal{A})$ in $\mathcal{H}_{x_*}$, $(1 - e^{-h H_{x_*}})^{1/2} V_{x_*}(\mathcal{A})$ is dense in $\mathcal{K}_{x_*}$, giving $\|e^{-t H_{x_*}}|_{\mathcal{K}_{x_*}}\| \le \rho$.

*(2)* In each phase $x \in X$,
$$
  S_x((\theta Y)\tau_T Z) = \langle V_x(Y), e^{-T H_x} V_x(Z) \rangle
  = \overline{m_x(Y)}\, m_x(Z) + \langle e^{-(T/2) H_x} w_x(Y), e^{-(T/2) H_x} w_x(Z) \rangle.
$$
By Cauchy–Schwarz in $\mathcal{H}_x$, $|\langle e^{-(T/2) H_x} w_x(Y), e^{-(T/2) H_x} w_x(Z) \rangle| \le \sqrt{c_x(Y, T)\, c_x(Z, T)}$. Integrating over $X$ and applying Cauchy–Schwarz in $L^2(X, \nu)$ gives $\le \sqrt{c_{\mathrm{mix}}(Y, T)\, c_{\mathrm{mix}}(Z, T)} \le \sqrt{B_Y B_Z} / T^2$. $\square$

---

## 6. Verification and Honest Scope

- **Exact-rational certificate:** `verify_certificate.py` (pure Python 3 stdlib, `fractions.Fraction` only, zero floats, rejects `python3 -O` with exit code 2) certifies all identities, exact rational constants, Chebyshev majorants, `#6429` free-field control thresholds, and 6 negative controls (`ALL_CHECKS_PASSED`).
- **What remains open on YM-E10:** Constructing the actual YM-D15 continuum witness with a strictly positive physical mass gap, proving uniform regulator-to-continuum error bounds for the mixed Wilson table before $t \to \infty$, and establishing conventional matching and YM-E8 periodic-to-ground comparison.
