# PC-141 · YM-D8: Exact Propagator Identification of `City.L0`, All-Orders Stress–$F^2$ OPE Master Identity, Multi-Loop Scheme-$X$ Invariants, and $D$-Dimensional $R_\xi$-Gauge Renormalization

**Roadmap node:** `YM-D8` (*Identify the submitted perturbative reference with conventional $\overline{\mathrm{MS}}$*)
**Status:** Partial result (unconditional exact theorems for the propagator kernel, all-orders Ward/RG OPE hierarchy, scheme-conversion group invariants, and $D$-dimensional $R_\xi$ one-loop renormalization; full all-orders Lean scale-forest subtraction equivalence remains explicitly open).

---

## 0. Conventions and Setup

Let $G$ be a compact nonabelian simple Lie group with Lie algebra $\mathfrak{g}$ of dimension $m_{\mathfrak{g}} = \dim \mathfrak{g}$. Fix generators $\{T^a\}_{a=1}^{m_{\mathfrak{g}}}$ normalized by
$$\operatorname{Tr}_{\mathrm{fund}}(T^a T^b) = \frac{1}{2}\delta^{ab}, \qquad [T^a, T^b] = i f^{abc} T^c, \qquad f^{acd} f^{bcd} = C_A \delta^{ab},$$
where $C_A = h^\vee$ is the dual Coxeter number ($C_A = N$ for $SU(N)$, $C_A = 0$ for abelian $U(1)$).

In $D = 4 - 2\epsilon$ Euclidean dimensions, define the loop-expansion parameter
$$a := \frac{g^2}{16\pi^2}, \qquad \bar{\mu}^2 := 4\pi e^{-\gamma_E} \mu^2.$$
In a mass-independent renormalization scheme (such as $\overline{\mathrm{MS}}$ or scheme $X$), the beta function is
$$\mu \frac{da}{d\mu} = \beta(a) = -2\sum_{k=0}^{\infty} \beta_k a^{k+2} = -2\bigl(\beta_0 a^2 + \beta_1 a^3 + \beta_2 a^4 + \beta_3 a^5 + \cdots\bigr),$$
with universal pure-Yang–Mills coefficients
$$\beta_0 = \frac{11}{3} C_A, \qquad \beta_1 = \frac{34}{3} C_A^2$$
(Gross–Wilczek 1973; Politzer 1973; Caswell 1974; Jones 1974), corresponding to $b_0 = \beta_0/(16\pi^2) = 11 C_A/(48\pi^2)$ in $\mu\,dg/d\mu = -b_0 g^3 - b_1 g^5 - \cdots$. In conventional $\overline{\mathrm{MS}}$, $\beta_2^{\overline{\mathrm{MS}}} = \frac{2857}{54} C_A^3$ (Tarasov–Vladimirov–Zharkov 1980). All algebraic identities in Theorems 2 and 3 hold for arbitrary rational $(\beta_0, \beta_1, \beta_2, \beta_3)$.

Let $S := F^a_{\mu\nu} F^{a\mu\nu}$ (summed over all ordered pairs $(\mu,\nu)$) denote the renormalized gauge-invariant scalar operator $[F^2]_R$, and let $T_{\mu\nu}$ denote the translation-normalized conserved stress-energy tensor.

---

## 1. Theorem 1: Exact Scale-by-Scale Equivalence and Finite-Cutoff Remainder of `City.L0` vs. Conventional Landau-Gauge Proper-Time $\overline{\mathrm{MS}}$

### Context
In the pinned November 2026 Lean submission (`yang-mills-group/OpenAI-YM-20261104`, commit `c1bb5a5566b2bad9d593980d470439f815895317`, `lean/YM/MS/City/Lines.lean`), the flow multiplier is defined by
$$\mathrm{brush}(r, p) := r^3 e^{-r^2 p^2}, \qquad \mathrm{precision}_{ij}(p) := p^2 \delta_{ij} - p_i p_j,$$
$$L_0(r)_{(\mathrm{gl},i),(\mathrm{gl},j)}(p) = \mathrm{brush}(r, p)\,\mathrm{precision}_{ij}(p), \qquad L_0(r)_{(\mathrm{anti},i),\mathrm{gh}}(p) = i\,\mathrm{brush}(r, p)\,p^2 p_i.$$
In `#6433`, the raw-reference identification claim was withdrawn because `City.L0` applies $1 - (1+u)e^{-u}$ to the full transverse propagator whereas a standard Schwinger proper-time cutoff applies $1 - e^{-u}$ to $\delta_{ij}$. Theorem 1 resolves this propagator discrepancy completely.

### Statement (Theorem 1)
Let $0 \le t_0 < T \le \infty$ with $t_0 = r_0^2$, $T = R^2$, and define the scale-integrated `City.L0` propagator (with the standard factor of $2$ undoing the pair halving noted in `YM/MS/Landau.lean`) and the standard Schwinger proper-time Landau propagator:
$$G^{\mathrm{City}}_{ij}(p; t_0, T) := \int_{r_0}^{R} 2\,L_0(r)_{ij}(p)\,dr = \int_{t_0}^{T} t e^{-t p^2}(p^2\delta_{ij} - p_i p_j)\,dt,$$
$$G^{\mathrm{Schw}}_{ij}(p; t_0, T) := \int_{t_0}^{T} \bigl(\delta_{ij} e^{-t p^2} - p_i p_j\,t e^{-t p^2}\bigr)\,dt.$$
Then:
1. **(Exact finite-cutoff difference identity).** For every $p \neq 0$ and every $0 \le t_0 < T < \infty$,
   $$G^{\mathrm{City}}_{ij}(p; t_0, T) = \frac{\delta_{ij} - p_i p_j/p^2}{p^2}\Bigl[(1 + t_0 p^2)e^{-t_0 p^2} - (1 + T p^2)e^{-T p^2}\Bigr],$$
   $$G^{\mathrm{Schw}}_{ij}(p; t_0, T) - G^{\mathrm{City}}_{ij}(p; t_0, T) = \delta_{ij}\Bigl(T e^{-T p^2} - t_0 e^{-t_0 p^2}\Bigr).$$
   Likewise, for the ghost-antighost line,
   $$G^{\mathrm{City}}_{\mathrm{gh},i}(p; t_0, T) := \int_{r_0}^R 2\,L_0(r)_{(\mathrm{anti},i),\mathrm{gh}}(p)\,dr = i\frac{p_i}{p^2}\Bigl[(1 + t_0 p^2)e^{-t_0 p^2} - (1 + T p^2)e^{-T p^2}\Bigr].$$
2. **(Exact scale-by-scale transversality).** For every $0 \le t_0 < T \le \infty$ and every $p \in \mathbb{R}^D$,
   $$p_i G^{\mathrm{City}}_{ij}(p; t_0, T) = 0, \qquad p_i G^{\mathrm{Schw}}_{ij}(p; t_0, T) = p_j\bigl(T e^{-T p^2} - t_0 e^{-t_0 p^2}\bigr).$$
   In particular, `City.L0` is strictly transverse at every finite cutoff, whereas $G^{\mathrm{Schw}}$ violates transversality at finite $T$.
3. **(Exact $D$-dimensional position-space equivalence and finite-cutoff remainder).** In $D$ Euclidean dimensions, the Fourier transform of the difference kernel is
   $$\Delta\widetilde{G}_{ij}(x; t_0, T) = \delta_{ij}\left[\frac{T}{(4\pi T)^{D/2}} e^{-|x|^2/(4T)} - \frac{t_0}{(4\pi t_0)^{D/2}} e^{-|x|^2/(4t_0)}\right].$$
   For every fixed separated point $x \neq 0$ and $\operatorname{Re}(D) > 2$, as $t_0 \to 0^+$ the UV difference vanishes super-exponentially, and as $T = R^2 \to \infty$ the IR difference decays as $O(T^{1 - D/2}) = O(R^{2 - D})$. At $(t_0, T) = (0, \infty)$, both propagators coincide identically as tempered distributions and equal the exact $D$-dimensional Landau-gauge position-space propagator:
   $$\widetilde{G}^{\mathrm{City}}_{ij}(x) = \widetilde{G}^{\mathrm{Schw}}_{ij}(x) = \frac{\Gamma(D/2 - 1)}{8\pi^{D/2} |x|^{D-2}}\left(\delta_{ij} + (D - 2)\frac{x_i x_j}{|x|^2}\right), \qquad \partial_i \widetilde{G}^{\mathrm{City}}_{ij}(x) = 0.$$
4. **(Exact Mellin-shift mechanism).** At complex Mellin exponent $s$,
   $$\frac{\int_0^\infty t^s\cdot t e^{-t p^2} p^2\,dt}{\int_0^\infty t^s\cdot e^{-t p^2}\,dt} = \frac{\Gamma(s + 2)}{\Gamma(s + 1)} = s + 1,$$
   which equals $1$ at $s = 0$ and differs by $+s$ for $s \neq 0$.
5. **(Exact $D$-dimensional free connected $\langle S(x) S(0)\rangle_{\mathrm{conn}}$ from `City.L0`).** Evaluating the free Wick contraction of $S = F^a_{\mu\nu} F^{a\mu\nu}$ with $\widetilde{G}^{\mathrm{City}}_{ij}(x)$ yields, for every integer $D \ge 4$,
   $$\langle S(x) S(0)\rangle_{\mathrm{conn}}^{\mathrm{free}} = \frac{m_{\mathfrak{g}}\, D(D - 1)(D - 2)^3\,\Gamma(D/2 - 1)^2}{2\pi^D |x|^{2D}},$$
   which at $D = 4$ reproduces $\frac{48\,m_{\mathfrak{g}}}{\pi^4 |x|^8}$.
6. **(Telescoping $E$-edge IR remainder).** On any $E$-edge Feynman graph $\Gamma$ with separated external points, replacing $G^{\mathrm{Schw}}(p; 0, T)$ by $G^{\mathrm{City}}(p; 0, T)$ decomposes via the $E$-edge telescoping identity into a sum over nonempty subsets $\emptyset \neq S \subseteq E(\Gamma)$ in which each edge in $S$ carries the entire UV-finite kernel $\delta_{ij} T e^{-T p^2}$, giving $O(T^{1 - D/2}) = O(R^{-2 + 2\epsilon})$ decay in $D = 4 - 2\epsilon$ and identical $1/\epsilon$ poles and finite parts in the unbounded limit $T \to \infty$.

### Proof
Setting $t = r^2$ gives $2 r^3 dr = t\,dt$, and with $u = t p^2$,
$$\int_{u_0}^{U} u e^{-u}\,du = (1 + u_0)e^{-u_0} - (1 + U)e^{-U}, \qquad \int_{u_0}^{U} e^{-u}\,du = e^{-u_0} - e^{-U}.$$
Subtracting the two identities on the $\delta_{ij}$ term immediately yields (1), and contracting with $p_i$ yields (2) since $p_i(p^2\delta_{ij} - p_i p_j) = 0$. Part (3) follows by the Gaussian Fourier transform $\int \frac{d^D p}{(2\pi)^D} e^{ip\cdot x - t p^2} = (4\pi t)^{-D/2} e^{-|x|^2/(4t)}$ and applying $(-\Delta\delta_{ij} + \partial_i\partial_j)$:
$$(-\Delta\delta_{ij} + \partial_i\partial_j)\frac{e^{-|x|^2/(4t)}}{(4\pi t)^{D/2}} = \frac{e^{-|x|^2/(4t)}}{(4\pi t)^{D/2}}\left[\frac{D-1}{2t}\delta_{ij} - \frac{|x|^2\delta_{ij} - x_i x_j}{4t^2}\right].$$
Multiplying by $t$ and integrating $\int_0^\infty dt$ via $\int_0^\infty t^{-\alpha-1} e^{-A/t}\,dt = \Gamma(\alpha) A^{-\alpha}$ with $A = |x|^2/4$ and $\Gamma(D/2) = (D/2-1)\Gamma(D/2-1)$ gives the $\delta_{ij}$ coefficient $\frac{D-1}{2} - (\frac{D}{2}-1) = \frac{1}{2}$ and the $x_i x_j/|x|^2$ coefficient $\frac{D}{2}-1$, yielding $\widetilde{G}^{\mathrm{City}}_{ij}(x)$. Its divergence is proportional to $(2-D) + (D-2)(-D + D + 1) = 0$. Part (4) is $\Gamma(s+2)/\Gamma(s+1) = s+1$. For Part (5), the longitudinal term $(D-2)x_i x_j |x|^{-D}$ is a pure gradient and drops identically from the curl $F_{\mu\nu} = \partial_\mu A_\nu - \partial_\nu A_\mu$, leaving the scalar part $2 C_D |x|^{2-D}\delta_{ij}$ with $C_D = \Gamma(D/2-1)/(8\pi^{D/2})$. At $x = e_0$, summing $\bigl[(h_{ac}\delta_{bd} - h_{ad}\delta_{bc} - h_{bc}\delta_{ad} + h_{bd}\delta_{ac})\bigr]^2$ with $h_{ac} = \delta_{ac} - D\delta_{a0}\delta_{c0}$ gives $4 D(D-1)(D-2)$, yielding the stated formula. Part (6) follows directly from multilinearity of the graph integrand in the edge propagators. $\square$

**Honest scope boundary:** Theorem 1 establishes exact equivalence of the `City.L0` propagator kernel and unbounded dimensional-regularization graph integrands with conventional Landau-gauge $\overline{\mathrm{MS}}$. Equivalence of the full Lean scale-forest subtraction operator (`YM/MS/ScaleForest/`) with all-orders BPHZ counterterm renormalization remains open.

---

## 2. Theorem 2: All-Orders Conservation + Callan–Symanzik Master Identity for the Stress–$F^2$ OPE and Two-/Three-Loop Extensions of `#6848`

### Statement (Theorem 2)
Assume the separated-point operator product expansion $T_{\mu\nu}(w)\,S(0) = C_{\mu\nu}(w; a)\,S(0) + \cdots$ in 4D pure Yang–Mills in a mass-independent scheme (with $\partial_\mu T_{\mu\nu} = 0$ and $\mu\frac{d}{d\mu} T_{\mu\nu} = 0$ on separated gauge-invariant correlators, and trace anomaly $T_{\mu\mu} = \frac{\beta(a)}{2a} S$ modulo equations of motion and BRST-exact operators). Decompose the $O(4)$-covariant symmetric tensor $C_{\mu\nu}(w; a)$ with $\ell := \ln(|w|\mu)$ as
$$C_{\mu\nu}(w; a) = \frac{1}{\pi^2 |w|^4}\left[A(\ell, a)\frac{w_\mu w_\nu}{|w|^2} + B(\ell, a)\delta_{\mu\nu}\right],$$
and define the radial contraction $R(\ell, a) := \pi^2 |w|^4 C_{nn} = A + B$ and the trace $\Theta(\ell, a) := \pi^2 |w|^4 C_{\mu\mu} = A + 4B$. Then:

1. **(All-orders conservation–RG master identity).** Stress-tensor conservation $\partial_\mu C_{\mu\nu}(w; a) = 0$ for $w \neq 0$ is equivalent to
   $$\frac{\partial R(\ell, a)}{\partial \ell} = \Theta(\ell, a),$$
   and RG-invariance of $C_{\mu\nu}$ (since $\gamma_S$ cancels between the LHS and RHS insertions of $S$) gives $(\partial_\ell + \beta(a)\partial_a) R(\ell, a) = 0$. Combining both yields the exact all-orders master identity:
   $$\Theta(\ell, a) = -\beta(a)\frac{\partial R(\ell, a)}{\partial a}.$$
2. **(Exact multi-loop trace and log-resummed radial expansions).** Writing the $\ell = 0$ radial series as $R(0, a) = 2 - \beta_0 a + r_2 a^2 + r_3 a^3 + O(a^4)$ (matching `#6848` through $O(a)$), the exact trace expansion through $O(a^4)$ is
   $$\Theta(0, a) = -2\beta_0^2 a^2 + \bigl(4\beta_0 r_2 - 2\beta_0\beta_1\bigr) a^3 + \bigl(6\beta_0 r_3 + 4\beta_1 r_2 - 2\beta_0\beta_2\bigr) a^4 + O(a^5),$$
   recovering `#6848`'s $-2\beta_0^2 a^2$ at $O(a^2)$ and giving the exact 3-loop and 4-loop trace coefficients. Moreover, the full $\ell$-dependent radial coefficient is $R(\ell, a) = R(0, \bar{a}(\ell))$ where $d\bar{a}/d\ell = -\beta(\bar{a})$, yielding
   $$R(\ell, a) = 2 - \beta_0 a + \bigl(r_2 - 2\beta_0^2 \ell\bigr) a^2 + \Bigl[r_3 + \bigl(4\beta_0 r_2 - 2\beta_0\beta_1\bigr)\ell - 4\beta_0^3 \ell^2\Bigr] a^3 + O(a^4).$$
3. **(Exact 2-loop and 3-loop connected scalar two-point ratio).** Let $G(s) := \langle S(s e_1) S(0)\rangle_{\mathrm{conn}}$, $L := \ln s$, and write the unit-separation amplitude at $\mu = 1$ as $G(1) = G_0(1 + k_1 a + k_2 a^2 + O(a^3))$. By RG-invariance of $T_{\mu\mu} = \frac{\beta(a)}{2a} S$,
   $$\frac{s^8 G(s)}{G(1)} = \left(\frac{\beta(\bar{a}(s))/\bar{a}(s)}{\beta(a)/a}\right)^2 \frac{1 + k_1\bar{a}(s) + k_2\bar{a}(s)^2 + \cdots}{1 + k_1 a + k_2 a^2 + \cdots},$$
   whose exact expansion through three loops ($O(a^3)$) is
   $$\frac{s^8 G(s)}{G(1)} = 1 + 4\beta_0 L\,a + \Bigl[12\beta_0^2 L^2 + \bigl(8\beta_1 + 2\beta_0 k_1\bigr) L\Bigr] a^2$$
   $$\quad + \Bigl[32\beta_0^3 L^3 + \bigl(52\beta_0\beta_1 + 12\beta_0^2 k_1\bigr) L^2 + \bigl(12\beta_2 + 2\beta_1 k_1 + 4\beta_0 k_2 - 2\beta_0 k_1^2\bigr) L\Bigr] a^3 + O(a^4),$$
   strictly extending `#6848`'s one-loop $1 + 4\beta_0 L\,a + O(a^{3/2})$ with universal double-log $12\beta_0^2 L^2$ and triple-log $32\beta_0^3 L^3$.

### Proof
For $r = |w|$ and $\partial_\mu f(\ell) = (w_\mu/r^2) f'(\ell)$, direct differentiation gives
$$\partial_\mu\bigl(A(\ell) r^{-6} w_\mu w_\nu\bigr) = \bigl(A' - 6A + 4A + A\bigr) r^{-6} w_\nu = (A' - A) r^{-6} w_\nu,$$
$$\partial_\mu\bigl(B(\ell) r^{-4} \delta_{\mu\nu}\bigr) = (B' - 4B) r^{-6} w_\nu.$$
Summing gives $(A'+B') - (A+4B) = \partial_\ell R - \Theta = 0$. Combining with $(\partial_\ell + \beta(a)\partial_a)R = 0$ yields $\Theta = -\beta(a)\partial_a R$. Expanding the product of $-\beta(a) = 2\beta_0 a^2 + 2\beta_1 a^3 + 2\beta_2 a^4 + \cdots$ and $\partial_a R(0,a) = -\beta_0 + 2 r_2 a + 3 r_3 a^2 + \cdots$ gives (2). For (3), integrating $d\bar{a}/dL = 2(\beta_0\bar{a}^2 + \beta_1\bar{a}^3 + \beta_2\bar{a}^4 + \cdots)$ with $\bar{a}(0) = a$ yields
$$\bar{a}(L) = a + 2\beta_0 L\,a^2 + (4\beta_0^2 L^2 + 2\beta_1 L)\,a^3 + (8\beta_0^3 L^3 + 10\beta_0\beta_1 L^2 + 2\beta_2 L)\,a^4 + O(a^5).$$
Substituting into $\bigl(\frac{\beta(\bar{a})/\bar{a}}{\beta(a)/a}\bigr)^2 \frac{\hat{G}(1,\bar{a})}{\hat{G}(1,a)}$ and collecting powers of $a$ gives the exact $O(a^2)$ and $O(a^3)$ formulas (verified independently by formal power-series multiplication in `verify_certificate.py`). $\square$

---

## 3. Theorem 3: All-Orders Scheme-Conversion Group Laws, Exact $\Lambda$-Ratio, Four Multi-Loop Scheme Invariants, and $U(1)$ Non-Triviality

### Statement (Theorem 3)
Let $a = \Phi(a_X) = a_X(1 + c_1 a_X + c_2 a_X^2 + c_3 a_X^3 + \cdots)$ be any formal analytic coupling reparametrization from scheme $X$ to $\overline{\mathrm{MS}}$ (with $c_k \in \mathbb{Q}$). Then:

1. **(Exact beta-function transformation group law).** Under $\beta_X(a_X) = \beta(\Phi(a_X))/\Phi'(a_X)$:
   $$\beta_0^X = \beta_0, \qquad \beta_1^X = \beta_1,$$
   $$\beta_2^X = \beta_2 - \beta_0 c_2 + \beta_0 c_1^2 + \beta_1 c_1,$$
   $$\beta_3^X = \beta_3 + 2\beta_2 c_1 + \beta_1 c_1^2 - 2\beta_0 c_3 + 4\beta_0 c_1 c_2 - 2\beta_0 c_1^3.$$
   The map $\Phi \mapsto \beta_X$ is a group action of formal diffeomorphisms tangent to the identity, with exact inverse $\Phi^{-1}$.
2. **(Exact all-orders Celmaster–Gonsalves $\Lambda$-scale conversion).** Because $\frac{1}{2\beta_0 a_X} - \frac{1}{2\beta_0 \Phi(a_X)} = \frac{c_1}{2\beta_0} + O(a_X)$, the RG-invariant scale ratio is determined exactly to all orders by $c_1$ alone:
   $$\ln\left(\frac{\Lambda_X}{\Lambda_{\overline{\mathrm{MS}}}}\right) = -\frac{c_1}{2\beta_0}.$$
3. **(Exact multi-loop transformation of $k_1, k_2, r_2, r_3, \Theta_3$ and four parameter-free scheme invariants).** Under $a = \Phi(a_X)$ (with any finite operator renormalization $S_X = Z_S(a_X) S$ cancelling identically from $C_{\mu\nu}$ and $G(s)/G(1)$, while $\hat{G}_X(1, a_X) = [\Phi'(a_X) a_X/\Phi(a_X)]^2 \hat{G}(1, \Phi(a_X))$):
   $$k_1^X = k_1 + 2 c_1, \qquad k_2^X = k_2 + 3 k_1 c_1 + 4 c_2 - c_1^2,$$
   $$r_2^X = r_2 - \beta_0 c_1, \qquad r_3^X = r_3 + 2 r_2 c_1 - \beta_0 c_2, \qquad \Theta_3^X = \Theta_3 - 4\beta_0^2 c_1.$$
   Consequently, the following **four multi-loop combinations are strictly scheme-independent** (invariant for all $c_1, c_2, c_3, \dots$):
   $$I_1 := 2 r_2 + \beta_0 k_1,$$
   $$I_2 := \Theta_3 + 2\beta_0^2 k_1 = 2\beta_0 I_1 - 2\beta_0\beta_1,$$
   $$I_3 := 4(r_3 - \beta_2) - 4 r_2 k_1 + 2\beta_1 k_1 - \beta_0 k_1^2,$$
   $$J_3 := 4\beta_0 k_2 + 16\beta_2 - 3\beta_0 k_1^2 - 8\beta_1 k_1.$$
   In particular, $c_1$ can be extracted independently from $G(s)$ ($\frac{1}{2}(k_1^X - k_1^{\overline{\mathrm{MS}}})$), from $C_{nn}$ ($\frac{1}{\beta_0}(r_2^{\overline{\mathrm{MS}}} - r_2^X)$), or from $C_{\mu\mu}$ ($\frac{1}{4\beta_0^2}(\Theta_3^{\overline{\mathrm{MS}}} - \Theta_3^X)$), and equality of all three provides a parameter-free two-loop matching test between scheme $X$ and $\overline{\mathrm{MS}}$.
4. **(Abelian $U(1)$ non-triviality separation; addressing `#4220` Trial T10/T2).** For abelian $U(1)$ ($C_A = 0$), $\beta_0 = \beta_1 = 0$, $R(\ell, a) \equiv 2$, $\Theta(\ell, a) \equiv 0$, and $s^8 G(s)/G(1) \equiv 1$. For every compact nonabelian simple group $G$ ($C_A = h^\vee \ge 2$), $\beta_0 = \frac{11}{3} C_A > 0$, $\beta_1 = \frac{34}{3} C_A^2 > 0$, $-2\beta_0^2 < 0$, and $12\beta_0^2 > 0$, strictly separating every nonabelian theory from free Maxwell theory at one, two, and three loops.

### Proof
Part (1) follows by expanding $\beta(\Phi(a_X))/\Phi'(a_X)$ as a formal power series in $a_X$. Part (2) follows from $\frac{1}{2\beta_0 a_X} - \frac{1}{2\beta_0 a} = \ln(\Lambda_{\overline{\mathrm{MS}}}/\Lambda_X) + O(a_X)$ and $1/\Phi(a_X) = a_X^{-1}(1 - c_1 a_X + O(a_X^2))$. For Part (3), $\frac{\beta(\Phi(a_X))/\Phi(a_X)}{\beta_X(a_X)/a_X} = \Phi'(a_X)\frac{a_X}{\Phi(a_X)} = 1 + c_1 a_X + (2 c_2 - c_1^2) a_X^2 + O(a_X^3)$; squaring and multiplying by $1 + k_1\Phi(a_X) + k_2\Phi(a_X)^2$ yields $k_1^X$ and $k_2^X$. Composing $R(0, \Phi(a_X))$ yields $r_2^X$ and $r_3^X$. Direct substitution confirms that all $c_1, c_2$ terms cancel identically in $I_1, I_2, I_3, J_3$. Part (4) is immediate from $\beta_0 = \frac{11}{3} C_A$ and $\beta_1 = \frac{34}{3} C_A^2$. $\square$

---

## 4. Theorem 4: First-Principles $D$-Dimensional $R_\xi$-Gauge One-Loop Renormalization, Taylor's Non-Renormalization Theorem, and Universal Simple-Group Ghost-Box Color Factorization

### Statement (Theorem 4)
In $D = 4 - 2\epsilon$ Euclidean dimensions with general $R_\xi$-gauge gluon propagator $D_{ab}(k) = \frac{\delta_{ab}}{k^2} - (1 - \xi)\frac{k_a k_b}{(k^2)^2}$ ($\xi = 0$ Landau gauge, $\xi = 1$ Feynman gauge), normalized to the master scalar bubble $M(1,1) = \int \frac{d^D k}{(2\pi)^D} \frac{1}{k^2 (k+p)^2} = \frac{1}{16\pi^2}\bigl(\frac{1}{\epsilon} + 2 - \ln(p^2/\bar{\mu}^2)\bigr) + O(\epsilon)$:

1. **(Exact $D$-dimensional gluon + ghost vacuum polarization and Slavnov–Taylor transversality).** For every dimension $D$ and every $\xi \in \mathbb{Q}$, the one-loop gluon + ghost self-energy is identically transverse ($p_\mu \Pi^{(1)}_{\mu\nu}(p; D, \xi) = 0$) and satisfies the exact rational identity
   $$\frac{\Pi^{(1)}_{\mu\nu}(p; D, \xi)}{C_A\,M(1,1)\,(p^2\delta_{\mu\nu} - p_\mu p_\nu)} = \frac{3D - 2}{2(D - 1)} + (1 - \xi)\frac{2D - 7}{2} - (1 - \xi)^2\frac{D - 4}{8},$$
   decomposing at $\xi = 1$ into gluon $\frac{6D-5}{4(D-1)}$ and ghost $\frac{1}{4(D-1)}$ (individually non-transverse with longitudinal parts $-\frac{1}{4}$ and $+\frac{1}{4}$ cancelling identically). At $D = 4 - 2\epsilon$, the $1/\epsilon$ pole and $\overline{\mathrm{MS}}$ finite part at $p^2 = \bar{\mu}^2$ are
   $$Z_3^{(1)}(\xi) = \left(\frac{13}{6} - \frac{\xi}{2}\right) C_A, \qquad \Pi_{\mathrm{fin}}^{(1)}(\xi) = \left(\frac{31}{9} - (1 - \xi) + \frac{1}{4}(1 - \xi)^2\right) C_A,$$
   giving Landau-gauge pole $\frac{13}{6} C_A = (\frac{25}{12} + \frac{1}{12}) C_A$ and exact finite part $\frac{97}{36} C_A$ (and Feynman-gauge pole $\frac{5}{3} C_A$ and finite part $\frac{31}{9} C_A$).
2. **(Exact $D$-dimensional ghost self-energy).** For every $D$ and $\xi$,
   $$\frac{\Sigma^{(1)}_{\mathrm{gh}}(p; D, \xi)}{C_A\,p^2\,M(1,1)} = \frac{1}{2} + (1 - \xi)\frac{D - 3}{4},$$
   giving $1/\epsilon$ pole $\tilde{Z}_3^{(1)}(\xi) = \frac{3 - \xi}{4} C_A$ and exact $\overline{\mathrm{MS}}$ finite part $\Sigma_{\mathrm{gh,fin}}^{(1)}(\xi) = 1\cdot C_A$ (strictly independent of $\xi$!).
3. **(Exact $D$-dimensional ghost-gluon vertex & Taylor's Non-Renormalization Theorem).** The two one-loop ghost-gluon vertex triangles have exact $D$-dimensional UV-pole coefficients $d_1 = \frac{\xi}{2D}$ and $d_2 = -\frac{(D-1)\xi}{2D}$, whose combined pole is
   $$\tilde{Z}_1^{(1)}(\xi) = -(d_1 - d_2)\,C_A = -\frac{\xi}{2} C_A \qquad (\text{independent of } D).$$
   In Landau gauge ($\xi = 0$), both $d_1 = 0$ and $d_2 = 0$ identically (**Taylor's Non-Renormalization Theorem**, $\tilde{Z}_1(\xi=0) = 1$).
4. **(Exact $\xi$-cancellation in $\beta_0$).** Across all $\xi \in \mathbb{Q}$,
   $$Z_g^{(1)} = \tilde{Z}_1^{(1)} - \tilde{Z}_3^{(1)} - \frac{1}{2} Z_3^{(1)} = \left[-\frac{\xi}{2} - \frac{3-\xi}{4} - \frac{1}{2}\left(\frac{13}{6} - \frac{\xi}{2}\right)\right] C_A = -\frac{11}{6} C_A \implies \beta_0 = \frac{11}{3} C_A.$$
5. **(Universal simple-group ghost-box antisymmetric color factorization; generalizing `#4998`).** For every compact simple Lie algebra $\mathfrak{g}$, the antisymmetric commutator projection of the four-leg ghost-box color trace satisfies
   $$\operatorname{Tr}_{\mathrm{adj}}\bigl([T^a, T^b][T^c, T^d]\bigr) = -C_A\,f^{abe} f^{cde},$$
   with **zero** quartic Casimir $d_A^{abcd}$ contamination (unlike the symmetric trace $\operatorname{Tr}_{\mathrm{adj}}(T^a T^b T^c T^d)$, whose ratio $R_{\mathrm{sym}}(H_1) = \operatorname{Tr}(\mathrm{ad}_{H_1}^4)/[\operatorname{Tr}(\mathrm{ad}_{H_1}^2)]^2$ is $\frac{1}{2}$ in $\mathfrak{su}(2)$ versus $\frac{1}{4}$ in $\mathfrak{su}(3)$). Thus `#4998`'s non-collinear antisymmetric ghost-box projection transfers universally from $\mathfrak{su}(2)$ to every compact simple gauge group $G$ with exact Casimir scaling $C_A/2$.

### Proof
Parts (1)–(3) follow by exact $D$-dimensional Feynman parameterization using the three-gluon vertex Ward identity $k_a V_{\mu a b}(p, k, -p-k) = (p^2\delta_{\mu b} - p_\mu p_b) - ((k+p)^2\delta_{\mu b} - (k+p)_\mu(k+p)_b)$ and $k_b D_{ab}(k) = \xi k_a/k^2$, with all tensor contractions evaluated index-by-index over $\mathbb{Q}$ in `verify_certificate.py` Suite 4 for $D \in \{4,5,6,7,8\}$. Part (4) is exact rational cancellation of $\xi$. Part (5) follows immediately from $[T^a, T^b] = i f^{abe} T^e$ and $\operatorname{Tr}_{\mathrm{adj}}(T^e T^f) = C_A\delta^{ef}$, and is verified explicitly on the exact integer adjoint matrices of $\mathfrak{sl}_2(\mathbb{Q})$ and $\mathfrak{sl}_3(\mathbb{Q})$ in Suite 4e and NC8. $\square$

---

## 5. Verification Summary and Open Scope

All four theorems and 8 genuine hypothesis-perturbation negative controls (NC1–NC8) are verified by `verify_certificate.py` using pure Python 3 stdlib `fractions.Fraction` arithmetic (zero `float`, zero `math.*`, refusing `python3 -O` with exit code `2`).

**What remains open for YM-D8:**
1. All-orders equivalence of the submitted Lean scale-forest subtraction operator (`YM/MS/ScaleForest/`) with BPHZ counterterm renormalization (beyond the propagator kernel and graph-by-graph unbounded integrand equivalence proved in Theorem 1).
2. Explicit evaluation of the scheme-$X$ finite constants $(c_1, c_2, k_1^X, r_2^X)$ directly from the Lean `MatchedRun` / `SchemeX` definitions in `OpenAI-YM-20261104` to plug into our parameter-free invariants $I_1, I_2, I_3, J_3$.
3. Diagonal contact-term renormalization and all-orders evanescent operator mixing.
