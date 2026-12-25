# PC-141 Block YM-E6: Clay Existence and Mass Gap for Every Compact Simple Lie Group — Structural Bridges, All-Group Identifiability, Vacuum-Uniqueness Bounds, Dimensional Transmutation, and Universal 4D Lattice Gap

**Block:** Physics Commons PC-141 · Track E · `YM-E6` (*Clay existence and mass gap for every compact simple group*)  
**Dependencies:** `YM-D15`, `YM-E5`, `YM-E11` (complementing our published `ym-d15`, `ym-e5`, `ym-e7`, `ym-e11`)  
**Prior Physics Commons context:** No prior `YM-E6` solution/partial-result issue exists; related roadmap/trial-suite challenges `#4207` and `#4217`, and `YM-E5`/`YM-E11` issue `#5218`.  
**Verification:** `python3 -I -B verify_certificate.py` — `ALL_CHECKS_PASSED` in `0.0223s` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*` calls, `-O` refused with exit code `2`, `8/8` negative controls).

---

## 0. Scope and Honesty Statement

`YM-E6` restates the Clay Millennium Prize Problem (*Quantum Yang–Mills Existence and Mass Gap*, Jaffe–Witten §4) for every compact simple Lie group $G$: construct a nontrivial pure 4D quantum Yang–Mills theory on $\mathbb{R}^4$ satisfying Gårding–Wightman or Osterwalder–Schrader (OS) axioms with local gauge-invariant curvature, covariant-derivative, and stress-tensor fields matching asymptotic freedom and conventional perturbative renormalization, and prove in that same vacuum reconstruction a unique vacuum, a nonzero complement, and a finite positive mass gap $0 < m_G = \inf \sigma(H_G|_{\Omega_G^\perp}) < \infty$.

**What this work proves unconditionally (over exact rationals):**
1. **Theorem 1** — Complete Lie-algebra identifiability from stress-tensor UV data $(\dim\mathfrak{g}, h^\vee(\mathfrak{g}))$ across all 9 compact simple Lie algebra families, together with exact global-form blindness of local perturbative correlators and the complete classification of global forms $G = \widetilde{G}/K$ and mutually local electric–magnetic line-operator lattices $(L_e, L_m) \subset Z \times \widehat{Z}$.
2. **Theorem 2** — Exact OS $\leftrightarrow$ Wightman vacuum-uniqueness and finite-gap certificates: sharp $k$-th order Gauss–Radau/Stieltjes upper bounds $W_k$ on the zero-energy vacuum-degeneracy atom $w_0$ (strictly sharper than $C_2$, exact on $(k+1)$-atom measures), constructive finite-gap upper certificates $m_G \le m_{\mathrm{eff}}(A; t, h) < \infty$, and an exact-rational gapless unique-vacuum counterexample separating $w_0 = 0$ from $m_G > 0$.
3. **Theorem 3** — Universal two-loop dimensional-transmutation collapse across all compact simple $\mathfrak{g}$ in 't Hooft normalization $\lambda = h^\vee g^2 / (16\pi^2)$, exact 3-loop scheme-transformation algebra ($b_0, b_1$ invariant, $b_2' = b_2 - c_1 b_1 + (c_2 - c_1^2) b_0$, $\Lambda'/\Lambda = \exp(3 c_1 / 22)$), exact-rational two-loop scale-ratio enclosures proving strictly slower running than 1-loop, and an explicit all-order perturbative blindness envelope certifying $\lim_{\lambda \to 0^+} \lambda^{-k} \Lambda_{\mathrm{2L}}(\lambda)/\mu = 0$ for every $k \ge 0$.
4. **Theorem 4** — Exact closed-form global minima $\mu_{\min}(\mathrm{adj})$ of the normalized adjoint character across all four infinite classical families ($A_{N-1}, B_n, C_n, D_n$) via multilinearity on $[-1, 1]^n$, an unconditional 4D lattice Dobrushin uniqueness and positive lattice mass-gap theorem on $\mathbb{T}_L^4$ ($L \ge 3$) for **every** compact simple Lie group $G$ (universally for $\beta \le 1/19$ and up to $2\times$ wider for adjoint actions), and the unified conditional Clay dependency ledger linking `YM-D15`, `YM-E5`, `YM-E7`, and `YM-E11` to `YM-E6`.

**What remains open:** An unconditional nonperturbative continuum construction of 4D pure Yang–Mills theory for any compact simple $G$, verification of the Jaffe–Witten §4 field/OPE axioms on that continuum reconstruction, and an unconditional uniform weak-coupling (continuum) mass gap $m_G > 0$. `YM-E6` remains **open** (Millennium-level).

---

## 1. Theorem 1: Universal Lie-Algebra Identifiability from Stress-Tensor UV Data & Global-Form Classification

### Statement

Let $\mathfrak{g}$ range over all compact simple Lie algebras up to isomorphism, classified by the Cartan–Killing list:
$$A_n\ (n\ge 1), \quad B_n\ (n\ge 2), \quad C_n\ (n\ge 3), \quad D_n\ (n\ge 4), \quad G_2, \quad F_4, \quad E_6, \quad E_7, \quad E_8.$$
Denote by $d_{\mathfrak{g}} = \dim\mathfrak{g}$ its dimension and by $h^\vee(\mathfrak{g}) \in \mathbb{Z}_{\ge 2}$ its dual Coxeter number.

1. **(Strict Injectivity of Stress-Tensor UV Data)** The map $\mathfrak{g} \mapsto (h^\vee(\mathfrak{g}), d_{\mathfrak{g}})$ — directly determined by the stress-tensor two-point UV central charge $c_T(\mathfrak{g}) \propto d_{\mathfrak{g}}$ and the one-loop asymptotic-freedom coefficient $\beta_0(\mathfrak{g}) = \frac{11}{3} h^\vee(\mathfrak{g})$ — is **strictly injective** across all compact simple Lie algebras. Specifically, for every integer $h \ge 4$, the dimensions of all simple Lie algebras with $h^\vee(\mathfrak{g}) = h$ satisfy the strict quadratic ordering:
   $$d_{\mathrm{exc}}(h) < d_{B/D}(h) < d_{A}(h) < d_{C}(h),$$
   where $d_{B/D}(h) = \frac{(h+1)(h+2)}{2}$ (realized by $B_{(h+1)/2}$ for odd $h \ge 5$ and $D_{h/2+1}$ for even $h \ge 6$), $d_A(h) = h^2 - 1$ (realized by $A_{h-1}$), and $d_C(h) = (h-1)(2h-1)$ (realized by $C_{h-1}$), with exact polynomial gaps:
   $$d_A(h) - d_{B/D}(h) = \frac{(h-4)(h+1)}{2} > 0 \quad (h \ge 5), \qquad d_C(h) - d_A(h) = (h-1)(h-2) > 0 \quad (h \ge 3).$$
   For the five exceptional algebras:
   - $h=4$: $d(G_2) = 14 < d(A_3) = 15 < d(C_3) = 21$;
   - $h=9$: $d(F_4) = 52 < d(B_5) = 55 < d(A_8) = 80 < d(C_8) = 136$;
   - $h=12$: $d(E_6) = 78 < d(D_7) = 91 < d(A_{11}) = 143 < d(C_{11}) = 253$;
   - $h=18$: $d(E_7) = 133 < d(D_{10}) = 190 < d(A_{17}) = 323 < d(C_{17}) = 595$;
   - $h=30$: $d(E_8) = 248 < d(D_{16}) = 496 < d(A_{29}) = 899 < d(C_{29}) = 1711$.
   At $h=2$, only $A_1$ ($d=3$) exists; at $h=3$, only $A_2$ ($d=8$) and $B_2 \cong C_2$ ($d=10$) exist.
2. **(Failure of Single-Invariant Identification)** Neither $d_{\mathfrak{g}}$ nor $h^\vee(\mathfrak{g})$ alone identifies $\mathfrak{g}$: $d(B_n) = d(C_n) = n(2n+1)$ for all $n \ge 3$, $d(E_6) = d(B_6) = d(C_6) = 78$ (triple collision), and $d(A_{10}) = d(D_8) = 120$.
3. **(Global-Form Blindness & Line-Operator Lattice Classification)** Every compact connected simple Lie group is of the form $G = \widetilde{G}/K$ with $\widetilde{G}$ simply connected and $K \le Z(\widetilde{G})$. All local perturbative correlators and OPE coefficients on $\mathbb{R}^4$ depend solely on $\mathfrak{g}$ and are completely blind to $K$. Up to Lie-group isomorphism, the number of global forms is:
   - $1$ for $G_2, F_4, E_8$ ($|Z|=1$);
   - $2$ for $B_n, C_n, E_7$ ($Z \cong \mathbb{Z}_2$) and $E_6$ ($Z \cong \mathbb{Z}_3$);
   - $\tau(N) = |\{d : d \mid N\}|$ for $A_{N-1}$ ($Z \cong \mathbb{Z}_N$);
   - $3$ for $D_{2k+1}$ ($k \ge 2$, $Z \cong \mathbb{Z}_4$: $\mathrm{Spin}(4k+2), SO(4k+2), PSO(4k+2)$);
   - $4$ for $D_{2k}$ ($k \ge 3$, $Z \cong \mathbb{Z}_2 \times \mathbb{Z}_2$: 5 central subgroups collapse to 4 classes via outer $\mathbb{Z}_2$ swapping $\mathrm{Ss}^+(4k) \cong \mathrm{Ss}^-(4k)$);
   - $3$ for $D_4$ (triality $S_3$ acts transitively on the three order-2 subgroups of $\mathbb{Z}_2 \times \mathbb{Z}_2$).
   For $Z = \mathbb{Z}_N$ ($A_{N-1}$), global forms together with discrete $\theta$-angles are distinguished by the $\sigma_1(N) = \sum_{d \mid N} d$ maximal mutually local Lagrangian line-operator lattices $L_{d,k} = \{(ad + bk, bN/d) \bmod N\} \subset \mathbb{Z}_N \times \mathbb{Z}_N$ of order $N$ satisfying the Dirac pairing $e_1 m_2 - e_2 m_1 \equiv 0 \pmod N$.

### Proof

For the classical families, substituting $n$ in terms of $h = h^\vee$:
- $A_{h-1}$: $d = (h-1)(h+1) = h^2 - 1$;
- $B_{(h+1)/2}$ (odd $h \ge 5$): $n = (h+1)/2 \ge 3$, $d = n(2n+1) = \frac{(h+1)(h+2)}{2}$;
- $D_{h/2+1}$ (even $h \ge 6$): $n = h/2 + 1 \ge 4$, $d = n(2n-1) = \frac{(h+2)(h+1)}{2}$;
- $C_{h-1}$ ($h \ge 4$): $n = h-1 \ge 3$, $d = n(2n+1) = (h-1)(2h-1) = 2h^2 - 3h + 1$.

Notice $B$ (odd $h \ge 5$) and $D$ (even $h \ge 6$) never share the same $h$ and follow the identical formula $d_{B/D}(h) = (h+1)(h+2)/2$. Subtracting directly:
$$d_A(h) - d_{B/D}(h) = (h^2 - 1) - \frac{h^2 + 3h + 2}{2} = \frac{h^2 - 3h - 4}{2} = \frac{(h-4)(h+1)}{2} > 0 \quad (\forall h \ge 5),$$
$$d_C(h) - d_A(h) = (2h^2 - 3h + 1) - (h^2 - 1) = h^2 - 3h + 2 = (h-1)(h-2) > 0 \quad (\forall h \ge 3).$$
Checking the five exceptional values $h \in \{4, 9, 12, 18, 30\}$ and $h \in \{2, 3\}$ completes Part 1. Parts 2–3 follow by direct evaluation and standard classification of outer automorphisms of Dynkin diagrams together with the symplectic Dirac pairing on $\mathbb{Z}_N \times \mathbb{Z}_N$: for each divisor $d \mid N$ and $0 \le k < d$, every pair $(a_1 d + b_1 k, b_1 N/d)$ and $(a_2 d + b_2 k, b_2 N/d)$ has pairing $(a_1 b_2 - a_2 b_1) N + (b_1 b_2 - b_2 b_1) k N/d \equiv 0 \pmod N$, and the $N$ pairs $(a, b) \in \mathbb{Z}_{N/d} \times \mathbb{Z}_d$ are distinct modulo $N$. $\square$

---

## 2. Theorem 2: Exact OS $\leftrightarrow$ Wightman Vacuum-Uniqueness & Finite-Gap Bridge

### Statement

Let $(\mathcal{H}, \Omega, H \ge 0)$ be the Osterwalder–Schrader Hilbert-space reconstruction of a reflection-positive, time-translation-invariant Euclidean QFT on $\mathbb{R}^4$ with $H\Omega = 0$. For any local Euclidean observable $A$ supported in $\{x_0 > 0\}$ with reconstructed vector $\psi_A \in \mathcal{H}$ and connected two-point function
$$C_A(t) := \langle \psi_A, e^{-t H}\psi_A\rangle - |\langle \Omega, \psi_A\rangle|^2 = \int_{[0,\infty)} e^{-tE}\,d\mu_A(E), \qquad t > 0,$$
fix $t_0 > 0$, step $h > 0$, and set $C_m := C_A(t_0 + mh)$ ($m = 0, 1, 2, \dots$) and $w_0 := \mu_A(\{0\}) = \|P_{\ker(H|_{\Omega^\perp})}\psi_A\|^2$ (the vacuum-degeneracy weight in sector $A$).

1. **(Sharp $k$-th Order Gauss–Radau/Stieltjes Vacuum-Degeneracy Upper Bound)** For every integer $k \ge 1$ such that the $k \times k$ shifted second-difference Gram matrix $(M_k)_{ij} := C_{i+j} - 2 C_{i+j+1} + C_{i+j+2}$ ($0 \le i,j \le k-1$) is nonsingular, define $\mathbf{d}_k := (C_i - C_{i+1})_{i=0}^{k-1}$ and
   $$W_k := C_0 - \mathbf{d}_k^T M_k^{-1} \mathbf{d}_k.$$
   Then:
   - $W_1 = \dfrac{C_0 C_2 - C_1^2}{C_0 - 2C_1 + C_2}$ strictly improves upon the naive upper bound $C_2$ by the exact positive amount $C_2 - W_1 = \dfrac{(C_1 - C_2)^2}{C_0 - 2C_1 + C_2} > 0$ (whenever $C_1 > C_2$);
   - The sequence is monotonically non-increasing and upper-bounds $w_0$:
     $$C_2 > W_1 \ge W_2 \ge \cdots \ge W_k \ge w_0 \ge 0;$$
   - Equality $W_k = w_0$ holds if and only if $\mu_A$ is supported on at most $k$ points in $(0, \infty)$ (plus the possible atom at $0$).
2. **(Constructive Finite-Gap Upper Certificate)** By Cauchy–Schwarz, $C_m C_{m+2} \ge C_{m+1}^2$, so the effective mass $m_{\mathrm{eff}}(A; t, h) := -\frac{1}{h}\ln\frac{C_A(t+h)}{C_A(t)}$ is non-increasing in $t$ and converges to $E_{\min}(A) = \inf\operatorname{supp}(\mu_A) \ge m_G$. In particular, any single observable $A$ with $0 < C_A(t+h) < C_A(t)$ certifies both $\Omega^\perp \ne \{0\}$ and $m_G \le m_{\mathrm{eff}}(A; t, h) < \infty$.
3. **(Exact Separation of Vacuum Uniqueness from Mass Gap)** The continuous positive measure $d\mu(E) = E e^{-E}\,dE$ on $[0, \infty)$ has exact rational moments $C_n = \frac{1}{(n+1)^2}$ ($t_0 = 1, h = 1$), unique vacuum ($w_0 = 0$, with $C_2 = \frac{1}{9} > W_1 = \frac{7}{88} > \cdots > W_5 < \frac{1}{400}$), yet zero mass gap ($m_G = 0$, $m_{\mathrm{eff}}(t, 1) = 2\ln\frac{t+2}{t+1} < \frac{2}{t+1} \to 0$).

### Proof

Change variable to $x = e^{-hE} \in (0, 1]$ and define the positive Borel measure $d\nu(x) = e^{-t_0 E}\,d\mu_A(E)$ on $(0, 1]$, decomposing $\nu = w_0 \delta_1 + \tilde\nu$ where $\tilde\nu(\{1\}) = 0$ and $\int_{(0,1)} d\tilde\nu = C_0 - w_0$. For any polynomial $p(x) = \sum_{j=0}^{k-1} a_j x^j \in \mathbb{R}_{\le k-1}[x]$, since $1 - x$ vanishes at $x = 1$:
$$\int_{(0,1)} (1 - x) x^j\,d\tilde\nu(x) = \int_{(0,1]} (1 - x) x^j\,d\nu(x) = C_j - C_{j+1} = (\mathbf{d}_k)_j,$$
$$\int_{(0,1)} (1 - x)^2 x^{i+j}\,d\tilde\nu(x) = \int_{(0,1]} (1 - x)^2 x^{i+j}\,d\nu(x) = C_{i+j} - 2 C_{i+j+1} + C_{i+j+2} = (M_k)_{ij}.$$
Therefore,
$$0 \le \int_{(0,1)} \bigl(1 - (1 - x)p(x)\bigr)^2\,d\tilde\nu(x) = (C_0 - w_0) - 2\mathbf{a}^T \mathbf{d}_k + \mathbf{a}^T M_k \mathbf{a}.$$
Minimizing the positive-definite quadratic form at $\mathbf{a}^* = M_k^{-1}\mathbf{d}_k$ gives $w_0 \le C_0 - \mathbf{d}_k^T M_k^{-1}\mathbf{d}_k = W_k$, with equality iff $1 - (1-x)p^*(x) = 0$ on $\operatorname{supp}(\tilde\nu)$, i.e. $|\operatorname{supp}(\tilde\nu)| \le k$. Monotonicity $W_{k+1} \le W_k$ follows immediately from $\mathbb{R}_{\le k-1}[x] \subset \mathbb{R}_{\le k}[x]$. For $k = 1$,
$$W_1 = C_0 - \frac{(C_0 - C_1)^2}{C_0 - 2C_1 + C_2} = \frac{C_0 C_2 - C_1^2}{C_0 - 2C_1 + C_2}, \qquad C_2 - W_1 = \frac{(C_1 - C_2)^2}{C_0 - 2C_1 + C_2} > 0.$$
Parts 2 and 3 follow from Cauchy–Schwarz on $d\nu(x)$ and direct integration $\int_0^\infty e^{-(n+1)E} E\,dE = (n+1)^{-2}$. $\square$

---

## 3. Theorem 3: Universal Two-Loop Dimensional Transmutation, Scheme-Invariance Algebra, and All-Order Perturbative Blindness

### Statement

For every compact simple Lie algebra $\mathfrak{g}$, define the 't Hooft-normalized coupling $\lambda := \frac{h^\vee(\mathfrak{g}) g^2}{16\pi^2} > 0$. Then the pure Yang–Mills renormalization-group equation collapses to the **universal, $\mathfrak{g}$-independent** flow
$$\mu\frac{d\lambda}{d\mu} = -2 b_0 \lambda^2 - 2 b_1 \lambda^3 - 2 b_2 \lambda^4 + O(\lambda^5), \qquad b_0 = \frac{11}{3}, \quad b_1 = \frac{34}{3}, \quad \frac{b_1}{b_0^2} = \frac{102}{121}.$$

1. **(Exact 3-Loop Scheme-Transformation Algebra)** Under any smooth perturbative scheme change $\lambda' = \lambda + c_1 \lambda^2 + c_2 \lambda^3 + O(\lambda^4)$ ($c_1, c_2 \in \mathbb{Q}$):
   - $b_0' = b_0$ and $b_1' = b_1$ are exact scheme invariants;
   - $b_2' = b_2 - c_1 b_1 + (c_2 - c_1^2) b_0$ is completely scheme-dependent and vanishes in the 't Hooft scheme $c_2 = c_1^2 + (c_1 b_1 - b_2)/b_0$;
   - The RG-invariant scale $\Lambda$ transforms purely by the 1-loop coefficient $c_1$ (independent of $c_2, c_3, \dots$ and of $\mathfrak{g}$):
     $$\frac{\Lambda'}{\Lambda} = \exp\!\left(\frac{c_1}{2 b_0}\right) = \exp\!\left(\frac{3 c_1}{22}\right).$$
2. **(Exact Rational Two-Loop Scale-Ratio Enclosures)** For any two couplings $0 < \lambda_2 < \lambda_1$, the exact two-loop RG scale ratio satisfies
   $$\ln\frac{\mu(\lambda_2)}{\mu(\lambda_1)} = \frac{3}{22}\left(\frac{1}{\lambda_2} - \frac{1}{\lambda_1}\right) - \frac{51}{121}\ln u, \qquad u := \frac{\lambda_1}{\lambda_2}\cdot\frac{11 + 34\lambda_2}{11 + 34\lambda_1} > 1.$$
   In particular, two-loop running is strictly slower than one-loop running for all $0 < \lambda_2 < \lambda_1$, and setting $z = \frac{u-1}{u+1} \in (0,1)$ yields exact rational enclosures for any truncation order $M \ge 1$:
   $$\frac{3}{22}\left(\frac{1}{\lambda_2} - \frac{1}{\lambda_1}\right) - \frac{51}{121}\left(2\sum_{m=0}^{M-1}\frac{z^{2m+1}}{2m+1} + \frac{2 z^{2M+1}}{(2M+1)(1-z^2)}\right) < \ln\frac{\mu(\lambda_2)}{\mu(\lambda_1)} < \frac{3}{22}\left(\frac{1}{\lambda_2} - \frac{1}{\lambda_1}\right) - \frac{51}{121}\left(2\sum_{m=0}^{M-1}\frac{z^{2m+1}}{2m+1}\right).$$
3. **(All-Order Perturbative Blindness to $m_G$)** The two-loop dimensional-transmutation scale $f(\lambda) := \Lambda_{\mathrm{2L}}(\lambda)/\mu = \left(\frac{3}{11\lambda} + \frac{102}{121}\right)^{51/121} e^{-3/(22\lambda)}$ satisfies, for every integer $k \ge 0$ and every $\lambda > 0$, the exact rational envelope
   $$0 < \frac{f(\lambda)}{\lambda^k} < \frac{(k+2)!}{(3/22)^{k+2}}\left(\lambda + \frac{3}{11}\right)\lambda \xrightarrow{\lambda \to 0^+} 0.$$
   Hence every perturbative derivative $f^{(k)}(0^+) = 0$ vanishes identically, certifying why no finite-order perturbative expansion can produce a positive lower bound on $m_G / \mu$.

### Proof

Inverting $\lambda' = \lambda + c_1 \lambda^2 + c_2 \lambda^3 + O(\lambda^4)$ gives $\lambda = \lambda' - c_1 (\lambda')^2 + (2 c_1^2 - c_2)(\lambda')^3 + O((\lambda')^4)$. Expanding $\beta'(\lambda') = (1 + 2 c_1 \lambda + 3 c_2 \lambda^2)\beta(\lambda)$ in powers of $\lambda'$ yields $b_0' = b_0$, $b_1' = b_1$, and
$$b_2' = b_0(5 c_1^2 - 2 c_2 - 6 c_1^2 + 3 c_2) + b_1(-3 c_1 + 2 c_1) + b_2 = b_2 - c_1 b_1 + (c_2 - c_1^2) b_0.$$
For $\Lambda$, $-\frac{1}{2 b_0 \lambda'} + \frac{1}{2 b_0 \lambda} = \frac{\lambda' - \lambda}{2 b_0 \lambda \lambda'} = \frac{c_1}{2 b_0} + O(\lambda) \to \frac{3 c_1}{22}$. For Part 2, partial fractions on $\frac{d\lambda}{2\lambda^2(b_0 + b_1\lambda)}$ gives the exact integral; $x \mapsto \frac{x}{11+34x}$ is strictly increasing on $(0,\infty)$, so $u > 1$, and $\ln u = 2\sum_{m=0}^\infty \frac{z^{2m+1}}{2m+1}$ has strictly positive terms bounded above by the geometric tail $\frac{2 z^{2M+1}}{(2M+1)(1-z^2)}$. For Part 3, since $0 < \frac{51}{121} < 1$, we have $y^{51/121} < 1 + \frac{3}{11\lambda}$ for all $\lambda > 0$ (where $y = \frac{3}{11\lambda} + \frac{102}{121}$), and $e^{3/(22\lambda)} > \frac{(3/(22\lambda))^{k+2}}{(k+2)!}$ gives the exact rational envelope. $\square$

---

## 4. Theorem 4: Exact Adjoint Character Minima, Universal All-Group 4D Lattice Dobrushin Mass Gap, and Unified Clay Architecture

### Statement

Consider 4D lattice Yang–Mills theory on the finite 4-torus $\mathbb{T}_L^4$ ($L \ge 3$) with compact connected simple gauge group $G$ and Wilson plaquette action $S_W(U) = \beta \sum_p \frac{1}{d_R}\operatorname{Re}\chi_R(U_p)$ in a finite-dimensional representation $R$ with normalized character minimum $\mu_{\min}(R) := \inf_{g \in G} \frac{1}{d_R}\operatorname{Re}\chi_R(g) \in [-1, 0)$.

1. **(Exact Adjoint Character Minima Across All Classical Simple Families)** For the adjoint representation $R = \mathrm{adj}$ (faithful on the adjoint group $G_{\mathrm{ad}} = \widetilde{G}/Z(\widetilde{G})$):
   - $A_{N-1}$ ($PSU(N)$, $N \ge 2$): $\min_{g} \chi_{\mathrm{adj}}(g) = -1$, so $\mu_{\min}(\mathrm{adj}) = -\dfrac{1}{N^2 - 1}$;
   - $B_n$ ($SO(2n+1)$, $n \ge 2$): $\min_{g} \chi_{\mathrm{adj}}(g) = -n$, so $\mu_{\min}(\mathrm{adj}) = -\dfrac{1}{2n+1}$;
   - $C_n$ ($PSp(n)$, $n \ge 2$): $\min_{g} \chi_{\mathrm{adj}}(g) = -n$, so $\mu_{\min}(\mathrm{adj}) = -\dfrac{1}{2n+1}$;
   - $D_n$ ($PSO(2n)$, $n \ge 3$): $\min_{g} \chi_{\mathrm{adj}}(g) = \begin{cases} -n & (n\text{ even}), \\ 2-n & (n\text{ odd}), \end{cases}$ so $\mu_{\min}(\mathrm{adj}) = \begin{cases} -\dfrac{1}{2n-1} & (n\text{ even}), \\ -\dfrac{n-2}{n(2n-1)} & (n\text{ odd}). \end{cases}$
   (In particular, $B_2 \cong C_2$ both give $-1/5$ and $D_3 \cong A_3$ both give $-1/15$, and $\mu_{\min}(\mathrm{adj}) \to 0^-$ as rank $\to \infty$ in all four families.)
2. **(Sharp Dobrushin TV Bound & Universal All-Group 4D Lattice Mass Gap)** On $\mathbb{T}_L^4$ ($L \ge 3$), each link $e$ belongs to $6$ plaquettes and shares at most one plaquette with each of its $18$ neighboring links $e'$. Changing one neighbor $U_{e'} \to U'_{e'}$ alters the single-link conditional Hamiltonian by an oscillation $D \le 2\beta(1 - \mu_{\min}(R))$. By the sharp total-variation bound $d_{\mathrm{TV}}(\nu_1, \nu_2) \le \tanh(D/4) \le D/4$ (attained on extremal 2-point measures), the Dobrushin interdependence coefficient satisfies
   $$\alpha_{G,R}(\beta) \le 18\tanh\!\left(\frac{1 - \mu_{\min}(R)}{2}\beta\right) \le 9\bigl(1 - \mu_{\min}(R)\bigr)\beta.$$
   Consequently, for **every** compact simple Lie group $G$ and **every** representation $R$, whenever
   $$\beta < \beta_*(G, R) := \frac{1}{9(1 - \mu_{\min}(R))}$$
   (which universally contains $\beta \le \frac{1}{19}$ for all $(G, R)$, and is up to **$2\times$ wider** for adjoint actions: $\beta_* = \frac{1}{12}$ for $SO(3)$, $\frac{8}{81}$ for $PSU(3)$, $\frac{5}{48}$ for $PSU(4)$, approaching $\frac{1}{9}$ as rank $\to \infty$), there is a unique infinite-volume Gibbs measure on $\mathbb{Z}^4$, unique vacuum, and an explicit positive lattice transfer-matrix mass gap
   $$m_{\mathrm{lat}}(G, R, \beta) \ge -\ln\bigl(9(1 - \mu_{\min}(R))\beta\bigr) > 0.$$
3. **(Unified Conditional Clay Architecture for `YM-E6`)** Combining our verified PC-141 blocks, a complete Wilson-route proof of `YM-E6` for any compact connected simple Lie group $G = \widetilde{G}/K$ decomposes cleanly into four exact interfaces:
   - *(i) Continuum OS reconstruction & field identification (`YM-D15` + Theorem 1):* Construct the continuum OS measure on $\mathbb{R}^4$ and verify the Jaffe–Witten §4 stress/OPE axioms; by Theorem 1, $(c_T, \beta_0)$ uniquely pins down $\mathfrak{g}$, while Theorem 3 fixes the universal two-loop $\Lambda$-scale.
   - *(ii) Simply connected physical spectral gap (`YM-E5` for $SU(2)$, `YM-E7` for remaining $\widetilde{G}$):* Establish the uniform physical-scale spectral gap $m_{\widetilde{G}} > 0$ on the simply connected cover $\widetilde{G}$.
   - *(iii) Center-quotient transfer (`YM-E11` + Theorem 1(3)):* Transfer the mass gap and discrete $\theta$-sector reflection positivity from $\widetilde{G}$ to every quotient $G = \widetilde{G}/K$ ($K \le Z(\widetilde{G})$), classified by the maximal mutually local line-operator lattices $(L_e, L_m)$.
   - *(iv) Vacuum uniqueness & finite-gap verification (Theorem 2):* Certify $w_0 = 0$ via $W_k \to 0$ and $m_G < \infty$ via $m_{\mathrm{eff}}(A; t, h)$.

### Proof

**Part 1:** For $g \in T$ in a maximal torus with eigen-angles $\pm\theta_j$ ($c_j = \cos\theta_j \in [-1, 1]$):
- $A_{N-1}$: $\chi_{\mathrm{adj}}(g) = |\operatorname{Tr}(g)|^2 - 1 \ge -1$, attained at $\operatorname{Tr}(g) = 0$.
- $C_n$: $\mathrm{adj} = \mathrm{Sym}^2(\mathbb{C}^{2n})$, so $\chi_{\mathrm{adj}}(g) = \frac{1}{2}((\operatorname{Tr}g)^2 + \operatorname{Tr}(g^2)) = 2(\sum c_j)^2 + 2\sum c_j^2 - n \ge -n$, attained at $c_1 = \dots = c_n = 0$.
- $D_n$: $\mathrm{adj} = \Lambda^2(\mathbb{C}^{2n})$, so $\chi_{\mathrm{adj}}(g) = \frac{1}{2}((\operatorname{Tr}g)^2 - \operatorname{Tr}(g^2)) = n + 4\sum_{1 \le i < j \le n} c_i c_j$, which is **affine (multilinear) in each $c_j$ separately**. Hence its global minimum on $[-1, 1]^n$ is attained at a vertex $c \in \{-1, +1\}^n$ with $S = \sum c_j = 2p - n$, where $\chi_{\mathrm{adj}} = 2 S^2 - n$, yielding $-n$ ($n$ even, $S=0$) and $2-n$ ($n$ odd, $|S|=1$).
- $B_n$: $\mathrm{adj} = \Lambda^2(\mathbb{C}^{2n+1})$, so $\chi_{\mathrm{adj}}(g) = n + 2\sum c_j + 4\sum_{i<j} c_i c_j$, also **multilinear in each $c_j$**. At vertices $c \in \{-1, +1\}^n$ with $S = 2p - n$, $\chi_{\mathrm{adj}} = 2 S(S+1) - n \ge -n$, attained at $S = 0$ ($n$ even) and $S = -1$ ($n$ odd).

**Part 2:** For any probability measure $\nu_2$ and $d\nu_1 = \frac{Y}{\mathbb{E}_{\nu_2}[Y]} d\nu_2$ with $Y \in [a, b]$, $R = b/a = e^D$, convexity of $y \mapsto (y - \mu)_+$ implies that $d_{\mathrm{TV}}(\nu_1, \nu_2) = \frac{\mathbb{E}[(Y-\mu)_+]}{\mu}$ is maximized on a 2-point distribution on $\{a, b\}$ with weight $p$ on $b$, where $F(p) = \frac{p(1-p)(R-1)}{pR + 1 - p}$ attains its global maximum $\frac{\sqrt{R}-1}{\sqrt{R}+1} = \tanh(D/4)$ at $p = \frac{1}{\sqrt{R}+1}$. On $\mathbb{T}_L^4$ ($L \ge 3$), two distinct links share at most one plaquette (for $L=2$ opposite links share two plaquettes, see NC-8), giving $D \le 2\beta(1 - \mu_{\min}(R))$ and $\alpha_{G,R}(\beta) \le 18\tanh(\frac{1-\mu_{\min}}{2}\beta) \le 9(1 - \mu_{\min})\beta$. Every step in the link-plaquette graph shifts the time coordinate $x_0$ by at most $1$, so spatial-slice observables separated by Euclidean time $t$ have graph distance $\ge t$, yielding $|\mathrm{Cov}(F, G)| \le C_{F,G} \frac{\alpha^t}{1 - \alpha}$ by Dobrushin's covariance inequality; combined with Osterwalder–Seiler reflection positivity, this certifies $m_{\mathrm{lat}}(G, R, \beta) \ge -\ln\alpha_{G,R}(\beta) > 0$. $\square$

---

## 5. Hypothesis-Perturbation Negative Controls (8/8 Verified)

1. **NC-1 (Drop $h^\vee$):** Triple dimension collision $d(B_6) = d(C_6) = d(E_6) = 78$ and cross-family collision $d(A_{10}) = d(D_8) = 120$, both cleanly separated by $h^\vee$.
2. **NC-2 (Local perturbative blindness to $K$):** $SU(4)$, $SO(6) = SU(4)/\mathbb{Z}_2$, and $PSU(4) = SU(4)/\mathbb{Z}_4$ share identical $(\dim, h^\vee, \beta_0, \beta_1) = (15, 4, 44/3, 544/3)$ yet have distinct electric line-operator orders $|L_e| \in \{4, 2, 1\}$.
3. **NC-3 (Drop OS positivity):** The signed ghost measure $\frac{1}{2}\delta_1 - \frac{1}{2}\delta_{1/2} + \delta_{1/4}$ satisfies $C_0 > C_1 > C_2 > 0$ and $C_0 - 2C_1 + C_2 = \frac{7}{16} > 0$, yet violates Theorem 2: $W_1 = \frac{3}{7} < \frac{1}{2} = w_0$.
4. **NC-4 (Unique vacuum $\not\Rightarrow$ mass gap):** $d\mu(E) = E e^{-E}\,dE$ has $w_0 = 0$ yet $m_{\mathrm{eff}}(t, 1) < \frac{2}{t+1} \to 0$ (verified at $t = 10, 100, 1000$).
5. **NC-5 (Break asymptotic freedom):** Adding $n_w = 12N$ fundamental Weyl fermions to $SU(N)$ flips $b_0 = -N/3 < 0$, destroying dimensional transmutation.
6. **NC-6 (Scheme dependence of $b_2$):** Setting $c_1 = 0, c_2 = 1$ shifts $b_2' = b_2 + b_0 \ne b_2$ while leaving $b_0, b_1$, and $\Lambda$ invariant.
7. **NC-7 (Violate Dobrushin threshold):** At $\beta = \frac{1}{15}$, $SU(2)$ fundamental fails ($\alpha = 6/5 > 1$) while $PSU(3)$ adjoint passes ($\alpha = 27/40 < 1$); at $\beta = \frac{1}{8}$, $PSU(3)$ adjoint also fails ($\alpha = 81/64 > 1$).
8. **NC-8 (Drop $L \ge 3$):** On $\mathbb{T}_2^4$, parallel links share $2$ plaquettes instead of $1$, doubling $D$ and invalidating the $L \ge 3$ bound.
