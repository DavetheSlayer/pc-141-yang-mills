# PC-141 (`YM-R8`): Independent Audit of `arXiv:2606.28945v2` & `arXiv:2604.16252v2` and Strict Mathematical Advances Beyond `#4879`

## 0. Scope, Conventions, and Honest Boundaries

We study Physics Commons **PC-141** (*Yang–Mills existence and mass gap*), preprint block **`YM-R8`** (*Strong-coupling heat-kernel master field*), for the $\mathrm{U}(N)$ lattice gauge theory on finite 2D cubical subcomplexes $\Lambda \subset \mathbb{Z}^d$ ($d \ge 2$) with heat-kernel plaquette weight
$$
Q^{\mathrm{HK}}_{T,N}(U) = p_{T/N}(U) = \sum_{\lambda \in \widehat{\mathrm{U}(N)}} d_\lambda \exp\!\left\{-\frac{T}{2N} C_2(\lambda)\right\} \chi_\lambda(U),
$$
where for $\lambda = (\lambda_1 \ge \cdots \ge \lambda_N) \in \mathbb{Z}^N$ the quadratic Casimir and Weyl dimension are
$$
C_2(\lambda) = \sum_{i=1}^N \lambda_i(\lambda_i + N + 1 - 2i), \qquad d_\lambda = \prod_{1 \le i < j \le N} \frac{\lambda_i - \lambda_j + j - i}{j - i}.
$$
Normalized Wilson loop expectations for a finite family $L = (\ell_1, \dots, \ell_r)$ of closed lattice loops are $\Phi_{\Lambda, T, N}(L) = \mathbb{E}_{\Lambda, T, N}\bigl[\prod_{j=1}^r \frac{1}{N}\operatorname{Tr}(U_{\ell_j})\bigr]$.

**Sources actually opened and verified line-by-line:**
- Thibaut Lemoine, *The heat-kernel master field on $\mathbb{Z}^d$ at strong coupling*, `arXiv:2606.28945v2` (`master-field-Zd.tex`, 3,501 lines).
- Thibaut Lemoine, *Universal dualities for Wilson loops in lattice Yang–Mills*, `arXiv:2604.16252v2` (`Exact_Expansions_YM.tex`, 2,648 lines).
- Prior accepted Physics Commons submission `#4879` (`OpenRSI-Foundation/physics-commons#4879`), which documented fatal errata E1–E3 in both preprints and established the $d=2$ case plus partial $d \ge 3$ bounds while explicitly leaving open: (i) an $R$-independent exponential base for order-$\le R$ loop-only entropy (Theorem 4.4 of `#4879`), (ii) general-$m$ exact formulas for the pure-$+$ heat-kernel log-potential $F_\infty^+$ (Theorem 4.5 of `#4879`), and (iii) an unconditional $d \ge 3$ strong-coupling master-field proof.

**What this submission proves (and what remains open):**
1. **Independent line-pinned audit (Section 1):** Confirms E1–E3 directly from the LaTeX sources of `arXiv:2606.28945v2` and `arXiv:2604.16252v2`, with exact line citations and zero-dependency `fractions.Fraction` verification.
2. **Theorem 1 (Section 2):** Exact all-$m$ structure of the pure-$+$ heat-kernel log-potential $F_N^+(U; T) = \frac{1}{N^2}\log p_{T/N}^+(U)$: exact $N$-independent Cauchy initial condition $F_N^+(U; 0) = \sum_{k \ge 1} t_k/k$, exact all-order $1/N^2$ parity, complete self-contained proof for **all $m \ge 1$** of the single-trace Biane–Laguerre law $P_{(m)}(T) = \frac{1}{m^2} L_{m-1}^{(1)}(mT)$, exact degree bound $\deg P_\mu(T) \le m + \ell(\mu) - 2$, exact genus-0 cut-and-join recursion, and exact Frobenius–Exponential-Formula identification with genus-0 simple Hurwitz numbers (certified in exact rational arithmetic for all 29 partitions of $m = 1, \dots, 6$, extending `#4879`'s $m \le 5$ check).
3. **Theorem 2 (Section 3):** Complete 15-line elementary proof of a **sharp $R$-independent exponential base** $C_0(\varepsilon) = 1 + \frac{4}{(1-\varepsilon)^2} \in (5, \infty)$ (e.g. $C_0 = \frac{481}{81} < 6$ at $\varepsilon = \frac{1}{10}$) for order-$\le R$ loop-only entropy, **completely closing `#4879` Theorem 4.4's open gap** (where the base was $5^{\lfloor R/2\rfloor + 1} \to \infty$ with $R$) and repairing Lemoine's Lemma 5.16 (`lem:loop-only-entropy`).
4. **Theorem 3 (Section 4):** Unconditional **all-dimension ($d \ge 2$)** pure-loop Makeenko–Migdal contraction for **any** convergent real conjugation-invariant multi-trace $\mathrm{U}(N)$ plaquette action $S_p(U) = N^2 \sum_{\mu \ne 0} c_\mu t^\mu$ (zero plaquette decorations, zero $S^2$ bubbles), proving unique master field, exact factorization, uniform-in-volume $O(1/N^2)$ convergence, and explicit exponential locality whenever $\frac{1}{4} + 2(d-1)\sum_{\mu \ne 0} w(\mu)\, 6^{4 w(\mu)} |c_\mu| < 1$ (e.g. $\beta < \frac{1}{3456(d-1)}$ for Wilson action, and explicit $T_0^{(K)}(d)$ for any finite truncation $F_N^{(K)}$ of the heat-kernel log-potential).
5. **Theorem 4 (Section 5):** Exact all-$N$ Migdal formula on the unit 3-cube $Q_3 \cong S^2$ and exact connected-cumulant + $y^7$-shell cancellation of Lemoine's E2 $S^2$-bubble divergence: for all $N \ge 4$, the $O(N^2)$ numerator terms $\frac{N(N-1)}{2} u^{7N-2} + (N^2-1) u^{7N} + \frac{N(N+1)}{2} u^{7N+2}$ and vacuum bubble $2N^2 u^{6N}$ cancel identically in $\Phi_{Q_3, T, N}(\partial p_0) = \mathrm{Num}/Z_{Q_3}$ to give $[y^7]\Phi_{Q_3, T, N}(\partial p_0) = (\frac{T^2}{2} - T - 1) + O(N^{-2})$.

**Explicit open boundaries (not claimed):**
- Uniform-in-$N$ multi-trace analyticity of the *full* untruncated heat-kernel log-potential $F_N(U; T) = \frac{1}{N^2}\log p_{T/N}(U)$ for $T > T_*$ (the single remaining single-plaquette analytic bridge needed to feed the untruncated heat-kernel action into Theorem 3 for an unconditional $d \ge 3$ `YM-R8` proof) remains open.
- Small heat-kernel time ($T$ below the strong-coupling / Douglas–Kazakov regime) and joint large-$N$ / continuum limits remain open.

---

## 1. Independent Line-Pinned Audit of `arXiv:2606.28945v2` and `arXiv:2604.16252v2`

Inspecting the primary LaTeX sources `master-field-Zd.tex` (3,501 lines) and `Exact_Expansions_YM.tex` (2,648 lines) directly confirms the following structural facts and fatal errata (cross-checking `#4879`):

1. **Heat-kernel normalization and limit order (`master-field-Zd.tex`, L156–L245, L295–L370):**
   Lemoine normalizes the heat-kernel Fourier coefficient as $\widehat{Q}^{\mathrm{HK}}_{T,N}(\lambda) = d_\lambda \exp\{-\frac{T}{2N} C_2(\lambda)\}$ (L295), with $T > 0$ held fixed as $N \to \infty$ (the 't Hooft scaling). Theorems 1.1 (`thm:main`, L156) and 1.2 (`thm:main-area-law`, L187) assert an all-order $1/N$-expansion, factorization, infinite-volume limit, and coefficientwise area law for $T > T_0(d)$ (and $T > T_{\mathrm{area}}(d)$), with the $1/N$-expansion taken at fixed volume first and then $\Lambda \uparrow \mathbb{Z}^d$ via exponential locality.
2. **Erratum E1 (Local-incidence recoupling — `Exact_Expansions_YM.tex` Prop. 4.8 L2131–L2225; `master-field-Zd.tex` Prop. 5.4 L2236–L2340):**
   In `prop:explicit-incidence-recoupling`, Lemoine writes the local-incidence contraction as a trace over an auxiliary mixed tensor space $T^{\mathrm{aux}}_{x,u} = T_{n', m'}$ of $A_{x,u;N}\rho_{n',m'}(U_{\partial p})$ with $(n',m') \in \{(n_p^+\pm 1, n_p^-), (n_p^+, n_p^-\pm 1)\}$. As documented in `#4879`, this fails in three independent ways: (E1a) entangled non-factorizing single traces for $m(\alpha_p) \ge 2$ yield the exact $1\times 2$ rectangle contradiction $N + 1 = 1 + 1/N$ for all $N \ge 2$ (difference $(N^2-1)/N > 0$); (E1b) opposite-orientation incidences have the wrong auxiliary tensor degree and omit $\beta = 0$; (E1c) the pure-determinant derivative $q\operatorname{Tr}(X_A)\det(U_{\partial p})^q$ is omitted, producing $q = 0$ for all $q \ne 0$.
3. **Erratum E2 (Closed $S^2$ bubbles — `master-field-Zd.tex` Thm. 4.3 `thm:pinned-block` L1376, Thm. 4.6 `thm:stable-hk-block` L1488):**
   On the unit 3-cube $Q_3 \subset \mathbb{Z}^3$ with $L = (\partial p_0)$ and plaquette decoration $\alpha = (\square, (2)^5)$, the reduced pinned-block observable evaluates to $\frac{d_\square d_{(2)}}{N} = \frac{N(N+1)}{2} \to +\infty$, and the constrained vacuum bubble $\alpha = ((2)^6)$ evaluates to $d_{(2)}^2 = \frac{N^2(N+1)^2}{4} \to +\infty$, directly refuting uniform-in-$N$ pinned-block bounds for every finite $T < \infty$.
4. **Erratum E3 (Transfer row-sum and signed cancellation — `master-field-Zd.tex` Lemma 5.11 `lem:paid-local-adjoint-row` L2680+):**
   Lemma 5.11 double-counts $e^{-cTr}$ when $p \in S(\zeta)$ (E3a), and taking absolute values in the $m=2$ shell sum destroys the essential signed cancellation between $\alpha_p = (2)$ ($C_2 = 2N+2$, $d_{(2)}/N = \frac{N+1}{2}$) and $\alpha_p = (1,1)$ ($C_2 = 2N-2$, $d_{(1,1)}/N = \frac{N-1}{2}$):
   $$
   \frac{N+1}{2}\!\left(1 - \frac{T}{N}\right) - \frac{N-1}{2}\!\left(1 + \frac{T}{N}\right) = 1 - T \qquad (\text{exact } O(N)\text{ cancellation}),
   $$
   whereas the absolute sum is $\frac{N+1}{2} + \frac{N-1}{2} = N \to +\infty$ (E3b).
5. **Gap in Lemma 5.16 (`lem:loop-only-entropy`, `master-field-Zd.tex` L2840–L2895) and `#4879` Theorem 4.4:**
   Lemoine's proof of Lemma 5.16 omits the potential bookkeeping for same-orientation mergers ($\Delta\Phi = +1$), and `#4879` Theorem 4.4 only proved $\sum_{s=0}^{\lfloor R/2\rfloor}\ell(L_0)^s 5^{(s+1)\ell(L_0)}$ (exponential base $5^{\lfloor R/2\rfloor + 1}$ growing exponentially with $R$). Theorem 2 below closes this gap completely with an $R$-independent base $C_0(\varepsilon) \in (5, \infty)$.

---

## 2. Theorem 1: Exact All-$m$ Pure-$+$ Heat-Kernel Log-Potential

Restrict to holomorphic (pure-$+$) representations $\lambda = (\lambda_1 \ge \cdots \ge \lambda_N \ge 0)$, for which $C_2(\lambda) = N|\lambda| + 2\kappa(\lambda)$ where $\kappa(\lambda) = \sum_{(i,j)\in\lambda}(j-i)$, and define the pure-$+$ heat kernel and log-potential
$$
p_{T/N}^+(U) := \sum_{\lambda \in \mathcal{P}_N} d_\lambda\, e^{-\frac{T}{2N} C_2(\lambda)} s_\lambda(U), \qquad F_N^+(U; T) := \frac{1}{N^2}\log p_{T/N}^+(U),
$$
written in the normalized power-sum traces $t_k := \frac{1}{N}\operatorname{Tr}(U^k)$ ($k \ge 1$).

### Theorem 1
*(a) (Exact Cauchy initial condition and pure $1/N^2$ parity.)* For every $N \ge 1$, as a formal power series in $t_1, t_2, \dots$:
$$
p_0^+(U) = \det(I - U)^{-N}, \qquad F_N^+(U; 0) = \sum_{k=1}^\infty \frac{t_k}{k} \qquad (\text{independent of } N).
$$
Moreover, $F_N^+(t; T)$ satisfies the exact finite-$N$ Riccati–Burgers PDE
$$
\partial_T F_N^+ + \frac{1}{2}\sum_{k \ge 1} k t_k \partial_{t_k} F_N^+ = -\frac{1}{2}\sum_{k \ge 2} k\!\left(\sum_{r=1}^{k-1} t_r t_{k-r}\right)\!\partial_{t_k} F_N^+ - \frac{1}{2N^2}\sum_{j,k \ge 1} jk\, t_{j+k}\partial_{t_j}\partial_{t_k} F_N^+ - \frac{1}{2}\sum_{j,k \ge 1} jk\, t_{j+k}(\partial_{t_j} F_N^+)(\partial_{t_k} F_N^+).
$$
Consequently, $F_N^+(t; T) = \sum_{g=0}^\infty N^{-2g} F_{(g)}^+(t; T)$ has pure $1/N^2$ parity to all orders, and at leading order $F_{(0)}^+(t; T) = \sum_{m=1}^\infty e^{-mT/2}\sum_{\mu \vdash m} P_\mu(T)\, t^\mu$ where each $P_\mu(T) \in \mathbb{Q}[T]$ is a polynomial in $T$.

*(b) (All-$m$ single-trace Biane–Laguerre law.)* For every integer $m \ge 1$,
$$
P_{(m)}(T) = [t_m e^{-mT/2}] F_{(0)}^+(t; T) = \frac{1}{m^2} L_{m-1}^{(1)}(mT) = \frac{1}{m^2}\sum_{r=0}^{m-1}\binom{m}{r+1}\frac{(-mT)^r}{r!}.
$$

*(c) (Exact degree bound and genus-0 cut-and-join / Hurwitz law.)* For every $m \ge 1$ and every partition $\mu = (\mu_1, \dots, \mu_\ell) \vdash m$, $\deg P_\mu(T) \le m + \ell - 2$, and the top-degree coefficients $h(\mu) := [T^{m+\ell-2}] P_\mu(T)$ satisfy the unique genus-0 cut-and-join recursion $(m + \ell - 2) h(\mu) = \operatorname{Split}(\mu) + \operatorname{Join}(\mu)$ with $h((1)) = 1$, and coincide via the Frobenius character formula and the Exponential Formula with the normalized connected genus-0 simple Hurwitz numbers:
$$
h(\mu) = \frac{(-1)^{m-\ell}}{|\operatorname{Aut}(\mu)| (m+\ell-2)!} \cdot \frac{H^\circ_{m+\ell-2}(\mu)}{\prod_{i=1}^\ell \mu_i} = \frac{(-1)^{m-\ell}}{|\operatorname{Aut}(\mu)|}\, m^{\ell - 3}\prod_{i=1}^\ell \frac{\mu_i^{\mu_i}}{\mu_i!}.
$$
In particular, for $\mu = (1^m)$, $[T^{2m-2} t_1^m e^{-mT/2}] F_{(0)}^+(t; T) = \frac{m^{m-3}}{m!}$ for all $m \ge 1$ (certified directly from the PDE in exact `Fraction` arithmetic for all 29 partitions of $m = 1, \dots, 6$).

### Proof of Theorem 1
**(a)** Since $d_\lambda = s_\lambda(1, \dots, 1)$ (with $N$ ones), the Cauchy identity for Schur polynomials gives
$$
p_0^+(U) = \sum_{\lambda \in \mathcal{P}_N} s_\lambda(1^N)\, s_\lambda(u_1, \dots, u_N) = \prod_{i=1}^N (1 - u_i)^{-N} = \det(I - U)^{-N}.
$$
Taking $\frac{1}{N^2}\log$ yields $F_N^+(U; 0) = -\frac{1}{N}\operatorname{Tr}\log(I - U) = \sum_{k=1}^\infty \frac{1}{k}\cdot\frac{1}{N}\operatorname{Tr}(U^k) = \sum_{k=1}^\infty \frac{t_k}{k}$, independent of $N$.

For the PDE, let $\{X_\alpha\}$ be an orthonormal basis of $\mathfrak{u}(N)$ with respect to $\langle X, Y\rangle = -\operatorname{Tr}(XY)$, so $\sum_\alpha (X_\alpha)_{ij}(X_\alpha)_{kl} = -\delta_{il}\delta_{jk}$ and $\Delta = \sum_\alpha X_\alpha^2$ satisfies $\Delta s_\lambda = -C_2(\lambda) s_\lambda$. Hence $\partial_T p_{T/N}^+ = \frac{1}{2N}\Delta p_{T/N}^+$, and $F_N^+ = \frac{1}{N^2}\log p_{T/N}^+$ satisfies $\partial_T F_N^+ = \frac{1}{2N}\Delta F_N^+ + \frac{N}{2}\sum_\alpha (X_\alpha F_N^+)^2$. Direct contraction on $t_k = \frac{1}{N}\operatorname{Tr}(U^k)$ gives:
$$
\sum_\alpha (X_\alpha t_j)(X_\alpha t_k) = \frac{jk}{N^2}\sum_\alpha \operatorname{Tr}(X_\alpha U^j)\operatorname{Tr}(X_\alpha U^k) = -\frac{jk}{N} t_{j+k},
$$
$$
\frac{1}{2N}\Delta t_k = \frac{k}{2N^2}\sum_{r=0}^{k-1}\sum_\alpha \operatorname{Tr}(X_\alpha U^r X_\alpha U^{k-r}) = -\frac{k}{2}\sum_{r=0}^{k-1} t_r t_{k-r} = -\frac{k}{2} t_k - \frac{k}{2}\sum_{r=1}^{k-1} t_r t_{k-r}.
$$
Substituting these into $\partial_T F_N^+ = \frac{1}{2N}\Delta F_N^+ + \frac{N}{2}\sum_\alpha (X_\alpha F_N^+)^2$ produces the stated Riccati–Burgers PDE. Since $N$ enters only through $N^{-2}$ and the initial datum $F_N^+(t;0)$ is $N$-independent, formal integration level-by-level in $m$ (and by increasing length $\ell(\mu)$ at each fixed $m$) yields a unique formal series $F_N^+ = \sum_{g \ge 0} N^{-2g} F_{(g)}^+$ with polynomial coefficients $P_\mu(T) \in \mathbb{Q}[T]$.

**(b)** Setting $N = \infty$ and extracting the single-trace coefficient $[t_m e^{-mT/2}]$ from the PDE: the split operator increases $\ell(\mu)$ by $+1$ and therefore does not contribute to $\ell((m)) = 1$, leaving the closed ODE
$$
P_{(m)}^'(T) = -\frac{1}{2}\sum_{j=1}^{m-1} j(m-j)\, P_{(j)}(T) P_{(m-j)}(T), \qquad P_{(m)}(0) = \frac{1}{m}.
$$
Set $A_m(T) := m P_{(m)}(T)$ and $\varphi(z, T) := \sum_{m=1}^\infty A_m(T) z^m$. Then $A_m'(T) = -\frac{m}{2}\sum_{j=1}^{m-1} A_j(T) A_{m-j}(T)$ with $A_m(0) = 1$, which is equivalent to the 1D inviscid Burgers equation
$$
\partial_T \varphi + z \varphi \partial_z \varphi = 0, \qquad \varphi(z, 0) = \frac{z}{1 - z}.
$$
By the method of characteristics, $\varphi$ is constant along $\frac{d(\log z)}{dT} = \varphi$, so $z = z_0 e^{T\varphi}$ where $\varphi = \frac{z_0}{1 - z_0}$, i.e. $z_0 = \frac{\varphi}{1 + \varphi}$. Thus $\varphi$ is the unique formal solution of
$$
\varphi = z\,(1 + \varphi)\, e^{-T\varphi}.
$$
Applying Lagrange inversion to $\varphi = z R(\varphi)$ with $R(u) = (1 + u) e^{-Tu}$ gives, for every $m \ge 1$,
$$
m P_{(m)}(T) = [z^m]\varphi = \frac{1}{m}[u^{m-1}]\bigl((1+u)^m e^{-mTu}\bigr) = \frac{1}{m}\sum_{r=0}^{m-1}\binom{m}{m-1-r}\frac{(-mT)^r}{r!} = \frac{1}{m}\sum_{r=0}^{m-1}\binom{m}{r+1}\frac{(-mT)^r}{r!}.
$$
Dividing by $m$ gives $P_{(m)}(T) = \frac{1}{m^2} L_{m-1}^{(1)}(mT)$. $\square$

**(c)** By induction on $(m, \ell(\mu))$ in the genus-0 PDE: in the split term $\nu = \mu - e_r - e_s + e_{r+s}$ has $|\nu| = m$ and $\ell(\nu) = \ell(\mu) - 1$, so $\deg P_\nu \le m + \ell(\mu) - 3$; in the quadratic term $\nu_1 \vdash m_1, \nu_2 \vdash m_2$ have $m_1 + m_2 = m$ and $\ell(\nu_1) + \ell(\nu_2) = \ell(\mu) + 1$, so $\deg(P_{\nu_1} P_{\nu_2}) \le (m_1 + \ell(\nu_1) - 2) + (m_2 + \ell(\nu_2) - 2) = m + \ell(\mu) - 3$. Integrating in $T$ gives $\deg P_\mu(T) \le m + \ell(\mu) - 2$ and yields the exact top-degree cut-and-join recursion $(m + \ell(\mu) - 2) h(\mu) = \operatorname{Split}(\mu) + \operatorname{Join}(\mu)$ with $h((1)) = 1$.

To identify $h(\mu)$ with genus-0 Hurwitz numbers: in $p_{T/N}^+(U) = \sum_{m \ge 0} e^{-mT/2}\sum_{\lambda \vdash m} d_\lambda e^{-\frac{T}{N}\kappa(\lambda)} s_\lambda(U)$, the dimension factor $d_\lambda = \frac{f^\lambda}{m!} N^m \prod_{(i,j)\in\lambda}(1 + \frac{j-i}{N})$ is $T$-independent, so any subleading power $N^{-a}$ ($a \ge 1$) from $d_\lambda$ lowers the maximal power of $T$ achievable at order $N^2$ by $a$. Replacing $d_\lambda$ by $\frac{f^\lambda}{m!} N^m$ and applying the Frobenius character formula $s_\lambda(U) = \frac{1}{m!}\sum_{\sigma \in S_m} \chi^\lambda(\sigma) N^{\ell(\sigma)} t_{\mathrm{cyc}(\sigma)}$ together with $\frac{1}{m!}\sum_{\lambda \vdash m} f^\lambda \chi^\lambda(\sigma) e^{-\frac{T}{N}\kappa(\lambda)} = [\sigma] e^{-\frac{T}{N}\mathcal{C}_2} = \sum_{r \ge 0}\frac{(-T/N)^r}{r!} H^\bullet_r(\sigma)$ (where $\mathcal{C}_2 \in \mathbb{C}[S_m]$ is the sum of all transpositions), the Exponential Formula passes from disconnected $H^\bullet_r$ to connected $H^\circ_r$ upon taking $\log$. At leading order $N^2$, the Euler-characteristic relation $m + \ell(\mu) - r = 2$ selects $r = m + \ell(\mu) - 2$, giving $h(\mu) = \frac{(-1)^{m-\ell}}{|\operatorname{Aut}(\mu)|(m+\ell-2)!} \frac{H^\circ_{m+\ell-2}(\mu)}{\prod_i \mu_i}$. Substituting the classical genus-0 Hurwitz formula $H^\circ_{m+\ell-2}(\mu) = (m+\ell-2)!\, m^{\ell-3}\prod_{i=1}^\ell \frac{\mu_i^{\mu_i}}{(\mu_i-1)!}$ yields the stated closed form (independently verified against the PDE in `verify_certificate.py` for all 29 partitions of $m = 1, \dots, 6$). $\square$

---

## 3. Theorem 2: Sharp $R$-Independent Exponential Base for Order-$\le R$ Loop-Only Entropy

Recall from `master-field-Zd.tex` (Section 5.3, L2815–L2895) that a loop-only history $\mathfrak{l} = (X_0, s_1, X_1, \dots, s_m, X_m)$ applies elementary loop-only moves at a deterministically chosen root $\mathfrak{r}(L)$:
- **Order-$0$ moves (splittings):** same-trace same-orientation ($\Delta\ell = 0, \Delta(\#L) = +1$) or same-trace opposite-orientation ($\Delta\ell = -2, \Delta(\#L) \ge -1$). Both strictly decrease the potential $\Phi(L) := \ell(L) - \#L \ge 0$ by at least $1$, and for each partner position $a \in \{1, \dots, n_1 - 1\}$ on the rooted component $\ell_1$ of length $n_1$, only one orientation occurs for a fixed word $L$.
- **Order-$2$ moves (mergers):** different-trace same-orientation ($\Delta\ell = 0, \Delta(\#L) = -1, \Delta\Phi = +1$) or different-trace opposite-orientation ($\Delta\ell = -2, \Delta(\#L) \ge -2$). At total asymptotic order $\le R$, at most $s \le \lfloor R/2 \rfloor$ mergers occur. Every elementary move has $|w_{\mathrm{loop}}^{[j]}| = 1$ and never increases $\ell(L)$.

### Theorem 2
Fix any $\varepsilon \in (0, 1)$ and set $C_0(\varepsilon) := 1 + \frac{4}{(1 - \varepsilon)^2}$ (for example, $\varepsilon = \frac{1}{10}$ gives $C_0 = \frac{481}{81} < 6$, and $C_0(\varepsilon) \downarrow 5$ as $\varepsilon \downarrow 0$). Then for every order $R \ge 0$, every $\gamma \ge 0$, every deterministic root rule $\mathfrak{r}$, and every rooted loop family $X_0 = (L_0, x_0, \zeta)$ with $\ell_0 := \ell(L_0) \ge 1$:
$$
\sum_{j=0}^R \sum_{\substack{\mathfrak{l} \in \mathcal{L}_{\le R}(X_0) \\ \operatorname{ord}(\mathfrak{l}) = j}} |w_{\mathrm{loop}}^{[j]}(\mathfrak{l})|\, e^{\gamma \ell(L_{Y(\mathfrak{l})})}
\le e^{\gamma \ell_0}\, C_0(\varepsilon)^{\ell_0 - \#L_0} \left(\frac{1}{1 - \varepsilon}\right)^{\#L_0} \left(\frac{108(1 - \varepsilon) C_0(\varepsilon)}{3125\,\varepsilon}\,\ell_0^5\right)^{\lfloor R/2 \rfloor}.
$$
In particular, the exponential base $C_0(\varepsilon)$ is **strictly independent of $R$**, closing the open gap of `#4879` Theorem 4.4 and establishing Lemoine's Lemma 5.16 (`eq:loop-only-entropy`) with explicit rational constants.

### Proof of Theorem 2
**Step 1 (Exact binomial-Catalan weight $d_\varepsilon(n)$ and rational sandwich).**
Define $d_\varepsilon(0) := 1$ and, for $n \ge 1$, define $d_\varepsilon(n)$ by the exact recurrence
$$
d_\varepsilon(n) = \frac{1}{1 - \varepsilon}\!\left(1 + \sum_{a=1}^{n-1} d_\varepsilon(a)\, d_\varepsilon(n - a)\right).
$$
Its generating function $f_\varepsilon(z) = \sum_{n=1}^\infty d_\varepsilon(n) z^n$ satisfies $f_\varepsilon(z) = \frac{1}{1-\varepsilon}\bigl(\frac{z}{1-z} + f_\varepsilon(z)^2\bigr)$, whose unique power-series solution vanishing at $z = 0$ is
$$
f_\varepsilon(z) = \frac{1 - \varepsilon}{2}\!\left(1 - \sqrt{1 - (C_0 - 1)\frac{z}{1 - z}}\right) = \frac{1 - \varepsilon}{4}(C_0 - 1)\sum_{k=0}^\infty C_k \left(\frac{C_0 - 1}{4}\right)^k \left(\frac{z}{1 - z}\right)^{k+1},
$$
where $C_k = \frac{1}{k+1}\binom{2k}{k}$ is the $k$-th Catalan number and $C_0 - 1 = \frac{4}{(1-\varepsilon)^2}$. Extracting $[z^n]$ gives the exact positive closed form
$$
d_\varepsilon(n) = \frac{1 - \varepsilon}{4}(C_0 - 1)\sum_{k=0}^{n-1} \binom{n - 1}{k} C_k \left(\frac{C_0 - 1}{4}\right)^k, \qquad n \ge 1.
$$
In particular, $d_\varepsilon(n)$ is strictly increasing for $n \ge 0$ (with $d_\varepsilon(1) = \frac{1}{1-\varepsilon} > 1 = d_\varepsilon(0)$).

We claim the elementary rational Catalan sandwich $\frac{4^k}{(k+1)^2} \le C_k \le 4^k$ for all $k \ge 0$. The upper bound is immediate from $C_k \le \binom{2k}{k} \le 4^k$. For the lower bound, $k = 0$ gives $1 \le 1$, and by induction:
$$
\frac{C_{k+1}}{C_k} = \frac{4k + 2}{k + 2} \ge \frac{4(k+1)^2}{(k+2)^2} \iff (4k+2)(k+2) - 4(k+1)^2 = 2k \ge 0.
$$
Substituting $\frac{4^k}{n^2} \le \frac{4^k}{(k+1)^2} \le C_k \le 4^k$ (for $0 \le k \le n - 1$) into the binomial sum for $d_\varepsilon(n)$ and using $\sum_{k=0}^{n-1}\binom{n-1}{k}(C_0 - 1)^k = C_0^{n-1}$ and $\frac{1-\varepsilon}{4}(C_0 - 1) = \frac{1}{1-\varepsilon}$ yields
$$
\frac{C_0^{n-1}}{(1 - \varepsilon)\, n^2} \le d_\varepsilon(n) \le \frac{C_0^{n-1}}{1 - \varepsilon} \qquad \forall\, n \ge 1.
$$

**Step 2 (Exact merger-ratio cancellation).**
For any $a, b \ge 1$, the upper and lower bounds immediately cancel all exponential powers of $C_0$:
$$
\frac{d_\varepsilon(a + b)}{d_\varepsilon(a)\, d_\varepsilon(b)} \le \frac{C_0^{a+b-1}/(1-\varepsilon)}{\bigl(C_0^{a-1}/((1-\varepsilon)a^2)\bigr)\bigl(C_0^{b-1}/((1-\varepsilon)b^2)\bigr)} = (1 - \varepsilon) C_0\, a^2 b^2.
$$
By monotonicity of $d_\varepsilon$, the same bound holds for $d_\varepsilon(a + b - 2) / (d_\varepsilon(a) d_\varepsilon(b))$ (opposite-orientation mergers).

**Step 3 (Lexicographic induction on $(s, \Phi(L))$).**
For any loop family $L = (\ell_1, \dots, \ell_r)$ with component lengths $(n_1, \dots, n_r)$ (and root on $\ell_1$), define the multiplicative weight $W_\varepsilon(L) := \prod_{j=1}^r d_\varepsilon(n_j)$, and let $H_s(L)$ denote the number of loop-only histories starting from $L$ with at most $s$ mergers. Set $K := \frac{108(1-\varepsilon) C_0}{3125\,\varepsilon}$ and $B_s(\ell) := (K \ell^5)^s$. We prove $H_s(L) \le B_s(\ell(L))\, W_\varepsilon(L)$ by lexicographic induction on $(s, \Phi(L)) \in \mathbb{N} \times \mathbb{N}$:
- Every splitting of $\ell_1$ at partner position $a \in \{1, \dots, n_1 - 1\}$ strictly decreases $\Phi(L)$, preserves $s$, does not increase $\ell(L)$, and produces component weights $d_\varepsilon(a) d_\varepsilon(n_1 - a)$ (same-orientation) or $d_\varepsilon(a-1) d_\varepsilon(n_1 - 1 - a) \le d_\varepsilon(a) d_\varepsilon(n_1 - a)$ (opposite-orientation). Hence by the induction hypothesis and the defining recurrence of $d_\varepsilon(n_1)$,
  $$
  1 + \sum_{\text{splits } L'} H_s(L') \le B_s(\ell(L))\!\left(1 + \sum_{a=1}^{n_1 - 1} d_\varepsilon(a) d_\varepsilon(n_1 - a)\right)\!\prod_{j=2}^r d_\varepsilon(n_j) = (1 - \varepsilon) B_s(\ell(L))\, W_\varepsilon(L).
  $$
- If $s = 0$, there are no mergers and $(1-\varepsilon) < 1$ closes the induction. If $s \ge 1$, each merger of $\ell_1$ with $\ell_j$ ($j \ge 2$, $n_j$ choices of partner $y$) reduces $s$ to $s - 1$ without increasing $\ell(L)$, so by Step 2 and AM–GM ($\sum_{j=2}^r n_j^3 \le (\ell - n_1)^3$ and $n_1^2(\ell - n_1)^3 \le \frac{2^2 \cdot 3^3}{5^5}\ell^5 = \frac{108}{3125}\ell^5$):
  $$
  \sum_{\text{mergers } L'} H_{s-1}(L') \le B_{s-1}(\ell(L))\, W_\varepsilon(L)\,(1-\varepsilon) C_0 \sum_{j=2}^r n_1^2 n_j^3 \le \varepsilon\, B_s(\ell(L))\, W_\varepsilon(L).
  $$
Adding the two inequalities gives $H_s(L) \le B_s(\ell(L)) W_\varepsilon(L)$. Finally, since $W_\varepsilon(L_0) \le \prod_{j=1}^{\#L_0} \frac{C_0^{n_j - 1}}{1-\varepsilon} = C_0^{\ell_0 - \#L_0}(1-\varepsilon)^{-\#L_0}$, $s \le \lfloor R/2 \rfloor$, and $\ell(L_{Y(\mathfrak{l})}) \le \ell_0$, multiplying by $e^{\gamma \ell_0}$ completes the proof. $\square$

---

## 4. Theorem 3: Unconditional All-Dimension ($d \ge 2$) Pure-Loop Makeenko–Migdal Contraction for Convergent Multi-Trace Actions

Consider any real, conjugation-invariant multi-trace plaquette action on a finite 2D cubical subcomplex $\Lambda \subset \mathbb{Z}^d$ ($d \ge 2$),
$$
S_\Lambda(U) = N^2 \sum_{p \in \Lambda} \sum_{\mu \ne 0} c_\mu \prod_{k \ne 0} \left(\frac{1}{N}\operatorname{Tr}(U_{\partial p}^k)\right)^{\mu_k}, \qquad w(\mu) := \sum_{k \ne 0} |k|\mu_k,
$$
where $c_{\bar\mu} = c_\mu \in \mathbb{R}$ (with $\bar\mu_k = \mu_{-k}$) and $\sum_{\mu \ne 0} w(\mu)\, 6^{4 w(\mu)} |c_\mu| < \infty$. Because $U_e U_e^{-1} = I$, every Wilson loop expectation $\Phi_{\Lambda, N}(L)$ depends only on the non-backtracking cyclic reduction of each loop in $L$; on the bipartite lattice $\mathbb{Z}^d$, every nonempty non-backtracking closed loop $\ell$ has even length $|\ell| \ge 4$.

Define the exact rational weight on families $L = (\ell_1, \dots, \ell_r)$ of nonempty non-backtracking closed loops on $\mathbb{Z}^d$:
$$
W(L) := \prod_{i=1}^r W(\ell_i), \qquad W(\ell) := \frac{1}{24}\cdot\frac{6^{|\ell|}}{(|\ell| + 1)^2}, \qquad W(\varnothing) := 1,
$$
and the Banach space $\mathcal{B} := \{ \Phi : \|\Phi\|_W := \sup_{L \ne \varnothing} |\Phi(L)| / W(L) < \infty \}$.

### Theorem 3
Suppose the multi-trace coefficients satisfy the explicit strong-coupling contraction condition
$$
\theta := \frac{1}{4} + 2(d - 1)\sum_{\mu \ne 0} w(\mu)\, 6^{4 w(\mu)} |c_\mu| < 1.
$$
Then in **every dimension $d \ge 2$**:
1. **(Exact pure-loop Schwinger–Dyson equation.)** For every nonempty family $L = (\ell_1, \dots, \ell_r)$ of non-backtracking loops in $\Lambda$ and every active edge $e$ at position $x$ on $\ell_1$, $\Phi_{\Lambda, N}$ satisfies the closed pure-loop equation (zero plaquette decorations, zero $S^2$ bubbles)
   $$
   \Phi_{\Lambda, N}(L) = (\mathcal{T}_{\mathrm{split}} \Phi_{\Lambda, N})(L) + (\mathcal{P}_{c, \Lambda} \Phi_{\Lambda, N})(L) + \frac{1}{N^2}(\mathcal{T}_{\mathrm{merge}} \Phi_{\Lambda, N})(L).
   $$
2. **(Strict contraction and unique master field.)** The linear operator $\mathcal{K}_\Lambda := \mathcal{T}_{\mathrm{split}} + \mathcal{P}_{c, \Lambda}$ (and its infinite-volume counterpart $\mathcal{K}_{\mathbb{Z}^d}$) satisfies $\|\mathcal{K}_\Lambda\|_W \le \theta < 1$, so the $N = \infty$ equation $\Phi = \mathbf{1}_\varnothing + \mathcal{K}_\Lambda \Phi$ (resp. $\mathcal{K}_{\mathbb{Z}^d}$) has a unique solution $\Phi_{\Lambda, \infty}$ (resp. $\Phi_{\mathbb{Z}^d, \infty}$) in $\mathcal{B}$.
3. **(Exact factorization.)** For every finite tuple of loops $(L_1, \dots, L_r)$, $\Phi_{\mathbb{Z}^d, \infty}(L_1, \dots, L_r) = \prod_{i=1}^r \Phi_{\mathbb{Z}^d, \infty}(L_i)$ (and likewise for $\Phi_{\Lambda, \infty}$).
4. **(Uniform-in-volume $O(1/N^2)$ convergence.)** For every $\Lambda \subset \mathbb{Z}^d$, every $N \ge 1$, and every $L$,
   $$
   |\Phi_{\Lambda, N}(L) - \Phi_{\Lambda, \infty}(L)| \le \frac{2\, W(L)}{(1 - \theta)\, N^2}.
   $$
5. **(Exponential locality and infinite-volume limit.)** For every finite $\Lambda \subset \mathbb{Z}^d$ and every $L \subset \Lambda$,
   $$
   |\Phi_{\Lambda, \infty}(L) - \Phi_{\mathbb{Z}^d, \infty}(L)| \le 2\,\theta^{\operatorname{dist}(L, \partial\Lambda)}\, W(L).
   $$
In particular, for the Wilson action ($|c_{e_1}| + |c_{e_{-1}}| = \beta$), $\theta < 1$ holds for all $\beta < \frac{1}{3456(d - 1)}$; for any finite truncation $S_p^{(K)}(U) = N^2 F_N^{(K)}(U; T)$ of the heat-kernel log-potential, $\theta < 1$ holds for all $T > T_0^{(K)}(d)$ explicitly.

### Proof of Theorem 3
**Step 1 (Haar integration by parts).** Applying $\sum_\alpha X_{\alpha, e}$ to $\frac{1}{N}\operatorname{Tr}(X_\alpha U_e A)\prod_{j=2}^r W_{\ell_j}\, e^{S_\Lambda(U)}$ with respect to the $\mathrm{U}(N)$ Haar measure and using $\sum_\alpha (X_\alpha)_{ij}(X_\alpha)_{kl} = -\delta_{il}\delta_{jk}$ gives:
- Active occurrence $x$: $-N W_{\ell_1} \prod_{j=2}^r W_{\ell_j}$.
- Another occurrence $y \ne x$ on $\ell_1$: $\mp N W_{u} W_{v} \prod_{j=2}^r W_{\ell_j}$ (splitting).
- Occurrence $y$ on $\ell_j$ ($j \ge 2$): $\mp \frac{1}{N} W_{\ell_1 \star \ell_j} \prod_{m \ne 1, j} W_{\ell_m}$ (merger, order $1/N^2$ after dividing by $-N$).
- Action derivative on $p \ni e$: $X_{\alpha, e} S_p = N\sum_{\mu \ne 0} c_\mu \sum_{k \ne 0} \mu_k k (\pm 1)\operatorname{Tr}(X_\alpha U_{\partial p}^k) t^{\mu - e_k}$, which contracts with $\frac{1}{N}\operatorname{Tr}(X_\alpha U_e A)$ to give $\mp N W_{\ell_1'} t^{\mu - e_k}$. Dividing by $-N$ gives item (1).

**Step 2 (Weight properties and contraction bound).** Set $f(m) := \frac{6^m}{(m+1)^2}$. For $m \ge 1$, $\frac{f(m+1)}{f(m)} = 6\bigl(\frac{m+1}{m+2}\bigr)^2 \ge \frac{8}{3} > 1$, so $f$ is strictly increasing. For $m \ge 4$, $W(\ell) = \frac{1}{24} f(m) \ge \frac{6^4}{24\cdot 25} = \frac{54}{25} > 2$ and $m \le 2 W(\ell)$.
- *Splitting bound:* Since $\ell_1$ is non-backtracking on $\mathbb{Z}^d$, both children of any splitting (same- or opposite-orientation) have nonempty cyclic reductions of lengths $\le a$ and $\le n - a$ (for $a \in \{1, \dots, n-1\}$), and at each position $a$ at most one orientation occurs. Thus
  $$
  \frac{|(\mathcal{T}_{\mathrm{split}}\Phi)(L)|}{\|\Phi\|_W\, W(L)} \le \frac{1}{24} (n+1)^2 \sum_{a=1}^{n-1} \frac{1}{(a+1)^2(n-a+1)^2}.
  $$
  Splitting the sum at $a \le n/2$ (where $n - a + 1 \ge \frac{n+1}{2}$) and using the elementary telescoping bound $\sum_{k=2}^\infty \frac{1}{k^2} < \frac{1}{4} + \sum_{k=3}^\infty \bigl(\frac{1}{k-1} - \frac{1}{k}\bigr) = \frac{3}{4}$ gives $(n+1)^2 \sum_{a=1}^{n-1}\frac{1}{(a+1)^2(n-a+1)^2} \le 2 \cdot 4 \cdot \frac{3}{4} = 6$, so $\|\mathcal{T}_{\mathrm{split}}\|_W \le \frac{6}{24} = \frac{1}{4}$.
- *Plaquette-insertion bound:* Each edge $e$ lies in at most $2(d-1)$ plaquettes $p \ni e$. Inserting $\partial p^k$ into $\ell_1$ yields a loop whose reduction has length $m' \le n + 4|k|$ (or $m' = 0$, where $W(\varnothing) = 1 < W(\ell_1)$), so $W(\ell_1') / W(\ell_1) \le f(n+4|k|)/f(n) \le 6^{4|k|}$. Each extra trace in $t^{\mu - e_k}$ has length $4|j|$ and weight $W(\partial p^j) = \frac{6^{4|j|}}{24(4|j|+1)^2} < 6^{4|j|}$. Multiplying gives $W(L_{x,p,k,\mu})/W(L) \le 6^{4 w(\mu)}$, and summing over $p, \mu, k$ (using $\sum_k \mu_k |k| = w(\mu)$) gives $\|\mathcal{P}_{c,\Lambda}\|_W \le 2(d-1)\sum_{\mu \ne 0} w(\mu) 6^{4w(\mu)} |c_\mu|$. Thus $\|\mathcal{K}_\Lambda\|_W \le \theta < 1$, proving (2) by Banach's fixed-point theorem.

**Step 3 (Factorization, $O(1/N^2)$ convergence, and exponential locality).**
- Since $\mathcal{K}_\Lambda$ acts only on $\ell_1$ and leaves $(\ell_2, \dots, \ell_r)$ untouched, the factorized functional $\Psi(L_1, \dots, L_r) := \prod_{i=1}^r \Phi_{\Lambda, \infty}(L_i)$ satisfies $\Psi = \mathbf{1}_\varnothing + \mathcal{K}_\Lambda \Psi$ and lies in $\mathcal{B}$ (as $|\Phi_{\Lambda, \infty}(L_i)| \le 1 \le W(L_i)$); uniqueness in $\mathcal{B}$ gives (3).
- For any $L$, $|\Phi_{\Lambda, N}(L)| \le 1 \le W(L)$ (unitarity), and there are at most $\ell(L)$ merger terms, each bounded by $1/N^2$. Since $W(\ell_i) \ge 2$ and $|\ell_i| \le 2 W(\ell_i)$ for all $i$, $\ell(L) = \sum_i |\ell_i| \le 2\sum_i W(\ell_i) \le 2\prod_i W(\ell_i) = 2 W(L)$ (using $\sum_{i=1}^r x_i \le \prod_{i=1}^r x_i$ for $x_i \ge 2$). Hence $\|\frac{1}{N^2}\mathcal{T}_{\mathrm{merge}}\Phi_{\Lambda, N}\|_W \le \frac{2}{N^2}$, and $\Phi_{\Lambda, N} - \Phi_{\Lambda, \infty} = (I - \mathcal{K}_\Lambda)^{-1}(\frac{1}{N^2}\mathcal{T}_{\mathrm{merge}}\Phi_{\Lambda, N})$ yields (4).
- Setting $\Delta_\Lambda := \Phi_{\Lambda, \infty} - \Phi_{\mathbb{Z}^d, \infty}$ (with $\|\Delta_\Lambda\|_W \le 2$), we have $\Delta_\Lambda(L) = (\mathcal{K}_\Lambda \Delta_\Lambda)(L)$ whenever $\operatorname{dist}(L, \partial\Lambda) \ge 1$. Iterating $D = \operatorname{dist}(L, \partial\Lambda)$ times (each step of $\mathcal{K}_\Lambda$ expands the spatial support by at most $1$ lattice step) yields $\Delta_\Lambda(L) = (\mathcal{K}_\Lambda^D \Delta_\Lambda)(L)$, hence $|\Delta_\Lambda(L)| \le \|\mathcal{K}_\Lambda\|_W^D \|\Delta_\Lambda\|_W W(L) \le 2\theta^D W(L)$, proving (5). $\square$

---

## 5. Theorem 4: Exact All-$N$ $Q_3 = S^2$ Migdal Formula and Connected-Cumulant $S^2$-Bubble Cancellation

The unit 3-cube $Q_3 \subset \mathbb{Z}^3$ (6 plaquettes, 12 edges, 8 vertices) is homeomorphic to the 2-sphere $S^2$ and is the exact site of Lemoine's E2 bubble counterexample.

### Theorem 4
For every $N \ge 1$ and $T > 0$, setting $u := e^{-T/(2N)}$ (so $y := e^{-T/2} = u^N$):
1. **(Exact Migdal formula on $Q_3 \cong S^2$.)**
   $$
   Z_{Q_3, T, N} = \sum_{\lambda \in \widehat{\mathrm{U}(N)}} d_\lambda^2\, u^{6 C_2(\lambda)}, \qquad
   \Phi_{Q_3, T, N}(\partial p_0) = \frac{1}{Z_{Q_3, T, N}} \sum_{\lambda \in \widehat{\mathrm{U}(N)}} \sum_{\substack{\mu = \lambda + e_i \\ \mu \in \widehat{\mathrm{U}(N)}}} \frac{d_\lambda d_\mu}{N}\, u^{C_2(\lambda) + 5 C_2(\mu)}.
   $$
2. **(Exact $y^7$-shell + connected-cumulant cancellation for all $N \ge 4$.)** While the unnormalized numerator contains $O(N^2)$ bubble terms at the $y^7$ shell ($\frac{N(N-1)}{2} u^{7N-2} + (N^2-1) u^{7N} + \frac{N(N+1)}{2} u^{7N+2}$, summing to $2N^2 - 1$ at $u = 1$) and $Z_{Q_3, T, N} = 1 + 2N^2 u^{6N} + \cdots$, the connected ratio $\Phi_{Q_3, T, N}(\partial p_0) = \mathrm{Num}/Z_{Q_3}$ cancels both $O(N^2)$ and $O(N)$ identically across the $y^7$ shell:
   $$
   \Phi_{Q_3, T, N}(\partial p_0) = y + y^5 + \left[\frac{N(N-1)}{2} e^{+T/N} - (N^2 + 1) + \frac{N(N+1)}{2} e^{-T/N}\right] y^7 + O(y^9)
   = y + y^5 + \left(\frac{T^2}{2} - T - 1\right) y^7 + O(N^{-2} y^7, y^9).
   $$

### Proof of Theorem 4
Gluing the 5 plaquettes of $Q_3 \setminus \{p_0\}$ along their 8 interior edges yields a disk with boundary $(\partial p_0)^{-1}$; by the convolution property of the $\mathrm{U}(N)$ heat kernel $p_{s_1} * p_{s_2} = p_{s_1 + s_2}$ and orthogonality of characters $\int_{\mathrm{U}(N)} \chi_\lambda(U)\overline{\chi_\mu(U)}\, dU = \delta_{\lambda\mu}$, integrating over the 8 interior edges replaces $\prod_{p \ne p_0} p_{T/N}(U_{\partial p})$ by $p_{5T/N}(U_{\partial p_0}^{-1})$. Integrating $p_{T/N}(U) p_{5T/N}(U^{-1})$ (resp. multiplied by $\frac{1}{N}\chi_\square(U)$) over $U = U_{\partial p_0} \in \mathrm{U}(N)$ using the Pieri rule $\chi_\lambda \chi_\square = \sum_{\mu = \lambda + e_i} \chi_\mu$ yields (1).

For (2), when $N \ge 4$, we have $11N - 10 > 7N + 2$ and $N^2 > 4N$, so the only pairs $(\lambda, \mu)$ with $C_2(\lambda) + 5 C_2(\mu) \le 7N + 2$ are $(0,\dots,0,-1) \to (0,\dots,0)$ (degree $N$, weight $1$), $(0,\dots,0) \to (1,0,\dots,0)$ (degree $5N$, weight $1$), $(0,\dots,0,-1,-1) \to (0,\dots,0,-1)$ (degree $7N - 2$, weight $\frac{N(N-1)}{2}$), $(1,0,\dots,0,-1) \to (1,0,\dots,0)$ (degree $7N$, weight $N^2 - 1$), and $(0,\dots,0,-2) \to (0,\dots,0,-1)$ (degree $7N + 2$, weight $\frac{N(N+1)}{2}$). Meanwhile $Z_{Q_3} = 1 + 2N^2 u^{6N} + O(u^{12N - 12})$. Dividing $\mathrm{Num}$ by $Z_{Q_3}$ subtracts $2N^2 \cdot 1$ from the $u^{7N}$ coefficient ($N^2 - 1 - 2N^2 = -N^2 - 1$), leaving $\frac{N(N-1)}{2} e^{T/N} - (N^2+1) + \frac{N(N+1)}{2} e^{-T/N} = (\frac{T^2}{2} - T - 1) + O(N^{-2})$. Exact rational verification for $N = 4, 5, 6$ is carried out in Suite 5 of `verify_certificate.py`. $\square$
