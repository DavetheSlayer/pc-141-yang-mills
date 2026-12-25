# Quantitative, Weakened-Hypothesis, and Sharp-Constant Advances on YM-E9

**Block:** Physics Commons PC-141 · Track E · YM-E9 (*Common phase, local-state density and transfer-pairing convergence*)  
**Predecessor:** Accepted issue #6341 (Denis Titov, pc-141-ym-e9-ordered-pairings: proof.md, majority.md, sections.md) and certified YM-E8 (#4762, #6436, and our ym-e8/ companion results).  
**Scope:** Conditional and exact operator-theoretic advances on the lattice-representative, majority-localization, period-scaling, and two-section affinity steps of YM-E9. We do **not** verify the physical hypotheses on the 4D Wilson YM-D15 trajectory, nor do we prove a continuum Yang–Mills construction or mass gap.

---

## 0. Setup and Notation

Fix a compact Lie group $G$ and a lattice sequence indexed by spatial torus index $k$, mesh index $N$, lattice spacing $a = a_{N,k} \to 0$ at fixed $k$, and temporal period $M = M_{N,k} \in \mathbb{N}$ with $M a \to L_k$ as $N \to \infty$ and $L_k \to \infty$ as $k \to \infty$. On the physical Hilbert space at each cutoff, let $T$ be the positive, compact, self-adjoint transfer operator normalized by its top eigenvalue $\lambda_0 = 1$, with simple unit vacuum $\Omega$ and positive eigenvalues $\lambda_i = e^{-a E_i}$ ($i \ge 0$, $E_0 = 0 \le E_1 \le \cdots$). Set
$$
Z := \operatorname{Tr} T^M, \qquad p_i := \frac{\lambda_i^M}{Z}, \qquad q := 1 - p_0 = \sum_{i \ge 1} p_i, \qquad S_\beta := \sum_{i \ge 0} p_i^\beta \quad (\beta \in (0, 1)).
$$
For a fixed countable linearly independent family $\{\psi_\alpha\}$ of centered continuum local vectors (modulo OS nulls) total on the vacuum complement of a selected continuum reconstruction with no zero-energy mass on that complement, fix a common positive time buffer $b > 0$, put $l_b := \lfloor b/a \rfloor$, $n := 2 l_b$, and define the buffered centered lattice columns
$$
V_\alpha := (1 - |\Omega\rangle\langle\Omega|)\, T^{l_b} A_\alpha \Omega, \qquad W := \sqrt{p_0}\, V.
$$
For any finite initial list of $d$ labels, let $A_\alpha$ have common slab length $r_{\mathrm{s}}$ with $r_{\mathrm{s}} a$ converging at fixed $k$ and bounded in $k$, and set $D := 2 r_{\mathrm{s}} + n$, $n_* := l_b$, $D_1 := 2 r_{\mathrm{s}} + n_*$, $B_1 := A^* T^{n_*} A$. As in #6341 §1, define the dyadic separated traces $B_{2j} := B_j T^g B_j$ ($g a \to s_g > 0$) and $H_m := Z^{-1}\operatorname{Tr}(T^{M - D_m} B_m)$ (with $n_*$ for $H_{2r}$ and with $n$ for $H_r$), as well as the spectral-basis quantities
$$
h_i := \lambda_i^{-D_1} (B_1)_{ii}, \qquad b_i := \lambda_i^{-D} \sum_l \lambda_l^n |A_{li}|^2 \le e^{(n - n_*) a E_i} h_i.
$$
For any integer $r \ge 1$, defining the $r$-fold separated operator $B_r := B_1 T^g B_1 \cdots T^g B_1$ ($r$ copies of $B_1$, $r - 1$ gaps $g$) and $Q := T^{g/2} B_1 T^{g/2} \succeq 0$, Jensen's inequality on the spectral measure of $Q$ at each eigenvector $e_i$ of $T$ ($\lambda_i > 0$) gives $\langle e_i, B_r e_i\rangle = \lambda_i^{-g}\langle e_i, Q^r e_i\rangle \ge \lambda_i^{-g}\langle e_i, Q e_i\rangle^r = \lambda_i^{(r-1)g} (B_1)_{ii}^r$. Multiplying by $\lambda_i^{M - D_r}/Z$ with $D_r = r D_1 + (r-1)g$ yields $\sum_i p_i h_i^{2r} \le H_{2r}$ and $\sum_i p_i b_i^r \le H_r$ for every integer $r \ge 1$ (including, as a special case, the dyadic recursion $r = 2^m$).

---

## 1. Theorem 1 — Generalized $(\beta, r)$ Scalar Criterion & Tightened Polar–Sylvester Repair

### Statement

**Theorem 1.** Let $r \ge 4$ be a dyadic integer (more generally any integer $r \ge 3$ for which the separated traces $H_r, H_{2r}$ are defined), and define the thermal power-sum exponent and interior-gap threshold
$$
\beta(r) := \frac{r - 2}{2(r - 1)} \in \left[\frac{1}{4}, \frac{1}{2}\right), \qquad \alpha_*(r) := \frac{1}{2} - \frac{1}{4(r - 1)} \in \left[\frac{3}{8}, \frac{1}{2}\right).
$$
1. **(Weakened thermal-summability scalar criterion)** Assume that for each sufficiently large $k$, $S_{\beta(r),k} := \limsup_N S_{\beta(r)} < \infty$, $q_k := \limsup_N q$, and
   $$
   \sqrt{q_k}\, S_{\beta(r),k}^{1 - 1/r} \longrightarrow 0 \qquad (k \to \infty), \tag{1.1}
   $$
   together with the two-slab convergence (2), four-slab convergence (3) of #6341 proof.md, and the separated moment bounds $\limsup_k \limsup_N H_{2r,\alpha} < \infty$ (at gap $n_*$) and $\limsup_k \limsup_N H_{r,\alpha} < \infty$ (at gap $n$) for each label $\alpha$. Then:
   - Every mesh subsequence has no loss of probability ($p_i \le (S_{\beta(r)}/(i+1))^{1/\beta(r)}$ with $1/\beta(r) > 2$, and $p_0 \ge S_{\beta(r)}^{-1/(1-\beta(r))}$);
   - On a sufficiently small variation box around the base four-slab gaps, every outer exponent satisfies $\alpha > \alpha' > \alpha_*(r)$ and $\sum_i p_i^{\alpha'} h_i \le H_{2r}^{1/(2r)} S_{\beta(r)}^{1 - 1/(2r)}$, justifying the discrete limiting expansions and extraction-independent measures $M_k(d\omega)$ and $G_{\omega,\alpha}$;
   - The extraction-independent error budget $\epsilon_\omega := \sqrt{q_k} \sum_{\alpha=1}^d \sqrt{G_{\omega,\alpha}}$ satisfies
     $$
     \mathcal{E}_{k,d} := \sum_{\omega > 0} \epsilon_\omega \le \sqrt{q_k}\, S_{\beta(r),k}^{1 - 1/r} \sum_{\alpha=1}^d \bigl(\limsup_N H_{r,\alpha}\bigr)^{1/r} \longrightarrow 0. \tag{1.2}
     $$
   At $r = 4$ this recovers #6341 (proof.md Eqs. (1), (6), (9)) with $\beta(4) = 1/3$ and $\alpha_*(4) = 5/12$. As $r$ increases ($\beta(8) = 3/7$, $\beta(16) = 7/15$, $\beta(r) \uparrow 1/2$), (1.1) strictly weakens #6341's $\sum_i p_i^{1/3} < \infty$ condition to any $\sum_i p_i^\beta < \infty$ with $\beta < 1/2$.

2. **(Tightened Polar–Sylvester column repair — one-sided and two-sided)** Fix any $\eta > 0$ and let $P_\omega$ project $\mathbb{C}^d$ onto the eigenspace of the reference Gram matrix strictly above $(1 + \eta)\epsilon_\omega$, with rank $r_\omega := \operatorname{rank}(P_\omega) \in \{0, 1, \dots, d\}$.
   - *(One-sided regime, proof.md §4)* If $0 \preceq C_\omega \preceq M_\omega$ and $\operatorname{tr}(M_\omega - C_\omega) \le \epsilon_\omega$, then $P_\omega C_\omega P_\omega \succeq \eta \epsilon_\omega P_\omega$ is strictly positive definite on $\operatorname{ran}(P_\omega)$, and the repaired column map $J_\omega := W_\omega P_\omega (P_\omega C_{\omega,N} P_\omega)^{-1/2} (P_\omega M_\omega P_\omega)^{1/2}$ satisfies, along any extraction with Gram limit $C_\omega$,
     $$
     \lim \|J_\omega - W_\omega\|_{\mathrm{HS}}^2 \le \begin{cases}
       d(1 + \eta)\epsilon_\omega & (r_\omega = 0), \\
       \Bigl((d - r_\omega)(1 + \eta) + \frac{1}{(\sqrt{1+\eta}+\sqrt{\eta})^2}\Bigr)\epsilon_\omega & (1 \le r_\omega \le d - 1), \\
       \frac{1}{(\sqrt{1+\eta}+\sqrt{\eta})^2}\epsilon_\omega & (r_\omega = d),
     \end{cases} \tag{1.3}
     $$
     which is uniformly bounded by $(1 + \eta)d\,\epsilon_\omega$ for every $r_\omega \in \{0, \dots, d\}$. Summing over the retained positive atoms $F$ with omitted trace $\tau = \operatorname{tr} M_k(\mathbb{R} \setminus F)$ yields
     $$
     \limsup_N \|J - W\|_{\mathrm{HS}}^2 \le \tau + \bigl((1 + \eta)d + 1\bigr)\mathcal{E}_{k,d}, \tag{1.4}
     $$
     strictly improving #6341 Eq. (12)'s $\tau + (2d + 2)\mathcal{E}_{k,d}$ for every $\eta < 1$ (nearly $2\times$ sharper as $\eta \downarrow 0$, and $5.83\times$ sharper on the full-rank square-root term at $\eta = 1$).
   - *(Two-sided regime, majority.md §5)* If $\|C_\omega - B_\omega^{\rho_*}\|_{\mathrm{op}} \le \epsilon_\omega$ with $B := B_\omega^{\rho_*} \succeq 0$, then $P_\omega C_\omega P_\omega \succeq \eta \epsilon_\omega P_\omega$, and the repaired column map $J_\omega$ satisfies
     $$
     \lim \|J_\omega - V_\omega\|_{\mathrm{HS}}^2 \le \left((d - r_\omega)(2 + \eta) + \frac{r_\omega}{(\sqrt{1+\eta}+\sqrt{\eta})^2}\right)\epsilon_\omega \le (2 + \eta)d\,\epsilon_\omega, \tag{1.5}
     $$
     reducing the total squared Hilbert–Schmidt repair bound in majority.md §5 from $1/k + 5d\, E_{k,d}$ to $1/k + (3 + \eta)d\, E_{k,d}$ (strictly sharper for all $\eta < 2$; nearly $2\times$ sharper per window as $\eta \downarrow 0$).

   Consequently, for every $\delta > 0$, the representative conclusion (4) of #6341 holds with arbitrarily short extra forward time translates ($\le \delta$) under (1.1) and the tighter constants (1.4)–(1.5).

### Proof of Theorem 1

**Part 1 (Generalized $(\beta, r)$ Hölder estimates).**
Since $p_0 \ge p_1 \ge \cdots \ge 0$ and $\sum_{i \ge 0} p_i = 1$:
- For every $i \ge 0$, $(i + 1) p_i^{\beta(r)} \le \sum_{j=0}^i p_j^{\beta(r)} \le S_{\beta(r)}$, so $p_i \le (S_{\beta(r)} / (i + 1))^{1/\beta(r)}$. Because $r \ge 3$ implies $\beta(r) = \frac{r-2}{2(r-1)} < \frac{1}{2}$, we have $1/\beta(r) > 2$, so $\sum_{i \ge 0} (i + 1)^{-1/\beta(r)} < \infty$ and no probability mass escapes along mesh subsequences.
- Moreover, $1 = \sum_i p_i^{\beta(r)} p_i^{1 - \beta(r)} \le p_0^{1 - \beta(r)} S_{\beta(r)}$, giving $p_0 \ge S_{\beta(r)}^{-1/(1-\beta(r))}$.

For the budget sum $\sum_i \sqrt{p_i}\, b_i$, apply Hölder's inequality with conjugate exponents $(r, \frac{r}{r-1})$:
$$
\sum_i \sqrt{p_i}\, b_i = \sum_i \bigl(p_i^{1/r} b_i\bigr)\, p_i^{\frac{1}{2} - \frac{1}{r}}
\le \left(\sum_i p_i b_i^r\right)^{1/r} \left(\sum_i p_i^{\left(\frac{1}{2} - \frac{1}{r}\right)\frac{r}{r-1}}\right)^{\frac{r-1}{r}}
= H_r^{1/r} S_{\beta(r)}^{1 - 1/r},
$$
because $\bigl(\frac{1}{2} - \frac{1}{r}\bigr)\frac{r}{r-1} = \frac{r - 2}{2(r - 1)} = \beta(r)$. Repeating #6341 §3 (Eqs. (7)–(9)) yields $\sum_\omega \sqrt{G_{\omega,\alpha}} \le \sum_e \sqrt{p(e)} \sum_\omega \operatorname{tr} D_{e,\omega}^\alpha \le S_{\beta(r),k}^{1 - 1/r} (\limsup_N H_{r,\alpha})^{1/r}$, hence (1.2).

For the four-slab tail estimate in #6341 §2, we must bound $\sum_i p_i^{\alpha'} h_i$ for $\alpha' < \alpha$, where $\alpha = \frac{1}{2} - \frac{n - n_*}{M} + O(1/M)$ tends to $\frac{1}{2}$ as $k \to \infty$ after shrinking the variation box. Apply Hölder with conjugate exponents $(2r, \frac{2r}{2r-1})$:
$$
\sum_i p_i^{\alpha'} h_i = \sum_i \bigl(p_i^{\frac{1}{2r}} h_i\bigr)\, p_i^{\alpha' - \frac{1}{2r}}
\le H_{2r}^{\frac{1}{2r}} \left(\sum_i p_i^{\frac{\alpha' - 1/(2r)}{1 - 1/(2r)}}\right)^{1 - \frac{1}{2r}}.
$$
The exponent inside the second sum is $\ge \beta(r)$ if and only if
$$
\alpha' \ge \frac{1}{2r} + \beta(r)\left(1 - \frac{1}{2r}\right) = \frac{2(r - 1) + (r - 2)(2r - 1)}{4r(r - 1)} = \frac{2r^2 - 3r}{4r(r - 1)} = \frac{2r - 3}{4(r - 1)} = \frac{1}{2} - \frac{1}{4(r - 1)} = \alpha_*(r).
$$
Since $\alpha_*(r) < \frac{1}{2}$ strictly for every $r \ge 3$, choosing the variation box sufficiently small and $k$ sufficiently large guarantees $\alpha_*(r) < \alpha' < \alpha$, so $p_i^{(\alpha' - 1/(2r))/(1 - 1/(2r))} \le p_i^{\beta(r)}$ (as $0 \le p_i \le 1$) and $\sum_i p_i^{\alpha'} h_i \le H_{2r}^{1/(2r)} S_{\beta(r)}^{1 - 1/(2r)}$. The rest of #6341 §§2–3 follows unchanged.

**Part 2 (Polar–Sylvester repair bound).**
We first establish an exact, ordering-free Hilbert–Schmidt square-root perturbation bound.

**Lemma 1.1 (Sylvester square-root bound).** *Let $A, B$ be $r \times r$ Hermitian positive-definite matrices with $A \succeq a_0 I$ and $B \succeq b_0 I$ for $a_0, b_0 > 0$. Then*
$$
\|B^{1/2} - A^{1/2}\|_{\mathrm{HS}}^2 \le \frac{\|B - A\|_{\mathrm{HS}}^2}{(\sqrt{b_0} + \sqrt{a_0})^2}. \tag{1.6}
$$

*Proof.* Set $X := B^{1/2} - A^{1/2}$ and $D := B - A$. Then $X$ satisfies the exact Sylvester identity
$$
B^{1/2} X + X A^{1/2} = B^{1/2}(B^{1/2} - A^{1/2}) + (B^{1/2} - A^{1/2}) A^{1/2} = B - A = D.
$$
Diagonalize $B = U \operatorname{diag}(\beta_1, \dots, \beta_r) U^*$ and $A = V \operatorname{diag}(\alpha_1, \dots, \alpha_r) V^*$ with unitary $U, V$, and set $\widetilde{X} := U^* X V$, $\widetilde{D} := U^* D V$. Since $\beta_i \ge b_0$ and $\alpha_j \ge a_0$, entrywise we have $(\sqrt{\beta_i} + \sqrt{\alpha_j}) \widetilde{X}_{ij} = \widetilde{D}_{ij}$. By unitary invariance of the Hilbert–Schmidt norm,
$$
\|X\|_{\mathrm{HS}}^2 = \sum_{i,j=1}^r |\widetilde{X}_{ij}|^2 = \sum_{i,j=1}^r \frac{|\widetilde{D}_{ij}|^2}{(\sqrt{\beta_i} + \sqrt{\alpha_j})^2} \le \frac{1}{(\sqrt{b_0} + \sqrt{a_0})^2} \sum_{i,j=1}^r |\widetilde{D}_{ij}|^2 = \frac{\|D\|_{\mathrm{HS}}^2}{(\sqrt{b_0} + \sqrt{a_0})^2}. \qquad \square
$$

Now apply Lemma 1.1 to the two regimes:
- *One-sided regime:* On $\operatorname{ran}(P_\omega)$ (dimension $r_\omega$), $S_\omega := P_\omega M_\omega P_\omega \succeq (1 + \eta)\epsilon_\omega P_\omega$. Since $D := S_\omega - P_\omega C_\omega P_\omega = P_\omega(M_\omega - C_\omega)P_\omega \succeq 0$ and $\operatorname{tr}(D) \le \operatorname{tr}(M_\omega - C_\omega) \le \epsilon_\omega$, we have $\|D\|_{\mathrm{op}} \le \operatorname{tr}(D) \le \epsilon_\omega$ and $\|D\|_{\mathrm{HS}}^2 \le \operatorname{tr}(D)^2 \le \epsilon_\omega^2$. Thus $P_\omega C_\omega P_\omega \succeq \eta \epsilon_\omega P_\omega \succ 0$ on $\operatorname{ran}(P_\omega)$, so $P_\omega C_{\omega,N} P_\omega$ is eventually strictly positive definite on $\operatorname{ran}(P_\omega)$. Using the polar decomposition $W_\omega P_\omega = U_N (P_\omega C_{\omega,N} P_\omega)^{1/2}$ ($U_N^* U_N = P_\omega$), we have $J_\omega = U_N S_\omega^{1/2}$ and, by orthogonality of $\operatorname{ran}(P_\omega)$ and $\operatorname{ran}(1 - P_\omega)$,
  $$
  \|J_\omega - W_\omega\|_{\mathrm{HS}}^2 = \operatorname{tr}\bigl((1 - P_\omega) C_{\omega,N}\bigr) + \|S_\omega^{1/2} - (P_\omega C_{\omega,N} P_\omega)^{1/2}\|_{\mathrm{HS}}^2.
  $$
  Passing to any cluster value $C_\omega$:
  - If $r_\omega = 0$, then $P_\omega = 0$, the second term vanishes, and $\operatorname{tr}(C_\omega) \le \operatorname{tr}(M_\omega) \le d(1 + \eta)\epsilon_\omega$.
  - If $r_\omega = d$, then $1 - P_\omega = 0$, the first term vanishes, and Lemma 1.1 with $b_0 = (1+\eta)\epsilon_\omega, a_0 = \eta\epsilon_\omega$ gives $\|S_\omega^{1/2} - C_\omega^{1/2}\|_{\mathrm{HS}}^2 \le \frac{\|D\|_{\mathrm{HS}}^2}{(\sqrt{1+\eta}+\sqrt{\eta})^2\epsilon_\omega} \le \frac{\epsilon_\omega}{(\sqrt{1+\eta}+\sqrt{\eta})^2}$.
  - If $1 \le r_\omega \le d - 1$, then $\operatorname{tr}((1 - P_\omega)C_\omega) \le \operatorname{tr}((1 - P_\omega)M_\omega) \le (d - r_\omega)(1 + \eta)\epsilon_\omega$ and Lemma 1.1 bounds the second term by $(\sqrt{1+\eta}+\sqrt{\eta})^{-2}\epsilon_\omega$.
  This proves (1.3). Since $(\sqrt{1+\eta}+\sqrt{\eta})^{-2} < 1 < 1 + \eta$ for all $\eta > 0$, every case is bounded by $(1 + \eta)d\,\epsilon_\omega$. Adding the outside-window mass $\tau + \mathcal{E}_{k,d}$ gives (1.4).

- *Two-sided regime:* On $\operatorname{ran}(P_\omega)$ (dimension $r_\omega$), $S := P_\omega B P_\omega \succeq (1 + \eta)\epsilon_\omega P_\omega$ and $\|P_\omega C_\omega P_\omega - S\|_{\mathrm{op}} \le \epsilon_\omega$, so $P_\omega C_\omega P_\omega \succeq \eta\epsilon_\omega P_\omega$ and $\|S - P_\omega C_\omega P_\omega\|_{\mathrm{HS}}^2 \le r_\omega \epsilon_\omega^2$. By Lemma 1.1, $\|S^{1/2} - (P_\omega C_\omega P_\omega)^{1/2}\|_{\mathrm{HS}}^2 \le r_\omega (\sqrt{1+\eta}+\sqrt{\eta})^{-2}\epsilon_\omega$. On $\operatorname{ran}(1 - P_\omega)$ (dimension $d - r_\omega$), $(1 - P_\omega)B(1 - P_\omega) \preceq (1 + \eta)\epsilon_\omega(1 - P_\omega)$ and $\|C_\omega - B\|_{\mathrm{op}} \le \epsilon_\omega$ imply $(1 - P_\omega)C_\omega(1 - P_\omega) \preceq (2 + \eta)\epsilon_\omega(1 - P_\omega)$, so $\operatorname{tr}((1 - P_\omega)C_\omega) \le (d - r_\omega)(2 + \eta)\epsilon_\omega$. Summing gives (1.5), and adding the outside mass $1/k + d E_{k,d}$ yields $1/k + (3 + \eta)d E_{k,d}$. $\square$

---

## 2. Theorem 2 — Quantitative Finite-Order Chebyshev Majority Theorem

In #6341 majority.md §§3–4, the uniform discrepancy bound (M6) is proved by a non-quantitative compactness and contradiction argument requiring periodic readings of *all* orders $m \ge 1$ and clustering bounds of *all* dyadic orders $l = 2^j \to \infty$, yielding no explicit rate for either (M6) or the $\epsilon$-net bound (M7). Theorem 2 replaces this with an explicit, finite-order, quantitative Chebyshev localization theorem.

### Statement

**Theorem 2.** Let $\nu_1, \nu_2$ be Borel probability measures on $[0, \infty)$ such that $\nu_1(\{x_1\}) \ge c$ and $\nu_2(\{x_2\}) \ge c$ for some $c \in (1/2, 1]$ and $x_1, x_2 \ge 0$, and suppose that for some integer $m \ge 1$ their moments match up to order $4m$:
$$
\int_0^\infty t^j \, d\nu_1(t) = \int_0^\infty t^j \, d\nu_2(t) \qquad (j = 0, 1, \dots, 4m). \tag{2.1}
$$
1. **(Compact support $[0, M]$)** If $\operatorname{supp}(\nu_1), \operatorname{supp}(\nu_2) \subseteq [0, M]$ ($M > 0$), then
   $$
   \frac{|x_1 - x_2|}{M} \le \delta_m(c) := \frac{R_m(c) - 1}{R_m(c) + 1}, \qquad R_m(c) := \left(\frac{\sqrt{c} + \sqrt{1 - c}}{\sqrt{2c - 1}}\right)^{1/m}. \tag{2.2}
   $$
   Equivalently, with $T_m$ the $m$-th Chebyshev polynomial of the first kind, for any $\delta \in (0, 1)$ satisfying the rational inequality
   $$
   T_m\!\left(\frac{1 + \delta^2}{1 - \delta^2}\right)^2 > \frac{c}{2c - 1}, \tag{2.3}
   $$
   we have $|x_1 - x_2| < \delta M$. In particular, $\delta_m(c) \le \frac{1}{2m} \ln\frac{\sqrt{c}+\sqrt{1-c}}{\sqrt{2c-1}} = O(1/m)$.

2. **(Unbounded support with ONE finite higher moment — no infinite dyadic clustering)** Suppose instead that $\int_0^\infty t^{2q}\, d\nu_i(t) \le B^{2q}$ ($i = 1, 2$) for a single integer $q > 2m$ and $B > 0$. Fix any cutoff $M \ge c^{-1/(2q)} B$ and any $\delta \in (0, 1)$. Then $x_1, x_2 \in [0, M]$ automatically, and if
   $$
   T_m\!\left(\frac{1 + \delta^2}{1 - \delta^2}\right)^2 > \frac{1}{2c - 1}\left[c + \left(\frac{4}{1 - \delta^2}\right)^{2m} \left(\frac{B}{M}\right)^{2q}\right], \tag{2.4}
   $$
   then $|x_1 - x_2| < \delta M$.

3. **(Explicit quantitative simultaneous bound for (M7))** In the setting of #6341 majority.md §4, assume $p_0 \ge c > 1/2$, $S_\beta = \sum_i p_i^\beta \le K_\beta$ for some $\beta \in (0, 1/2)$, an $r$-th moment bound $\varphi(X^r) \le M_r^r$ for some $r > \frac{2 - 2\beta}{1 - 2\beta}$ (generalizing #6341's $\beta = 1/3, r = 8$), moment matching (M2) up to order $4m$, and a single higher moment $\varphi(X^{2q}) \le B^{2q}$ ($q > 2m$). Let $\Delta_{m,q}(c, B)$ be any upper bound on $|x_f^\rho - x_f^{\rho'}|$ certified by (2.4) (or $\delta_m(c) M$ if supported on $[0, M]$). Then for every $\eta \in (0, 1)$ and $\epsilon > 0$,
   $$
   \sum_\omega \sup_\rho |x_\omega^\rho - x_\omega^{\rho_*}| \le 2\left(1 + \frac{2}{\sqrt{c}\,\epsilon}\right)^{\lfloor \eta^{-2}\rfloor} \Delta_{m,q}(c, B) + M_r K_\beta^{\frac{r-1}{r}}\left(\epsilon + \frac{2}{\sqrt{c}}\,\eta^{\frac{r-2}{2r} - \beta\frac{r-1}{r}}\right). \tag{2.5}
   $$
   In particular, for any target tolerance $\tau > 0$, explicit finite parameters $(\eta, \epsilon, m, q)$ drive the right-hand side below $\tau$ without compactness or infinite-order limits.

### Proof of Theorem 2

**Parts 1 and 2.** Suppose for contradiction that $|x_1 - x_2| \ge \Delta := \delta M$ with $\delta \in (0, 1)$. In Part 2, $c x_i^{2q} \le \int t^{2q} d\nu_i(t) \le B^{2q}$ implies $x_i \le c^{-1/(2q)} B \le M$, so in both parts $x_1, x_2 \in [0, M]$. Define the quadratic map and degree-$4m$ polynomial
$$
u(t) := \frac{2(t - x_1)^2 - (M^2 + \Delta^2)}{M^2 - \Delta^2}, \qquad P(t) := \frac{T_m(u(t))^2}{T_m(u(x_1))^2}.
$$
Observe the exact properties of $P$:
1. $P(t) \ge 0$ for all $t \in \mathbb{R}$, and $P(x_1) = 1$, where $u(x_1) = -\frac{M^2 + \Delta^2}{M^2 - \Delta^2} = -\frac{1 + \delta^2}{1 - \delta^2} < -1$. Since $|T_m(-y)| = T_m(y)$ for $y \ge 1$, the denominator is $T_m\bigl(\frac{1 + \delta^2}{1 - \delta^2}\bigr)^2$.
2. For $t \in [0, M]$ with $|t - x_1| \in [\Delta, M]$, we have $\Delta^2 \le (t - x_1)^2 \le M^2$, hence $u(t) \in [-1, 1]$ and $|T_m(u(t))| \le 1$, so $P(t) \le \alpha := T_m\bigl(\frac{1 + \delta^2}{1 - \delta^2}\bigr)^{-2}$.
3. For $t \in [0, M]$ with $|t - x_1| < \Delta$, we have $u(x_1) \le u(t) < -1$. Since $T_m(|u|)$ is strictly increasing on $[1, \infty)$, $|T_m(u(t))| \le |T_m(u(x_1))|$, so $0 \le P(t) \le 1$.

Now integrate $P$ against $\nu_1$ and $\nu_2$. By (2.1) and $\deg(P) = 4m$, $\int_0^\infty P\, d\nu_1 = \int_0^\infty P\, d\nu_2$. Since $P \ge 0$ everywhere and $\nu_1(\{x_1\}) \ge c$,
$$
\int_0^\infty P\, d\nu_1 \ge c\, P(x_1) = c.
$$
On $[0, M]$, since $|x_2 - x_1| \ge \Delta$ implies $P(x_2) \le \alpha$ and $P \le 1$ on $[0, M]$,
$$
\int_{[0, M]} P\, d\nu_2 \le c\, \alpha + (1 - c) \cdot 1 = 1 - c + c\,\alpha.
$$
In Part 1, $\nu_2((M, \infty)) = 0$, so $c \le 1 - c + c\alpha$, i.e., $T_m\bigl(\frac{1+\delta^2}{1-\delta^2}\bigr)^2 = \alpha^{-1} \le \frac{c}{2c-1}$, contradicting (2.3). To obtain the closed form (2.2), set $R := \frac{1 + \delta}{1 - \delta} > 1$ and observe the exact algebraic identity
$$
\frac{1 + \delta^2}{1 - \delta^2} = \frac{1}{2}\!\left(R + R^{-1}\right) \implies T_m\!\left(\frac{1 + \delta^2}{1 - \delta^2}\right) = \frac{1}{2}\!\left(R^m + R^{-m}\right).
$$
Solving $\frac{1}{2}(R^m + R^{-m}) = A := \sqrt{\frac{c}{2c-1}} > 1$ yields $R^m = A + \sqrt{A^2 - 1} = \frac{\sqrt{c} + \sqrt{1-c}}{\sqrt{2c-1}}$, hence $\delta = \frac{R - 1}{R + 1} = \delta_m(c)$. Since $\frac{R-1}{R+1} = \tanh(\frac{1}{2}\ln R) \le \frac{1}{2}\ln R$, we also obtain $\delta_m(c) \le \frac{1}{2m}\ln\frac{\sqrt{c}+\sqrt{1-c}}{\sqrt{2c-1}}$.

In Part 2, for $t > M$ and $x_1 \in [0, M]$, we have $0 < t - x_1 \le t$. Split into two cases:
- *Case A ($t - x_1 \le M$):* Then $u(x_1) \le u(t) \le 1$, so $0 \le P(t) \le 1$. Since $T_m(u_0) = \frac{1}{2}(R^m + R^{-m}) \le R^m = (\frac{1+\delta}{1-\delta})^m$, we have $\alpha (\frac{4}{1-\delta^2})^{2m} \ge (\frac{4}{(1+\delta)^2})^{2m} > 1$, so $P(t) \le 1 < \alpha (\frac{4}{1-\delta^2})^{2m} (t/M)^{2q}$.
- *Case B ($t - x_1 > M$):* Then $1 < u(t) < \frac{2 t^2}{M^2 - \Delta^2}$. For every $u \ge 1$, $T_m(u) = \frac{1}{2}\bigl((u+\sqrt{u^2-1})^m + (u-\sqrt{u^2-1})^m\bigr) \le \frac{1}{2}((2u)^m + 1) \le (2u)^m$, so
$
P(t) \le \alpha \left(\frac{4}{1 - \delta^2}\right)^{2m} \left(\frac{t}{M}\right)^{4m} \le \alpha \left(\frac{4}{1 - \delta^2}\right)^{2m} \left(\frac{t}{M}\right)^{2q}.
$
Thus the bound holds for every $t > M$.
Integrating over $(M, \infty)$ against $\nu_2$ yields
$$
\int_{(M, \infty)} P\, d\nu_2 \le \alpha \left(\frac{4}{1 - \delta^2}\right)^{2m} \left(\frac{B}{M}\right)^{2q}.
$$
Combining with $c \le \int_{[0,M]} P\, d\nu_2 + \int_{(M,\infty)} P\, d\nu_2$ gives $2c - 1 \le \alpha\bigl[c + (\frac{4}{1-\delta^2})^{2m}(B/M)^{2q}\bigr]$, contradicting (2.4).

**Part 3 (Quantitative (M7)).**
In #6341 majority.md §4, $P$ projects onto levels with $p(e) \ge \eta$; if $m_e = |I_e|$ is the multiplicity of level $e$, then $\sum_{p(e) \ge \eta} m_e \le \eta^{-1}$, so the real dimension of $\operatorname{ran}(P)$ is $D_\eta = \sum_{p(e)\ge \eta} m_e^2 \le (\sum_{p(e)\ge\eta} m_e)^2 \le \lfloor \eta^{-2} \rfloor$. Every projected functional $P v_\rho$ lies in the closed Euclidean ball of radius $c^{-1/2}$ in $\mathbb{R}^{D_\eta}$. A maximal $\epsilon$-separated subset $\{P v_{\rho_1}, \dots, P v_{\rho_N}\}$ has disjoint open balls of radius $\epsilon/2$ contained in the ball of radius $c^{-1/2} + \epsilon/2$, so by volume comparison
$$
N \le \left(\frac{c^{-1/2} + \epsilon/2}{\epsilon/2}\right)^{D_\eta} = \left(1 + \frac{2}{\sqrt{c}\,\epsilon}\right)^{D_\eta} \le \left(1 + \frac{2}{\sqrt{c}\,\epsilon}\right)^{\lfloor \eta^{-2}\rfloor}.
$$
For each $j \in \{1, \dots, N\}$, splitting $\omega$ into the sets $f_j^+ = \{\omega : x_\omega^{\rho_j} > x_\omega^{\rho_*}\}$ and $f_j^- = \{\omega : x_\omega^{\rho_j} < x_\omega^{\rho_*}\}$ gives
$$
\sum_\omega |x_\omega^{\rho_j} - x_\omega^{\rho_*}| = (x_{f_j^+}^{\rho_j} - x_{f_j^+}^{\rho_*}) + (x_{f_j^-}^{\rho_*} - x_{f_j^-}^{\rho_j}) \le 2\,\Delta_{m,q}(c, B).
$$
Finally, by Hölder with exponents $(r, \frac{r}{r-1})$ and $p_i < \eta$ on $1 - P$ (with $\beta(r) = \frac{r-2}{2(r-1)} > \beta$ since $r > \frac{2-2\beta}{1-2\beta}$),
$$
\sum_\omega \|(1 - P) u_\omega\| \le \sum_{p_i < \eta} \sqrt{p_i}\, d_i \le \varphi(X^r)^{1/r} \left(\sum_{p_i < \eta} p_i^{\beta(r)}\right)^{\frac{r-1}{r}} \le M_r \left(\eta^{\beta(r) - \beta} K_\beta\right)^{\frac{r-1}{r}} = M_r K_\beta^{\frac{r-1}{r}} \eta^{\frac{r-2}{2r} - \beta\frac{r-1}{r}},
$$
and the same calculation without the $p_i < \eta$ cutoff gives $\sum_\omega \|u_\omega\| \le M_r K_\beta^{(r-1)/r}$. Substituting these bounds into $|x_\omega^\rho - x_\omega^{\rho_*}| \le \sum_{j=1}^N |x_\omega^{\rho_j} - x_\omega^{\rho_*}| + \epsilon \|u_\omega\| + 2 c^{-1/2}\|(1-P)u_\omega\|$ and summing over $\omega$ proves (2.5). $\square$

---

## 3. Theorem 3 — Full $(0, 1/2]$ Single-Period Obstruction Family & Period-$\ell$ Spectral-Gap Escape

### Statement

**Theorem 3.**
1. **(Sharpness of the single-period $1/2$ barrier for every rational $p_0 \in (0, 1/2]$)** For every rational $r_0 = u/v \in (0, 1/2]$ ($u, v \in \mathbb{N}$, $1 \le 2u \le v$), there exists a sequence of finite-dimensional positive self-adjoint transfers $T_{N,k}$ with $a = (\log 2)/N$, $M = k N$ ($k \ge 4$), uniformly bounded thermal sums $\sum_i p_i^\beta$ for every $\beta > 0$, identical normalized periodic word traces of **every** order $m \ge 1$ on even and odd meshes, identical clustering bounds (M3) of every order, and limiting vacuum weight
   $$
   \lim_{k \to \infty} \lim_{N \to \infty} p_0 = \frac{u}{v},
   $$
   for which no orthogonal (or even vacuum-leaking) representatives have actual inner mesh limits with non-constant outer time decay.

2. **(Period-$\ell$ spectral-gap escape for arbitrary $p_0 \in (0, 1/2]$)** Let $T$ be any positive compact self-adjoint normalized transfer with vacuum probability $p_0 \ge c_0 > 0$ at period $M$ and relative spectral gap $\theta := \lambda_1^M / \lambda_0^M = p_1 / p_0 \le \theta_0 < 1$. Then at any integer period multiple $\ell M$ ($\ell \ge 2$), the vacuum probability $p_0^{(\ell)} := \lambda_0^{\ell M} / \operatorname{Tr}(T^{\ell M})$ satisfies the exact lower bound
   $$
   p_0^{(\ell)} = \frac{1}{1 + \sum_{i \ge 1} (p_i/p_0)^\ell} \ge \frac{p_0}{p_0 + (1 - p_0)\theta^{\ell - 1}} \ge \frac{c_0}{c_0 + (1 - c_0)\theta_0^{\ell - 1}}. \tag{3.1}
   $$
   In particular, for every integer
   $$
   \ell > 1 + \frac{\ln\bigl((1 - c_0)/c_0\bigr)}{\ln(1/\theta_0)}, \tag{3.2}
   $$
   we have $p_0^{(\ell)} > 1/2$ strictly, so Theorem 2 and the majority criterion apply at period $\ell M$ (with margin $c^{(\ell)} = \frac{c_0}{c_0 + (1-c_0)\theta_0^{\ell-1}} > 1/2$). Moreover, if a two-ratio isolation witness from YM-E8 ($Q_j \ge c > 0$, $D_j \le b < 1$ at period $M$) is available, then $\theta_0 = b^{1/(j+1)} < 1$ and (3.2) applies directly.

### Proof of Theorem 3

**Part 1.** Set $a = (\log 2)/N$, $M = k N$ ($k \ge 4$), so $L_k = M a = k \log 2$ and $e^{-L_k/k} = 1/2$. Let system $A$ be a two-level transfer with energies $\{0, 1\}$ and slab $|1\rangle\langle 0|$ of width $0$, and let system $B$ have energies $\{0, 1 + 2/k\}$ and slab $|1\rangle\langle 0|$.
- On **even** $N$, form the direct sum of:
  (i) $1$ copy of $A$ at energy shift $0$ (unnormalized period-$M$ trace $1 + 2^{-k}$);
  (ii) $2$ copies of $B$ shifted by $1/k$ (each having unnormalized trace $2^{-1}(1 + 2^{-k-2})$, aggregate $1 + 2^{-k-2}$);
  (iii) when $v > 2u$, $2(v - 2u)$ spectator one-level copies shifted by $\frac{\log_2(2u)}{k}$ with zero slab (each having unnormalized weight $(2u)^{-1}$, aggregate $\frac{v - 2u}{u}$).
- On **odd** $N$, swap $A$ and $B$: $1$ copy of $B$ at shift $0$, $2$ copies of $A$ shifted by $1/k$, and the same $2(v - 2u)$ zero-slab spectators shifted by $\frac{\log_2(2u)}{k}$.

Because $2 e^{-L_k / k} = 1$, for every word built from the active slab $|1\rangle\langle 0|$ and its adjoint, the unnormalized trace on the $A$-sector is $1 \cdot \operatorname{Tr}_A(\cdots)$ on even $N$ and $2 \cdot \frac{1}{2} \operatorname{Tr}_A(\cdots)$ on odd $N$ — identical up to $O(a)$ integer rounding, and likewise for $B$. The partition function on both parities is
$$
Z = (1 + 2^{-k}) + (1 + 2^{-k-2}) + \frac{v - 2u}{u} = \frac{v}{u} + \frac{5}{4} 2^{-k},
$$
so $p_0 = 1/Z \to u/v$ as $k \to \infty$. The non-vacuum active spectra at fixed $k$ are $\{1/k, 1, 1 + 3/k\}$ (even) and $\{1/k, 1 + 2/k, 1 + 1/k\}$ (odd), whose only common point is $1/k$ (while spectators carry zero slab and shift $\frac{\log_2(2u)}{k} \to 0$). By Laplace-transform uniqueness, any common inner limit measure on $[0, \infty)$ is supported on $\{0, 1/k, \frac{\log_2(2u)}{k}\}$, so its outer limit as $k \to \infty$ is constant in $t$ and cannot match any non-constant continuum target $e^{-t}$.

**Part 2.** Since $p_i / p_0 \le p_1 / p_0 = \theta$ for all $i \ge 1$ and $\ell \ge 2$,
$$
\sum_{i \ge 1} \left(\frac{p_i}{p_0}\right)^\ell \le \theta^{\ell - 1} \sum_{i \ge 1} \frac{p_i}{p_0} = \theta^{\ell - 1} \frac{1 - p_0}{p_0}.
$$
Inverting $1 + \sum_{i \ge 1} (p_i/p_0)^\ell$ gives (3.1) directly. Since $\frac{x}{x + (1-x)\theta^{\ell-1}}$ is strictly increasing in $x \in (0, 1)$ and strictly decreasing in $\theta \in (0, 1)$, substituting $p_0 \ge c_0$ and $\theta \le \theta_0$ gives the second inequality in (3.1). Finally, $\frac{c_0}{c_0 + (1-c_0)\theta_0^{\ell-1}} > \frac{1}{2} \iff (1 - c_0)\theta_0^{\ell-1} < c_0 \iff \theta_0^{\ell-1} < \frac{c_0}{1-c_0}$, which is equivalent to (3.2). For #6341's obstruction ($c_0 = 1/2$, $\theta_0 = 1/2$), (3.2) holds already at $\ell = 2$, yielding $p_0^{(2)} \ge 2/3 > 1/2$. $\square$

---

## 4. Theorem 4 — Asymptotically Exact Two-Section TV–Affinity Bound

In #6341 sections.md §2 Eq. (2), for a finite-regulator positive slice operator $S$ on a shorter period $2 \le b < M$ with $K = S^n$ ($b = 2n$) or $K = S^n B$ ($b = 2n + 1$, $B B^* = S$), joint two-section density $p(x,y) = K(x,y)^2 / Z(b)$, marginals $p_X, p_Y$, and $p_{0,b} := \Lambda^b / Z(b) = A_b^2$, Titov proves $1 - \sqrt{p_{0,b}} \le \delta_b := \|p - p_X p_Y\|_{\mathrm{TV}} \le 3\sqrt{1 - p_{0,b}}$.

### Statement

**Theorem 4.** Under the exact hypotheses of #6341 sections.md §§1–2 (for both even $b = 2n$ and odd $b = 2n + 1$),
$$
1 - \sqrt{p_{0,b}} \le \delta_b := \|p - p_X p_Y\|_{\mathrm{TV}} \le \min\!\Bigl(\sqrt{1 - p_{0,b}} + (1 - p_{0,b}^2),\ \sqrt{1 - p_{0,b}^3}\Bigr). \tag{4.1}
$$
1. The upper bound (4.1) is **strictly smaller** than #6341's $3\sqrt{1 - p_{0,b}}$ for every $p_{0,b} \in [0, 1)$, remains $\le 1$ on the entire interval $[0, 1]$ (whereas $3\sqrt{1-p_{0,b}} > 1$ for $p_{0,b} < 8/9$), and improves the leading constant as $p_{0,b} \to 1^-$ by a factor of **$3\times$**:
   $$
   \sqrt{1 - p_{0,b}} + (1 - p_{0,b}^2) = \sqrt{1 - p_{0,b}} + O(1 - p_{0,b}).
   $$
2. **(Asymptotic optimality of leading constant $1$)** On the 2-state symmetric Markov transfer $K = \frac{1}{2}\begin{pmatrix} 1+t & 1-t \\ 1-t & 1+t \end{pmatrix}$ ($0 < t < 1$), we have exact equalities $p_{0,b} = \frac{1}{1 + t^2}$ and $\delta_b = \frac{t}{1 + t^2} = \sqrt{p_{0,b}(1 - p_{0,b})}$, so $\lim_{p_{0,b} \to 1^-} \frac{\delta_b}{\sqrt{1 - p_{0,b}}} = 1$. Hence no leading constant smaller than $1$ can hold in front of $\sqrt{1 - p_{0,b}}$.

### Proof of Theorem 4

Write the singular value decomposition of the Hilbert–Schmidt kernel $K$ ($K K^* = S^b$) as $K(x,y) = \sum_{i \ge 0} \Lambda_i^{b/2} \psi_i(x) \phi_i(y)$, where $\{\psi_i\}$ and $\{\phi_i\}$ are orthonormal in $L^2(\mu)$ and $L^2(\nu)$ ($\nu = \mu$ for even $b$, $\nu = \gamma$ for odd $b$), and $\psi_0, \phi_0 \ge 0$ (by Perron–Frobenius / positivity of $K$). Set $p_{i,b} := \Lambda_i^b / Z(b)$ so $\sum_{i \ge 0} p_{i,b} = 1$.

By orthonormality of $\{\phi_i\}$ and $\{\psi_i\}$, the exact marginals of $p(x,y) = K(x,y)^2 / Z(b)$ are
$$
p_X(x) = \frac{1}{Z(b)} \int K(x,y)^2 \, d\nu(y) = \frac{(K K^*)(x,x)}{Z(b)} = \sum_{i \ge 0} p_{i,b}\, \psi_i(x)^2 \ge p_{0,b}\, \psi_0(x)^2,
$$
and similarly
$$
p_Y(y) = \frac{(K^* K)(y,y)}{Z(b)} = \sum_{i \ge 0} p_{i,b}\, \phi_i(y)^2 \ge p_{0,b}\, \phi_0(y)^2
$$
**pointwise**. Multiplying the two pointwise inequalities yields
$$
p_X(x)\, p_Y(y) \ge p_{0,b}^2\, \psi_0(x)^2 \phi_0(y)^2 \qquad \text{pointwise}. \tag{4.2}
$$

- **First upper bound ($\sqrt{1 - p_{0,b}} + 1 - p_{0,b}^2$):** Let $q_0(x,y) := \psi_0(x)^2 \phi_0(y)^2$. Since $\mathcal{A}(p, q_0) = \int \sqrt{p\, q_0} = \frac{1}{\sqrt{Z(b)}} \langle \psi_0, K \phi_0 \rangle = \sqrt{p_{0,b}}$, the Fuchs–van de Graaf inequality gives $\|p - q_0\|_{\mathrm{TV}} \le \sqrt{1 - p_{0,b}}$. For the product-marginal difference, (4.2) implies $q_0 - p_X p_Y \le (1 - p_{0,b}^2) q_0$ pointwise, hence
  $$
  \|p_X p_Y - q_0\|_{\mathrm{TV}} = \int (q_0 - p_X p_Y)_+ \le (1 - p_{0,b}^2) \int q_0 = 1 - p_{0,b}^2.
  $$
  By the triangle inequality, $\delta_b = \|p - p_X p_Y\|_{\mathrm{TV}} \le \|p - q_0\|_{\mathrm{TV}} + \|q_0 - p_X p_Y\|_{\mathrm{TV}} \le \sqrt{1 - p_{0,b}} + (1 - p_{0,b}^2)$.

- **Second upper bound ($\sqrt{1 - p_{0,b}^3}$):** Directly from (4.2),
  $$
  \mathcal{A}(p, p_X p_Y) = \int \sqrt{p(x,y)\, p_X(x)\, p_Y(y)} \ge p_{0,b} \int \sqrt{p(x,y)}\, \psi_0(x)\phi_0(y) = p_{0,b} \sqrt{p_{0,b}} = p_{0,b}^{3/2}.
  $$
  Applying Fuchs–van de Graaf directly to $(p, p_X p_Y)$ gives $\delta_b \le \sqrt{1 - \mathcal{A}(p, p_X p_Y)^2} \le \sqrt{1 - p_{0,b}^3}$.

- **Strict improvement over $3\sqrt{1 - p_{0,b}}$:** For all $p \in [0, 1)$, $1 - p^3 = (1 - p)(1 + p + p^2) < 3(1 - p) < 9(1 - p)$, so $\sqrt{1 - p^3} < \sqrt{3}\sqrt{1 - p} < 3\sqrt{1 - p}$ strictly everywhere on $[0, 1)$.

- **Asymptotic optimality:** For $K = \frac{1}{2}\begin{pmatrix} 1+t & 1-t \\ 1-t & 1+t \end{pmatrix}$ ($0 < t < 1$), the eigenvalues are $1$ and $t$, so $Z = 1 + t^2$ and $p_{0,b} = \frac{1}{1 + t^2}$. Entrywise $p = \frac{1}{2(1+t^2)}\begin{pmatrix} (1+t)^2/2 & (1-t)^2/2 \\ (1-t)^2/2 & (1+t)^2/2 \end{pmatrix}$ with uniform marginals $p_X = p_Y = (1/2, 1/2)$. Hence
  $$
  \delta_b = \frac{1}{2}\left[2\left(\frac{(1+t)^2}{4(1+t^2)} - \frac{1}{4}\right) + 2\left(\frac{1}{4} - \frac{(1-t)^2}{4(1+t^2)}\right)\right] = \frac{t}{1 + t^2} = \sqrt{p_{0,b}(1 - p_{0,b})},
  $$
  so $\delta_b / \sqrt{1 - p_{0,b}} = \sqrt{p_{0,b}} \to 1$ as $p_{0,b} \to 1^-$. $\square$

---

## 5. Honest Scope Statement

1. All four theorems are **conditional** (Theorems 1–3) or **finite-regulator exact** (Theorem 4): none verifies the physical separated-trace, thermal-weight, phase-identification, or clustering hypotheses on the 4D Wilson YM-D15 sequence.
2. Theorem 1 weakens the thermal summability exponent from $\beta = 1/3$ to any $\beta < 1/2$ (at the cost of higher-order separated traces $H_{r}, H_{2r}$) and tightens the repair constants nearly $2\times$, but does not eliminate the need for small mesh-dependent column corrections.
3. Theorem 2 makes the majority criterion completely quantitative and finite-order (eliminating compactness and infinite-order dyadic clustering), while Theorem 3 shows that the single-period $1/2$ threshold is sharp on all of $(0, 1/2]$ and is escaped at period $\ell M$ once a spectral gap $\theta < 1$ is available.
4. Constructing actual physical lattice representatives on the 4D Wilson trajectory and closing YM-E9 unconditionally remain open.
