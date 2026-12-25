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

## 3. Theorem 3 — Full $(0, 1/2]$ Single-Period Obstruction Family & Period-$\ell$ Vacuum-Weight Amplification

### Statement

**Theorem 3.**
1. **(Sharpness of the single-period $1/2$ barrier for every rational $p_0 \in (0, 1/2]$)** For every rational $r_0 = u/v \in (0, 1/2]$ ($u, v \in \mathbb{N}$, $1 \le 2u \le v$), there exists a sequence of finite-dimensional positive self-adjoint transfers $T_{N,k}$ with simple unit vacuum, $a = (\log 2)/N$, $M = k N$ ($k \ge 4u + 4$), uniformly bounded thermal sums $\sum_i p_i^\beta$ for every $\beta > 0$, identical normalized periodic word traces **(M2)** of **every** order $m \ge 1$ on even and odd meshes, clustering bounds **(M3)** of every order $\ell \ge 1$ ($\lim_{k \to \infty} \lim_{N \to \infty} H_\ell / H_1^\ell = 1$), and limiting vacuum weight
   $$
   \lim_{k \to \infty} \lim_{N \to \infty} p_0 = \frac{u}{v},
   $$
   for which no orthogonal (or even vacuum-leaking) representatives have actual inner mesh limits with non-constant outer time decay.

2. **(Period-$\ell$ vacuum-weight amplification and conditional majority criterion at period $\ell M$)** Let $T$ be any positive compact self-adjoint normalized transfer with vacuum probability $p_0 \ge c_0 > 0$ at period $M$ and relative spectral gap $\theta := \lambda_1^M / \lambda_0^M = p_1 / p_0 \le \theta_0 < 1$. Then at any integer period multiple $\ell M$ ($\ell \ge 2$), the vacuum probability $p_0^{(\ell)} := \lambda_0^{\ell M} / \operatorname{Tr}(T^{\ell M})$ satisfies the exact lower bound
   $$
   p_0^{(\ell)} = \frac{1}{1 + \sum_{i \ge 1} (p_i/p_0)^\ell} \ge \frac{p_0}{p_0 + (1 - p_0)\theta^{\ell - 1}} \ge \frac{c_0}{c_0 + (1 - c_0)\theta_0^{\ell - 1}}. \tag{3.1}
   $$
   In particular, for every integer
   $$
   \ell > 1 + \frac{\ln\bigl((1 - c_0)/c_0\bigr)}{\ln(1/\theta_0)}, \tag{3.2}
   $$
   we have $p_0^{(\ell)} > 1/2$ strictly, with margin $c^{(\ell)} := \frac{c_0}{c_0 + (1 - c_0)\theta_0^{\ell - 1}} > 1/2$. Moreover, if a two-ratio isolation witness from YM-E8 ($Q_j \ge c > 0$, $D_j \le b < 1$ at period $M$) is available, then $\theta_0 = b^{1/(j+1)} < 1$ and (3.1)–(3.2) apply directly.

   **Conditional application of the majority criterion at period $\ell M$:** If, **in addition** to $p_0 \ge c_0$, $\theta \le \theta_0 < 1$, and (3.2), the lattice sequence satisfies the periodic word-limit hypothesis **(M2)**, the clustering bounds **(M3)**, and a uniform thermal-sum bound $S_\beta^{(\ell)} := \sum_{i \ge 0} (p_i^{(\ell)})^\beta \le K_\beta^{(\ell)}$ (for some $\beta \in (0, 1/2)$) **at period $\ell M$**, then Theorem 2 and the majority criterion of #6341 apply at period $\ell M$ with majority margin $c^{(\ell)} > 1/2$.

   *Remark (non-inheritance of (M2) at period $\ell M$; obstruction of #6341 is not broken).* Passing to period $\ell M$ boosts only the vacuum weight $p_0^{(\ell)}$ and does **not** automatically preserve the period-$M$ word limits (M2), nor does it escape or break the obstruction of #6341 (or Part 1 above). In #6341's example at period $2M$, the unshifted and shifted copies have period-$2M$ weights $1$ and $1/2$ (instead of $1$ and $1$), so the two-slab reading alternates between even and odd meshes and (M2) fails at period $2M$; the transfer operator $T_{N,k}$ itself is unchanged and has no representatives at any period.

### Proof of Theorem 3

**Part 1.** Set $\alpha_1 := \log_2(2u) \ge 1$, $\alpha_2 := \log_2(4u) = \alpha_1 + 1 \ge 2$, and $c := 2u + 2 \in \mathbb{N}$. Since $2^x > x$ for all $x > 0$, applying this to $x = \log_2(2u)$ yields $2u > \alpha_1$, so $c = 2u + 2 > \alpha_1 + 2 > \alpha_2$ and the six shift offsets are strictly ordered:
$$
0 < \alpha_1 < \alpha_2 < c < c + \alpha_1 < c + \alpha_2.
$$
Choose $a = (\log 2)/N$ and $M = k N$ with integer $k \ge 4u + 4 > c + \alpha_2$, so $L_k = M a = k \log 2$, $e^{-L_k \alpha_1 / k} = (2u)^{-1}$, and $e^{-L_k \alpha_2 / k} = (4u)^{-1}$. Let system $A$ be a two-level transfer with energies $\{0, 1\}$ and active slab $|1\rangle\langle 0|$ of width $r_{\mathrm{s}} = 0$, and let system $B$ have energies $\{0, 1 + c/k\}$ and active slab $|1\rangle\langle 0|$ of width $r_{\mathrm{s}} = 0$.
- On **even** $N$, form the direct sum of:
  (i) $1$ copy of $A$ at energy shift $0$ (ground weight $1$);
  (ii) $v - 2u$ copies of $A$ at energy shift $s_1 := \alpha_1 / k$ (each having ground weight $(2u)^{-1}$, aggregate $\frac{v - 2u}{2u}$);
  (iii) $v$ copies of $B$ at energy shift $s_1 = \alpha_1 / k$ (each having ground weight $(2u)^{-1}$, aggregate $\frac{v}{2u}$).
- On **odd** $N$, form the direct sum of:
  (i) $1$ copy of $B$ at energy shift $0$ (ground weight $1$);
  (ii) $2(v - 2u)$ copies of $B$ at energy shift $s_2 := \alpha_2 / k$ (each having ground weight $(4u)^{-1}$, aggregate $\frac{v - 2u}{2u}$);
  (iii) $2v$ copies of $A$ at energy shift $s_2 = \alpha_2 / k$ (each having ground weight $(4u)^{-1}$, aggregate $\frac{v}{2u}$).

Every copy carries its active slab $|1\rangle\langle 0|$, so the total slab $S = \bigoplus_j |1_j\rangle\langle 0_j|$ is block-diagonal across all copies. Because $s_1, s_2 > 0$, the unit eigenvalue $\lambda_0 = 1$ (energy $0$) is simple on both parities. The Hilbert-space dimension is $2(2v - 2u + 1)$ on even $N$ and $2(4v - 4u + 1)$ on odd $N$, independent of $N$ and $k$, so $\sum_i p_i^\beta \le 2(4v - 4u + 1)$ for every $\beta > 0$.

- *Partition function and vacuum weight.* On even $N$, the total $A$-sector ground weight is $1 + \frac{v - 2u}{2u} = \frac{v}{2u}$ and the total $B$-sector ground weight is $\frac{v}{2u}$. On odd $N$, the total $B$-sector ground weight is $1 + \frac{2(v - 2u)}{4u} = \frac{v}{2u}$ and the total $A$-sector ground weight is $\frac{2v}{4u} = \frac{v}{2u}$. Hence on both parities,
  $$
  Z_{\mathrm{even}} = Z_{\mathrm{odd}} = \frac{v}{2u}\bigl((1 + 2^{-k}) + (1 + 2^{-k-c})\bigr) = \frac{v}{2u}\bigl(2 + 2^{-k} + 2^{-k-c}\bigr),
  $$
  so $p_0 = 1/Z \to u/v$ as $k \to \infty$.
- *Identical periodic word traces (M2).* For any periodic word $W = T^{n_1} S^{\sigma_1} \cdots T^{n_{2m}} S^{\sigma_{2m}}$ built from $S, S^*$ with $\sum_{j=1}^{2m} n_j = M$, a copy at shift $s$ contributes $T_{\mathrm{copy}}^{n_j} = e^{-a n_j s} T_{\mathrm{base}}^{n_j}$, so the shift factors multiply around the full period to $\prod_j e^{-a n_j s} = e^{-L_k s}$. Summing over all copies gives
  $$
  \operatorname{Tr}_{\mathrm{even}}(W) = \operatorname{Tr}_{\mathrm{odd}}(W) = \frac{v}{2u}\bigl(\operatorname{Tr}_A(W) + \operatorname{Tr}_B(W)\bigr),
  $$
  so every normalized periodic word trace $Z^{-1}\operatorname{Tr}(W)$ of every order $m \ge 1$ is identical on even and odd meshes (and converges as $N \to \infty$ at fixed $k$).
- *Clustering bounds (M3) of every order $\ell \ge 1$.* Let $B_1 = S^* T^{n_*} S$ ($n_* a \to t_* > 0$) and $B_\ell = B_1 T^g \cdots T^g B_1$ ($g a \to s_g > 0$, $D_\ell = \ell n_* + (\ell - 1)g < M$). On a copy of $A$ (resp. $B$) at shift $s$, $B_1 = e^{-a n_*(s + E)} |0\rangle\langle 0|$ with $E = 1$ (resp. $E = 1 + c/k$), so $\operatorname{Tr}_{\mathrm{copy}}(T^{M - D_\ell} B_\ell) = e^{-L_k s} x^\ell$ where $x_A := e^{-a n_*}$ and $x_B := e^{-a n_*(1 + c/k)}$. Summing over all copies on either parity yields
  $$
  H_\ell = \frac{1}{Z}\cdot\frac{v}{2u}\bigl(x_A^\ell + x_B^\ell\bigr) = \frac{x_A^\ell + x_B^\ell}{2 + 2^{-k} + 2^{-k-c}}.
  $$
  The factor $v/(2u)$ cancels identically, giving for every $\ell \ge 1$:
  $$
  \frac{H_\ell}{H_1^\ell} = \frac{\bigl(2 + 2^{-k} + 2^{-k-c}\bigr)^{\ell - 1}\bigl(x_A^\ell + x_B^\ell\bigr)}{\bigl(x_A + x_B\bigr)^\ell}.
  $$
  Taking $N \to \infty$ ($x_A \to e^{-t_*}$, $x_B \to e^{-t_*(1 + c/k)}$) and then $k \to \infty$ ($x_B \to e^{-t_*}$, $2^{-k} \to 0$) yields
  $$
  \lim_{k \to \infty}\lim_{N \to \infty}\frac{H_\ell}{H_1^\ell} = \frac{2^{\ell - 1} \cdot 2 e^{-\ell t_*}}{(2 e^{-t_*})^\ell} = 1 \le 1,
  $$
  establishing (M3) for every order $\ell \ge 1$.
- *Non-existence of representatives.* At fixed $k \ge 4u + 4$, the Hamiltonian spectra are contained in
  $$
  \operatorname{Spec}(H_{\mathrm{even}}) \subseteq \left\{0,\ \frac{\alpha_1}{k},\ 1,\ 1 + \frac{\alpha_1}{k},\ 1 + \frac{c + \alpha_1}{k}\right\}, \qquad
  \operatorname{Spec}(H_{\mathrm{odd}}) \subseteq \left\{0,\ \frac{\alpha_2}{k},\ 1 + \frac{\alpha_2}{k},\ 1 + \frac{c}{k},\ 1 + \frac{c + \alpha_2}{k}\right\}.
  $$
  By the strict ordering $0 < \alpha_1 < \alpha_2 < c < c + \alpha_1 < c + \alpha_2 < k$, we have $\operatorname{Spec}(H_{\mathrm{even}}) \cap \operatorname{Spec}(H_{\mathrm{odd}}) = \{0\}$. If any sequence of representatives $\{v_{N,k}\}$ (orthogonal or vacuum-leaking) has an inner mesh limit $F_k(t) = \lim_{N \to \infty} \langle v_{N,k}, T_{N,k}^{\lfloor t/a \rfloor} v_{N,k}\rangle$ for all $t \ge 0$, then any weak-$*$ subsequential limit $\mu_k^{\mathrm{even}}$ (resp. $\mu_k^{\mathrm{odd}}$) of the spectral measures along even (resp. odd) $N$ is supported on $\operatorname{Spec}(H_{\mathrm{even}})$ (resp. $\operatorname{Spec}(H_{\mathrm{odd}})$) and has Laplace transform $F_k(t)$. By uniqueness of Laplace transforms on $[0, \infty)$, $\mu_k^{\mathrm{even}} = \mu_k^{\mathrm{odd}} =: \mu_k$, whence $\operatorname{supp}(\mu_k) \subseteq \{0\}$. Thus $F_k(t) \equiv \mu_k(\{0\})$ is constant in $t$ (identically $0$ for vacuum-orthogonal representatives), so its outer limit as $k \to \infty$ is constant in $t$ and cannot match any non-constant continuum target $e^{-t}$.

**Part 2.** Since $p_i / p_0 \le p_1 / p_0 = \theta$ for all $i \ge 1$ and $\ell \ge 2$,
$$
\sum_{i \ge 1} \left(\frac{p_i}{p_0}\right)^\ell \le \theta^{\ell - 1} \sum_{i \ge 1} \frac{p_i}{p_0} = \theta^{\ell - 1} \frac{1 - p_0}{p_0}.
$$
Inverting $1 + \sum_{i \ge 1} (p_i/p_0)^\ell$ gives (3.1) directly. Since $\frac{x}{x + (1-x)\theta^{\ell-1}}$ is strictly increasing in $x \in (0, 1)$ and strictly decreasing in $\theta \in (0, 1)$, substituting $p_0 \ge c_0$ and $\theta \le \theta_0$ gives the second inequality in (3.1). Finally, $\frac{c_0}{c_0 + (1-c_0)\theta_0^{\ell-1}} > \frac{1}{2} \iff (1 - c_0)\theta_0^{\ell-1} < c_0 \iff \theta_0^{\ell-1} < \frac{c_0}{1-c_0}$, which is equivalent to (3.2). When (M2), (M3), and the thermal-sum bound $S_\beta^{(\ell)} \le K_\beta^{(\ell)}$ also hold at period $\ell M$, all hypotheses of Theorem 2 and #6341's majority criterion are satisfied at period $\ell M$ with majority threshold $c^{(\ell)} > 1/2$. For #6341's obstruction ($c_0 = 1/2$, $\theta_0 = 1/2$) at $\ell = 2$, (3.1) gives $p_0^{(2)} \ge 2/3 > 1/2$, but on even (resp. odd) $N$ the $A$- and $B$-sectors carry period-$2M$ weights $(1, 1/2)$ (resp. $(1/2, 1)$), so $H_1^{(2M)}$ alternates between even and odd meshes and (M2) fails at period $2M$. $\square$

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
3. Theorem 2 makes the majority criterion completely quantitative and finite-order (eliminating compactness and infinite-order dyadic clustering), while Theorem 3 shows that the single-period $1/2$ threshold is sharp on all of $(0, 1/2]$ (with full (M2) and (M3) clustering) and quantifies the period-$\ell M$ vacuum-weight boost $p_0^{(\ell)} > 1/2$ under a spectral gap $\theta < 1$, which feeds into the majority criterion at period $\ell M$ only when (M2), (M3), and the thermal-sum bound also hold at period $\ell M$ (it does not break #6341's obstruction).
4. Constructing actual physical lattice representatives on the 4D Wilson trajectory and closing YM-E9 unconditionally remain open.
