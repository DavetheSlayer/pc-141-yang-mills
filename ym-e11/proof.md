# YM-E11: Universal Central-Flux Comparisons, Discrete Theta Sectors, All-Group Sharp Flatness Bounds, and Signed-Integral Wilson Transfer

**Block:** Physics Commons PC-141 · Track E · `YM-E11` (*Full physical gap for all remaining compact simple groups*)  
**Baselines:** Accepted submissions [#6411](https://github.com/OpenRSI-Foundation/physics-commons/issues/6411) (D. Titov, Dec 24, 2026) and [#5218](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218) (G. I. Rubtsov, Dec 22, 2026)  
**Scope:** Partial result on the optional cover-to-quotient comparison route of `YM-E11` across all compact simple Lie groups $\widetilde G$ (Cartan types $A_n, B_n, C_n, D_n, E_6, E_7, E_8, F_4, G_2$). This work does **not** prove an unconditional 4D continuum mass gap for any compact simple group $G$; the cover gap, the `YM-D15` physical identifications, and the continuum verification of the endpoint rate budget remain open.

---

## 0. Setting and Conventions

Let $\widetilde G$ be a compact simply connected simple Lie group, $K \le Z(\widetilde G)$ a finite central subgroup of order $q = |K|$, and $G = \widetilde G / K$ the corresponding quotient global form. (For $G_2, F_4, E_8$, $Z(\widetilde G) = \{1\}$ and the cover-to-quotient comparison is trivial.)

Work on a four-dimensional periodic hypercubic lattice $\mathbb T^4 = \prod_{\mu=0}^3 (\mathbb Z / L_\mu \mathbb Z)$ with even periods $L_\mu \ge 4$ and $V = \prod_{\mu=0}^3 L_\mu$ sites, product Haar probability measure $dU$ on oriented links, and a strictly positive continuous class plaquette weight $W : \widetilde G \to (0, \infty)$ with $W(g) = W(g^{-1})$. For a $K$-valued plaquette cochain $b = (b_p)$, define
$$
  Z_b(X) = \int X(U) \prod_p W(b_p U_p)\, dU,
$$
where $X$ is a bounded complex observable on quotient links lifted to $\widetilde G$ (hence invariant under arbitrary independent $K$-shifts on links). A cochain $b$ is *flat* ($db = 1$) if the oriented product of $b_p$ around every elementary 3-cube is $1$. As in `#6411` Part 1, $Z_b(X)$ for flat $b$ depends only on the six cohomology fluxes $a = (a_{\mu\nu})_{0 \le \mu < \nu \le 3} \in K^6$. Write $Z_0 = Z_{a=1}$ and $\mu_0(X) = Z_0(X)/Z_0(1)$.

For Wilson weights in a $d$-dimensional continuous unitary representation $\rho$ of $\widetilde G$ and bare dimensionless coupling $\beta \ge 0$:
$$
  W(g) = \exp(\beta f(g)), \qquad f(g) = \frac{1}{d}\operatorname{Re}\operatorname{Tr}\rho(g), \qquad \bar W(g) = \frac{1}{q}\sum_{z \in K} W(zg).
$$
All finite-lattice constants and comparisons below are certified in exact rational arithmetic (`fractions.Fraction`, zero floating-point operations) by `verify_certificate.py`.

---

## 1. Theorem 1 — Minimal-Reflection Flux-Subgroup Comparison, Discrete $\theta$-Sectors, and Reduced-Moment Phase-Law Domination

View the six coordinate 2-torus flux planes as the edge set $E(K_4) = \{\{\mu,\nu\} : 0 \le \mu < \nu \le 3\}$ of the complete graph $K_4$ on the four spacetime axes $\{0, 1, 2, 3\}$. For any subset $E \subseteq E(K_4)$, define the unnormalized uniform average over fluxes supported on $E$:
$$
  N_E(X) = q^{-|E|} \sum_{a \in K^E} Z_a(X), \qquad \mu_E(X) = \frac{N_E(X)}{N_E(1)}, \qquad c_E = \frac{Z_0(1)}{N_E(1)},
$$
where $a_{\mu\nu} = 1$ for $\{\mu,\nu\} \notin E$. For a subset of axes $S \subseteq \{0,1,2,3\}$, let $\Theta_i$ be site reflection in axis $i$ (with complex conjugation of values), $R_i F = (\Theta_i F) F$, and $R_S = \prod_{i \in S} R_i$ (the reflections commute on pointwise products).

### Statement (Theorem 1)

1. **(Vertex-cover minimal reflection bound)** Let $E \subseteq E(K_4)$ have vertex-cover number $\tau = \tau(E) \in \{0, 1, 2, 3\}$, and let $S \subseteq \{0, 1, 2, 3\}$ be a minimal vertex cover of $(V=\{0,1,2,3\}, E)$ with $|S| = \tau$. For any lifted quotient observable $F$ supported strictly inside the intersection of the $\tau$ chosen half-slabs (for $i \in S$) and any $u \in \mathbb C$:
   $$
     1 \le c_E \le q^{|E|}, \qquad |\mu_E(F) - u|^{2^\tau} \le \mu_E(R_S(F - u)) \le c_E\, \mu_0(R_S(F - u)).
   $$
   Exhaustively across all $2^6 = 64$ subsets $E \subseteq E(K_4)$, the distribution of $\tau(E)$ is $\{0:1,\; 1:22,\; 2:40,\; 3:1\}$; in particular **every proper subset $E \subsetneq E(K_4)$ satisfies $\tau(E) \le 2$**, and:
   - **Temporal (electric) fluxes** $E_{\mathrm{el}} = \{01, 02, 03\}$: $\tau = 1$ ($S = \{0\}$, single time reflection $R_0$), exponent **$2$**, $c_{\mathrm{el}} \le q^3$, $2$ reflected copies.
   - **Spatial (magnetic) fluxes** $E_{\mathrm{mag}} = \{12, 13, 23\}$: $\tau = 2$ ($S = \{1, 2\}$, two spatial reflections $R_2 R_1$), exponent **$4$**, $c_{\mathrm{mag}} \le q^3$, $4$ reflected copies.
   - **Any 5 fluxes** $E = E(K_4) \setminus \{23\}$: $\tau = 2$ ($S = \{0, 1\}$), exponent **$4$**, $c \le q^5$, $4$ reflected copies.
   - **All 6 fluxes** $E = E(K_4)$: $\tau = 3$ (recovering `#6411` Theorem 1 as the unique $\tau = 3$ case).

2. **(Discrete $\theta$-sector reflection positivity & Parseval sum rule)** For any character $\chi = (\chi_{\mathrm{el}}, \chi_{\mathrm{mag}}) \in \widehat{K^6} = \widehat{K^3_{\mathrm{el}}} \times \widehat{K^3_{\mathrm{mag}}}$, define the discrete $\theta$-sector functionals
   $$
     N_{(0, \chi_{\mathrm{el}})}(X) = q^{-3} \sum_{a_{\mathrm{el}} \in K^3} \chi_{\mathrm{el}}(a_{\mathrm{el}}) Z_{(0, a_{\mathrm{el}})}(X), \qquad
     N_{(\mathrm{mag}, \chi_{\mathrm{el}})}(X) = q^{-6} \sum_{a_{\mathrm{mag}} \in K^3} \sum_{a_{\mathrm{el}} \in K^3} \chi_{\mathrm{el}}(a_{\mathrm{el}}) Z_{(a_{\mathrm{mag}}, a_{\mathrm{el}})}(X),
   $$
   and $N_\chi(X) = q^{-6} \sum_{a \in K^6} \chi(a) Z_a(X)$. Then:
   - *(Time-cut positivity & Parseval)* For every $\chi_{\mathrm{el}} \in \widehat{K^3}$ and every $F$ in the positive-time half-slab, $0 \le N_{(0, \chi_{\mathrm{el}})}(R_0 F) \le Z_0(R_0 F)$ and $\sum_{\chi_{\mathrm{el}} \in \widehat{K^3}} N_{(0, \chi_{\mathrm{el}})}(R_0 F) = Z_0(R_0 F)$. Whenever $N_{(0, \chi_{\mathrm{el}})}(1) > 0$,
     $$
       |\mu_{(0, \chi_{\mathrm{el}})}(F) - u|^2 \le \frac{Z_0(1)}{N_{(0, \chi_{\mathrm{el}})}(1)}\, \mu_0(R_0(F - u)).
     $$
   - *(Spatial-averaged electric $\theta$-sector)* Whenever $N_{(\mathrm{mag}, \chi_{\mathrm{el}})}(1) > 0$ and $F$ lies in the intersection of the $(0, 1, 2)$ half-slabs,
     $$
       |\mu_{(\mathrm{mag}, \chi_{\mathrm{el}})}(F) - u|^8 \le \left(\frac{Z_0(1)}{N_{(\mathrm{mag}, \chi_{\mathrm{el}})}(1)}\right)^4 \mu_0(R_2 R_1 R_0(F - u)).
     $$
   - *(Global $\ell^2$-Parseval bound over all $q^6$ discrete $\theta$-angles)* For every $F$ in the intersection of the $(1, 2, 3)$ half-slabs,
     $$
       \sum_{\chi \in \widehat{K^6}} \left|\frac{N_\chi(F)}{Z_0(1)}\right|^2 = q^{-6} \sum_{a \in K^6} \left|\frac{Z_a(F)}{Z_0(1)}\right|^2 \le \mu_0(R_3 R_2 R_1 F)^{1/4}.
     $$

3. **(Reduced-moment phase-law domination)** Under the mixed-limit setting of `#6411` Theorem 3 on a probability space $(X, \nu)$ with phase values $v_F(x) = \omega_x(F)$, for any flux subset $E \subseteq E(K_4)$ with vertex-cover number $\tau = \tau(E) \ge 1$, assume:
   - the span of $v_F$ is dense in $L^{4^\tau}(\nu)$ and contained in $L^{4^\tau}(\nu)$;
   - for each $F$, $v_{R_S F} \to |v_F|^{2^\tau}$ in $L^{2^\tau}(\nu)$ as the $\tau$ reflection cuts recede successively.
   Then every simultaneous accumulation functional $\ell_E$ of $\mu_E$ is represented by a probability density $h_E$ on $(X, \nu)$ satisfying
   $$
     \ell_E(F) = \int h_E v_F\, d\nu, \qquad 0 \le h_E \le c_{E,*} \le q^{|E|} \quad \nu\text{-a.e.}
   $$
   In particular, electric fluxes ($\tau = 1$) require only **$L^4(\nu)$ density and $L^2(\nu)$ clustering** ($16\times$ lower moment order than `#6411`'s $L^{64}$), and magnetic fluxes ($\tau = 2$) require only **$L^{16}(\nu)$ density and $L^4(\nu)$ clustering** ($4\times$ lower moment order).

### Proof of Theorem 1

**Part 1.** At a single site-reflection plane in direction $i \in S$, split $E$ into tangential pairs $J = \{e \in E : i \notin e\}$ and normal pairs $E_\perp = \{e \in E : i \in e\}$. Placing the normal seams in the last step of the returning half adjacent to the cut, the boundary Haar-measure-preserving shifts $S_{a_\perp}$ form a unitary representation of $K^{E_\perp}$ on $L^2(dA\,dB)$. Their uniform average $P = q^{-|E_\perp|} \sum_{a_\perp \in K^{E_\perp}} S_{a_\perp}$ is an orthogonal projection ($P^* = P = P^2$), so for fixed tangential fluxes $a_J$,
$$
  q^{-|E_\perp|} \sum_{a_\perp} Z_{(a_J, a_\perp)}((\Theta_i H) F) = \langle P v_H, P v_F \rangle.
$$
Averaging over $a_J \in K^J$ preserves positivity and yields the two single-cut inequalities
$$
  0 \le N_E(R_i F) \le N_J(R_i F), \qquad |N_E(F)|^2 \le N_E(1)\, N_E(R_i F).
$$
Iterating the second inequality $|S| = \tau$ times along $i \in S$ while keeping all fluxes in $E$ gives $|\mu_E(F)|^{2^\tau} \le \mu_E(R_S F)$. Because $R_S F$ is a reflected square for every $i \in S$, applying the first inequality successively for each $i \in S$ erases every flux pair incident to $i$. Since $S$ is a vertex cover of $E$, no flux pair in $E$ remains after all $\tau$ steps, giving $N_E(R_S F) \le Z_0(R_S F)$ and hence $\mu_E(R_S F) \le c_E \mu_0(R_S F)$. Setting $F = 1$ gives $N_E(1) \le Z_0(1)$, while retaining only $a = 1$ gives $N_E(1) \ge q^{-|E|} Z_0(1)$, so $1 \le c_E \le q^{|E|}$. Replacing $F$ by $F - u$ gives the centered form. If any edge $\{w, z\} \notin E$, then $\{0,1,2,3\} \setminus \{w, z\}$ is a 2-vertex cover of $E$, proving $\tau(E) \le 2$ for every proper subset $E \subsetneq E(K_4)$.

**Part 2.** At the time cut $i = 0$, the temporal shifts $S_{a_{\mathrm{el}}}$ form a unitary representation of $K^3$ on $L^2(dA\,dB)$. For any character $\chi_{\mathrm{el}} \in \widehat{K^3}$, the operator
$$
  P_{\chi_{\mathrm{el}}} = q^{-3} \sum_{a_{\mathrm{el}} \in K^3} \overline{\chi_{\mathrm{el}}(a_{\mathrm{el}})} S_{a_{\mathrm{el}}}
$$
satisfies $P_{\chi_{\mathrm{el}}}^* = P_{\chi_{\mathrm{el}}} = P_{\chi_{\mathrm{el}}}^2$, $P_{\chi_{\mathrm{el}}} P_{\psi_{\mathrm{el}}} = 0$ for $\chi_{\mathrm{el}} \ne \psi_{\mathrm{el}}$, and $\sum_{\chi_{\mathrm{el}}} P_{\chi_{\mathrm{el}}} = I$. Hence for any fixed $a_{\mathrm{mag}} \in K^3$,
$$
  N_{(a_{\mathrm{mag}}, \chi_{\mathrm{el}})}(R_0 F) = \langle P_{\chi_{\mathrm{el}}} v_F, P_{\chi_{\mathrm{el}}} v_F \rangle \ge 0, \qquad
  \sum_{\chi_{\mathrm{el}} \in \widehat{K^3}} N_{(a_{\mathrm{mag}}, \chi_{\mathrm{el}})}(R_0 F) = \langle v_F, v_F \rangle = Z_{(a_{\mathrm{mag}}, 0)}(R_0 F).
$$
Setting $a_{\mathrm{mag}} = 0$ and applying Cauchy–Schwarz $|\langle P_{\chi_{\mathrm{el}}} v_1, P_{\chi_{\mathrm{el}}} v_F \rangle|^2 \le \|P_{\chi_{\mathrm{el}}} v_1\|^2 \|P_{\chi_{\mathrm{el}}} v_F\|^2$ proves the single-reflection electric $\theta$-sector bound. Averaging positively over $a_{\mathrm{mag}} \in K^3$ gives $0 \le N_{(\mathrm{mag}, \chi_{\mathrm{el}})}(R_0 F) \le N_{(\mathrm{mag}, 0)}(R_0 F)$ and $|N_{(\mathrm{mag}, \chi_{\mathrm{el}})}(F)|^2 \le N_{(\mathrm{mag}, \chi_{\mathrm{el}})}(1)\, N_{(\mathrm{mag}, 0)}(R_0 F)$. Since $R_0 F$ remains inside the spatial half-slabs for axes $1, 2$, applying Part 1 with $E = E_{\mathrm{mag}}$ ($\tau = 2$, $S = \{1, 2\}$) to $G = R_0 F$ gives
$$
  N_{(\mathrm{mag}, 0)}(R_0 F)^4 \le N_{(\mathrm{mag}, 0)}(1)^3\, Z_0(R_2 R_1 R_0 F) \le Z_0(1)^3\, Z_0(R_2 R_1 R_0 F).
$$
Combining the two displays and dividing by $N_{(\mathrm{mag}, \chi_{\mathrm{el}})}(1)^8$ yields the spatial-averaged electric $\theta$-sector bound. Finally, by Plancherel/Parseval on the finite abelian group $K^6$ together with the single-flux bound $|Z_a(F)/Z_0(1)|^8 \le \mu_0(R_3 R_2 R_1 F)$ (`#6411` Eq. (4)),
$$
  \sum_{\chi \in \widehat{K^6}} \left|\frac{N_\chi(F)}{Z_0(1)}\right|^2 = q^{-6} \sum_{a \in K^6} \left|\frac{Z_a(F)}{Z_0(1)}\right|^2 \le \mu_0(R_3 R_2 R_1 F)^{1/4}.
$$

**Part 3.** Let $p = 2^\tau \in \{2, 4, 8\}$. Passing to the regulator and cluster limits in Part 1 gives $|\ell_E(F)| \le c_{E,*}^{1/p} \|v_F\|_p$. Since $L^{p^2}(\nu)$ is dense in $L^p(\nu)$ on a probability space, Riesz duality produces $h_E \in L^{p/(p-1)}(\nu)$ with $\ell_E(F) = \int h_E v_F\, d\nu$. Before clustering, $0 \le \int h_E v_{R_S F}\, d\nu \le c_{E,*} \int v_{R_S F}\, d\nu$. Since $v_{R_S F} \to |v_F|^p$ in $L^p(\nu)$ and $h_E \in L^{p/(p-1)}(\nu)$, Hölder's inequality passes to $0 \le \int h_E |v_F|^p\, d\nu \le c_{E,*} \int |v_F|^p\, d\nu$. For any measurable $A \subseteq X$, pick $v_{F_j} \to \mathbf{1}_A$ in $L^{p^2}(\nu)$. By the elementary inequality
$$
  \||f|^p - |g|^p\|_p \le p (\|f\|_{p^2} + \|g\|_{p^2})^{p-1} \|f - g\|_{p^2},
$$
we have $|v_{F_j}|^p \to \mathbf{1}_A$ in $L^p(\nu)$, hence $0 \le \int_A h_E\, d\nu \le c_{E,*} \nu(A)$ for every measurable $A$. Since $\ell_E(1) = 1$, $0 \le h_E \le c_{E,*} \le q^{|E|}$ $\nu$-a.e. $\square$

---

## 2. Theorem 2 — Universal All-Coupling Single-Face Extremum Across Compact Simple Lie Groups

Define the unnormalized relative reweighting factor $R_\beta(U) = \mathbb E_{b\ \mathrm{unif.\ flat}} \prod_p \frac{W(b_p U_p)}{\bar W(U_p)} = q^{3(V-1)} \mathbb P_\beta(db = 1 \mid U)$, and expand the normalized single-face weight in characters of $K$:
$$
  \frac{W(z U_p)}{\bar W(U_p)} = \sum_{\chi \in \widehat K} h_\chi(U_p; \beta)\, \chi(z), \qquad h_\chi(U_p; \beta) = \frac{\sum_{z \in K} \overline{\chi(z)}\, W(z U_p)}{\sum_{z \in K} W(z U_p)}.
$$

### Statement (Theorem 2)

For **every $\beta \ge 0$**, **every face matrix $U_p \in \widetilde G$**, and **every character $\chi \in \widehat K$**, the simultaneous single-face extremum $|h_\chi(U_p; \beta)| \le h_\chi(I; \beta)$ holds — and therefore
$$
  \sup_U |R_\beta(U) - 1| = R_\beta(\mathbf{1}) - 1, \qquad
  \sup_U \mathbb P_\beta(db = 1 \mid U) = \mathbb P_\beta(db = 1 \mid \mathbf{1})
$$
at every coupling $\beta \ge 0$ — in all four universal center families below, covering **every compact simple Lie group in Cartan types $B_n, C_n, D_n, E_6, E_7$ and all $SU(2k)/\mathbb Z_2$, $SU(3k)/\mathbb Z_3$, $SU(4k)/\mathbb Z_4$**:

1. **($K = \mathbb Z_2$ with $\rho(z_0) = -I_d$)** Covers $Sp(n) \to PSp(n)$ ($\mathbb C^{2n}$), $\mathrm{Spin}(2n+1) \to SO(2n+1)$ (spinor $\Delta$), $\mathrm{Spin}(2n) \to SO(2n), \mathrm{Ss}(4k)$ (half-spinor $\Delta_\pm$), $E_7 \to E_7/\mathbb Z_2$ ($\mathbf{56}$), and $SU(2k) \to SU(2k)/\mathbb Z_2$ ($\mathbb C^{2k}$):
   $$
     |h_1(U_p; \beta)| = |\tanh(\beta u_p)| \le \tanh(\beta) = \eta_{\mathbb Z_2}(\beta), \qquad u_p = f(U_p) \in [-1, 1].
   $$

2. **($K = \mathbb Z_3$ on the entire unit disk $|u_p| \le 1$, $\rho(\zeta) = \zeta I_d$)** Covers **$E_6 \to E_6/\mathbb Z_3$ ($\mathbf{27}$)** and **all $SU(3k) \to SU(3k)/\mathbb Z_3$ ($\mathbb C^{3k}$)** (removing `#6411`'s $u_p \in \Delta_3$ restriction):
   $$
     |h_{\pm 1}(U_p; \beta)| \le \frac{e^{3\beta |u_p|/2} - 1}{e^{3\beta |u_p|/2} + 2} \le \frac{e^{3\beta/2} - 1}{e^{3\beta/2} + 2} = \eta_{\mathbb Z_3}(\beta), \qquad u_p = \frac{1}{d}\operatorname{Tr}\rho(U_p) \in \mathbb D.
   $$

3. **($K = \mathbb Z_4$ on the entire unit disk $|u_p| \le 1$, $\rho(i) = i I_d$)** Covers **all $\mathrm{Spin}(4k+2) \to PSO(4k+2)$** (half-spinor $\Delta_+$) and **all $SU(4k) \to SU(4k)/\mathbb Z_4$ ($\mathbb C^{4k}$)**:
   $$
     |h_{\pm 1}(U_p; \beta)| \le \tanh(\beta/2), \qquad |h_2(U_p; \beta)| \le \tanh^2(\beta/2).
   $$

4. **($K = \mathbb Z_2 \times \mathbb Z_2$ on $\Delta = \Delta_+ \oplus \Delta_-$)** Covers **all $\mathrm{Spin}(4k) \to PSO(4k)$** ($k \ge 2$):
   $$
     |h_{(1,0)}(U_p; \beta)|,\, |h_{(0,1)}(U_p; \beta)| \le \tanh(\beta/2), \qquad |h_{(1,1)}(U_p; \beta)| \le \tanh^2(\beta/2).
   $$

5. **(General $SU(N)/\mathbb Z_m$ defect scale, all $m \ge 2$)** For any $m \mid N$ in the defining representation of $SU(N)$, $S_m(\beta) = \sum_{j=0}^{m-1} e^{-2\beta \sin^2(\pi j / m)}$ satisfies $S_m(\beta)^{-6V} \le \sup_U \mathbb P_\beta(db = 1 \mid U) \le S_m(\beta)^{-3(V-1)}$, so as $V \to \infty$ the supremum vanishes iff $V e^{-2\beta \sin^2(\pi/m)} \to \infty$ and tends to $1$ iff $V e^{-2\beta \sin^2(\pi/m)} \to 0$ (critical scale $\beta_{\mathrm{crit}}(V; m) = \frac{\log V}{2\sin^2(\pi/m)}$).

### Proof of Theorem 2

Once $|h_\chi(U_p; \beta)| \le h_\chi(I; \beta)$ holds for all $\chi \in \widehat K$ with $h_\chi(I; \beta) \ge 0$, expanding the product in $R_\beta(U)$ over surviving closed 2-chains $s \in \mathcal D$ (as in `#6411` Part 3b §2) and applying the triangle inequality after subtracting $s = 0$ immediately gives $|R_\beta(U) - 1| \le R_\beta(\mathbf{1}) - 1$, and multiplying by $q^{-3(V-1)}$ gives $\mathbb P_\beta(db = 1 \mid U) \le \mathbb P_\beta(db = 1 \mid \mathbf{1})$. It therefore suffices to prove the single-face bounds (1)–(4).

**Case 1 ($K = \mathbb Z_2$).** Since $\rho(z_0) = -I_d$, $f(z_0 U_p) = -u_p$, so $W(z_0 U_p) = e^{-\beta u_p}$, $\bar W(U_p) = \cosh(\beta u_p)$, and $h_1(U_p; \beta) = \tanh(\beta u_p)$. Since $|u_p| \le 1$ and $\tanh$ is odd and increasing, $|h_1| \le \tanh(\beta) = h_1(I; \beta)$.

**Case 2 ($K = \mathbb Z_3$ on the entire unit disk $\mathbb D$).** Write $u_p = r e^{i\theta}$ with $r \in [0, 1]$. The case $r = 0$ or $\beta = 0$ is trivial ($h_{\pm 1} = 0$). Fix $r \in (0, 1]$ and $\beta > 0$. By $\mathbb Z_3$ and complex-conjugation symmetry, we may assume $\theta \in [0, \pi/3]$. Set $\lambda_j = r\cos(\theta + 2\pi j/3)$ for $j = 0, 1, 2$ and $a_j = e^{\beta \lambda_j}$. Since $\lambda_0 + \lambda_1 + \lambda_2 = 0$, we have $a_0 a_1 a_2 = 1$, and with $X = a_0 + a_1 + a_2$, $Y = a_0^{-1} + a_1^{-1} + a_2^{-1} = a_0 a_1 + a_1 a_2 + a_2 a_0$:
$$
  |h_{\pm 1}(r e^{i\theta}; \beta)|^2 = \frac{|a_0 + \zeta^{-1} a_1 + \zeta^{-2} a_2|^2}{X^2} = \frac{X^2 - 3Y}{X^2} = 1 - \frac{3Y}{X^2}.
$$
On $\theta \in (0, \pi/3)$, we have $\lambda_0 > \lambda_2 > \lambda_1$, so $u := a_0 / a_2 > 1$ and $v := a_2 / a_1 > 1$. Moreover,
$$
  \log u = \beta(\lambda_0 - \lambda_2) = \sqrt{3}\,\beta r \sin(\tfrac{\pi}{3} - \theta), \qquad
  \log v = \beta(\lambda_2 - \lambda_1) = \sqrt{3}\,\beta r \sin(\theta),
$$
while $-\lambda_0' = r\sin\theta$, $-\lambda_1' = r\sin(\frac{\pi}{3} - \theta)$, and $\lambda_2' = (-\lambda_0') + (-\lambda_1')$. Differentiating $\log(X^2/Y)$ with respect to $\theta$ gives
$$
  -\frac{XY}{\beta}\frac{\partial}{\partial\theta}\log\frac{X^2}{Y}
  = \sum_{j=0}^2 (-\lambda_j') M_j
  = r\sin\theta\,(M_0 - M_2) - r\sin(\tfrac{\pi}{3} - \theta)\,(M_2 - M_1),
$$
where $M_j := 2 a_j Y + X / a_j$ (note the plus sign from $-(Y'/Y) = +\beta \sum \lambda_j' / a_j Y$). Expressing $M_j$ in terms of $u = a_0/a_2 > 1$ and $v = a_2/a_1 > 1$ yields
$$
  M_0 - M_2 = (u - 1)\!\left(2v + 1 + \frac{1}{u} - \frac{1}{uv}\right), \qquad
  M_2 - M_1 = (v - 1)\!\left(1 - u + \frac{1}{v} + \frac{2}{uv}\right).
$$
Substituting $\sin\theta / \sin(\frac{\pi}{3} - \theta) = \log v / \log u$, it suffices to show $\frac{M_0 - M_2}{\log u} > 3 > \frac{M_2 - M_1}{\log v}$ for all $u, v > 1$:
- Since $\frac{u - 1}{\log u} > 1$ and $2v + 1 + \frac{1}{u}(1 - \frac{1}{v}) > 3$, we have $\frac{M_0 - M_2}{\log u} > 3$.
- Since $1 - u < 0$ and $\frac{2}{uv} < \frac{2}{v}$, we have $1 - u + \frac{1}{v} + \frac{2}{uv} < \frac{3}{v}$, so $\frac{M_2 - M_1}{\log v} < \frac{3(v - 1)}{v\log v} = \frac{3(1 - 1/v)}{\log v} < 3$ (as $\log v > 1 - 1/v$ for $v > 1$).

Hence $\frac{\partial}{\partial\theta}\log(X^2/Y) < 0$ on $(0, \pi/3)$, so $|h_{\pm 1}(r e^{i\theta}; \beta)| \le |h_{\pm 1}(r; \beta)| = \frac{e^{3\beta r/2} - 1}{e^{3\beta r/2} + 2}$, which is strictly increasing in $r \in [0, 1]$ and bounded by $\eta_{\mathbb Z_3}(\beta)$.

**Case 3 ($K = \mathbb Z_4$ on the entire unit disk $\mathbb D$).** Write $\beta u_p = a + i b$ with $a, b \in \mathbb R$ and $a^2 + b^2 \le \beta^2$. The four weights are $e^{\pm a}, e^{\pm b}$, so $\bar W(U_p) = \frac{1}{2}(\cosh a + \cosh b)$, and
$$
  h_2(U_p; \beta) = \frac{\cosh a - \cosh b}{\cosh a + \cosh b}, \qquad
  h_1(U_p; \beta) = \overline{h_3(U_p; \beta)} = \frac{\sinh a + i\sinh b}{\cosh a + \cosh b}.
$$
- For $r = 2$: since $1 \le \cosh a, \cosh b \le \cosh\beta$, $|h_2| \le \frac{\cosh\beta - 1}{\cosh\beta + 1} = \tanh^2(\beta/2) = h_2(I; \beta)$.
- For $r = \pm 1$: $|h_1|^2 = \frac{\cosh^2 a + \cosh^2 b - 2}{(\cosh a + \cosh b)^2} = 1 - \frac{2(\cosh a \cosh b + 1)}{(\cosh a + \cosh b)^2}$. Now:
  1. $(\cosh a - 1)(\cosh b - 1) \ge 0 \implies \cosh a + \cosh b \le \cosh a \cosh b + 1$.
  2. Since $g(x) = \cosh\sqrt{x} - 1 = \sum_{n=1}^\infty \frac{x^n}{(2n)!}$ has strictly positive power-series coefficients, it is superadditive on $[0, \infty)$: $(\cosh a - 1) + (\cosh b - 1) = g(a^2) + g(b^2) \le g(a^2 + b^2) \le g(\beta^2) = \cosh\beta - 1$, so $\cosh a + \cosh b \le \cosh\beta + 1$.
  3. Multiplying (1) and (2) gives $(\cosh a + \cosh b)^2 \le (\cosh\beta + 1)(\cosh a \cosh b + 1)$, hence
     $$
       |h_1(U_p; \beta)|^2 \le 1 - \frac{2}{\cosh\beta + 1} = \tanh^2(\beta/2) = h_1(I; \beta)^2.
     $$

**Case 4 ($K = \mathbb Z_2 \times \mathbb Z_2$ on $\Delta_+ \oplus \Delta_-$).** Let $u_\pm = \frac{1}{2^{2k-1}}\operatorname{Re}\operatorname{Tr}_{\Delta_\pm}(U_p) \in [-1, 1]$. For $z = (\varepsilon_+, \varepsilon_-) \in \{\pm 1\}^2 \cong \mathbb Z_2 \times \mathbb Z_2$, $f(z U_p) = \frac{1}{2}(\varepsilon_+ u_+ + \varepsilon_- u_-)$, so $W(z U_p) = e^{\frac{\beta}{2}\varepsilon_+ u_+} e^{\frac{\beta}{2}\varepsilon_- u_-}$ and $\bar W(U_p) = \cosh(\frac{\beta}{2} u_+) \cosh(\frac{\beta}{2} u_-)$. Thus
$$
  \frac{W(z U_p)}{\bar W(U_p)} = \bigl(1 + \varepsilon_+ \tanh(\tfrac{\beta}{2} u_+)\bigr)\bigl(1 + \varepsilon_- \tanh(\tfrac{\beta}{2} u_-)\bigr),
$$
and every Fourier coefficient is bounded by its value at $u_+ = u_- = 1$.

**Case 5 (General $SU(N)/\mathbb Z_m$).** For $z_j = e^{2\pi i j/m} I_N$, $1 - f(z_j) = 1 - \cos(2\pi j/m) = 2\sin^2(\pi j/m)$, so Theorem 4 of `#6411` yields $S_m(\beta)^{-6V} \le \sup_U \mathbb P_\beta(db = 1 \mid U) \le S_m(\beta)^{-3(V-1)}$ with $S_m(\beta) = 1 + 2 e^{-2\beta \sin^2(\pi/m)} + \cdots$ ($1 + e^{-2\beta}$ for $m=2$), giving the stated crossover. $\square$

---

## 3. Theorem 3 — 10-Face Closed-Chain Gap, Exact Degree $D = 78$, Fuss–Catalan Cluster Bounds, and Sharp Two-End Asymptotics

### Statement (Theorem 3)

On any 4D periodic torus $\mathbb T^4$ with all periods $L_\mu \ge 4$ and any finite abelian group $K$ of order $q \ge 2$:

1. **(10-face closed 2-chain gap)** Every connected nonzero closed $K$-valued 2-chain on $\mathbb T^4$ has support size $n = 6$ (an elementary 3-cube boundary with a constant nonzero coefficient in $K \setminus \{0\}$) or **$n \ge 10$**. No closed 2-chain of size $7, 8,$ or $9$ exists over any finite abelian group $K$, and size $10$ is attained (two adjacent elementary 3-cubes sharing one face).

2. **(Exact 4D lattice exclusion degrees & Fuss–Catalan subtree bound)**
   - Every elementary 3-cube shares an edge with **exactly $D = 78$** other elementary 3-cubes (improving `#6411`'s $D = 132$ by $1.69\times$) and shares a face with exactly $D_{\mathrm{face}} = 18$ others.
   - Every plaquette has $\Delta = 20$ edge-neighbors. The number of connected plaquette sets of size $n \ge 2$ containing a fixed plaquette is at most the Fuss–Catalan count
     $$
       r_n = \frac{20}{18n + 2}\binom{19n}{n - 1} < \frac{20 n}{(18n + 2)(18n + 1)}\,\rho^n, \qquad
       \rho = \frac{19^{19}}{18^{18}} < \frac{503}{10} = 50.3.
     $$

3. **(Sharp two-end uniform asymptotics for all four universal families $K \in \{\mathbb Z_2, \mathbb Z_3, \mathbb Z_4, \mathbb Z_2 \times \mathbb Z_2\}$)**
   Let $m_K = 1$ for $K = \mathbb Z_2$ and $m_K = 2$ for $K \in \{\mathbb Z_3, \mathbb Z_4, \mathbb Z_2 \times \mathbb Z_2\}$. Let $\eta = \eta_K(\beta)$ be the dominant nontrivial Fourier coefficient ($\tanh\beta$ for $\mathbb Z_2$, $\frac{e^{3\beta/2}-1}{e^{3\beta/2}+2}$ for $\mathbb Z_3$, $\tanh(\beta/2)$ for $\mathbb Z_4, \mathbb Z_2 \times \mathbb Z_2$), and let $w_K(\beta) = \sum_{\chi \ne 1} h_\chi(I; \beta)$ ($\eta$ for $\mathbb Z_2$, $2\eta$ for $\mathbb Z_3$, $2\eta + \eta^2$ for $\mathbb Z_4, \mathbb Z_2 \times \mathbb Z_2$). Then uniformly over all even periods $L_\mu \ge 4$, whenever $\frac{503}{10} w_K(\beta) < 1$:
   $$
     4 \log\!\left(1 + \frac{m_K \eta^6}{(1 + m_K \eta^6)^{78}}\right)
     \le \frac{1}{V} \log R_\beta(\mathbf{1})
     \le 4 m_K \eta^6 + 4 \delta_K \eta^{12} + \frac{60}{16471} \frac{\bigl(\frac{503}{10} w_K(\beta)\bigr)^{10}}{1 - \frac{503}{10} w_K(\beta)},
   $$
   where $\delta_K = 0$ for $K = \mathbb Z_2, \mathbb Z_3$ and $\delta_K = 1$ for $K = \mathbb Z_4, \mathbb Z_2 \times \mathbb Z_2$.
   - For $SU(3)$ and $E_6$ ($K = \mathbb Z_3$, $w = 2\eta$): the convergence domain is **$\eta < \frac{5}{503} \approx 0.00994$** ($7.95\times$ wider than `#6411`'s $\eta < 1/800$), the remainder is **$O(\eta^{10})$** (vs $O(\eta^7)$), and at $\eta = 1/1000$ the remainder is **$> 3.65 \times 10^{10}\times$ sharper** than `#6411` Eq. (13).
   - At weak coupling ($\beta \to \infty$), with $x_K = e^{-\beta \Delta_K}$ ($\Delta_{\mathbb Z_2} = 2$, $\Delta_{\mathbb Z_3} = 3/2$, $\Delta_{\mathbb Z_4} = \Delta_{\mathbb Z_2^2} = 1$) and $w_K^{\mathrm{wc}} = x$ ($\mathbb Z_2$), $2x$ ($\mathbb Z_3$), $2x + x^2$ ($\mathbb Z_4, \mathbb Z_2^2$):
     $$
       \frac{1}{V}\log \sup_U \mathbb P_\beta(db = 1 \mid U) = -6 \log S_K(\beta) + 4 m_K x_K^6 + O(x_K^{10})
     $$
     uniformly in the periods (3 full orders sharper than `#6411` Eq. (18)'s $O(x^7)$). In the scaling limit $V \to \infty$, $V x_K \to b \in [0, \infty)$,
     $$
       \sup_U \mathbb P_\beta(db = 1 \mid U) \to e^{-6 m_K b} = \begin{cases} e^{-6b} & (K = \mathbb Z_2), \\ e^{-12b} & (K \in \{\mathbb Z_3, \mathbb Z_4, \mathbb Z_2 \times \mathbb Z_2\}). \end{cases}
     $$

### Proof of Theorem 3

**Part 1 (10-face gap).** Let $s$ be a connected nonzero closed $K$-valued 2-chain on $\mathbb T^4$ ($L_\mu \ge 4$) of support size $n \le 9$. Choose a direction $d \in \{0, 1, 2, 3\}$ contained in at least one face of $s$, and let $m \ge 1$ be the number of occupied unit layers in direction $d$. In each occupied layer, conservation at edges parallel to $d$ forces the faces containing $d$ to cut the transverse 3-torus $\mathbb T^3$ in a nonzero closed 1-chain. Since $\mathbb T^3$ ($L_\mu \ge 4$) is simple and bipartite with girth $4$, every nonzero closed 1-chain has at least $4$ edges.
- If $m \ge 2$: there are at least $4m \ge 8$ vertical faces. Since $m \le \lfloor 9/4 \rfloor = 2 < 4 \le L_d$, the occupied layers cannot wrap around direction $d$, so there are at least two distinct boundary slices separating occupied from empty layers. Each boundary slice carries a nonzero closed 1-chain that must be canceled by at least $1$ tangential cap face, giving $n \ge 4m + 2 \ge 10$, contradiction.
- If $m = 1$: let $v \ge 4$ be the number of vertical faces (forming a closed 1-chain $C$ in $\mathbb T^3$) and $c_1, c_2 \ge 1$ the numbers of cap faces in the two distinct end slices, with $v + c_1 + c_2 = n \le 9$.
  - $v = 4$: $C$ is a 4-cycle in $\mathbb T^3$. A winding 4-cycle (when $L_i = 4$) is homologically nontrivial in $H_1(\mathbb T^3; K)$ and cannot bound any 2-chain $T_i$, so $C$ must be the boundary of a single unit square $Q$. For either cap $T_i$ with $\partial T_i = \partial Q$, consider the closed 2-chain $T_i - Q$ in $\mathbb T^3$: if $Q \notin \operatorname{supp} T_i$, then $T_i - Q$ is a nonzero closed 2-chain of size $c_i + 1$, hence $c_i + 1 \ge 6 \implies c_i \ge 5$; if $Q \in \operatorname{supp} T_i$ with the same coefficient as $Q$, then $T_i - Q$ has size $c_i - 1$, so either $c_i = 1$ ($T_i = Q$) or $c_i - 1 \ge 6 \implies c_i \ge 7$; if $Q \in \operatorname{supp} T_i$ with a different coefficient, then $T_i - Q$ is a nonzero closed 2-chain of size $c_i \ge 6$. Thus $c_i \in \{1\} \cup \{5, 6, \dots\}$. If $(c_1, c_2) = (1, 1)$, then $s$ is an elementary 3-cube boundary ($n = 6$); otherwise $c_1 + c_2 \ge 6$, so $n \ge 4 + 6 = 10$, contradiction.
  - $v = 5$: impossible in any simple bipartite graph (every vertex of $C$ has degree $\ge 2$; a 5-cycle is odd; if some vertex has degree $\ge 3$, then $C$ has $\le 4$ vertices, and any bipartite graph on $\le 4$ vertices has at most $4$ edges).
  - $v = 6$ or $v = 7$: a single plaquette has only $4 < v$ boundary edges, so $c_1 \ge 2$ and $c_2 \ge 2$, giving $n \ge 6 + 2 + 2 = 10$, contradiction.
  - $v \ge 8$: $c_1, c_2 \ge 1 \implies n \ge 10$, contradiction.

Thus $n = 6$ (elementary cube) or $n \ge 10$. Two adjacent elementary 3-cubes sharing one face have opposite orientations on the shared face and give a closed 2-chain of size $6 + 6 - 2 = 10$.

**Part 2 (Lattice degrees & Fuss–Catalan bound).** Direct enumeration on $\mathbb Z^4$ (certified in `verify_certificate.py`) gives $D = 78$, $D_{\mathrm{face}} = 18$, and $\Delta = 20$. For the tree bound, fix an ordering of the $20$ edge-neighbors at every plaquette. Every connected plaquette set of size $n$ containing a fixed root plaquette has a rooted spanning tree, which embeds injectively into the infinite $20$-regular rooted tree $\mathbb T_{20}$ (root has $20$ ordered children, every non-root has $19$). Let $B(x) = x(1 + B(x))^{19}$ count rooted subtrees in the $19$-ary tree and $R(x) = x(1 + B(x))^{20}$ count rooted subtrees in $\mathbb T_{20}$. By Lagrange inversion on $x = u/(1+u)^{19}$, for $n \ge 2$:
$$
  r_n = [x^{n-1}](1 + B(x))^{20} = \frac{20}{n - 1}\binom{19n}{n - 2} = \frac{20}{18n + 2}\binom{19n}{n - 1}.
$$
By the binomial theorem with $p = 1/19$, $1 = (\frac{1}{19} + \frac{18}{19})^{19n} > \binom{19n}{n} 19^{-19n} 18^{18n}$, so $\binom{19n}{n-1} = \frac{n}{18n+1}\binom{19n}{n} < \frac{n}{18n+1} \rho^n$, giving $r_n < \frac{20n}{(18n+2)(18n+1)} \rho^n$.

**Part 3 (Two-end asymptotics).** For the lower bound, edge-disjoint collections of elementary 3-cubes carrying any of the $m_K$ dominant labels have activity $t = m_K \eta^6$ and exclusion degree $D = 78$, giving $4V \log(1 + t/(1+t)^{78}) \le \log R_\beta(\mathbf{1})$. For the upper bound, dropping compatibility between connected components bounds $\log R_\beta(\mathbf{1})$ by the sum of component weights: $n = 6$ cubes contribute $4V(m_K \eta^6 + \delta_K \eta^{12})$, no components exist for $n \in \{7, 8, 9\}$ by Part 1, and each component of size $n \ge 10$ contains $n$ root plaquettes among the $6V$ plaquettes, so summing over roots and dividing by $n$ gives
$$
  \sum_{n=10}^\infty \frac{6V}{n} r_n w_K(\beta)^n
  < V \sum_{n=10}^\infty \frac{120}{(18n+2)(18n+1)} (\rho w_K)^n
  \le V \frac{120}{182 \cdot 181} \frac{(\frac{503}{10} w_K)^{10}}{1 - \frac{503}{10} w_K}
  = V \frac{60}{16471} \frac{(\frac{503}{10} w_K)^{10}}{1 - \frac{503}{10} w_K}.
$$
At weak coupling, duality on $\mathbb T^4$ turns closed cochains $db = 1$ into closed 2-chains on the dual 4-torus with weights $x_K = e^{-\beta \Delta_K}$ (and $x_K^2$ for the secondary element in $\mathbb Z_4, \mathbb Z_2^2$), so the identical lower and upper bounds apply with $x_K$ in place of $\eta_K$, giving $-6\log S_K(\beta) + 4 m_K x_K^6 + O(x_K^{10})$ and the scaling limit $e^{-6 m_K b}$. $\square$

---

## 4. Theorem 4 — Signed-Integral Wilson-Endpoint Transfer, Finite-Time Spectral-Weight Enclosure, and Two-Way Bound

Work under the endpoint physical hypotheses (1)–(3) of `#6411` Part 4, generalized to any $C^1$ path $s \in [0, 1] \mapsto W_s$ of strictly positive continuous inversion-invariant class plaquette weights with $W_0 = W_C$ and $W_1 = W_Q$, with $C_s(t) = E_s[(\Theta X_s) X_s] \ge 0$ and $J_s(t) = \partial_s C_s(t)$ as in `#6411` Eq. (14) (with $L_p(s) = \partial_s \log W_s(b_p U_p)$).

### Statement (Theorem 4)

1. **(Signed-integral rate budget, allowing $\gamma < 0$)** Define the signed rate integral
   $$
     I_B(t) = \limsup_{\text{period} \to \infty} \limsup_{\text{mesh} \downarrow 0} \int_0^1 \frac{J_s(t)}{C_s(t) + a_B e^{-\lambda t}}\, ds.
   $$
   Note $I_B(t) \le \limsup_{\text{period}} \limsup_{\text{mesh}} \int_0^1 \frac{[J_s(t)]_+}{C_s(t) + a_B e^{-\lambda t}}\, ds$ always (strictly smaller whenever $J_s < 0$ on a subinterval). If $\limsup_{t \to \infty} I_B(t) / t \le \gamma$ for a common $\gamma < \min(\lambda, m)$ (including $\gamma < 0$), then
   $$
     \ker H_Q = \mathbb C \Omega_Q, \qquad
     \min(\lambda - \gamma_+,\; m - \gamma) \le \inf\sigma(H_Q|_{\Omega_Q^\perp}) < \infty,
   $$
   where $\gamma_+ = \max(0, \gamma)$. In particular, whenever $\gamma < 0$, the transferred gap is at least **$m + |\gamma| > m$** (uncapped by $\lambda$ and strictly exceeding `#6411` Theorem 6's cap $\min(\lambda, m)$).

2. **(Explicit finite-$t$ spectral-weight enclosure)** For every $t > 0$ and every spectral threshold $b > 0$,
   $$
     \langle v_{Q, B},\, \mathbf{1}_{[0, b]}(H_Q)\, v_{Q, B} \rangle
     \le e^{bt}\Bigl[\bigl(\|v_{C, B}\|^2 e^{-mt} + a_B e^{-\lambda t}\bigr) e^{I_B(t)} - a_B e^{-\lambda t}\Bigr].
   $$

3. **(Reverse transfer: quotient $\to$ cover $K$-invariant sector)** Reversing the path $s \mapsto 1 - s$ with $I_B^{\mathrm{rev}}(t) = \limsup_{\text{period}}\limsup_{\text{mesh}} \int_0^1 \frac{-J_s(t)}{C_s(t) + a_B e^{-\lambda t}}\, ds$: if $H_Q$ has gap at least $m_Q > 0$, the centered cover words span a dense subspace of the $K$-invariant vacuum complement $\mathcal H_C^K \ominus \mathbb C \Omega_C$, and $\limsup_{t \to \infty} I_B^{\mathrm{rev}}(t)/t \le \gamma_{\mathrm{rev}} < \min(\lambda, m_Q)$, then
   $$
     \inf\sigma\bigl(H_C|_{\mathcal H_C^K \ominus \mathbb C \Omega_C}\bigr) \ge \min(\lambda - \gamma_{\mathrm{rev},+},\; m_Q - \gamma_{\mathrm{rev}}).
   $$

### Proof of Theorem 4

At any fixed regulator, $\frac{d}{ds}\log(C_s(t) + a_B e^{-\lambda t}) = \frac{J_s(t)}{C_s(t) + a_B e^{-\lambda t}}$, so integrating over $s \in [0, 1]$ gives the exact identity
$$
  C_1(t) + a_B e^{-\lambda t} = \bigl(C_0(t) + a_B e^{-\lambda t}\bigr) \exp\!\left(\int_0^1 \frac{J_s(t)}{C_s(t) + a_B e^{-\lambda t}}\, ds\right).
$$
Taking $\limsup_{\text{mesh}\downarrow 0}$ and $\limsup_{\text{period}\to\infty}$ (using Theorem 2 of `#6411` to identify the limit of $C_0(t)$ with the untwisted cover pairing $\le \|v_{C,B}\|^2 e^{-mt}$, and the quotient endpoint limit of $C_1(t)$ with $\langle v_{Q,B}, e^{-t H_Q} v_{Q,B}\rangle$) gives
$$
  \langle v_{Q,B}, e^{-t H_Q} v_{Q,B}\rangle \le \bigl(\|v_{C,B}\|^2 e^{-mt} + a_B e^{-\lambda t}\bigr) e^{I_B(t)} - a_B e^{-\lambda t}.
$$
Since $e^{-t H_Q} \ge e^{-bt} \mathbf{1}_{[0, b]}(H_Q)$ by the spectral theorem, multiplying by $e^{bt}$ yields Part 2. For Part 1, let $0 < \epsilon < \min(\lambda - \gamma_+, m - \gamma) - b$. For sufficiently large $t$ along the sequence, $I_B(t) \le (\gamma + \epsilon) t$:
- If $\gamma \ge 0$: the bracket is at most $(\|v_{C,B}\|^2 + a_B) e^{-(\min(\lambda, m) - \gamma - \epsilon)t}$, so the RHS of Part 2 tends to $0$ as $t \to \infty$.
- If $\gamma < 0$: choose $\epsilon < -\gamma$, so $e^{(\gamma + \epsilon)t} - 1 < 0$. Then the $a_B e^{-\lambda t}(e^{(\gamma+\epsilon)t} - 1)$ term is strictly negative and drops out, leaving $\|v_{C,B}\|^2 e^{-(m - \gamma - \epsilon)t}$, so the RHS of Part 2 tends to $0$ for every $b < m - \gamma$!

Since $\mathbf{1}_{[0, b]}(H_Q)$ is a bounded projection and the centered words are total in $\Omega_Q^\perp$, $\mathbf{1}_{[0, b]}(H_Q)|_{\Omega_Q^\perp} = 0$, proving $\ker H_Q = \mathbb C \Omega_Q$ and the gap bound. Part 3 follows by interchanging endpoints $0 \leftrightarrow 1$ (noting that lifted quotient observables test precisely the $K$-invariant subspace $\mathcal H_C^K$ of the cover). $\square$

---

## 5. What Remains Open

As in `#6411` and `#5218`, the full `YM-E11` Millennium-level problem remains open:
1. No unconditional continuum mass gap is proved for any compact simple group $G$ in 4D.
2. Establishing the cover gap $m > 0$ for simply connected $\widetilde G$, constructing the `YM-D15` physical witness, and verifying the signed-integral rate budget $I_B(t)/t \le \gamma$ along a 4D continuum Wilson trajectory remain open.
3. For $SU(N)/\mathbb Z_m$ with $m \ge 5$, Theorem 2(5) gives the exact weak-coupling critical scale $\beta_{\mathrm{crit}}(V; m) = \frac{\log V}{2\sin^2(\pi/m)}$, while proving the all-coupling unit-disk single-face extremum $|h_r(u; \beta)| \le h_r(1; \beta)$ for $m \ge 5$ (which passed all numerical tests for $m = 5, \dots, 12$ with zero violations) remains an inviting open lemma.
