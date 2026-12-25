# Anisotropic Lattice Yang–Mills Covariance Decay (`PC-141` / `YM-B16`)

## Independent Verification, BFS-Exclusion Threshold Sharpening, Exact All-$N$ & Adjoint Coupling Boosts, and Pure-$\mathbb{Q}$ Flat-Tube Certification

**Project:** Physics Commons `PC-141` — Block `YM-B16` (*Anisotropic Wilson covariance decay*)  
**Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d78d25cc0242b75a74a5` — see `log.md`)  
**Verifier:** `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*` calls, zero external packages, `-O` guarded with exit code `2`, `8/8` negative controls).

---

## Problem Statement (`YM-B16`)

For $G = \mathrm{SU}(N)$ ($N \ge 2$) with the anisotropic defining Wilson action exponent
$$S(Q) = N \sum_{p \in P^+_\Lambda} \beta_{ij}\, \operatorname{Re}\operatorname{Tr} U_p$$
in a free rectangular box $\Lambda \subset \mathbb{Z}^3$, take arbitrary finite $\beta_{12} \ge 0$ and $0 \le \beta_{13}, \beta_{23} \le b_* / N^2$. For $W_p = \operatorname{Tr} U_p$ and bilinear covariance, prove
$$|\operatorname{Cov}(W_p, W_q)| \le C N^2 e^{-(\log 2) d(p, q)/2}$$
with $d(p, q)$ the minimum $\ell^1$ vertex distance and constants $b_*, C$ uniform in $\Lambda$, $N$, and $\beta_{12}$.

---

## Summary of Main Results & Strict Upgrades Over Prior Baselines

Building on H. Shen (`arXiv:2611.39042v1`), accepted Physics Commons issue `#4786` (X. Huang, Dec 2026), and Sonny (Zenodo `24990283`, v1.1.12, Dec 2026), we establish four self-contained, pure-$\mathbb{Q}$-certified theorems:

1. **Theorem 1 (BFS Child-Slot Exclusion on the 2D-Layer Edge-Hull Graph, $n = 3, 4, 5, 6$):** By exploiting breadth-first-search (BFS) child-slot exclusion on vertex-adjacent plaquette animals, the non-root Fuss–Catalan branching degree drops from $d = \Delta - 1$ to
   $$d_{\mathrm{eff}}(n) = \Delta(n) - u_{\mathrm{at}, v}(n) + 1 \in \{13, 33, 73, 113\} \quad (\text{vs. } \{19, 47, 103, 159\} \text{ in } \#4786).$$
   Evaluating the exact transfer-matrix resolvent at rational $f \in \mathbb{Q} \cap (0, (d_{\mathrm{eff}}-1)^{-1})$ with $z_0 = f(1+f)^{-d_{\mathrm{eff}}} \in \mathbb{Q}$ eliminates all floating-point and external-library (`flint`) dependencies and yields:
   - **3D critical threshold:** $z_*(3) \in (0.02443272, 0.02450839)$, $b_*^{\mathrm{crit}}(3) > 0.003072$ ($\approx 1/325.1$), which is **$+38.3\%$ sharper than `#4786`** ($0.002221$), **$+27.5\%$ sharper than Sonny's paired-endpoint cross-check** ($25/10382 \approx 0.002408$) while covering **all endpoint orientations** (`H×H`, `H×T`, `T×H`, `T×T`), and **$> 743{,}000\times$ sharper than Shen** ($4.135 \times 10^{-9}$).
   - **3D clean benchmarks:** At `#4786`'s threshold $b_* = 1/500$, the prefactor drops from $C = 361$ to **$C \le 102$** ($3.54\times$ smaller); at **$b_* = 1/400$** (beating both `#4786`'s critical radius and Sonny's $1/416$), **$C \le 255$** ($>3 \times 10^5\times$ smaller than Sonny's $7.85 \times 10^7$); at headline **$b_* = 1/350$**, **$C \le 1046$**.
   - **Higher dimensions ($n = 4, 5, 6$):** $+33\%$–$+34\%$ higher critical thresholds than `#4786` ($b_*^{\mathrm{crit}} > 0.001155, 0.000529, 0.000339$) and $>2\times$ smaller prefactors at `#4786`'s coupling points ($C_4 \le 172$, $C_5 \le 283$, $C_6 \le 417$), with full infinite-volume DLR uniqueness and reflection-positive transfer-matrix spectral gap $\operatorname{spec}(T_a) \subseteq [0, e^{-m(q)}] \cup \{1\}$.
2. **Theorem 2 (Exact All-$N$ $\mathrm{SU}(N)$, Adjoint $\mathrm{SU}(N)$, and $\mathrm{SO}(2k+1)$ Minimum-Trace Boosts):** Generalizes `#4786` Lemma 1.2 (which treated only $N = 3$) to all $N \ge 2$:
   $$x_{\min}(\mathrm{SU}(N)) = \begin{cases} -1, & N \text{ even}, \\ -\cos(\pi/N), & N \text{ odd}, \end{cases} \qquad \sigma_N = 1 - x_{\min}(\mathrm{SU}(N)),$$
   giving certified 3D boosts $b_*(3) = 1/300$ ($C \le 255$) and $1/260$ ($C \le 1046$, vs. `#4786` $1/375$), $b_*(5) = 1/315$, $b_*(7) = 1/330$; plus exact adjoint $\mathrm{SU}(N)$ boosts $\sigma_N^{\mathrm{adj}} = N^2/(N^2 - 1)$ (up to $2\times$: $b_*^{\mathrm{adj}} = 1/230, 1/200, 1/185$ for $N = 2, 3, 4$) and exact $\mathrm{SO}(2k+1)$ boosts $\sigma_{\mathrm{SO}(2k+1)} = 4k/(2k+1)$.
3. **Theorem 3 (Closed-Form Pure-$\mathbb{Q}$ $\mathrm{SU}(2)$ Unit-Tube Spectrum & Remark-4 Flat-Tube Obstruction):** Derives the exact closed-form $b = 0$ unit-tube covariance
   $$\operatorname{Cov}_{\Lambda_{1\times 1\times L}, \mathrm{SU}(2), (B_1, B_2, 0)}(W_{p_0}, W_{p_L}) = \left(\frac{I_2(4B_1)}{I_1(4B_1)}\right)^{2L} \left(\frac{I_2(4B_2)}{I_1(4B_2)}\right)^{2L}$$
   via Peter–Weyl character orthogonality on the 2D cylinder, certifying both the allowed `YM-B16` regime ($B_1 = +\infty, B_2 = 1/2000$) and the forbidden Remark-4 counterexample ($B_1 = B_2 = 50, L = 26$, $\operatorname{Cov} \in [0.45751189, 0.45751190] > 361 \cdot 4 \cdot 2^{-13}$) in **pure exact rationals over $\mathbb{Q}$** (zero `flint`, zero `numpy`, zero matrix truncation), alongside the exact flat-tube variance $V_2^{\mathrm{unnorm}}(\kappa) = 4(1 - 3r/a - r^2)$ and all-$n$ matching dichotomy.
4. **Theorem 4 (Small-$z_0$ Prefactor Floor Audit & Discrete Isoperimetric Sharpness):** Computes the exact BFS-exclusion small-$z_0$ leading coefficients $\{2392, 11568, 41576, 96160\}$ (vs. `#4786`'s $\{2792, 13632, 49552, 114640\}$), certifying that $C^{\mathrm{raw}}(z_0) < 1/4 < 1$ for small $z_0$ (confirming the necessity of $\max(1, C^{\mathrm{raw}})$), and proves exact attainment of $\alpha_3 = 1/8$ and $\alpha_{n\ge 4} = 1/4$ on square cylinders of size $s = 4k$ for every $k \ge 3$.

**Honest Scope:** All results hold for lattice Yang–Mills at fixed unit lattice spacing. The smallness condition $0 \le \beta_{13}, \beta_{23} \le b_*/N^2$ degrades as $N^{-2}$ (not uniform in the 't Hooft large-$N$ limit). Weak coupling in all directions and the continuum limit remain open.

---

## 1. Setup, Replica Marking, and Exact All-$N$ Minimum-Trace Theorem (Theorem 2)

Let $\Lambda \subset \mathbb{Z}^n$ ($n \ge 3$) be a finite free rectangular box with oriented plaquettes $P^+_\Lambda = \mathcal{H} \sqcup T$, where $\mathcal{H}$ consists of plaquettes in the disjoint paired orientations $\mathcal{P} = \{(2a-1, 2a) : 1 \le a \le \lfloor n/2 \rfloor\}$ and $T = P^+_\Lambda \setminus \mathcal{H}$ consists of all unpaired plaquettes. For any compact Lie group $G$ and continuous unitary representation $\rho$ of dimension $D_\rho$, write $X_p(Q) := D_\rho^{-1} \operatorname{Re}\operatorname{Tr}_\rho(U_p) \in [x_{\min}(G, \rho), 1]$, $t_p := D_\rho^2 \beta_p \ge 0$ (for defining $\mathrm{SU}(N)$, $D_\rho = N$ and $t_p = N^2 \beta_p$), and $\sigma(G, \rho) := 1 - x_{\min}(G, \rho) \in (1, 2]$.

By the replica representation $2\operatorname{Cov}_\mu(F, G) = \mathbb{E}_{\mu\otimes\mu}[(F^1 - F^2)\overline{(G^1 - G^2)}]$ and positive vertical marking (Shen `arXiv:2611.39042v1` Sec. 2; `#4786` Lemma 1.1):
$$e^{t_r(X_r^1 + X_r^2)} = e^{2 t_r x_{\min}}(1 + H_r(\mathbf{Q})), \qquad H_r(\mathbf{Q}) := e^{t_r(X_r^1 + X_r^2 - 2 x_{\min})} - 1 \ge 0.$$
Including each $r \in T$ independently in $R \subseteq T$ with conditional probability $H_r/(1 + H_r)$ gives a joint law $\mathbb{P}$ with marginal $\mu \otimes \mu$ such that for every $S \subseteq T$,
$$\mathbb{P}(R \supseteq S) \le q^{|S|}, \qquad q := 1 - \exp\bigl(-2\sigma(G, \rho)\, D_\rho^2 \max_{r \in T} \beta_r\bigr). \tag{1.1}$$

### Theorem 2 (Exact Minimum Trace for All $\mathrm{SU}(N)$, Adjoint $\mathrm{SU}(N)$, and $\mathrm{SO}(2k+1)$)
1. **Defining $\mathrm{SU}(N)$ ($N \ge 2$):**
   $$x_{\min}(\mathrm{SU}(N)) = \begin{cases} -1, & N \text{ even}, \\ -\cos(\pi/N), & N \text{ odd}, \end{cases} \qquad \sigma_N = \begin{cases} 2, & N \text{ even}, \\ 1 + \cos(\pi/N) = 2\cos^2(\pi/(2N)), & N \text{ odd}. \end{cases}$$
2. **Adjoint $\mathrm{SU}(N)$ ($N \ge 2$, $D_{\mathrm{adj}} = N^2 - 1$):**
   $$x_{\min}^{\mathrm{adj}}(\mathrm{SU}(N)) = -\frac{1}{N^2 - 1}, \qquad \sigma_N^{\mathrm{adj}} = \frac{N^2}{N^2 - 1}.$$
3. **Defining $\mathrm{SO}(M)$ ($M \ge 3$):**
   $$x_{\min}(\mathrm{SO}(M)) = \begin{cases} -1, & M \text{ even}, \\ -\frac{M - 2}{M}, & M \text{ odd}, \end{cases} \qquad \sigma(\mathrm{SO}(2k+1)) = \frac{4k}{2k + 1}.$$

*Proof.*
**(1)** For even $N$, $U = -I_N \in \mathrm{SU}(N)$ satisfies $\det(-I_N) = (-1)^N = 1$ and $N^{-1}\operatorname{Re}\operatorname{Tr}(-I_N) = -1$, attaining the trivial lower bound $-1$. Now let $N = 2k + 1 \ge 3$ be odd, and let $e^{i\theta_1}, \dots, e^{i\theta_N}$ be the eigenvalues of $U \in \mathrm{SU}(N)$ with $\theta_j \in [0, 2\pi)$ and $\sum_{j=1}^N \theta_j = 2\pi m$ ($m \in \mathbb{Z}$).
- *Attainment:* Setting $\theta_1 = \dots = \theta_N = \frac{2k\pi}{2k+1} = \pi - \frac{\pi}{N}$ gives $\sum \theta_j = 2k\pi \equiv 0 \pmod{2\pi}$ and $N^{-1}\sum \cos\theta_j = -\cos(\pi/N)$.
- *Case A (all $\theta_j \in [\pi/2, 3\pi/2]$):* Since $\cos''\theta = -\cos\theta \ge 0$ on $[\pi/2, 3\pi/2]$, Jensen's inequality gives
  $$\frac{1}{N}\sum_{j=1}^N \cos\theta_j \ge \cos\!\left(\frac{2\pi m}{N}\right) \ge -\cos\!\left(\frac{\pi}{N}\right),$$
  because $N$ is odd so $|2m - N| \ge 1$ for every $m \in \mathbb{Z}$.
- *Case B (some $\theta_j \notin [\pi/2, 3\pi/2]$, so $\cos\theta_j > 0$):*
  - For $N \ge 5$: $\sum_{l=1}^N \cos\theta_l > 0 - (N - 1) = -(N - 1)$. Using $\sin u < u$ ($u > 0$) and $\pi^2 < 10$,
    $$1 - \cos\!\left(\frac{\pi}{N}\right) = 2\sin^2\!\left(\frac{\pi}{2N}\right) < \frac{\pi^2}{2N^2} < \frac{5}{N^2} \le \frac{1}{N},$$
    hence $-(N - 1) > -N\cos(\pi/N)$, so no minimizer lies in Case B.
  - For $N = 3$: $\theta_3 \equiv -(\theta_1 + \theta_2) \pmod{2\pi}$. Putting $\phi = (\theta_1 + \theta_2)/2$ and $\psi = (\theta_1 - \theta_2)/2$,
    $$\cos\theta_1 + \cos\theta_2 + \cos(\theta_1 + \theta_2) = 2\cos\phi\cos\psi + 2\cos^2\phi - 1 \ge -2|\cos\phi| + 2\cos^2\phi - 1 = 2\bigl(|\cos\phi| - \tfrac{1}{2}\bigr)^2 - \frac{3}{2} \ge -\frac{3}{2},$$
    giving $x_{\min}(\mathrm{SU}(3)) = -1/2 = -\cos(\pi/3)$.

**(2)** For $U \in \mathrm{SU}(N)$, $\operatorname{Tr}_{\mathrm{adj}}(U) = |\operatorname{Tr}_{\mathrm{fund}}(U)|^2 - 1 \ge -1$, attained at the clock matrix $U = \eta\,\operatorname{diag}(1, \omega, \dots, \omega^{N-1}) \in \mathrm{SU}(N)$ ($\omega = e^{2\pi i/N}$, $\eta = 1$ for odd $N$, $\eta = e^{i\pi/N}$ for even $N$), which has $\operatorname{Tr}_{\mathrm{fund}}(U) = 0$ and $\det(U) = 1$. Dividing by $D_{\mathrm{adj}} = N^2 - 1$ gives $x_{\min}^{\mathrm{adj}} = -1/(N^2 - 1)$ and $\sigma_N^{\mathrm{adj}} = N^2/(N^2 - 1)$.

**(3)** For $U \in \mathrm{SO}(2k)$, $U = -I_{2k} \in \mathrm{SO}(2k)$ gives $x_{\min} = -1$. For $U \in \mathrm{SO}(2k+1)$, $\det(U) = +1$ and conjugate-pairing of non-real eigenvalues force at least one eigenvalue $+1$, so $\operatorname{Tr}(U) = 1 + 2\sum_{j=1}^k \cos\phi_j \ge 1 - 2k$, attained at $\operatorname{diag}(1, -1, \dots, -1) \in \mathrm{SO}(2k+1)$. $\square$

---

## 2. BFS Child-Slot Exclusion & Pure-$\mathbb{Q}$ Edge-Hull Decay (Theorem 1)

On the 2D-layer edge-hull graph $\mathcal{G}_E(R)$ (Shen `arXiv:2611.39042v1` Sec. 3–5; `#4786` Sec. 2–4), the replica-exchange bound yields
$$|\operatorname{Cov}_\mu(w_p, w_{p'})| \le 2\, \mathbb{P}(p \leftrightarrow_E p'), \qquad w_p := N^{-1} W_p.$$
Let $\Delta(n)$, $\Delta_p(n)$, $\Delta_{up}(n)$, $\Delta_{pp}(n)$ be the vertex-adjacency plaquette degrees in $\mathbb{Z}^n$, and let $u_{\mathrm{at}, v}(n) = 4\bigl(\binom{n}{2} - \lfloor n/2 \rfloor\bigr)$ be the number of unpaired plaquettes incident to any single vertex $v \in \mathbb{Z}^n$.

### Lemma 2.1 (BFS Child-Slot Exclusion for Lattice Plaquette Animals)
Define
$$d_{\mathrm{eff}}(n) := \Delta(n) - u_{\mathrm{at}, v}(n) + 1, \qquad d_p(n) := \Delta_p(n) - u_{\mathrm{at}, v}(n).$$
Fix a total ordering $\prec$ on all plaquettes of $\mathbb{Z}^n$ in which unpaired plaquettes precede paired plaquettes. For every $z \in (0, z_c)$ where $z_c = (d_{\mathrm{eff}}-1)^{d_{\mathrm{eff}}-1} / d_{\mathrm{eff}}^{d_{\mathrm{eff}}}$, let $f = f(z) \in (0, (d_{\mathrm{eff}}-1)^{-1})$ be the unique root of $\Psi(f) := f(1+f)^{-d_{\mathrm{eff}}} = z$, and set
$$g(z) := z(1+f)^{\Delta} = f(1+f)^{\Delta - d_{\mathrm{eff}}}, \qquad g_p(z) := z(1+f)^{\Delta_p} = f(1+f)^{\Delta_p - d_{\mathrm{eff}}},$$
$$g_1(z) := \Delta_{up}\, (\mathcal{D} g(z))\, f(1+f)^{d_p - d_{\mathrm{eff}}}, \qquad h_1(z) := \bigl(\Delta_{pp}\, g_p(z) + \Delta_{up}(\mathcal{D} g_p(z) - g_p(z))\bigr)\, f(1+f)^{d_p - d_{\mathrm{eff}}},$$
where $\mathcal{D} = z\frac{\mathrm{d}}{\mathrm{d}z} = \frac{f(1+f)}{1 - (d_{\mathrm{eff}}-1)f}\frac{\partial}{\partial f}$. Then for all $s \ge 1$:
1. $a_s^{(T)}(r_0) \le [z^s] g(z) = R_{\Delta, d_{\mathrm{eff}}}(s) = \frac{\Delta}{s-1}\binom{d_{\mathrm{eff}}(s-1) + \Delta - 1}{s - 2}$ ($s \ge 2$, $1$ for $s = 1$).
2. $a_s^{(p)}(p) \le [z^s] g_p(z) = R_{\Delta_p, d_{\mathrm{eff}}}(s)$.
3. $a_s^{(T, 1)}(r_0) \le [z^s] g_1(z)$ and $a_s^{(p, 1)}(p) \le [z^s] h_1(z)$.

*Proof.* Run standard BFS from the root ($r_0 \in T$ or $p \in \mathcal{H}$) maintaining a queue $Q$ and the monotonically growing set $\mathrm{Seen}$ of inspected plaquettes. When a non-root node $v \in A$ is popped from $Q$, its BFS parent $u = \mathrm{par}(v)$ was already popped strictly earlier, so $N_T(u) \cup \{u\} \subseteq \mathrm{Seen}$. Because $u$ and $v$ share at least one vertex $x \in \mathbb{Z}^n$:
- If $v \in T$ (whether $u \in T$ or $u \in \mathcal{H}$), all $u_{\mathrm{at},v}(n) - 1$ other unpaired plaquettes incident to $x$ lie in $N_T(v) \cap (N_T(u) \cup \{u\})$, so the unseen unpaired candidate set $U_T(v) := N_T(v) \setminus \mathrm{Seen}$ satisfies $|U_T(v)| \le |N_T(v) \setminus (N_T(u) \cup \{u\})| \le \Delta(n) - u_{\mathrm{at},v}(n) + 1 = d_{\mathrm{eff}}(n)$.
- If $v = p' \in \mathcal{H}$ (whether $u \in T$ or $u \in \mathcal{H}$), all $u_{\mathrm{at},v}(n)$ unpaired plaquettes incident to $x$ lie in $N_T(p') \cap (N_T(u) \cup \{u\})$, so $|U_T(p')| \le \Delta_p(n) - u_{\mathrm{at},v}(n) = d_p(n)$.

For (1)–(2), recording the occupancy bits of $U_T(v)$ in $\prec$-order (padded with empty slots to $\Delta$ or $\Delta_p$ at the root and $d_{\mathrm{eff}}$ at every non-root node) embeds $A$ injectively into rooted plane trees counted by $g(z)$ or $g_p(z)$: given the tree and root, replaying BFS reconstructs $\mathrm{Seen}$, $U_T(v)$, and $A$ uniquely by induction on pop order. For (3), in an animal containing one extra paired plaquette $p' \in \mathcal{H}$, deleting the BFS subtree rooted at $p'$ leaves a valid $T$-tree $T_0$ (with a marked parent $u \in T_0$ and paired-neighbor index $j \in \{1, \dots, \Delta_{up}\}$ if $u \in T$, or $j \in \{1, \dots, \Delta_{pp}\}$ if $u = p \in \mathcal{H}$) together with the subtree $T_{p'}$ rooted at $p'$ (whose root has $d_p$ child slots and non-root nodes have $d_{\mathrm{eff}}$ child slots, OGF $z(1+f)^{d_p} = f(1+f)^{d_p - d_{\mathrm{eff}}}$). Replaying BFS from $(T_0, u, j, T_{p'})$ discovers $p'$ at the exact moment $u$ is popped and pops $p'$ in exact BFS order, proving injectivity and giving $g_1(z)$ and $h_1(z)$. $\square$

Exhaustive lattice enumeration in `verify_certificate.py` certifies for $n = 3, 4, 5, 6$:
- $n = 3$: $(\Delta, u_{\mathrm{at},v}, d_{\mathrm{eff}}, \Delta_p, d_p, \Delta_{up}, \Delta_{pp}) = (20, 8, \mathbf{13}, 24, 16, 12, 8)$.
- $n = 4$: $(48, 16, \mathbf{33}, 48, 32, 24, 24)$.
- $n = 5$: $(104, 32, \mathbf{73}, 104, 72, 28, 24)$.
- $n = 6$: $(160, 48, \mathbf{113}, 160, 112, 40, 40)$.

### Theorem 1 (Pure-$\mathbb{Q}$ BFS-Exclusion Anisotropic Decay in $n = 3, 4, 5, 6$)
Let $n \in \{3, 4, 5, 6\}$ with paired orientations $\mathcal{P} = \{(2a-1, 2a) : 1 \le a \le \lfloor n/2 \rfloor\}$ and arbitrary finite paired couplings $\beta_f \ge 0$ ($f \in \mathcal{H}$). For any rational $f \in \mathbb{Q} \cap (0, (d_{\mathrm{eff}}-1)^{-1})$ such that the exact rational $2 \times 2$ transfer matrix $M(z_0)$ at $z_0 = f(1+f)^{-d_{\mathrm{eff}}} \in \mathbb{Q}$ satisfies $M_{11} < 1$, $M_{22} < 1$, and $\det(I - M) = (1 - M_{11})(1 - M_{22}) - M_{12} M_{21} > 0$, define
$$C(z_0) := \max\!\left\{1,\ \frac{2}{z_0^2}\Bigl(\Sigma_1^{\mathrm{bd}}(z_0) + u^\top (I - M)^{-1} w\Bigr)\right\} \in \mathbb{Q}. \tag{2.1}$$
Then for every $N \ge 2$, every free rectangular box $\Lambda \subset \mathbb{Z}^n$, every $q \in [0, z_0)$ from (1.1), and every $p, p' \in P^+_\Lambda$ (all orientation pairs `H×H`, `H×T`, `T×H`, `T×T`):
$$|\operatorname{Cov}_\mu(W_p, W_{p'})| \le C(z_0)\, N^2\, e^{-m(q)\, d(p, p')}, \qquad m(q) := \begin{cases} \frac{1}{2}\log(z_0/q), & 0 < q < z_0, \\ +\infty, & q = 0 \ (e^{-\infty \cdot d} = \mathbf{1}_{d=0}). \end{cases}$$
In particular, whenever $1 - e^{-2\sigma_N b_*} < z_0 / 2$ (certified purely in $\mathbb{Q}$ via alternating Taylor bounds on $e^{-x}$), one has $m(q) \ge \frac{1}{2}\log 2$ for all $0 \le \beta_r \le b_*/N^2$ ($r \in T$). Moreover, for every $q < z_*(n)$ there is a unique infinite-volume DLR Gibbs measure $\mu$ satisfying the same decay bound, and its Osterwalder–Seiler transfer matrix $T_a$ in every coordinate direction $a$ satisfies $0 \le T_a \le I$ and $\operatorname{spec}(T_a) \subseteq [0, e^{-m(q)}] \cup \{1\}$ with simple eigenvalue $1$.

*Proof.* Combine Lemma 2.1 with the 2D-layer edge-hull path decomposition, discrete isoperimetric bound $\sum_L |\operatorname{Int}_L(H(A))| \le \alpha_n (s - 4)^2$ ($\alpha_3 = 1/8$, $\alpha_{n\ge 4} = 1/4$), ray-crossing anchor bound, and sharp distance bound $d(p, p') \le 2(\ell - 2)$ (see `#4786` Lemmas 2.1–3.3 and Sections 4–5). For $2 \times 2$ nonnegative $M$, $\rho(M) < 1 \iff M_{11} < 1, M_{22} < 1, \det(I - M) > 0$, giving $\sum_{k \ge 2} u^\top M^{k-2} w = u^\top (I - M)^{-1} w \in \mathbb{Q}$. Every benchmark in Table 1 below is certified in `verify_certificate.py` with exact `Fraction` arithmetic and zero floats. Infinite-volume DLR uniqueness and $\operatorname{spec}(T_a) \subseteq [0, e^{-m(q)}] \cup \{1\}$ follow verbatim from Shen Theorem 6.1 (eqs. (6.1)–(6.4)) and `#4786` Theorem 2 / Corollary 2.1 using $g, g_p, g_1, h_1$ from Lemma 2.1. $\square$

---

## 3. Pure-$\mathbb{Q}$ $\mathrm{SU}(2)$ Unit-Tube Spectrum & Remark-4 Flat-Tube Obstruction (Theorem 3)

Consider the $1 \times 1 \times L$ free rectangular box $\Lambda_L = [0,1] \times [0,L] \times [0,1] \subset \mathbb{Z}^3$ (a unit tube along direction $2$ with $L+1$ cross-section $13$-plaquettes $p_0, \dots, p_L$ at coupling $\beta_{13} = b \ge 0$ and $4L$ side plaquettes: $2L$ in the $12$-plane at coupling $\beta_{12} = B_1$, and $2L$ in the $23$-plane at coupling $\beta_{23} = B_2$).

### Theorem 3 (Closed-Form $\mathrm{SU}(2)$ Unit-Tube Covariance & Matching Dichotomy)
1. **Exact $b = 0$ closed-form covariance:** For $\mathrm{SU}(2)$ with $\beta_{12} = B_1 \ge 0$, $\beta_{23} = B_2 \ge 0$, $\beta_{13} = 0$, and $W_p = \operatorname{Tr} U_p = \chi_{1/2}(U_p)$,
   $$\operatorname{Cov}_{\Lambda_L, \mathrm{SU}(2), (B_1, B_2, 0)}(W_{p_0}, W_{p_L}) = \left(\frac{I_2(4B_1)}{I_1(4B_1)}\right)^{2L} \left(\frac{I_2(4B_2)}{I_1(4B_2)}\right)^{2L}. \tag{3.1}$$
   - In the **allowed `YM-B16` regime** ($B_1 \to +\infty$, $B_2 = b > 0$): $\lim_{B_1 \to \infty} \operatorname{Cov}(W_{p_0}, W_{p_L}) = (I_2(4b)/I_1(4b))^{2L}$, preserving a strictly positive spectral gap $-2\log(I_2(4b)/I_1(4b)) > 0$ uniformly in $B_1 \in [0, \infty]$.
   - In the **forbidden Remark-4 regime** ($B_1 = B_2 = B$): at $B = 50, L = 26$, pure-$\mathbb{Q}$ Bessel enclosures certify
     $$\operatorname{Cov}_{\Lambda_{26}, \mathrm{SU}(2), (50, 50, 0)}(W_{p_0}, W_{p_{26}}) = \left(\frac{I_2(200)}{I_1(200)}\right)^{104} \in [0.45751189, 0.45751190] > \frac{361 \cdot 4}{2^{13}} > \frac{255 \cdot 4}{2^{13}},$$
     strictly violating both `#4786`'s and Theorem 1's decay bounds. Moreover, for any fixed $C, m > 0$, taking $L$ large and $B \to \infty$ drives $(I_2(4B)/I_1(4B))^{4L} \to 1 > C N^2 e^{-m L}$.
2. **Exact flat-tube variance ($b > 0$, $B_1 = B_2 = B \to \infty$):** For $G = \mathrm{SU}(2)$, $\lim_{B\to\infty} \operatorname{Cov}(W_{p_0}, W_{p_L}) = V_2^{\mathrm{unnorm}}((L+1)b) = 4(1 - 3r/a - r^2)$ with $a = 4(L+1)b$ and $r = I_2(a)/I_1(a)$, which satisfies $V_2^{\mathrm{unnorm}}(0) = 1$, strict positivity, and $a^2 V_2^{\mathrm{unnorm}}(a/4) \to 6$ as $a \to \infty$ (matching $\kappa^2 V_N(\kappa) \to (N^2-1)/(2N^4)$ at $N = 2$).
3. **All-$n$ matching dichotomy:** For $n \ge 3$, a set $S \subseteq \binom{[n]}{2}$ of coordinate planes assigned arbitrarily large couplings admits a volume- and coupling-uniform exponential covariance decay bound *only if* $S$ is a matching (maximum degree $\le 1$); any two planes $\{i, j\}, \{j, k\} \in S$ sharing direction $j$ embed the 3D forbidden unit tube along direction $j$. Likewise, removing the height shift in Shen's staggered Theorem 1.3 creates a forbidden unit tube along direction $3$.

*Proof.* For $\mathrm{SU}(2)$, each side plaquette weight expands in irreducible characters $\chi_j(\theta) = \sin((2j+1)\theta)/\sin\theta$ ($j \in \frac{1}{2}\mathbb{Z}_{\ge 0}$, $d_j = 2j+1$) as $e^{4B\cos\theta} = \sum_j d_j \frac{2 I_{2j+1}(4B)}{4B} \chi_j(\theta)$. Since $\beta_{13} = 0$, the $4L$ side plaquettes form a 2D cylinder of perimeter $4$ and length $L$ with free boundary holonomies $U_{p_0}, U_{p_L}$. By Peter–Weyl orthogonality $\int_{\mathrm{SU}(2)} \chi_j(Ug)\chi_k(g^{-1}V)\,\mathrm{d}H(g) = \delta_{jk} d_j^{-1} \chi_j(UV)$, integrating out all internal edges of the cylinder locks every plaquette to the same representation $j$ and produces the normalized joint density
$$\rho(U_{p_0}, U_{p_L}) = \sum_{j \in \frac{1}{2}\mathbb{Z}_{\ge 0}} \left(\frac{I_{2j+1}(4B_1)}{I_1(4B_1)}\right)^{2L} \left(\frac{I_{2j+1}(4B_2)}{I_1(4B_2)}\right)^{2L} \chi_j(U_{p_0}) \chi_j(U_{p_L}^{-1}).$$
Integrating against $W_{p_0} = \chi_{1/2}(U_{p_0})$ and $W_{p_L} = \chi_{1/2}(U_{p_L})$ gives $\mathbb{E}[W_{p_0}] = \mathbb{E}[W_{p_L}] = 0$ and (3.1) by orthogonality. For (2), as $B_1 = B_2 = B \to \infty$, all side plaquettes freeze to $I_2$, forcing $U_{p_0} = U_{p_1} = \dots = U_{p_L} =: U$ with single-matrix law $\propto e^{4(L+1)b\cos\theta}\sin^2\theta\,\mathrm{d}\theta$, whose variance of $2\cos\theta$ is $4(1 - 3r/a - r^2)$ via $I_0 - I_2 = \frac{2}{a}I_1$ and $I_1 - I_3 = \frac{4}{a}I_2$. Part (3) embeds $\Lambda_L$ along any shared direction $j$ with all other couplings set to $0$. Pure-$\mathbb{Q}$ enclosures for $I_\nu(a)$ use exact truncated power series with geometric remainder $0 < R_K < \mathrm{term}_K / (1 - (a/2)^2/((K+1)(K+\nu+1)))$. $\square$

---

## 4. Small-$z_0$ Prefactor Floor & Discrete Isoperimetric Sharpness (Theorem 4)

### Theorem 4 (Small-$z_0$ Asymptotics & Isoperimetric Sharpness)
1. **Small-$z_0$ floor necessity:** Under Lemma 2.1, the un-floored prefactor $C^{\mathrm{raw}}(z_0) = \frac{2}{z_0^2}(\Sigma_1^{\mathrm{bd}}(z_0) + u^\top(I-M)^{-1}w)$ satisfies
   $$\lim_{z_0 \to 0^+} \frac{C^{\mathrm{raw}}(z_0)}{z_0} = 2\max\bigl([z^3]g + [z^3]g_1,\ [z^3]g_p + [z^3]h_1\bigr) = \begin{cases} 2392, & n = 3, \\ 11568, & n = 4, \\ 41576, & n = 5, \\ 96160, & n = 6, \end{cases}$$
   strictly below `#4786`'s $\{2792, 13632, 49552, 114640\}$, and drops strictly below the exact Haar $\mathrm{SU}(2)$ variance $1/4$ (and below $1$) for small $z_0$ (e.g., at $f = 10^{-5}$ in 3D, $C^{\mathrm{raw}} \approx 0.0239 < 1/4 < 1$). Thus the floor $\max(1, C^{\mathrm{raw}}(z_0))$ in (2.1) is structurally necessary.
2. **Exact sharpness of $\alpha_3 = 1/8$ and $\alpha_{n\ge 4} = 1/4$:** For every integer $k \ge 3$, a $k \times k$ square cylinder of $s = 4k$ vertical plaquettes in $\mathbb{Z}^3$ has boundary perimeter $4k$ in exactly $2$ horizontal layers and strictly encloses $2(k-1)^2 = \frac{1}{8}(4k - 4)^2 = \alpha_3(s - 4)^2$ interior vertices. In $n \ge 4$, $4$ paired layers of perimeter $4k$ attain $4(k-1)^2 = \frac{1}{4}(4k - 4)^2 = \alpha_n(s - 4)^2$ identically.

---

## 5. Verification & Negative Controls

Running `python3 verify_certificate.py` certifies all four theorems and 8 hypothesis-perturbation negative controls (`NC1`–`NC8`) in pure Python 3 stdlib exact rationals (`ALL_CHECKS_PASSED`). Running `python3 -O verify_certificate.py` exits with code `2`.
