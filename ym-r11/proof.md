# Sharpened Hard-Cutoff Asymptotics and Finite-Degree Two-Cube Tests for the 4D SU(2) Wilson Transfer Matrix at b = 10

**Partial result for [PC-141 · YM-R11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-R11/).** This work studies the symmetric pure defining $SU(2)$ Wilson discrete-time transfer matrix at fixed coupling $b = 10$ ($\beta_W = 20$) on four-dimensional periodic rectangular and cubic tori with all periods $L_\mu \ge 4$. It strictly sharpens both the uniform hard-cutoff error exponent and transition window of [#6372](https://github.com/OpenRSI-Foundation/physics-commons/issues/6372) (building on [#5945](https://github.com/OpenRSI-Foundation/physics-commons/issues/5945)) and the finite-degree rational two-cube sufficient gap test of [#5945](https://github.com/OpenRSI-Foundation/physics-commons/issues/5945) and [#4310](https://github.com/OpenRSI-Foundation/physics-commons/issues/4310). A volume-uniform lower bound on the physical spectral gap at $b = 10$ (and the continuum mass gap) remains open.

---

## 1. Setup and Main Theorems

Equip the independent positive links of a four-dimensional periodic lattice $\Lambda = \prod_{\mu=0}^3 (\mathbb{Z}/L_\mu\mathbb{Z})$ ($L_\mu \ge 4$) with normalized Haar measure on $SU(2)$. Each unoriented plaquette $p$ carries the pure defining Wilson weight
$$
k(g) = \exp(10\,\chi_1(g)) = \sum_{j \ge 0} c_j\,\chi_j(g), \qquad c_j = d_j\,\kappa_j, \qquad d_j = j+1,
$$
where $\chi_j$ is the $SU(2)$ character of spin $j/2$, $\kappa_j = I_{j+1}(20)/10 = \sum_{r \ge 0} 10^{j+2r}/(r!(j+r+1)!)$, and $z = c_0 = I_1(20)/10$. On a cubic spatial torus of side $L \ge 4$, each time slice has $E = 3L^3$ spatial links and $E$ spatial plaquettes (more generally $E = 3\prod_{a=1}^3 L_a$ on rectangular spatial tori).

On the site-gauge-invariant subspace of $L^2(SU(2)^E)$, let $K$ be product convolution by $k$ over spatial links and $W$ multiplication by the product of spatial plaquette weights. The symmetric transfer operator $T = W^{1/2} K W^{1/2}$ and the Gram operator $B = K^{1/2} W K^{1/2}$ are positive trace-class operators sharing the same nonzero eigenvalues $\lambda_0 > \lambda_1 \ge \lambda_2 \ge \cdots$ (counted with multiplicity). Let $\Omega$ be the unique normalized positive top eigenvector of $B$, $P$ the orthogonal projection onto link labels $j \le n$ on every spatial link, $\mu_0 \ge \mu_1 \ge \cdots$ the eigenvalues of the compressed Gram operator $PBP$, and $F_n = \|P\Omega\|^2$. Set
$$
m = n + 1, \qquad c = 10\,e\,4^{5/6}, \qquad h_m = -6m\log(m/c), \qquad t = \frac{m}{40}, \qquad l = e^{-20}, \qquad D(x) = e^{100}(1+10x)e^{10x}.
$$

### Theorem 1 (Sharpened Uniform Hard-Cutoff Error, Transition Window, and Cylinder Comparison)
Let $L_{\min} = \min_{0 \le \mu \le 3} L_\mu \ge 4$, and define for $m \ge 40$ ($t = m/40 \ge 1$)
$$
\begin{aligned}
U_m^{(4)} &= l^{-195}\,(4t^6)^{-m}\,D(4t)\,D(t)^{20}\,D(t^{5/14})^{30}\,D(t^{15/56})^{32}\,D(t^{1/4})^{64}\,D(t^{5/28})^{16}\,D(t^{5/56})^{32}, \\
U_m^{(5)} &= l^{-185}\,(4t^6)^{-m}\,D(4t)\,D(t)^{20}\,D(t^{5/16})^{60}\,D(t^{1/4})^{64}\,D(t^{5/32})^{40}.
\end{aligned}
$$
1. **Single-face upper bound:** In the positive interpolation $k_s = k - (1-s)g_m$ ($s \in [0, 1]$, $g_m = \sum_{j \ge m} c_j \chi_j$) of #6372 §2, the single-face insertion ratio $J_p$ satisfies $J_p \le U_m^{(4)}$ uniformly for all periods $L_\mu \ge 4$, and $J_p \le U_m^{(5)}$ uniformly whenever $L_{\min} \ge 5$ (indeed whenever the two axes of $p$ have period at least $5$).
2. **Uniform asymptotic expansion:** Combining with the matching lower bound $A_m$ of #6372 §4 (which already satisfies $\log A_m = h_m + O(\log m)$), uniformly in all periods $\ge L_{\min}$,
$$
\log\left(\frac{1}{E}\log\frac{\lambda_0}{\mu_0}\right) = -6m\log(m/c) + \begin{cases} O(m^{5/14}) & (L_{\min} = 4), \\ O(m^{5/16}) & (L_{\min} \ge 5). \end{cases}
$$
The same expansion holds for $\operatorname{Tr} B^M / \operatorname{Tr}(PBP)^M$ normalized by $EM$ (temporal period $M \ge L_{\min}$), and for simultaneous six-orientation cutoff normalized by $2E$ or $2EM$.
3. **Narrowed transition window:** Let $x > c$ solve $6x\log(x/c) = \log E$. In the regime $m/x \to 1$, $(\mu_0/\lambda_0, F_n) \to (1,1)$ when $m - x$ grows positively faster than $x^{\gamma}/\log x$ and to $(0,0)$ when $x - m$ grows positively faster than $x^{\gamma}/\log x$, with $\gamma = 5/14$ for $L_{\min} = 4$ and $\gamma = 5/16$ for $L_{\min} \ge 5$ (narrowing #6372's unresolved window $x^{5/6}/\log x$ by $x^{10/21}$ and $x^{25/48}$ respectively).
4. **Preserved fifth-power ordered eigenvalue comparison:** Every integrated link in both expansions lies strictly inside the unwrapped 5-step kinetic cylinder $[-2, 3]$ and 4-step spatial cylinder $[-2, 2]$. Consequently, for every index $i \ge 0$ and both kinetic-only ($a = 1$) and simultaneous kinetic-spatial ($a = 2$) truncations,
$$
|\lambda_i(1)^5 - \lambda_i(0)^5| \le 5 a E\, U_m^{(k)}\, \lambda_0(1)^5 \qquad (k = 4 \text{ for } L_{\min}=4,\; k = 5 \text{ for } L_{\min} \ge 5),
$$
covering all mixed blocks without eigenvector alignment.

### Theorem 2 (Sharpened Finite-Degree Rational Two-Cube Sufficient Gap Tests at $b = 10, N = 8$)
Let $b_j$ ($0 \le j \le 100$) be the exact rational Taylor-100 character coefficients of $k(g) = \exp(10\chi_1(g))$, and let $I_L(d_T, d_S)$ denote the exact rational four-torus partition function on $(\mathbb{Z}/L\mathbb{Z})^4$ with temporal plaquette weight $\sum_{j=0}^{d_T} b_j \chi_j$ and spatial plaquette weight $w^{(d_S)} = \sum_{j=0}^{d_S} w_j \chi_j$ defined in §3. Each $w^{(d_S)}$ ($d_S \in \{34, 33, 32\}$) has strictly positive exact rational character coefficients ($w_j > 0$ for all $0 \le j \le d_S$, $w_0 = b_0$) and satisfies $|w^{(d_S)}/k - 1| \le \varepsilon_{d_S}$ everywhere on $SU(2)$ with $\varepsilon_{34} = 13/10000$, $\varepsilon_{33} = 9/2000$, $\varepsilon_{32} = 7/500$.

For every pair $(d_T, d_S)$ in the table below, the stated rational inequality between $I_{16}(d_T, d_S)$ and $I_8(d_T, d_S)^{16}$ implies $Q_8 = Z_{16}/Z_8^{16} \ge 97/100$, and hence by #4310 Theorem 1 implies $\lambda_1(L)/\lambda_0(L) \le \exp(-5/2048)$ on every cubic spatial torus of side $L \ge 8$:

| $(d_T, d_S)$ | One-link kinetic basis $\sum_{j=0}^{d_T} d_j^2$ | vs. #5945 (`5,525`) | Certified $(1 - 2X_{16})(1 - Y_{16})$ | Sufficient rational inequality |
|---|---:|---:|---:|---|
| `(24, 34)` | `5,525` | `0.0%` ($d_S$: `37 -> 34`) | $\ge 9999/10000$ (`0.999928`) | $9999\,I_{16} \ge 9700\,I_8^{16}$ |
| `(23, 34)` | `4,900` | `-11.3%` | $\ge 1999/2000$ (`0.999525`) | $1999\,I_{16} \ge 1940\,I_8^{16}$ |
| `(22, 34)` | `4,324` | `-21.7%` | $\ge 9969/10000$ (`0.996953`) | $9969\,I_{16} \ge 9700\,I_8^{16}$ |
| `(22, 33)` | `4,324` | `-21.7%` ($d_S$: `37 -> 33`) | $\ge 4969/5000$ (`0.993865`) | $4969\,I_{16} \ge 4850\,I_8^{16}$ |
| `(21, 34)` | `3,795` | `-31.3%` | $\ge 4907/5000$ (`0.981440`) | $4907\,I_{16} \ge 4850\,I_8^{16}$ |
| `(23, 32)` | `4,900` | `-11.3%` ($d_S$: `37 -> 32`) | $\ge 124/125$ (`0.992140`) | $496\,I_{16} \ge 485\,I_8^{16}$ |
| `(22, 32)` | `4,324` | `-21.7%` ($d_S$: `37 -> 32`) | $\ge 1949/2000$ (`0.974587`) | $1949\,I_{16} \ge 1940\,I_8^{16}$ |

---

## 2. Proof of Theorem 1 (Three-Layer Coplanar Singlet Split)

### 2.1. Geometry and Disjoint Edge Sets
Place the marked plaquette $p_0$ in the $(0, 1)$ coordinate plane with base vertex $(0,0,0,0)$ and corners $\{0,1\} \times \{0,1\} \times \{0\} \times \{0\}$. Let $E_0$ be its $4$ central links. Each $e \in E_0$ belongs to $5$ other plaquettes:
- $16$ **transverse first faces** $F_1^{\mathrm{tr}}$ (lying in planes $(0,2),(0,3),(1,2),(1,3)$), and
- $4$ **coplanar first faces** $F_1^{\mathrm{cp}}$ (lying in the $(0,1)$ plane: $[-1,0]\times[0,1]$, $[1,2]\times[0,1]$, $[0,1]\times[-1,0]$, $[0,1]\times[1,2]$).

Define the Layer-2 integrated link set $E_2 = E_2^{\mathrm{tr}} \cup E_2^{\mathrm{opp}} \cup E_2^{\mathrm{side}}$:
- $E_2^{\mathrm{tr}}$ ($16$ links): the unique edge of each $f \in F_1^{\mathrm{tr}}$ opposite its central edge. These $16$ links are precisely the boundaries of the $4$ translates $F_{\mathrm{tr}} = \{p_0 \pm e_2, p_0 \pm e_3\}$, four links per translate.
- $E_2^{\mathrm{opp}}$ ($4$ links): the edge of each $f \in F_1^{\mathrm{cp}}$ opposite its central edge.
- $E_2^{\mathrm{side}}$ ($8$ links): the two side edges of each $f \in F_1^{\mathrm{cp}}$ perpendicular to its central edge.

Crucially, **no transverse first face touches any link in $E_2^{\mathrm{opp}} \cup E_2^{\mathrm{side}}$**, because every vertex of $F_1^{\mathrm{tr}}$ in the $(0,1)$ plane is one of the four corners of $p_0$, whereas every link of $E_2^{\mathrm{opp}} \cup E_2^{\mathrm{side}}$ has at least one endpoint outside $\{0,1\}^2 \times \{0\}^2$.

Define the Layer-3 integrated link set $E_3 = E_3^{\mathrm{cor}} \cup E_3^{\mathrm{wrap}}$:
- The $4$ **corner squares** $F_{\mathrm{cor}} = \{[-1,0]\times[-1,0],\; [1,2]\times[-1,0],\; [-1,0]\times[1,2],\; [1,2]\times[1,2]\}$ in the $(0,1)$ plane each contain exactly $2$ links of $E_2^{\mathrm{side}}$. Let $E_3^{\mathrm{cor}}$ ($8$ links) be their remaining $2$ outer edges each.
- Along axis $\mu \in \{0, 1\}$, if $L_\mu = 4$, the two opposite edges in $E_2^{\mathrm{opp}}$ perpendicular to axis $\mu$ lie at coordinates $2$ and $-1 \equiv 3 \pmod 4$, forming a **wrap square** ($[2,3]\times[0,1]$ if $L_0=4$; $[0,1]\times[2,3]$ if $L_1=4$). Let $F_{\mathrm{wrap}}$ be this set of $0, 1,$ or $2$ wrap squares, and let $E_3^{\mathrm{wrap}}$ ($2|F_{\mathrm{wrap}}|$ links) be their $2$ side edges each (not in $E_2^{\mathrm{opp}}$).

All sets $E_0, E_2^{\mathrm{tr}}, E_2^{\mathrm{opp}}, E_2^{\mathrm{side}}, E_3^{\mathrm{cor}}, E_3^{\mathrm{wrap}}$ are pairwise disjoint, totaling $40$ links when $L_0, L_1 \ge 5$ and $40 + 2|F_{\mathrm{wrap}}| \le 44$ links for all $L_\mu \ge 4$.

### 2.2. Stabilization for $L \ge 5$ and Cylinder Span
On the unwrapped lattice $\mathbb{Z}^4$, every link in $E_0 \cup E_2 \cup E_3^{\mathrm{cor}}$ has coordinates in $[-1, 2] \times [-1, 2] \times [-1, 1] \times [-1, 1]$. Consequently:
1. Every plaquette touching any link in $E_0 \cup E_2 \cup E_3^{\mathrm{cor}}$ lies in $[-2, 3] \times [-2, 3] \times [-2, 2] \times [-2, 2]$, spanning $5$ consecutive unit intervals along axes $0, 1$ and $4$ consecutive unit intervals along axes $2, 3$. Since $5$ consecutive unit intervals are pairwise distinct modulo $L$ for every $L \ge 5$ (and $4$ consecutive unit intervals are distinct for $L \ge 4$), the expanded plaquette set ($185$ faces) and all link-face incidences are **identical for every rectangular torus with $L_0, L_1 \ge 5$ and $L_2, L_3 \ge 4$**.
2. In the unwrapped **5-step kinetic cylinder** ($t \in [-2, 3]$, where $p_0$ is temporal spanning $t \in [0, 1]$ along axis $0$ or $1$) and the unwrapped **4-step spatial cylinder** ($t \in [-2, 2]$, where $p_0$ is spatial at $t = 0$ with time along axis $2$ or $3$), every integrated link (including any spatial wrap links $E_3^{\mathrm{wrap}}$ when a spatial period equals $4$) lies strictly in the interior ($t \in [-1, 2]$ for kinetic, $t \in [-1, 1]$ for spatial). No spatial half-weight on the fixed boundary slices $t = -2, 3$ (or $t = -2, 2$) is expanded.

### 2.3. Exact Rational Singlet Multipliers
Expand $g_m$ on $p_0$ and $k_s$ on every other face touching $E_{\mathrm{int}} = E_0 \cup E_2 \cup E_3$. In any nonzero integrated term with labels $\ell_f \ge 0$ ($\ell_{p_0} = j \ge m$), the $SU(2)$ singlet constraint at each integrated link $e \in E_{\mathrm{int}}$ with designated owner face $f_0 \ni e$ gives $\sum_{f \ni e,\, f \ne f_0} \ell_f \ge \ell_{f_0}$. Hence for $t = m/40 \ge 1$ and any nonnegative rational weight $y_e \ge 0$,
$$
t^{y_e \left(\sum_{f \ni e,\, f \ne f_0} \ell_f - \ell_{f_0}\right)} \ge 1.
$$
Start with $(4t)^j / (4t^6)^m$ on $p_0$ and apply weight $5/4$ at each of the $4$ central links $e \in E_0$ (owned by $p_0$). This produces $(4t^6)^{j-m} \ge 1$ on $p_0$ and initial exponent $5/4$ on every first face $f \in F_1^{\mathrm{tr}} \cup F_1^{\mathrm{cp}}$. Next apply:
- **Case A ($L_0, L_1 \ge 5$):** $y_{\mathrm{tr}} = \frac{1}{4}$ on $E_2^{\mathrm{tr}}$, $y_{\mathrm{opp}} = \frac{5}{16}$ on $E_2^{\mathrm{opp}}$, $y_{\mathrm{side}} = \frac{5}{16}$ on $E_2^{\mathrm{side}}$, $y_{\mathrm{cor}} = \frac{5}{32}$ on $E_3^{\mathrm{cor}}$. Every face in the $20$ active faces $F_1^{\mathrm{tr}} \cup F_{\mathrm{tr}}$ receives exact exponent $1$. Among the $164$ remaining expanded faces: $4$ coplanar first faces ($5/4 - 5/16 - 10/16 = 5/16$), $20$ opposite second faces ($5/16$), $32$ non-corner side second faces ($5/16$), $4$ corner squares ($2(5/16) - 2(5/32) = 5/16$), $64$ non-translate transverse second faces ($1/4$), and $40$ corner-outer third faces ($5/32$). Total: $185$ faces.
- **Case B (all $L_\mu \ge 4$):** $y_{\mathrm{tr}} = \frac{1}{4}$ on $E_2^{\mathrm{tr}}$, $y_{\mathrm{opp}} = \frac{5}{14}$ on $E_2^{\mathrm{opp}}$, $y_{\mathrm{side}} = \frac{15}{56}$ on $E_2^{\mathrm{side}}$, $y_{\mathrm{cor}} = \frac{5}{56}$ on $E_3^{\mathrm{cor}}$, $y_{\mathrm{wrap}} = \frac{5}{28}$ on $E_3^{\mathrm{wrap}}$. All $20$ active faces receive exact exponent $1$. At $L = (4,4,4,4)$ ($195$ expanded faces), the $174$ non-active faces have exact exponents: $4$ coplanar first faces ($5/14$), $16$ non-wrap opposite second faces ($5/14$), $2$ wrap squares ($2(5/14) - 2(5/28) = 5/14$), $4$ corner squares ($2(15/56) - 2(5/56) = 5/14$), $4$ third faces touching two corner-outer and one wrap-outer link ($2(5/56) + 5/28 = 5/14$), $32$ non-corner side second faces ($15/56$), $64$ transverse second faces ($1/4$), $16$ wrap-outer third faces ($5/28$), and $32$ corner-outer third faces ($5/56$). When $0$ or $1$ axes of $p_0$ have period $4$, the same weights yield $\le 195$ faces and max non-active exponent $5/14$ (verified exhaustively over all $16$ tori in $\{4,5\}^4$).

### 2.4. Completion of Theorem 1
Taking absolute values, bounding $|\chi_j| \le d_j$, using $\sum_{j \ge 0} d_j c_j x^j \le D(x)$ (#6372 §2), and reinserting the at most $195$ (or $185$) expanded weights via $k_s \ge l = e^{-20}$ yields $J_p \le U_m^{(4)}$ (all $L_\mu \ge 4$) and $J_p \le U_m^{(5)}$ ($L_{\min} \ge 5$). Taking logarithms at $t = m/40$ gives $\log U_m^{(\gamma)} = -6m\log(m/c) + O(m^\gamma)$ with $\gamma = 5/14$ ($L_{\min} = 4$) and $\gamma = 5/16$ ($L_{\min} \ge 5$). Combining with the matching lower bound $A_m$ ($\log A_m = -6m\log(m/c) + O(\log m)$), the interpolation bounds (11)–(13) of #6372, the mean-value theorem on $6x\log(x/c) = \log E$, and the 5-step/4-step cylinder kernel domination of #6372 §5.1 completes the proof. $\square$

---

## 3. Proof of Theorem 2 (Exact Rational Spatial Polynomials and Two-Cube Tests)

### 3.1. Four-Link Conditioning and Interpolation Framework
By the four-link conditioning bound of #5945 (`local.md` §1 & §4), for any spatial weight $v$ with nonnegative summable character coefficients, constant term $v_0 \ge z_* = b_0$, and $|v/k - 1| \le \varepsilon$, the single-face insertion ratio $Z_j/Z_0$ obeys $0 \le Z_j/Z_0 \le d_j R_j^2 S_j^2$ (temporal face) and $0 \le Z_j/Z_0 \le d_j S_j^4$ (spatial face), where $R_j = I_{j+1}(100)/I_1(100)$ and $S_j = \min(1, R_j + ((1+\varepsilon)/(1-\varepsilon))^4 - 1)$.
Interpolating spatial weights as $(1-s)k + s w$ ($s \in [0, 1]$) gives $|\log(J_L/Z_L)| \le X_L$ with $X_L = (3 L^4 / z_*) [\delta + \sum_{j=0}^{100} d_j |b_j - w_j| S_j^4]$ and $\delta = e^{20} 20^{101}/101!$. Fixing spatial weight $w$ and truncating temporal weights to $\sum_{j=0}^{d_T} b_j \chi_j$ decreases the kinetic operator in operator order ($0 \preceq K_0 \preceq K$), so diagonal convexity in the eigenbasis of the positive trace-class transfer operator gives $(1 - Y_L) J_L \le I_L \le J_L$ with $Y_L = (3 L^4 / z_*) [\delta + \sum_{j=d_T+1}^{100} d_j b_j R_j^2 S_j^2]$. Since $X_{16} = 16 X_8$ and $Y_{16} = 16 Y_8$,
$$
\frac{Z_{16}}{Z_8^{16}} \ge e^{-2 X_{16}} (1 - Y_8)^{16} \frac{I_{16}}{I_8^{16}} \ge (1 - 2 X_{16})(1 - Y_{16}) \frac{I_{16}}{I_8^{16}}.
$$

### 3.2. Tail-Compensated Basis and Exact Rational Certification
We construct $w^{(d_S)}$ ($d_S \in \{34, 33, 32\}$) by fixing $w_j = b_j$ for $0 \le j \le j_0$ ($j_0 = 17$ for $d_S = 34$; $j_0 = 16$ for $d_S \in \{33, 32\}$) and adding an exact rational linear combination of the triangular basis $\psi_k(\theta) = (2 + \chi_1(\theta))^q \chi_k(\theta)$ ($q = \min(k - j_0 - 1, d_S - k)$, $j_0 < k \le d_S$). Each $\psi_k$ is supported strictly on $[j_0+1, d_S]$ and vanishes to order $q$ at $s = 1 + \cos\theta = 0$.

Writing $w^{(d_S)}(\theta) = P_{d_S}(s)$ in $s = 1 + \cos\theta \in [0, 2]$, we certify $\max_{s \in [0, 2]} |P_{d_S}(s) e^{20 - 20s} - 1| \le \varepsilon_{d_S}$ in pure `fractions.Fraction` arithmetic via adaptive interval subdivision: on each $[a, b] \subset [0, 2]$ with center $c$ and half-width $r$ obeying $20r \le 1/2$, we shift $P_{d_S}(c + u) = Q(u)$, multiply by the degree-10 Taylor polynomial of $e^{-20u}$ (Lagrange remainder $\le 2(20r)^{11}/11!$ since $e^{20r} \le e^{1/2} < 2$), bracket $e^{20 - 20c}$ to Taylor order 75, and verify $r_0 - \mathrm{tail}_R > 0$ and $\max(|v_{\mathrm{lo}} - 1|, |v_{\mathrm{hi}} - 1|) \le \varepsilon_{d_S}$. Combining with exact rational upper bounds on $R_j = I_{j+1}(100)/I_1(100)$ (165 series terms plus exact geometric tail $2500/(165(166+j))$) certifies all seven $(d_T, d_S)$ rows in Theorem 2. $\square$

---

## 4. Verification

Run the standalone zero-dependency Python 3 verifier:
```sh
python3 -I -B verify_certificate.py
```
Exact output is saved in `check_output.txt` (`ALL_CHECKS_PASSED`, exit code `0`, ~2.5s; `-O` rejected with exit code `2`).
