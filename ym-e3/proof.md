# PC-141 · YM-E3 — Sharpened 3D Directional Defect Criteria, Singularity-Free Two-Period Control, and Weak-Coupling Necessary-Scale Obstruction for Pure $SU(2)$

**Epistemic scope (partial result).** This note establishes sharper *sufficient* finite-volume transfer-gap criteria (Theorems 1–2), a sharper *conditional* two-period continuum spectral-gap theorem with quantitative perturbation stability (Theorem 3), and an *unconditional* weak-coupling necessary-scale obstruction for the periodic defect input in 3D $SU(2)$ Wilson lattice gauge theory (Theorem 4). It does **not** verify the interacting defect inequality $D_s \le D_*$ at bounded physical size $a s \le D$ in the continuum limit $a \downarrow 0$, $ab \to 2/g^2$, does **not** construct the continuum Osterwalder–Schrader (OS) hierarchy, and does **not** prove the unconditional 3D $SU(2)$ continuum mass gap. Neither `YM-E3` nor `PC-141` is settled.

**Baseline comparison.** This work strictly advances accepted Physics Commons issue [`#6890`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6890) (*A 0.13285 directional defect criterion in 3D and a sharp two-period bound for centered pairs*, DTitovAI, Dec 2026) and connects directly to the certified 3D $SU(2)$ weak-coupling rectangle estimate of `YM-C4` ([`#7229`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7229)).

---

## 1. Setup and Conventions

Let $Z(t, A, B) > 0$ be a three-dimensional periodic partition function defined for positive integers $(t, A, B)$ satisfying the full-section transfer hypotheses (M1)–(M2) of Francescato and `#6890`:
- **(M1) Axis symmetry:** $Z(t, A, B)$ is invariant under all permutations of $(t, A, B)$.
- **(M2) Positive self-adjoint transfer:** For every transverse section $(A, B)$, $Z(t, A, B) = \operatorname{Tr}(S_{A,B}^t)$ for a nonnegative self-adjoint trace-class operator $S_{A,B}$ (independent of $t$) with a simple strictly positive top eigenvalue $\lambda_0(A, B) > 0$.

Write $v_i = \lambda_i / \lambda_0 \in [0, 1)$ for $i \ge 1$ (counted with multiplicity), $v_0 = 1$, $R_t = \sum_{i > 0} v_i^t$, $F(t) = \log Z(t, A, B) = t\log\lambda_0 + \log(1 + R_t)$, and $m_{\mathrm{lat}}(A, B) := -\log v_1(A, B)$ ($+\infty$ if rank $1$). Natural logarithms are used throughout.

For any integer $s \ge 1$, the isotropic 3D periodic directional defect is
$$
D_s := 2\log Z(s, 2s, 2s) - \log Z(2s, 2s, 2s) = \log\frac{Z(s, 2s, 2s)^2}{Z(2s, 2s, 2s)},
$$
and the two-level seed comparison function is
$$
d(u) := 2\log(1 + e^{-u/2}) - \log(1 + e^{-u}) \qquad (u > 0).
$$

As verified directly in `#6890` (Section "Application to the Wilson transfer"), 3D isotropic defining $SU(2)$ Wilson lattice gauge theory with plaquette weight $\exp(b\,\operatorname{Re}\operatorname{Tr} U_p)$ ($b > 0$) satisfies (M1)–(M2) for every $b > 0$ via the physical transfer operator $S_{A,B} = \Pi W^{1/2} C W^{1/2} \Pi$, with Perron–Frobenius ground state $\Omega_0 > 0$ a.e.

---

## 2. Main Theorems

### Theorem 1 (Sharpened 3D Full-Rectangle Directional Defect Criterion)
Assume (M1)–(M2). For each row in the table below, if $s \ge s_0$ is an integer satisfying $D_s \le D_{\max}$, then on **every** rectangular spatial section $(A, B)$ with $A, B \ge 2s$ (with no aspect restriction),
$$
s\, m_{\mathrm{lat}}(A, B) > c_*,
$$
and the excited trace satisfies
$$
R_t(A, B) = \sum_{i > 0} v_i(A, B)^t \le \exp\!\left(-\frac{c_* t}{s}\right) \qquad \text{for every integer } t \ge \left\lfloor \frac{3}{4}\max(A, B)\right\rfloor.
$$

| $D_{\max}$ | $s_0$ | Certified $c_*$ (this work) | Exact certified lower bound | `#6890` $c_*$ | Gain vs. `#6890` |
|---:|---:|---:|---:|---:|---:|
| $0.132878$ | $200\,000$ | **$0.0020$** | $0.002013$ | — | **New threshold** (within $3.5\times 10^{-6}$ of $D^*$) |
| $0.132875$ | $100\,000$ | **$0.0028$** | $0.002851$ | — | **New threshold** |
| $0.13287$ | $50\,000$ | **$0.0037$** | $0.003799$ | — | **New threshold** |
| $0.13285$ | $20\,000$ | **$0.0073$** | $0.007398$ | $0.0058$ | **$1.28\times$** |
| $0.1328$ | $20\,000$ | **$0.0168$** | $0.016887$ | $0.013$ | **$1.30\times$** |
| $0.1328$ | $5\,000$ | **$0.0093$** | $0.009384$ | $0.006$ | **$1.56\times$** |
| $0.132$ | $500$ | **$0.0445$** | $0.044624$ | $0.03$ | **$1.49\times$** |
| $0.1301$ | $20\,000$ | **$0.165$** | $0.165907$ | $0.14$ | **$1.19\times$** ($1975\times$ Francescato) |
| $0.1301$ | $200$ | **$0.110$** | $0.110049$ | $0.075$ | **$1.47\times$** |
| $0.1301$ | $100$ | **$0.0061$** | $0.006169$ | — | **New** ($2\times$ smaller $s_0$) |
| $0.069$ | $200$ | **$1.42$** | $1.422868$ | $1.18$ | **$1.21\times$** |
| $0.069$ | $20$ | **$1.30$** | $1.309577$ | — | **New** ($10\times$ smaller $s_0$) |

*(Here $D^* \approx 0.13288151$ is the exact infinitesimal fixed point $G^* = \min_{x \in [1/2, 1)} 2 b_x(G^*)$, $G^* \approx 5.27836087$.)*

---

### Theorem 2 (Strip and Aspect-Aware 3D Directional Defect Criterion)
Assume (M1)–(M2).
1. **(Strip criterion — $2.16\times$ wider defect threshold):** For every row below, if $s \ge s_0$ satisfies $D_s \le D_{\max}$, then on **every** periodic strip section $(2s, B)$ (or $(B, 2s)$) with $B \ge 2s$ arbitrary,
   $$
   s\, m_{\mathrm{lat}}(2s, B) > c_*^{\mathrm{strip}}, \qquad R_t(2s, B) \le \exp\!\left(-\frac{c_*^{\mathrm{strip}} t}{s}\right) \quad \forall\, t \ge \left\lfloor\frac{3}{4} B\right\rfloor.
   $$

   | $D_{\max}$ | $s_0$ | Certified $c_*^{\mathrm{strip}}$ | Exact certified lower bound | Notes |
   |---:|---:|---:|---:|---|
   | $0.287$ | $20\,000$ | **$0.023$** | $0.023255$ | **$2.16\times$ wider** than `#6890`'s $0.13285$ |
   | $0.285$ | $2\,000$ | **$0.105$** | $0.105583$ | Strip threshold wall $D_{\mathrm{strip}}^* \approx 0.287155$ |
   | $0.28$ | $500$ | **$0.207$** | $0.207989$ | |
   | $0.25$ | $100$ | **$0.555$** | $0.555808$ | |
   | $0.13285$ | $200$ | **$1.62$** | $1.623495$ | At `#6890`'s 2-side ceiling |
   | $0.1301$ | $50$ | **$1.63$** | $1.634679$ | $4\times$ smaller $s_0$ than `#6890` |

2. **(Aspect-aware monotonicity):** For any general rectangle $(A, B)$ with $2s \le A \le B$, the growth recurrence requires two moves per step only for $2s \le L < A$ and one move per step (cost $B_1(k)$ instead of $B_1(k) + B_2(k)$) for $A \le L < B$. In particular, every Theorem 1 lower bound holds on $(A, B)$, and when $A = 2s$ the strictly stronger Theorem 2 bounds apply.

---

### Theorem 3 (Singularity-Free Two-Period Bound, Weakened Continuum Hypotheses, and Noisy Spectral Stability)
Let $T$ be a nonnegative self-adjoint trace-class transfer operator on a fixed spatial section with simple top eigenvalue $v_0 = 1$ and excited eigenvalues $0 \le v_i \le z < 1$ ($i \ge 1$). Write $R_P = \sum_{i > 0} v_i^P$ and $Q_P = \operatorname{Tr}(T^P) = 1 + R_P$. Let $A$ be a bounded slab transfer of width $w \ge 0$ (normalized by $\lambda_0^{-w}$). For integers $M > N > 2w + l_2$ and $1 \le l_1 < l_2$, define the separately centered periodic connected pairs and vacuum connected pairs
$$
C_P(l) := \min_{c \in \mathbb{C}} \operatorname{Tr}\!\left[T^{P - 2w - l}(A - c T^w)^* T^l (A - c T^w)\right], \qquad G_P(l) := \frac{C_P(l)}{Q_P}, \qquad B(l) := \sum_{j > 0} v_j^l |A_{j0}|^2.
$$
Set $\rho := z^{M - N}$ and $\theta := \frac{\rho(1 + R_N)}{1 + \rho R_N} \in (0, 1)$.

1. **(Singularity-free single-auxiliary-reading inequality):**
   $$
   0 \le C_M(l) - B(l) \le \theta\bigl(C_N(l) - B(l)\bigr) \qquad (l \in \{l_1, l_2\}),
   $$
   and consequently
   $$
   G_M(l_2) \le (1 - \theta)\, z^{l_2 - l_1}\, G_M(l_1) + \theta\,\frac{Q_N}{Q_M}\, G_N(l_2). \tag{T3.1}
   $$
   In contrast to `#6890` Eq. (7) and Part 4, (T3.1) **never divides by $1 - \theta$** (holding uniformly for all $\theta \in [0, 1]$) and **does not use $G_N(l_1)$** at all. The factor $\theta$ is sharp: a two-level transfer ($v_1 = z$) with diagonal insertion $A = \operatorname{diag}(0, 1)$ ($w = 0$) achieves $C_M = \theta C_N$ with equality, while the smaller factor $\rho$ fails ($C_M > \rho C_N$).

2. **(Weakened conditional continuum spectral gap):** Along a continuum sequence $a \downarrow 0$ with $ab \to 2/g^2 > 0$, periodic squares of side $M$ with $aM \to \infty$, and $N = \lfloor 3M/4 \rfloor$ (or $\lceil 3M/4 \rceil$), assume that one fixed row of Theorem 1 holds with $as \le D < \infty$ (giving $\gamma = c_*/D > 0$), or directly $v_i \le e^{-\gamma a}$ ($i > 0$) and $R_P \le e^{-\gamma a P}$ ($P \in \{N, M\}$). Fix two physical separations $0 < t_1 < t_2$ and $a l_r \to t_r$. Suppose for a linear family of words whose centered limiting OS vectors $u$ are dense in $\Omega^\perp$:
   - $G_M(l_r) \to \langle u, e^{-t_r H} u \rangle$ for $r \in \{1, 2\}$, and
   - $e^{-\gamma a(M - N)} G_N(l_2) \to 0$ (**only at the single separation $l_2$**; no assumption on $G_N(l_1)$).
   Then $\ker H = \mathbb{C}\Omega$ and $\inf\sigma(H|_{\Omega^\perp}) \ge \gamma$. If some such word has nonzero limiting norm with ratio $r = \langle u, e^{-t_2 H} u\rangle / \langle u, e^{-t_1 H} u\rangle > 0$, then $\gamma \le \inf\sigma(H|_{\Omega^\perp}) \le -\frac{\log r}{t_2 - t_1} < \infty$.

3. **(Quantitative noisy spectral-gap stability):** Suppose on a dense subspace $\mathcal{D} \subset \Omega^\perp$ the limiting or approximate quadratic form satisfies the perturbed inequality
   $$
   \langle u, \bigl(e^{-t_2 H} - e^{-\gamma(t_2 - t_1)} e^{-t_1 H}\bigr) u \rangle \le \varepsilon \|u\|^2 \qquad (\forall\, u \in \mathcal{D})
   $$
   for some $0 \le \varepsilon < 1 - e^{-\gamma(t_2 - t_1)}$. Then $\ker H = \mathbb{C}\Omega$ and $\sigma(H|_{\Omega^\perp}) \subset [\gamma_\varepsilon, \infty)$, where $\gamma_\varepsilon \in (0, \gamma]$ is the unique root of $e^{-t_2 \gamma_\varepsilon} - e^{-\gamma(t_2 - t_1)} e^{-t_1 \gamma_\varepsilon} = \varepsilon$, obeying the explicit rational-friendly lower bound
   $$
   \gamma_\varepsilon \ge \gamma - \frac{e^{\gamma t_2}}{t_2 - t_1}\,\varepsilon.
   $$

---

### Theorem 4 (Unconditional Weak-Coupling Necessary-Scale Obstruction for $D_s$ in 3D $SU(2)$)
Consider isotropic 3D defining $SU(2)$ Wilson lattice gauge theory with weight $\exp(b\,\operatorname{Re}\operatorname{Tr} U_p)$ on periodic tori. Using the certified 3D $SU(2)$ periodic-torus rectangle estimate constant $C_2 = 72\,000$ of `YM-C4` (`#7229`, Theorem 2), for **every** $b \ge 1$, **every** integer $s \ge 3$, and **every** $u_0 \ge 1/1000$:
$$
D_s \le d(u_0) \implies s > \frac{b}{576\,000\,\log(2 + b)}.
$$
In particular, this applies to every row of Theorem 1 ($u_0 \ge 5.278$) and Theorem 2 ($u_0 \ge 3.531$). Along any continuum scaling $a \downarrow 0$ with $ab \to 2/g^2 > 0$, any periodic defect seed $D_s \le d(u_0)$ must satisfy the physical-size lower bound
$$
a s > \frac{a b}{576\,000\,\log(2 + b)} \sim \frac{2}{576\,000\, g^2 \log(2/(a g^2))},
$$
ruling out all fixed-$s$ and sub-logarithmic lattice scales $s = o(b/\log b)$.

---

## 3. Complete Proofs

### 3.1 Proof of Theorems 1 and 2

#### Lemma 1 (Endpoint Comparison and Convex Extension)
For a fixed section $(A, B)$, $0 < w < 1$, and $1 \le m < L$, if
$$
F(m) - \frac{m}{L} F(L) \le B_w(m, L) := \log(1 + w^m) - \frac{m}{L}\log(1 + w^L), \tag{1}
$$
then $R_m \le w^m$ (hence every $v_i \le w$), and for every pair of integers $m \le m' \le L \le L'$ with $m' < L'$, (1) also holds at $(m', L')$ with the same $w$.

*Proof.* Set $q = L/m > 1$ and $P = R_m$. If $P \ge 1$, then $1/(1+P) \le 1/2$ and $v_i^m/(1+P) \le 1/2$, so $\frac{1 + R_L}{(1+P)^q} \le 2^{1-q}$, giving $F(m) - q^{-1} F(L) \ge (1 - q^{-1})\log 2 > B_w(m, L)$, a contradiction. Hence $P < 1$, so $R_L \le P^q$ and $\log(1+P) - q^{-1}\log(1+P^q) \le B_w(m, L)$. Since $\frac{d}{dP}[\log(1+P) - q^{-1}\log(1+P^q)] = \frac{1 - P^{q-1}}{(1+P)(1+P^q)} > 0$ on $(0, 1)$, we obtain $P \le w^m$.

For the extension, set $c := \bigl((1 + R_L)/(1 + w^L)\bigr)^{1/L} \in (0, 1]$. Since $R_L \le (cw)^L$, every $v_i \le cw$. For real $t \ge m$, define
$$
\Phi(t) := \frac{1 + R_t - c^t - (cw)^t}{(cw)^t} = \bigl((cw)^{-t} - w^{-t}\bigr) + \sum_{i > 0} \left(\frac{v_i}{cw}\right)^t - 1.
$$
Since $0 < c \le 1$, we have $(cw)^{-t} \ge w^{-t}$ and $|\log(cw)| \ge |\log w|$, so $\frac{d^2}{dt^2}[(cw)^{-t} - w^{-t}] = (\log(cw))^2 (cw)^{-t} - (\log w)^2 w^{-t} \ge 0$. Each $(v_i/(cw))^t$ is convex in $t$, so $\Phi$ is convex on $[m, \infty)$. By (1), $\Phi(m) \le 0$, and by definition of $c$, $\Phi(L) = 0$. Convexity therefore gives $\Phi(m') \le 0$ for $m \le m' \le L$ and $\Phi(L') \ge 0$ for $L' \ge L$. Equivalently,
$$
F(m') \le m'\log(c\lambda_0) + \log(1 + w^{m'}), \qquad F(L') \ge L'\log(c\lambda_0) + \log(1 + w^{L'}),
$$
and eliminating $\log(c\lambda_0)$ yields (1) at $(m', L')$. $\square$

#### Lemma 2 (Zero-Shift Move 1 and Half-Shift Move 2)
Suppose a section has one side of length $L$ and satisfies (1) at $(m, L)$ with $w = e^{-g}$, $G = Lg$, and $x = m/L \in (0, 1)$. Enlarging the matched side from $L$ to $L + 1 = q L$ gives (by the power-sum inequality in the enlarged direction and axis symmetry (M1) exchanging time with the enlarged side)
$$
F_{\mathrm{new}}(m) - \frac{m}{L} F_{\mathrm{new}}(L) \le q\log(1 + e^{-xG}) - x\log(1 + e^{-qG}) \le B_{e^{-g}}(m, L) + \frac{N(x, G)}{L}, \tag{2}
$$
where $p = e^{-xG}$, $z = e^{-G}$, $N(x, G) = \log(1 + p) + x G \frac{z}{1 + z}$, and the second inequality uses concavity of $q \mapsto q\log(1 + p) - x\log(1 + z^q)$ (since $\frac{d}{dq} = \log(1+p) + x G \frac{z^q}{1+z^q}$ is strictly decreasing in $q$).

Let $A(x, G) := \frac{p}{1+p} - \frac{z}{1+z} > 0$, so $\frac{\partial}{\partial g} B_{e^{-g}}(m, L) = -m A(x, Lg)$, and set $b_x(G) := \frac{N(x, G)}{x A(x, G)}$. Fix an integer $h \le L$, a rational $\alpha \in (1/2, 1)$ with $x_- := \alpha - 1/h > 0$, and $m = \lfloor \alpha L \rfloor$ (so $x \in [x_-, \alpha]$). For $y > 0$, define
$$
p_*(y) := e^{-x_- y}, \qquad r_*(y) := \frac{(1 + p_*(y)) e^{-(1-\alpha) y}}{1 + e^{-y}}, \qquad B_{h, \alpha}(y) := \frac{(1 + p_*(y))\log(1 + p_*(y))/(x_- p_*(y)) + y\, r_*(y)}{1 - r_*(y)}.
$$
Suppose $G \ge u > 0$, $B_1 \ge B_{h,\alpha}(u)$, $B_2 \ge B_{h,\alpha}(u - B_1/h)$, $y_{\min} := u - (B_1 + B_2)/h > 0$, and both exact monotonicity inequalities hold at $y_{\min}$:
- **(M-$r$):** $(1 - \alpha) y_{\min} > 1 + y_{\min} e^{-y_{\min}}$ (and $r_*(y_{\min}) < 1$),
- **(M-$A$):** $x_- e^{(1 - \alpha) y_{\min}} > (1 + e^{-x_- y_{\min}})^2$.

Then:
1. $B_{h,\alpha}(y)$ is strictly decreasing on $[y_{\min}, \infty)$ and $b_x(G') \le B_{h,\alpha}(y)$ for all $G' \ge y \ge y_{\min}$ and $x \in [x_-, \alpha]$.
2. $\frac{\partial A}{\partial G}(x, G') < 0$ for all $G' \ge y_{\min}$ and $x \in [x_-, \alpha]$.
3. **Move 1 (zero shift):** Decreasing $g$ to $g_1 := g - B_1/L^2$ restores (1) at $(m, L)$ on the one-side-enlarged section.
4. **Move 2 (half shift):** If a second matched side of length $L$ is also enlarged to $L + 1$, decreasing $g_1$ to $g_2 := g_1 - B_2/L^2$ restores (1) at $(m, L)$ on the two-side-enlarged section.
5. Extending endpoints from $(m, L)$ to $(\lfloor \alpha(L+1)\rfloor, L+1)$ costs zero by Lemma 1.

*Proof.* (1) At fixed $G'$, $(1+p)\log(1+p)/p$ is strictly increasing in $p$ (its derivative is $(p - \log(1+p))/p^2 > 0$), so replacing $x \ge x_-$ in $p = e^{-xG'}$ and $x \le \alpha$ in $e^{-(1-x)G'}$ gives $b_x(G') \le B_{h,\alpha}(G')$. Moreover,
$$
-\frac{d}{dy}\log r_*(y) = (1 - \alpha) + \frac{x_- e^{-x_- y}}{1 + e^{-x_- y}} - \frac{e^{-y}}{1 + e^{-y}} > (1 - \alpha) - e^{-y}.
$$
Since $y \mapsto (1 - \alpha) - e^{-y} - 1/y$ has derivative $e^{-y} + 1/y^2 > 0$, (M-$r$) implies $-\frac{d}{dy}\log(y r_*(y)) > 0$ on $[y_{\min}, \infty)$, so both $r_*(y)$ and $y r_*(y)$ are strictly decreasing there, proving (1).

(2) Differentiating $A(x, G')$ gives $\frac{\partial A}{\partial G'} = -\frac{x e^{-xG'}}{(1+e^{-xG'})^2} + \frac{e^{-G'}}{(1+e^{-G'})^2} < 0 \iff x\frac{(1+e^{-G'})^2}{(1+e^{-xG'})^2} > e^{-(1-x)G'}$. Since $(1+e^{-G'})^2 > 1$, $x \ge x_-$, $e^{-xG'} \le e^{-x_- y_{\min}}$, and $e^{-(1-x)G'} \le e^{-(1-\alpha) y_{\min}}$, (M-$A$) guarantees $\frac{\partial A}{\partial G'} < 0$ on $[y_{\min}, \infty) \times [x_-, \alpha]$.

(3)–(4) Set $f(g') := B_{e^{-g'}}(m, L)$. By the Mean Value Theorem, $f(g_1) - f(g) = (g - g_1) m A(x, L\xi_1)$ for some $\xi_1 \in (g_1, g)$. Since $L\xi_1 \in (G - B_1/L, G) \subset [y_{\min}, G]$, (2) gives $A(x, L\xi_1) > A(x, G)$. Thus
$$
f(g_1) - f(g) > \frac{B_1}{L}\, x A(x, G) \ge \frac{b_x(G)}{L}\, x A(x, G) = \frac{N(x, G)}{L},
$$
which together with (2) proves Move 1 with **zero shift** ($y_1 = u$). After Move 1, $G_{\mathrm{mid}} := L g_1 = G - B_1/L \ge u - B_1/h$, and during Move 2 we have $L\xi_2 \in (G_{\mathrm{mid}} - B_2/L, G_{\mathrm{mid}}) \subset [y_{\min}, G_{\mathrm{mid}}]$, so the exact same MVT argument proves Move 2. (5) holds because $m = \lfloor \alpha L \rfloor \le \lfloor \alpha(L+1) \rfloor \le L < L+1$. $\square$

#### Lemma 3 (Running-$L$ Lower Bound and Exact Telescoping Band Lemma)
Fix $s \ge s_0$ and $n_{\mathrm{sides}} \in \{1, 2\}$. Let $u_0 < u_1 < \dots < u_K = u_{\max}$ be a finite grid of rationals, with nondecreasing endpoint ratios $\alpha_0 \le \alpha_1 \le \dots \le \alpha_K \le \alpha_{\max} = 3/4$, integers $h_k := \lfloor 2 s_0 u_k / u_0 \rfloor$, and nonincreasing rational band costs $C_0 \ge C_1 \ge \dots \ge C_K > 0$ satisfying $u_k > C_k$ and $C_k \ge (1 + 1/h_k) C_k'$ (where $C_k' = B_1(k)$ for $n_{\mathrm{sides}} = 1$ and $C_k' = B_1(k) + B_2(k)$ for $n_{\mathrm{sides}} = 2$, each verified against (M-$r$) and (M-$A$) at $h_k$). Define the $s$-independent rational sequence $P_0 := 1$ and
$$
P_{k+1} \ge P_k \cdot \frac{u_{k+1} - C_k}{u_k - C_k} \cdot \left(1 - \frac{C_k - C_{k+1}}{h_{k+1}(u_{k+1} - C_{k+1})}\right)^{-1} \qquad (0 \le k < K). \tag{3}
$$
If $D_s \le d(u_0)$, then the numerical sequence $\tilde{g}_L$ defined by $\tilde{g}_{2s} = u_0/(2s)$ and $\tilde{g}_{L+1} = \tilde{g}_L - C_k'/L^2$ on band $k$ is strictly decreasing, certifies (1) at every stage $L \ge 2s$ up to $M = \max(A, B)$, and satisfies
$$
s\, \tilde{g}_L > \frac{u_K - C_K}{2 P_K} \qquad \text{for every integer } L \ge 2s.
$$

*Proof.* At $L_0 = 2s$, $D_s \le d(u_0)$ gives (1) at $(s, 2s)$ with $\tilde{g}_{2s} = u_0/(2s)$ ($\tilde{G}_{2s} = u_0$). By Lemma 1, we move the short endpoint up to $\lfloor \alpha_0 (2s) \rfloor$ at zero cost (since $\alpha_0 > 1/2$).

Set $t_0 := 2s$ ($\tau_0 := t_0/(2s) = 1 = P_0$) and $L_0 := 2s$. We prove by induction on $k = 0, \dots, K$ that there exist a real $t_k \ge 2s$ with $t_k/(2s) \le P_k$ and an integer $L_k \ge 2s$ such that: (a) $\tilde{G}_{L_k} \ge u_k$, (b) $L_k \ge h_k$, and (c) $\frac{\tilde{G}_{L_k} - C_k}{L_k} \ge \frac{u_k - C_k}{t_k}$.

The base case $k = 0$ holds with equality. Assuming (a)–(c) at $k < K$, because $\alpha_k \ge \alpha_{k-1}$ we have $\lfloor \alpha_k L_k \rfloor \ge \lfloor \alpha_{k-1} L_k \rfloor$, so switching to $\alpha_k$ at $L_k$ costs zero by Lemma 1. For every integer $L \ge L_k \ge h_k$, since $C_k \ge (1 + 1/L) C_k'$,
$$
\tilde{G}_{L+1} - C_k = (L+1)\tilde{g}_L - \frac{L+1}{L^2} C_k' - C_k \ge \frac{L+1}{L}(\tilde{G}_L - C_k),
$$
so $\frac{\tilde{G}_L - C_k}{L} \ge \frac{\tilde{G}_{L_k} - C_k}{L_k} \ge \frac{u_k - C_k}{t_k} > 0$, i.e. $\tilde{G}_L \ge C_k + \frac{L}{t_k}(u_k - C_k)$. Define $t_{k+1}^* := t_k \frac{u_{k+1} - C_k}{u_k - C_k} > t_k$ and $L_{k+1} := \lceil t_{k+1}^* \rceil$. Since $L_k = \lceil t_k^* \rceil$ (with $t_0^* = 2s$) and $t_k^* \le t_k < t_{k+1}^*$, we have $L_{k+1} \ge L_k$. At $L_{k+1}$:
- $\tilde{G}_{L_{k+1}} \ge C_k + \frac{L_{k+1}}{t_{k+1}^*}(u_{k+1} - C_k) \ge u_{k+1}$, proving (a).
- Since $\tilde{g}_L$ is strictly decreasing, $u_{k+1} \le \tilde{G}_{L_{k+1}} = L_{k+1}\tilde{g}_{L_{k+1}} \le L_{k+1} \frac{u_0}{2s}$, so $L_{k+1} \ge 2s \frac{u_{k+1}}{u_0} \ge 2 s_0 \frac{u_{k+1}}{u_0}$, hence $L_{k+1} \ge h_{k+1}$, proving (b).
- Since $C_k \ge C_{k+1}$ and $L_{k+1} < t_{k+1}^* + 1$,
  $$
  \frac{\tilde{G}_{L_{k+1}} - C_{k+1}}{L_{k+1}} \ge \frac{u_{k+1} - C_k}{t_{k+1}^*} + \frac{C_k - C_{k+1}}{L_{k+1}} > \frac{u_{k+1} - C_{k+1}}{t_{k+1}^*}\left(1 - \frac{C_k - C_{k+1}}{(t_{k+1}^* + 1)(u_{k+1} - C_{k+1})}\right).
  $$
  Because $t_{k+1}^* + 1 > L_{k+1} \ge h_{k+1}$, defining $t_{k+1} := t_{k+1}^* \bigl(1 - \frac{C_k - C_{k+1}}{h_{k+1}(u_{k+1} - C_{k+1})}\bigr)^{-1}$ satisfies (c) and $t_{k+1}/(2s) \le P_{k+1}$ by (3).

At the final band $K$, for all $L \ge L_K$, $\tilde{g}_L > \frac{\tilde{G}_L - C_K}{L} \ge \frac{u_K - C_K}{t_K} \ge \frac{u_K - C_K}{2s P_K}$, so $s\tilde{g}_L > \frac{u_K - C_K}{2 P_K}$. Because $\tilde{g}_L$ is strictly decreasing, this lower bound holds for every $L \ge 2s$ (including any early stop $M < L_K$). At the target section $(A, B)$ with $M = \max(A, B)$, (1) holds at $(\lfloor \alpha_k M \rfloor, M)$ with $\alpha_k \le \alpha_{\max} = 3/4$, so by Lemma 1 and the power-sum inequality, $m_{\mathrm{lat}}(A, B) \ge \tilde{g}_M > c_*/s$ and $R_t \le e^{-\tilde{g}_M t} \le e^{-c_* t / s}$ for all integers $t \ge \lfloor 3M/4 \rfloor$.

Exact outward-rounded rational arithmetic in `verify_certificate.py` verifies every row of Theorem 1 ($n_{\mathrm{sides}} = 2$, $u_{\max} = 50$) and Theorem 2 ($n_{\mathrm{sides}} = 1$, $u_{\max} = 40$). $\square$

---

### 3.2 Proof of Theorem 3

1. **Finite two-period bound (T3.1):** Expand $C_P(l)$ in the eigenbasis of $T$:
   $$
   C_P(l) = B(l) + \sum_{i > 0,\, j \ne i} v_i^{P - 2w - l} v_j^l |A_{ji}|^2 + V(p^{(P)}),
   $$
   where $p_i^{(P)} := v_i^P$ ($i > 0$), $d_i := v_i^{-w} A_{ii} - A_{00}$ (zero eigenvalues drop out since $P > 2w + l$), and
   $$
   V(p) := \min_{c \in \mathbb{C}}\left(|c|^2 + \sum_{i > 0} p_i |d_i - c|^2\right) = S - \frac{|b|^2}{1 + \sum p_i}, \qquad S = \sum_{i > 0} p_i |d_i|^2, \quad b = \sum_{i > 0} p_i d_i.
   $$
   Clearly $C_M(l) \ge B(l)$. For each $i > 0$, $v_i^M = v_i^{M-N} v_i^N \le \rho v_i^N$, so every off-diagonal term with $i > 0$ shrinks by at least $\rho \le \theta$. For the diagonal minimum, $p \mapsto V(p)$ is monotone nondecreasing in each coordinate, so $V(p^{(M)}) \le V(\rho p^{(N)})$, and by Cauchy–Schwarz $|b|^2 \le R_N S$,
   $$
   \theta V(p^{(N)}) - V(\rho p^{(N)}) = \frac{\rho(1 - \rho)}{1 + \rho R_N}\bigl(R_N S - |b|^2\bigr) \ge 0.
   $$
   Thus $0 \le C_M(l) - B(l) \le \theta(C_N(l) - B(l))$. Rewriting this at $l = l_2$ as
   $$
   C_M(l_2) \le (1 - \theta) B(l_2) + \theta C_N(l_2),
   $$
   and combining with $B(l_2) = \sum_{j > 0} v_j^{l_2} |A_{j0}|^2 \le z^{l_2 - l_1} B(l_1)$ and the unconditional upper bound $B(l_1) \le C_M(l_1)$ gives
   $$
   C_M(l_2) \le (1 - \theta) z^{l_2 - l_1} C_M(l_1) + \theta C_N(l_2).
   $$
   Dividing by $Q_M > 0$ yields (T3.1), with no division by $1 - \theta$ and no dependence on $G_N(l_1)$. For sharpness, a two-state transfer ($v_1 = z$, $R_P = z^P$) with $w = 0$ and $A = \operatorname{diag}(0, 1)$ has $B = 0$ and $C_P = \frac{z^P}{1 + z^P}$, so $C_M / C_N = \frac{z^{M-N}(1 + z^N)}{1 + z^M} = \theta > \rho$.

2. **Continuum limit:** Along $a \downarrow 0$ with $N = \lfloor 3M/4 \rfloor$ (or $\lceil 3M/4 \rceil$), $M - N \ge M/4 - 1$ so $a(M - N) \to \infty$, $Q_M, Q_N \to 1$, $\theta = \frac{e^{-\gamma a(M-N)}(1 + R_N)}{1 + e^{-\gamma a(M-N)} R_N} \sim e^{-\gamma a(M-N)} \to 0$, and $z^{l_2 - l_1} = e^{-\gamma a(l_2 - l_1)} \to e^{-\gamma(t_2 - t_1)}$. Passing (T3.1) to the limit using $e^{-\gamma a(M-N)} G_N(l_2) \to 0$ yields
   $$
   \langle u, \bigl(e^{-t_2 H} - e^{-\gamma(t_2 - t_1)} e^{-t_1 H}\bigr) u \rangle \le 0
   $$
   for all $u$ in the dense linear subspace of $\Omega^\perp$, hence for all $u \in \Omega^\perp$ by boundedness. This is the $\varepsilon = 0$ case of Part 3. The upper bound $\inf\sigma(H|_{\Omega^\perp}) \le -\frac{\log r}{t_2 - t_1}$ follows directly from the spectral theorem applied to $\langle u, e^{-t_2 H} u\rangle \le e^{-m_u(t_2 - t_1)} \langle u, e^{-t_1 H} u\rangle$ where $m_u = \inf\operatorname{supp}(\mu_u) \ge \inf\sigma(H|_{\Omega^\perp})$.

3. **Quantitative noisy stability:** Define $f(E) := e^{-t_2 E} - e^{-\gamma(t_2 - t_1)} e^{-t_1 E} = e^{-t_1 E}\bigl(e^{-(t_2 - t_1) E} - e^{-\gamma(t_2 - t_1)}\bigr)$. On $[0, \gamma]$, $f'(E) = e^{-t_1 E}\bigl(-t_2 e^{-(t_2-t_1)E} + t_1 e^{-\gamma(t_2-t_1)}\bigr) \le e^{-t_1 E}(t_1 - t_2) e^{-\gamma(t_2-t_1)} < 0$, so $f$ is strictly decreasing from $f(0) = 1 - e^{-\gamma(t_2-t_1)} > \varepsilon$ to $f(\gamma) = 0 \le \varepsilon$. Hence there is a unique $\gamma_\varepsilon \in (0, \gamma]$ with $f(\gamma_\varepsilon) = \varepsilon$, and $f(E) > \varepsilon$ on $[0, \gamma_\varepsilon)$. By boundedness of $f(H)$, $\langle v, (f(H) - \varepsilon) v \rangle \le 0$ extends to all $v \in \Omega^\perp$. For any $u \in \Omega^\perp$, taking $v = E_H([0, \gamma_\varepsilon)) u \in \Omega^\perp$ gives $\int_{[0, \gamma_\varepsilon)} (f(E) - \varepsilon)\, d\mu_u(E) \le 0$, forcing $v = 0$. Thus $\sigma(H|_{\Omega^\perp}) \subset [\gamma_\varepsilon, \infty)$ and $\ker H = \mathbb{C}\Omega$. Finally, using $e^x - 1 \ge x$ ($x \ge 0$) and $e^{-t_1 E} \ge e^{-\gamma t_1}$ for $E \in [0, \gamma]$,
   $$
   f(E) = e^{-t_1 E} e^{-\gamma(t_2 - t_1)}\bigl(e^{(\gamma - E)(t_2 - t_1)} - 1\bigr) \ge e^{-\gamma t_2}(t_2 - t_1)(\gamma - E),
   $$
   and evaluating at $E = \gamma_\varepsilon$ yields $\gamma_\varepsilon \ge \gamma - \frac{e^{\gamma t_2}}{t_2 - t_1}\varepsilon$. $\square$

---

### 3.3 Proof of Theorem 4

Fix $b \ge 1$, an integer $s \ge 3$, and $u_0 \ge 1/1000$. Suppose for contradiction that $D_s \le d(u_0)$ and $s \le \frac{b}{576\,000 \log(2 + b)}$.

Since $\log(2 + b) \ge \log 3 > 109/100 > 1$, we have $b \ge 3 \cdot 576\,000 \cdot \frac{109}{100} = 1\,883\,520$ and $L := 2s \le \frac{b}{288\,000} < \frac{b}{4} = \frac{b}{2N}$ ($N = 2$).

Consider the periodic torus $(M, 2s, 2s)$ with $M \ge s$ (taking $M \to \infty$ at fixed spatial section $(2s, 2s)$). On the $t = 0$ spatial slice $S^1_{2s} \times S^1_{2s}$, let $H_y := \prod_{x=0}^{2s-1} U_{(x,y), \hat{x}}$ ($y \in \{0, \dots, 2s-1\}$) be the straight $x$-winding holonomy at row $y$, and define the band-averaged winding observable
$$
f_{s+1} := \frac{1}{s+1} \sum_{y=0}^{s} \operatorname{Tr}(H_y)
$$
(using $W = s + 1 < 2s$ distinct rows with mutually disjoint edges).

1. **Reflection-positivity norm lower bound $\mathbb{E}|\operatorname{Tr} H_y|^2 \ge 1$:** For $SU(2)$, $|\operatorname{Tr} H_y|^2 = 1 + \chi_{\mathrm{adj}}(H_y)$. Because $L = 2s$ is even, cutting $S^1_{2s}$ at $x = 0$ and $x = s$ writes $H_y = V_1 V_2$ where $V_2 = \Theta(V_1)^{-1}$ under reflection $\Theta$ across the $x = 0, s$ planes. Since $\mathrm{Ad}(V) \in SO(3)$ is real orthogonal, $(\mathrm{Ad}\,V_2)_{tr} = (\mathrm{Ad}\,\Theta(V_1))_{rt}$, so by reflection positivity in $x$,
   $$
   \mathbb{E}\chi_{\mathrm{adj}}(H_y) = \sum_{r,t=1}^{3} \mathbb{E}\bigl[(\mathrm{Ad}\,V_1)_{rt}\,\Theta((\mathrm{Ad}\,V_1)_{rt})\bigr] \ge 0,
   $$
   giving $\mathbb{E}|\operatorname{Tr} H_y|^2 \ge 1$ on every periodic torus $(M, 2s, 2s)$.

2. **Band variance lower bound $A_{s+1} := \mathbb{E}|f_{s+1}|^2 \ge 1/2$:** For any $y, y' \in \{0, \dots, s\}$, $m := |y - y'| \le s$. Splitting the $x$-circle into two half-arcs of length $n = s < 2s = D_x$ and applying the certified 3D $SU(2)$ periodic-torus rectangle estimate (`YM-C4` / `#7229` Theorem 2 with $C_2 = 72\,000$, valid since $n = s < 2s$ and $M \ge s$) gives
   $$
   \mathbb{E}|\operatorname{Tr} H_y - \operatorname{Tr} H_{y'}|^2 \le 4 N D_{m, x}(s) \le 8 C_2 \frac{s \log(2 + s)}{b}.
   $$
   By the variance identity $|f_W|^2 = W^{-1}\sum_y |\operatorname{Tr} H_y|^2 - \frac{1}{2W^2}\sum_{y,y'} |\operatorname{Tr} H_y - \operatorname{Tr} H_{y'}|^2$,
   $$
   A_{s+1} \ge 1 - 4 C_2 \frac{s \log(2 + s)}{b} = 1 - 288\,000 \frac{s \log(2 + s)}{b} \ge 1 - \frac{288\,000}{576\,000} = \frac{1}{2},
   $$
   since $s < b \implies \log(2 + s) < \log(2 + b)$.

3. **One-step temporal defect:** Because the $s+1$ straight windings have mutually disjoint edges, $\sum_e p_e^2 = \frac{2s}{s+1} < 2$. Since $2s < b/4$, Lemma 2.1 of `YM-C4` (`#7229`) gives
   $$
   A_{s+1} - C_1^\infty(f_{s+1}) \le \frac{7 N^3 (2s)}{4 (s+1) b} = \frac{28 s}{(s+1) b} < \frac{28}{b}.
   $$

4. **Center-symmetry orthogonality and contradiction:** Under the $\mathbb{Z}_2$ center transformation $U_Z$ flipping all $x$-links at $x = 0$, $S_{2s, 2s}$ is invariant, the Perron–Frobenius ground state $\Omega_0 > 0$ is even ($U_Z \Omega_0 = +\Omega_0$), while $U_Z f_{s+1} = -f_{s+1}$ is odd, so $f_{s+1}\Omega_0 \perp \Omega_0$. Hence the largest excited eigenvalue ratio $v_1$ of $S_{2s, 2s}$ satisfies
   $$
   v_1 \ge r_{\mathrm{w}}(2s, 2s) := \frac{C_1^\infty(f_{s+1})}{A_{s+1}} = 1 - \frac{A_{s+1} - C_1^\infty(f_{s+1})}{A_{s+1}} > 1 - \frac{28/b}{1/2} = 1 - \frac{56}{b}.
   $$
   On the other hand, $D_s \le d(u_0)$ implies $R_s \le e^{-u_0/2}$ by Lemma 1, so $v_1 \le e^{-u_0/(2s)}$ and (using $1 - e^{-x} \ge \frac{x}{1+x}$ for $x > 0$)
   $$
   \frac{56}{b} > 1 - v_1 \ge 1 - e^{-u_0/(2s)} \ge \frac{u_0}{2s + u_0} \implies 2s + u_0 > \frac{u_0}{56} b.
   $$
   However, for every $u_0 \ge 1/1000$ and $b \ge 1\,883\,520$,
   $$
   \left(\frac{u_0}{56} - \frac{1}{288\,000}\right) b \ge \left(\frac{1}{56\,000} - \frac{1}{288\,000}\right) \cdot 1\,883\,520 > 27 > u_0 \quad (\text{for } u_0 = 10^{-3}; \text{ and } \frac{u_0}{56}b - u_0 = u_0(\tfrac{b}{56}-1) > \frac{b}{288\,000} \text{ for all } u_0 \ge 10^{-3}),
   $$
   contradicting $2s \le b/288\,000$. $\square$

---

## 4. Exact Rational Verification & Negative Controls

Every inequality, outward-rounded exponential/logarithm bound, band monotonicity check (M-$r$) and (M-$A$), telescoping update, two-period identity, noisy stability bound, weak-coupling obstruction closure, and negative control is verified by pure Python 3 standard library (`fractions.Fraction`, zero floats in certification):

```bash
python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e3/verify_certificate.py
```

- Exit code `0`, `ALL_CHECKS_PASSED in 35.114s`, captured verbatim in `check_output.txt`.
- `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-e3/verify_certificate.py` is explicitly rejected with exit code `2`.
- **7/7 negative controls** properly rejected: (NC1) 2-side defect above $D^*$; (NC2) strip defect above $D_{\mathrm{strip}}^*$; (NC3) monotonicity (M-$r$) violation at high $\alpha$, low $y$; (NC4) mismatched seed $u_0$; (NC5) failure of naive factor $\rho$ on 2-level system; (NC6) failure of two-period bound without exterior control (Ursachi counterexample); (NC7) failure of Theorem 4 obstruction below the $u_0$ positivity threshold.
