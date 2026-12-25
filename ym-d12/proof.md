# PC-141 · YM-D12: Independent Projected Four-Leg Ghost-Box Evaluator Comparison

**Block:** `YM-D12` (*Independent projected four-leg ghost-box evaluator comparison*)  
**Runtime:** `rmpr4-alpha` `4.0.0-alpha.5`  
**Verifier:** `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*`, refuses `-O` with exit code 2; `ALL_CHECKS_PASSED` in `1.80 s`, `8/8` negative controls passed)

---

## 1. Setup, Conventions, and Scope Honesty

Let $p \in \mathbb{R}^4 \setminus \{0\}$, $P = |p|$, $v = p/P$, and let $e \in S^3$ be a unit polarization vector with $c := e \cdot v = \cos\theta$. For any four distinct real collinear momentum knots $\mathbf{a} = (a_0, a_1, a_2, a_3) \in \mathbb{R}^4$ (corresponding to external collinear momenta $p_j = (a_j - a_{j-1}) p$ with $a_4 = a_0$, $\sum_{j=1}^4 p_j = 0$; the YM-D12 benchmark $(p, p, p, -3p)$ is $\mathbf{a}_* = (0, 1, 2, 3)$), define the rescaled Euclidean propagators and cutoff kernel:
$$
D_j(k) := |k + a_j v|^2, \qquad H(u) := (1 + u) e^{-u}, \qquad H_j(k) := H\bigl(R^2 D_j(k)\bigr), \qquad R := \rho P > 0.
$$
In Landau-gauge $\overline{\mathrm{MS}}$ before scheme-$X$ conversion (at $\bar\mu = P$, matching §6 of the November matching assessment and `GhostBoxSource.lean`), the normalized subtracted scalar ghost-box integral with transverse polarization ($e \cdot v = 0$) is
$$
C_R(\mathbf{a}) := \frac{8}{\pi^2} \int_{\mathbb{R}^4} \left[ \frac{(e \cdot k)^4}{\prod_{j=0}^3 D_j(k)} \prod_{j=0}^3 \bigl(1 - H_j(k)\bigr) - \frac{(e \cdot k)^4}{(|k + \bar a v|^2 + 1)^4} \right] d^4 k,
$$
where $\bar a = \frac{1}{4}\sum_{j=0}^3 a_j$. Setting $H_j \equiv 0$ defines the infinite-cutoff limit $C_\infty(\mathbf{a})$, and $\Delta_{\mathbf{a}}(R) := C_\infty(\mathbf{a}) - C_R(\mathbf{a})$ is the normalized infrared cutoff deficit (denoted $C_R, C_\infty, \Delta(R)$ at the benchmark $\mathbf{a}_* = (0, 1, 2, 3)$). For general unit polarization $e \in S^3$ ($e \cdot v = \cos\theta$), the Landau-gauge ghost-gluon vertex carries the outgoing ghost momentum, so the numerator $(e \cdot k)^4$ becomes $\prod_{j=0}^3 e \cdot (k + a_j v)$, yielding the angle-dependent finite constant $C_\infty(\mathbf{a}, \theta)$ in dimensional regularization ($d = 4 - 2\epsilon$, $\overline{\mathrm{MS}}$ subtraction of the universal $\theta$-independent $1/\epsilon$ pole).

**Scope honesty.** This work proves four new analytic and certified-rational theorems extending the conventional Landau-gauge $\overline{\mathrm{MS}}$ ghost-box side and finite-cutoff error analysis beyond `#4275`, `#4435`, and `#4807`. It does **not** re-prove the Lean 4 formalization of `SubmittedFinitePartTest` (already proved in `#4435`), does **not** prove universal simple-group color identities (proved separately in `ym-d8/`), and does **not** address scheme-$X$ conversion, non-ghost four-gluon diagrams, all-orders matching (`YM-D8`), or the Yang–Mills mass gap.

---

## 2. Theorem 1: Arbitrary Collinear Kinematics, Universal Polarization Law, and Confluent Limits

### Statement

**Theorem 1.** Let $\mathbf{a} = (a_0, a_1, a_2, a_3) \in \mathbb{R}^4$ have pairwise distinct entries, and for each unordered pair $0 \le i < j \le 3$ with complementary indices $\{k_1, k_2\} = \{0, 1, 2, 3\} \setminus \{i, j\}$, define the canonical divided-difference edge weight
$$
w_{ij}(\mathbf{a}) := \frac{1}{(a_i - a_{k_1})(a_i - a_{k_2})(a_j - a_{k_1})(a_j - a_{k_2})}.
$$
Then:
1. **(Universal knot identities)** For every distinct $\mathbf{a} \in \mathbb{R}^4$,
   $$
   \sum_{0 \le i < j \le 3} w_{ij}(\mathbf{a}) = 0, \qquad
   \sum_{0 \le i < j \le 3} w_{ij}(\mathbf{a})(a_i - a_j)^2 = 0, \qquad
   \sum_{0 \le i < j \le 3} w_{ij}(\mathbf{a})(a_i - a_j)^4 = 10.
   $$
2. **(Arbitrary-knot transverse constant)** The infinite-cutoff transverse constant has the exact closed form
   $$
   C_\infty(\mathbf{a}) = -6 \int_{\Delta_3} \log V_{\mathbf{a}}(x)\,dx = \frac{46}{15} - \frac{1}{5} \sum_{0 \le i < j \le 3} w_{ij}(\mathbf{a})(a_i - a_j)^4 \log|a_i - a_j|,
   $$
   where $V_{\mathbf{a}}(x) = \sum_{i<j}(a_i - a_j)^2 x_i x_j$. Its rational constant $\frac{46}{15}$ is completely independent of $\mathbf{a}$, and $C_\infty(\lambda\mathbf{a} + \beta) = C_\infty(\mathbf{a}) - 2\log|\lambda|$ for all $\lambda \neq 0, \beta \in \mathbb{R}$.
3. **(Universal polarization collapse)** For every unit polarization $e \in S^3$ with $e \cdot v = \cos\theta$, the $\overline{\mathrm{MS}}$ finite part $C_\infty(\mathbf{a}, \theta) = C_\infty(\mathbf{a}) + \cos^2\theta\,I_2(\mathbf{a}) + \cos^4\theta\,I_4(\mathbf{a})$ satisfies the exact universal relation
   $$
   I_4(\mathbf{a}) = 2\,I_2(\mathbf{a}) + \frac{4}{3}, \qquad
   C_\infty(\mathbf{a}, \theta) = C_\infty(\mathbf{a}) + (\cos^2\theta + 2\cos^4\theta)\,I_2(\mathbf{a}) + \frac{4}{3}\cos^4\theta,
   $$
   where $I_2(\mathbf{a})$ has universal rational part $-\frac{4}{5}$ (and $I_4(\mathbf{a})$ has universal rational part $-\frac{4}{15}$):
   $$
   I_2(\mathbf{a}) = -\frac{4}{5} + \sum_{0 \le i < j \le 3} \left[\frac{2}{3}\left(\frac{1}{u_{ij}v_{ij}} + \frac{1}{u'_{ij}v'_{ij}}\right) - \frac{4}{15} w_{ij}(\mathbf{a}) d_{ij}^2\right] d_{ij}^2 \log|d_{ij}|,
   $$
   with $d_{ij} = a_j - a_i$, $u_{ij} = a_{k_1} - a_i$, $v_{ij} = a_{k_2} - a_i$, $u'_{ij} = a_{k_1} - a_j$, $v'_{ij} = a_{k_2} - a_j$.
4. **(Longitudinal collapse & edge decoupling)** At longitudinal polarization $\theta = 0$ ($e = v$), the rational part is universally $2$, and an edge $ij$ decouples identically from the logarithmic sum of $C_\infty^{\mathrm{long}}(\mathbf{a}) := C_\infty(\mathbf{a}, 0)$ if and only if
   $$
   2(u_{ij}v_{ij} + u'_{ij}v'_{ij}) = d_{ij}^2.
   $$
   At the YM-D12 benchmark $\mathbf{a}_* = (0, 1, 2, 3)$, both length-$2$ edges $(0,2)$ and $(1,3)$ satisfy this condition, so $\log 2$ cancels identically:
   $$
   C_\infty^{\mathrm{long}}(0, 1, 2, 3) = 2 - \frac{9}{4}\log 3, \qquad
   I_2(0, 1, 2, 3) = -\frac{4}{5} - \frac{32}{45}\log 2 + \frac{3}{5}\log 3, \qquad
   I_4(0, 1, 2, 3) = -\frac{4}{15} - \frac{64}{45}\log 2 + \frac{6}{5}\log 3.
   $$
5. **(Confluent soft/forward limits)** Taking pairwise knot limits yields the exact finite values
   $$
   C_\infty(0, 0, 1, 2) = \frac{71}{30} - \frac{12}{5}\log 2 \quad (\text{one soft leg}), \qquad
   C_\infty(0, 0, 1, 1) = \frac{5}{3} \quad (\text{forward scattering}).
   $$

### Proof

**Step 1 (Mean-preserving double Stokes reduction).** For any subset $S \subseteq \{0, 1, 2, 3\}$ of size $3$, there is a unique tangent vector $d^{(S)}$ on the face $\Delta_S$ satisfying $\sum_{i\in S} d^{(S)}_i = \sum_{i\in S} a_i d^{(S)}_i = 0$ and $\sum_{i\in S} a_i^2 d^{(S)}_i = 1$, given by the Lagrange divided-difference weights $d^{(S)}_i = \prod_{k \in S \setminus \{i\}} (a_i - a_k)^{-1}$. On the full 3-simplex $\Delta_3$, choose any vector $d$ with $\sum_{i=0}^3 d_i = \sum_{i=0}^3 a_i d_i = 0$ and $\sum_{i=0}^3 a_i^2 d_i = 1$ (for instance $d = d^{(\{0,1,2\})}$ with $d_3 = 0$). Along any such $d$, the mean $m(x) = \sum x_i a_i$ satisfies $D_d m = 0$, while $V_{\mathbf{a}}(x) = \sum x_i a_i^2 - m^2$ satisfies $D_d V_{\mathbf{a}} = 1$.

For any smooth function $f(m)$ and twice-differentiable $g(V)$ with $g(0) = 0$ and integrable $g'(V), g''(V)$ on $\Delta_3$, applying the divergence theorem along $d$ on $\Delta_3$ and then along $d^{(S)}$ on each triangular face $S = \{0,1,2,3\}\setminus\{\ell\}$ gives
$$
\int_{\Delta_3} f(m)\,g''(V_{\mathbf{a}})\,dx = \sum_{0 \le i < j \le 3} \Bigl(d_{k_1} d^{(\{i,j,k_2\})}_{k_2} + d_{k_2} d^{(\{i,j,k_1\})}_{k_1}\Bigr) \int_0^1 f\bigl(m_{ij}(t)\bigr)\,g\bigl(d_{ij}^2 t(1-t)\bigr)\,dt.
$$
By direct algebraic simplification (inserting $d_3 = 0$, $d_i = \prod_{k\in\{0,1,2\}\setminus\{i\}}(a_i-a_k)^{-1}$), the combined edge coefficient for every pair $0 \le i < j \le 3$ equals $w_{ij}(\mathbf{a})$ identically:
- If $k_2 = 3$, then $d_{k_2} = 0$ and $d_{k_1} d^{(\{i,j,3\})}_3 = \frac{1}{(a_{k_1}-a_i)(a_{k_1}-a_j)} \cdot \frac{1}{(a_3-a_i)(a_3-a_j)} = w_{ij}(\mathbf{a})$.
- If $3 \in \{i, j\}$ (say $j = 3$), then $d_{k_1} d^{(\{i,3,k_2\})}_{k_2} + d_{k_2} d^{(\{i,3,k_1\})}_{k_1}$ combines over the common denominator $(a_{k_1}-a_i)(a_{k_2}-a_i)(a_{k_1}-a_3)(a_{k_2}-a_3)(a_{k_1}-a_{k_2})$, and the numerator $(a_{k_1}-a_3) - (a_{k_2}-a_3) = a_{k_1}-a_{k_2}$ cancels, leaving $w_{i3}(\mathbf{a})$.

**Step 2 (Universal knot identities).** Apply Step 1 with $f \equiv 1$ and $g(V) = V^m$ for $m = 0, 1, 2$.
- For $m = 0$ ($g'' = 0$): $0 = \sum_{i<j} w_{ij}(\mathbf{a})$.
- For $m = 1$ ($g'' = 0$): $0 = \sum_{i<j} w_{ij}(\mathbf{a}) d_{ij}^2 \int_0^1 t(1-t)\,dt = \frac{1}{6}\sum_{i<j} w_{ij}(\mathbf{a}) d_{ij}^2$.
- For $m = 2$ ($g'' = 2$): $\frac{1}{3} = 2\operatorname{vol}(\Delta_3) = \sum_{i<j} w_{ij}(\mathbf{a}) d_{ij}^4 \int_0^1 t^2(1-t)^2\,dt = \frac{1}{30}\sum_{i<j} w_{ij}(\mathbf{a}) d_{ij}^4$, hence $\sum_{i<j} w_{ij}(\mathbf{a}) d_{ij}^4 = 10$.

**Step 3 (Transverse constant $C_\infty(\mathbf{a})$).** Set $f \equiv 1$ and $g(V) = \frac{1}{2} V^2 (\log V - \frac{3}{2})$ ($g''(V) = \log V$). Using $\int_0^1 q^2\,dt = \frac{1}{30}$ and $\int_0^1 q^2\log q\,dt = -\frac{47}{900}$ for $q = t(1-t)$, we obtain $\int_0^1 g(d_{ij}^2 q)\,dt = \frac{d_{ij}^4}{60}(2\log|d_{ij}| - \frac{46}{15})$. Multiplying by $-6$ and substituting $\sum w_{ij} d_{ij}^4 = 10$ gives Part 2.

**Step 4 (Arbitrary polarization angle and universal collapse).** Shifting the loop momentum $k = k' - m(x) v$ in Schwinger parameters $t_0, \dots, t_3$ ($T = \sum t_j$, $x_j = t_j/T$) transforms the numerator into $\prod_{j=0}^3 (e \cdot k' + c(a_j - m))$. Odd powers of $e \cdot k'$ vanish by $k' \mapsto -k'$ symmetry. Using the Gaussian moments $\langle(e\cdot k')^4\rangle = \frac{3}{4T^2}$, $\langle(e\cdot k')^2\rangle = \frac{1}{2T}$, $\langle 1\rangle = 1$ (valid for every unit vector $e \in S^3$, independent of $\theta$) and normalizing by $\frac{3}{4} \cdot \frac{1}{6} = \frac{1}{8}$ gives
$$
I_2(\mathbf{a}) = 4 \int_{\Delta_3} \frac{e_2(\mathbf{a} - m)}{V_{\mathbf{a}}}\,dx, \qquad
I_4(\mathbf{a}) = 8 \int_{\Delta_3} \frac{e_4(\mathbf{a} - m)}{V_{\mathbf{a}}^2}\,dx,
$$
where $e_2, e_4$ are the elementary symmetric polynomials in $a_0 - m, \dots, a_3 - m$. Both integrals are absolutely convergent (near vertex $j$, $V_{\mathbf{a}} \asymp 1-x_j$ and $e_4(\mathbf{a}-m) = O(1-x_j)$). Applying Step 1 with $g(V) = V(\log V - 1)$ for $I_2$ and $g(V) = -\log V$ for $I_4$ (justified by $V \mapsto V + \delta$, $\delta \downarrow 0$ since $e_4$ vanishes on all edges and vertices) yields
$$
I_2(\mathbf{a}) = 4\sum_{i<j} w_{ij} d_{ij}^2 \int_0^1 e_2(t)\,q\,(2\log|d_{ij}| + \log q - 1)\,dt, \qquad
I_4(\mathbf{a}) = -8\sum_{i<j} w_{ij} \int_0^1 e_4(t)\,(2\log|d_{ij}| + \log q)\,dt.
$$
On edge $ij$, write $u_1 = -d_{ij} t$, $u_2 = d_{ij}(1-t)$ and $v_1(t) = a_{k_1} - m_{ij}(t)$, $v_2(t) = a_{k_2} - m_{ij}(t)$. Then $u_1 u_2 = -d_{ij}^2 q$, $u_1 + u_2 = d_{ij}(1-2t)$, $e_4 = -d_{ij}^2 q v_1 v_2$, and $e_2 = -d_{ij}^2 q + d_{ij}(1-2t)(v_1+v_2) + v_1 v_2$, so
$$
d_{ij}^2 q\,e_2(t) + e_4(t) = d_{ij}^2 q\bigl[-d_{ij}^2 q + d_{ij}(1-2t)(v_1(t) + v_2(t))\bigr].
$$
Since $v_1(t) + v_2(t) = (u_{ij} + v_{ij}) - 2 d_{ij} t$, and $\int_0^1 q(1-2t)\,dt = 0$ while $\int_0^1 q^2\,dt = \int_0^1 q(1-2t)(-2t)\,dt = \frac{1}{30}$, we have the **exact edge-by-edge identity**
$$
\int_0^1 \bigl[d_{ij}^2 q\,e_2(t) + e_4(t)\bigr]\,dt = d_{ij}^4\left(-\frac{1}{30} + \frac{1}{30}\right) = 0.
$$
Consequently, the $\log|d_{ij}|$ coefficient of $I_4$ is $-16 w_{ij}\int_0^1 e_4\,dt = +16 w_{ij} d_{ij}^2 \int_0^1 q e_2\,dt$, which is **identically $2\times$** that of $I_2$ ($8 w_{ij} d_{ij}^2 \int_0^1 q e_2\,dt$). Evaluating $\int_0^1 e_4(t)\,dt = -d_{ij}^2\bigl[\frac{u_{ij}v_{ij}+u'_{ij}v'_{ij}}{12} - \frac{d_{ij}^2}{30}\bigr]$ gives the explicit logarithmic formula for $I_2(\mathbf{a})$. For the rational parts, $\int_0^1 \bigl[d_{ij}^2 q e_2(t)(\log q - 1) + \frac{1}{2} e_4(t) \log q\bigr]\,dt$ reduces via $\sum w_{ij} = \sum w_{ij} d_{ij}^2 = 0$ and $\sum w_{ij} d_{ij}^4 = 10$ to universal rational constants: $I_2^{\mathrm{rat}} = -\frac{4}{5}$, $I_4^{\mathrm{rat}} = -\frac{4}{15}$, hence $I_4(\mathbf{a}) - 2 I_2(\mathbf{a}) = \frac{4}{3}$ identically.

**Step 5 (Longitudinal decoupling & confluent limits).** At $\theta = 0$, the $\log|d_{ij}|$ coefficient of $C_\infty(\mathbf{a}) + 3 I_2(\mathbf{a})$ is $w_{ij} d_{ij}^2\bigl[2(u_{ij}v_{ij}+u'_{ij}v'_{ij}) - d_{ij}^2\bigr]$, which vanishes iff $2(u_{ij}v_{ij}+u'_{ij}v'_{ij}) = d_{ij}^2$. For $\mathbf{a} = (0, 0, 1, 1)$, $V(x) = u(1-u)$ where $u = x_0 + x_1$ has density $u(1-u)$ on $[0,1]$, giving $C_\infty(0,0,1,1) = -12\int_0^1 u(1-u)\log u\,du = \frac{5}{3}$. For $(0, \varepsilon, 1, 2)$ as $\varepsilon \to 0$, expanding the six edge terms to $O(1)$ cancels the $\varepsilon^{-1}$ poles and yields $\frac{46}{15} - \frac{1}{5}(\frac{7}{2} + 12\log 2) = \frac{71}{30} - \frac{12}{5}\log 2$. $\square$

---

## 3. Theorem 2: All-Order Asymptotics, 5th-Order Recurrence, Gevrey-1 Divergence, and Universal Sign Theorem

### Statement

**Theorem 2.**
1. **(Exact all-order benchmark asymptotics)** At $\mathbf{a}_* = (0, 1, 2, 3)$, the spherical-average rational function $F_*(z) = \frac{17}{648} + \frac{1/60}{2-z} - \frac{16/135}{3-z} + \frac{1/2160}{6-z} + \frac{16/15}{1+z} - \frac{81/80}{2+z}$ has exact Taylor coefficients $f_0 = \frac{5}{9}$ and, for all $k \ge 1$,
   $$
   f_k = \frac{1}{60\cdot 2^{k+1}} - \frac{16}{135\cdot 3^{k+1}} + \frac{1}{2160\cdot 6^{k+1}} + (-1)^k\left(\frac{16}{15} - \frac{81}{80\cdot 2^{k+1}}\right),
   $$
   yielding the complete asymptotic expansion $\Delta(R) \sim \sum_{k=0}^\infty d_k R^{-2k-6}$ with exact coefficients $d_k = (k+4)(k+2)!\,f_k$:
   $$
   d_0 = \frac{40}{9}, \quad d_1 = -\frac{2665}{108}, \quad d_2 = \frac{21877}{162}, \quad d_3 = -\frac{68299}{81}, \quad d_4 = \frac{4346255}{729}, \quad d_5 = -\frac{30884945}{648}, \dots
   $$
2. **(Exact 5th-order integer recurrence)** For every $k \ge 1$,
   $$
   72 f_{k+5} + 36 f_{k+4} - 50 f_{k+3} - 5 f_{k+2} + 8 f_{k+1} - f_k = 0.
   $$
3. **(Strict sign alternation & Gevrey-1 envelope)** For every $k \ge 1$, $(-1)^k d_k > 0$ and
   $$
   \frac{16}{15} - \frac{247}{240\cdot 2^{k+1}} - \frac{16}{135\cdot 3^{k+1}} - \frac{1}{2160\cdot 6^{k+1}}
   \;\le\; \frac{(-1)^k d_k}{(k+4)(k+2)!}
   \;\le\; \frac{16}{15} - \frac{239}{240\cdot 2^{k+1}} + \frac{16}{135\cdot 3^{k+1}} + \frac{1}{2160\cdot 6^{k+1}}
   \;<\; \frac{16}{15}.
   $$
   Hence $\sum d_k R^{-2k-6}$ is factorially divergent (Gevrey-1) with optimal truncation index $N_{\mathrm{opt}}(R) \approx R^2 - 3$.
4. **(Universal sign theorem for arbitrary collinear knots)** For **every** distinct $\mathbf{a} = (a_0, a_1, a_2, a_3) \in \mathbb{R}^4$, the leading and subleading cutoff coefficients of $\Delta_{\mathbf{a}}(R) = d_0(\mathbf{a}) R^{-6} + d_1(\mathbf{a}) R^{-8} + O(R^{-10})$ are
   $$
   d_0(\mathbf{a}) = 8\sum_{j=0}^3 P_j > 0, \qquad
   d_1(\mathbf{a}) = -\frac{15}{2}\sum_{j=0}^3 P_j \sum_{\substack{i < k \\ i,k \neq j}} \left(\frac{1}{a_i - a_j} - \frac{1}{a_k - a_j}\right)^2 < 0,
   $$
   where $P_j = \prod_{i \neq j} (a_i - a_j)^{-2}$. In particular, $d_0(\mathbf{a}) > 0$ and $d_1(\mathbf{a}) < 0$ universally.

### Proof

Parts 1–3 follow directly from expanding each simple pole $(b - z)^{-1} = \sum_{k\ge 0} b^{-k-1} z^k$ of $F_*(z)$ for $b \in \{2, 3, 6, -1, -2\}$, multiplying by $\int_0^\infty u^{k+2}(1+u)e^{-u}\,du = (k+4)(k+2)!$, and clearing denominators in the characteristic polynomial $72\prod_b (X - b^{-1}) = (4X^2-1)(3X-1)(6X-1)(X+1) = 72X^5 + 36X^4 - 50X^3 - 5X^2 + 8X - 1$. The Gevrey-1 envelope follows from the triangle inequality on the three positive-pole terms $r_k = \frac{1}{60\cdot 2^{k+1}} - \frac{16}{135\cdot 3^{k+1}} + \frac{1}{2160\cdot 6^{k+1}}$ together with $\frac{239}{240\cdot 2^{k+1}} > \frac{16}{135\cdot 3^{k+1}} + \frac{1}{2160\cdot 6^{k+1}}$ for all $k \ge 1$.

For Part 4, around center $-a_j v$ put $k + a_j v = r n$, $t = n \cdot v$, $z = r^2$, and offsets $d_i = a_i - a_j$ ($i \neq j$). Expanding $\prod_{i\neq j}(d_i^2 + 2 d_i r t + z)^{-1} = P_j\bigl[1 - 2rt S_{1,j} + z(2t^2(S_{1,j}^2 + S_{2,j}) - S_{2,j}) + O(r^3)\bigr]$ (with $S_{m,j} = \sum_{i\neq j} d_i^{-m}$) and averaging against $8(e\cdot n)^4$ using $\mathbb{E}[8(e\cdot n)^4] = 1$ and $\mathbb{E}[8(e\cdot n)^4 t^2] = \frac{1}{8}$ gives $f_0(\mathbf{a}) = \sum_j P_j$ and
$$
f_1(\mathbf{a}) = \sum_{j=0}^3 P_j \left(\frac{1}{4} S_{1,j}^2 - \frac{3}{4} S_{2,j}\right) = -\frac{1}{4}\sum_{j=0}^3 P_j \sum_{\substack{i < k \\ i,k \neq j}} \left(\frac{1}{a_i - a_j} - \frac{1}{a_k - a_j}\right)^2 < 0,
$$
where the strict inequality holds because all four knots are distinct. Multiplying by $(0+4)2! = 8$ and $(1+4)3! = 30$ yields $d_0(\mathbf{a})$ and $d_1(\mathbf{a})$. $\square$

---

## 4. Theorem 3: Sharp Global Maximum $g(k) \le 1/16$ and $35.56\times$ Tighter Exterior Cutoff Bound

### Statement

**Theorem 3.** At $\mathbf{a}_* = (0, 1, 2, 3)$ with $e \perp v$, $|e| = 1$, let $g(k) := (e \cdot k)^4 / \prod_{j=0}^3 D_j(k)$.
1. **(Exact global maximum)** Everywhere on $\mathbb{R}^4$ (not merely off the four balls),
   $$
   \sup_{k \in \mathbb{R}^4} g(k) = \frac{1}{16},
   $$
   attained at $k_\parallel = -\frac{3}{2}$, $|k_\perp| = \frac{\sqrt{3}}{2}$, $e \parallel k_\perp$. This tightens `#4807`'s exterior bound $g \le \frac{4}{9}$ by a factor of $\frac{64}{9} \approx 7.11\times$.
2. **(Sharp $O(3)_\perp$-averaged exterior bound)** Let $B(R)$ be the sum of the four single-$H_j$ integrals on the disjoint balls $|k + jv| < \frac{1}{2}$, and $\Omega = \mathbb{R}^4 \setminus \bigcup_{j=0}^3 B(-jv, \frac{1}{2})$. Since $D_j$, $H_j$, and $\mathbf{1}_\Omega$ are $O(3)_\perp$-invariant, averaging $(e\cdot k_\perp)^4$ over the transverse 2-sphere $S^2(r_\perp)$ gives $\frac{1}{5} r_\perp^4$, hence $g_{\mathrm{avg}}(k) \le \frac{1}{80}$ globally and
   $$
   0 \;\le\; \Delta(R) - B(R) \;\le\; \frac{2}{5 R^4} e^{-R^2/4}\left(\frac{R^4}{16} + \frac{3R^2}{4} + 3\right).
   $$
   This tightens `#4807`'s exterior bound $\frac{128}{9R^4} e^{-R^2/4}(\frac{R^4}{16}+\frac{3R^2}{4}+3)$ by an exact factor of $\frac{320}{9} \approx 35.56\times$.

### Proof

Write $t = k_\parallel + \frac{3}{2}$, $w = t^2 \ge 0$, $u = |k_\perp|^2 \ge 0$, and $s = u + w \ge u \ge 0$. Since $(e\cdot k)^4 \le u^2$, it suffices to show $D_0 D_1 D_2 D_3 \ge 16 u^2$ for all $u, w \ge 0$. Direct expansion gives the exact identities
$$
D_1 D_2 = (u + w + \tfrac{1}{4})^2 - w = (s - \tfrac{1}{4})^2 + u, \qquad
D_0 D_3 = (u + w + \tfrac{9}{4})^2 - 9w = (s - \tfrac{9}{4})^2 + 9u.
$$
Multiplying yields, for every fixed $s \ge 0$,
$$
D_0 D_1 D_2 D_3 - 16 u^2 = (s - \tfrac{1}{4})^2(s - \tfrac{9}{4})^2 + \bigl[9(s - \tfrac{1}{4})^2 + (s - \tfrac{9}{4})^2\bigr] u - 7 u^2,
$$
which is a **strictly concave quadratic in $u \in [0, s]$**. Its minimum on $[0, s]$ therefore occurs at an endpoint:
- At $u = 0$: $(s - \frac{1}{4})^2(s - \frac{9}{4})^2 \ge 0$.
- At $u = s$ ($w = 0$): $(s^2 + \frac{13}{2}s + \frac{9}{16})(s - \frac{3}{4})^2 \ge 0$, with equality iff $s = u = \frac{3}{4}, w = 0$ (where $D_0 = D_3 = 3, D_1 = D_2 = 1$, $u^2 / (D_0 D_1 D_2 D_3) = \frac{9/16}{9} = \frac{1}{16}$).

For Part 2, $\frac{1}{|S^2|}\int_{S^2} (e\cdot\omega)^4\,d\omega = \frac{1}{2}\int_{-1}^1 x^4\,dx = \frac{1}{5}$. Integrating $H_j$ over $|k+jv| \ge \frac{1}{2}$ gives $\frac{\pi^2}{R^4} e^{-a}(a^2+3a+3)$ ($a = R^2/4$); multiplying by $\frac{8}{\pi^2} \cdot 4 \cdot \frac{1}{80} = \frac{2}{5\pi^2}$ yields the claimed bound. $\square$

---

## 5. Theorem 4: Ultra-Tight Exact-Rational Finite-$R$ Enclosures and Catalan $n$-Leg History Count

### Statement

**Theorem 4.**
1. **(Certified finite-$R$ rational enclosures)** Combining Theorem 2's alternating Taylor bounds on $F_*(z)$ for $z \in [0, 1/4]$ (using exact remainder dominance $\frac{833213}{3060288} < \frac{64}{75}$), Theorem 3's $320/9\times$ tighter exterior bound, exact rational Taylor lower bounds $e^a > \sum_{m=0}^M a^m/m!$, and $K = 190$ terms of the artanh series for $\log 2, \log 3$ yields pure exact-rational enclosures:

   | $R$ | Truncation $N$ | Certified Enclosure of $C_R$ (32 digits) | Enclosure Width | Improvement vs. `#4807` |
   |---:|---:|:---|---:|---:|
   | $8$ | $19$ | $[0.09598527929831768942154738110796,\; 0.09598528660710857696187036484871]$ | $7.31 \times 10^{-9}$ | New (not in `#4807`) |
   | $16$ | $43$ | $[0.09600062347124610463591828111142,\; 0.09600062347124610463591828112015]$ | $8.72 \times 10^{-30}$ | **$344\times$ tighter** |
   | $32$ | $43$ | $[0.09600087863848437497652225901885,\; 0.09600087863848437497652225901886]$ | $9.24 \times 10^{-83}$ | **$> 10^{55}\times$ tighter** |
   | $64$ | $43$ | $[0.09600088269078478069311769978613,\; 0.09600088269078478069311769978614]$ | $4.67 \times 10^{-111}$ | New (not in `#4807`) |

   All $R = 16, 32$ intervals lie strictly inside `#4807`'s published intervals and prove that the November assessment's 768-node quadrature values at $R = 16, 32, \infty$ all lie between $3.041 \times 10^{-11}$ and $3.042 \times 10^{-11}$ below the true values (confirming a constant $R$-independent UV-quadrature truncation bias).
2. **(Catalan $n$-leg history count)** For any $n$-leg one-loop ghost polygon ($n \ge 2$) built by binary `bridge` merges of cubic vertices followed by a single `loop` closure (`GhostBoxSource.lean`), the number of distinct binary-tree histories is the Catalan number $C_{n-1} = \frac{1}{n}\binom{2n-2}{n-1}$ ($1, 2, 5, 14, 42$ for $n = 2, 3, 4, 5, 6$), recovering YM-D12's five histories at $n = 4$.

### Proof

All rational inequalities, Taylor remainder bounds, exponential lower bounds, and Catalan tree enumerations are executed and certified directly in exact `fractions.Fraction` arithmetic in `verify_certificate.py` (see `check_output.txt`). $\square$
