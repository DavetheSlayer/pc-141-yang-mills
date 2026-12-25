# PC-141 Block YM-C10 — Executive Summary of Certified Results

## Theorem & Quantifiers
For 4D $U(N)$ defining-representation Wilson lattice gauge theory on periodic hypercubes $(\mathbb{Z}/L\mathbb{Z})^4$ with action exponent $N\beta \sum_p \operatorname{Re}\operatorname{Tr} U_p$ at $\beta = 10$ (each unoriented plaquette counted once, $u_{N,L} = \mathbb{E}_{N,L}[\operatorname{Re}\operatorname{Tr} U_p / N]$):

1. **Unconditional Finite-$N$, Finite-$L$ Upper Bound (ZERO external input):**
   For every $N \ge 1$ and every periodic hypercube side length $L \ge 10$ (odd or even),
   $$
   u_{N,L} \le \frac{12191}{12500} = \mathbf{0.97528}.
   $$

2. **Large-$N$ Two-Sided Enclosure (same #4702 §§1–7 input as #6761; no planar factorization):**
   Every subsequential limit $u$ of $u_{N,L}$ as $L, N \to \infty$ (including taking $L \to \infty$ first for $S_N$, then $N \to \infty$) lies in
   $$
   \left[\frac{9691}{10000},\; \frac{24381}{25000}\right] = [\mathbf{0.9691},\; \mathbf{0.97524}],
   \qquad \text{width} = \frac{307}{50000} = \mathbf{0.00614}.
   $$
   In particular, $\limsup_{N \to \infty} \sup_{z \in S_N} |z - 0.97217| \le 0.00307$.

## Comparison Against Prior Frontier

| Submission | Lower Bound | Upper Bound | Width | Width Reduction | Finite-$N$ Upper Bound? |
|---|---:|---:|---:|---:|---|
| **#4702** (accepted, Yu) | `0.9662` | `0.9757` | `0.00950` | baseline | No ($L, N \to \infty$) |
| **#6761** (in review, Titov) | `0.9685` | `0.9755` | `0.00700` | `-26.32%` vs #4702 | No ($L, N \to \infty$) |
| **This work** | **`0.9691`** (`9691/10000`) | **`0.97524`** (`24381/25000`) | **`0.00614`** (`307/50000`) | **`-35.37%`** vs #4702, **`-12.29%`** vs #6761 | **Yes: `0.97528`** (`12191/12500`) for all $N \ge 1, L \ge 10$ |

## Key Mathematical Upgrades
1. **Exact expectation-level transported-derivative stencils (704 edges, BFS radius 3):** Replacing almost-sure configurationwise bounds ($l = 0.949, m = 0.9757$) with exact finite-$N$ integration by parts and Hilbert–Schmidt trace-product bounds yields an exact affine bound $\beta^2 \mathbb{E}[\operatorname{tr} V^2] \le B(u) = 10(\alpha_0 + \alpha_1 u)$ with $B_{\text{fin}}(0.97528) \approx 19.7072$, $B_{\infty}(0.97524) \approx 19.6723$, and $B_{\text{low}}(0.9691) \approx 19.5687$ (vs. $B = 19.87$ in #6761).
2. **Closed-form quartic spectral identity (Lemma 3.1):** For $J = S(I - p(C - zI))$, the exact minimum of $-(g(t) - a_0 t)/t^2$ over $t \in [-1-z, 1-z]$ is attained at $t = 1 - z$ with exact cancellation of $p^2$ terms, giving $M(z, p) = 1 - 2p(1+z) \ge 1 - 4p$ with zero `#4702` spectral cutoff needed.
3. **Quadratic spectral test + exact bivariate Bernstein certificate:** Using $J = S(I + c_1(C-xI) + c_2(C-xI)^2)$ and AM-GM linearization converts the variance bound into a single bivariate polynomial inequality $\Phi(x, c) \ge L_0$ on the full #4702 random-trace rectangle $[l, m] \times [z_0, 1] = [0.949, 0.9757] \times [0.73, 1]$, certified on $8 \times 16 = 128$ sub-rectangles in exact rational Bernstein arithmetic ($Q(0.9691) \approx 0.387693$, slope $S_Q = 17.09$, $R = 7003/20000 = 0.35015$, site gap $+0.003366$, bond gap $+0.003343$).
4. **Radius-2 transported-derivative stencils + centered $p_0$ tests on the 6-link and 8-link cut loops:** Slashes the three loop bounds from $(0.968, 0.961, 0.958)$ in #6761 to $(0.96179, 0.95487, 0.94986)$ (single runs) and $0.96243$ (6-link RMS), plus chord-bound tightening on single-plaquette runs, using the full #4702 range $[0.949, 0.9757]$ in the chord bound for $\mathbb{E}[x^2]$, reducing $D_0$ from $32.005$ to $31.714156$.

## Verification Command & Runtime
```bash
python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c10/verify_certificate.py
```
- **Exit code:** `0` (`ALL_CHECKS_PASSED`, 5/5 negative controls passed, zero floats, `-O`/`-OO` exits `2`)
- **Runtime:** `4.330 s` (pure Python 3 stdlib, zero third-party dependencies)
- **Exact output:** saved in `/workspace/yang-mills/rmpr4/pc141/ym-c10/check_output.txt`
