# PC-141 · YM-D12 Results Summary

**Block:** `YM-D12` (*Independent projected four-leg ghost-box evaluator comparison*)  
**Workspace:** `/workspace/yang-mills/rmpr4/pc141/ym-d12/`  
**Runtime:** `rmpr4-alpha` `4.0.0-alpha.5`

---

## 1. Existing YM-D12 Issues Audited

No newer YM-D12 issues were posted beyond the three closed accepted submissions:

| Issue | Status | Author | Scope / What Remains Open |
|---|---|---|---|
| `#4275` | Accepted (closed) | `itsalissonsilva` | Verified $C_\infty = \frac{46}{15} + \frac{32}{15}\log 2 - \frac{81}{20}\log 3$ at the single point $(p,p,p,-3p)$, $e\cdot p=0$, and leading cutoff term $40/(9R^6)$; uncertified `scipy` quadrature at finite $R$. |
| `#4435` | Accepted (closed) | `bochencs` | Machine-checked Lean 4 proof of `SubmittedFinitePartTest G` (incl. `SUtwo`) and five-history exhaustion at $(p,p,p,-3p)$, $e\cdot p=0$; crude upper bound on cutoff error. |
| `#4807` | Accepted (closed) | `Greyyy-HJC` | Independent Lean checks of histories/signs/scale orders, spherical average $F_*(z)$, first two cutoff terms $\frac{40}{9R^6} - \frac{2665}{108R^8}$, exterior bound $g \le 4/9$, and rational enclosures at $R=16$ (width $3\times 10^{-27}$) and $R=32$ (width $1\times 10^{-27}$). |

---

## 2. Quantitative Comparison Against `#4275`, `#4435`, and `#4807`

| Aspect | Prior Best (`#4275` / `#4435` / `#4807`) | This Work (`ym-d12/`) | Strict Upgrade |
|---|---|---|---|
| **Collinear kinematics** | Single knot set $\mathbf{a}_* = (0,1,2,3)$ only | Arbitrary distinct $\mathbf{a} = (a_0,a_1,a_2,a_3) \in \mathbb{R}^4$ + confluent limits $(0,0,1,2)$, $(0,0,1,1)$ | Universal closed-form $C_\infty(\mathbf{a})$ with universal rational part $46/15$ |
| **Polarization angle $\theta$** | Strictly transverse $e\cdot p = 0$ ($\theta = \pi/2$) only | Arbitrary unit $e \in S^3$ ($e\cdot v = \cos\theta$) | Exact universal collapse $I_4(\mathbf{a}) = 2 I_2(\mathbf{a}) + 4/3$; longitudinal $\log 2$ cancellation $C_\infty^{\mathrm{long}}(0,1,2,3) = 2 - \frac{9}{4}\log 3$ |
| **Asymptotic expansion $\Delta(R)$** | First 2 terms ($d_0 = 40/9, d_1 = -2665/108$) at $\mathbf{a}_*$ (`#4807`) | Exact closed-form $d_k$ for **all** $k \ge 0$, 5th-order integer recurrence, Gevrey-1 envelope, and universal $d_0(\mathbf{a})>0, d_1(\mathbf{a})<0$ | All-order closed form + universal sign theorem for every distinct $\mathbf{a}$ |
| **Global bound on $g(k)$** | $g(k) \le 4/9$ off the four balls (`#4807`) | Sharp global max $\sup_{\mathbb{R}^4} g(k) = 1/16$ + $O(3)_\perp$-averaged $g_{\mathrm{avg}} \le 1/80$ | **$64/9\times$** ($7.11\times$) pointwise; **$320/9\times$** ($35.56\times$) on exterior tail $\Delta - B$ |
| **Finite-$R$ enclosure ($R=16$)** | Width $3 \times 10^{-27}$ (`#4807`, $N=15,16$) | Width $8.72 \times 10^{-30}$ ($N=43$, exact rational $e^{-a}$) | **$344\times$ tighter** (nested in `#4807`) |
| **Finite-$R$ enclosure ($R=32$)** | Width $1 \times 10^{-27}$ (`#4807`, $N=15,16$) | Width $9.24 \times 10^{-83}$ ($N=43$, exact rational $e^{-a}$) | **$> 10^{55}\times$ tighter** (nested in `#4807`) |
| **Additional scales ($R=8, 64$)** | Not certified in `#4807` | $R=8$ (width $7.31\times 10^{-9}$), $R=64$ (width $4.67\times 10^{-111}$) | New certified rational enclosures |

---

## 3. Verifier & Negative Controls

- **Command:** `python3 /workspace/yang-mills/rmpr4/pc141/ym-d12/verify_certificate.py`
- **Result:** `ALL_CHECKS_PASSED in 1797 ms` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*` calls).
- **`-O` refusal check:** `python3 -O /workspace/yang-mills/rmpr4/pc141/ym-d12/verify_certificate.py` exits with status `2`.
- **Negative controls (8/8 passed):**
  - `NC-1`: Dropped factor in $w_{ij}(\mathbf{a})$ breaks $\sum w_{ij} r_{ij}^4 = 10$.
  - `NC-2`: Perturbed $I_4 - 2 I_2 = 4/3 \to 1$ rejected.
  - `NC-3`: Shifted knot $a_3 = 3 \to 4$ breaks longitudinal $\log 2$ cancellation.
  - `NC-4`: Perturbed 5th-order recurrence coefficient $72 \to 71$ fails at $k = 1$.
  - `NC-5`: Perturbed Gevrey-1 upper envelope (dropping $+\frac{16}{135\cdot 3^{k+1}}$) fails at $k = 1$.
  - `NC-6`: Perturbed global bound $16 u^2 \to (16 + 1/100) u^2$ fails at $(k_\parallel = -3/2, r_\perp^2 = 3/4)$.
  - `NC-7`: November assessment 768-node value at $R=16$ (`0.09600062344083096`) rejected as outside certified $[C_{16}^{\mathrm{lo}}, C_{16}^{\mathrm{hi}}]$.
  - `NC-8`: Degenerate (non-distinct) knots $(0,1,1,2)$ trigger `ZeroDivisionError` in $d_0, d_1$.

---

## 4. Honest Open Scope

- Does not re-formalize Lean 4 `SubmittedFinitePartTest` (already completed in `#4435`) or universal simple-group color factors (completed in `ym-d8/`).
- Non-ghost one-loop four-gluon diagrams, scheme-$X$ conversion, all-orders perturbative identification (`YM-D8`), and the Yang–Mills mass gap remain open.
