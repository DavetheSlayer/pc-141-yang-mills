# PC-141 / YM-C11: Certified Two-Sided Plaquette Enclosure for 4D $SU(3)$ Wilson Gauge Theory at $b=2$

## Result

For four-dimensional $SU(3)$ Wilson lattice gauge theory on the periodic hypercube $(\mathbb{Z}/L\mathbb{Z})^4$ with action $b\sum_p \operatorname{Re}\operatorname{Tr} U_p$ at $b = 2$ ($\beta_W = 6$), we prove with exact rational arithmetic:

- **Primary enclosure (all periodic hypercubes $L \ge 5$, odd and even, and every periodic subsequential limit $\mu$):**
  $$\mu\!\left[\frac{\operatorname{Re}\operatorname{Tr} U_p}{3}\right] \in \left[\frac{5691}{12500},\, \frac{3381}{5000}\right] = [0.45528,\, 0.6762], \qquad \text{width } u - l = 0.22092.$$
- **Bonus short-period lower bound (all $L \ge 3$, including $L = 3, 4$):**
  $$u_L > \frac{9103}{20000} = 0.45515.$$

This strictly improves both endpoints over the prior YM-C11 frontier (`#4871`: `[0.4500, 0.6797]` accepted; `#5256`: `[0.4541, 0.6765]` in review; `#6371`: `0.4550` lower bound in review).

## Method

- **Upper bound (`u < 0.6762`, $L \ge 5$):** Upgrades the finite-torus transported-variation and connector-separation framework (`#4871`, `#5256`) with a 12-row exact Bernstein-certified degree-5 score table, Hybrid Level-2 auxiliary contractions (`aux2`), and sharpened opposite-vertex connector separation, checked modularly for every $L = 5, \dots, 15$ and once in lifted $\mathbb{Z}^4$ coordinates for $L \ge 16$ ($|v_i| \le 7$), followed by exact $10^{24}$-scale product quadrature.
- **Lower bound (`l > 0.45528` for $L \ge 5$; `l > 0.45515` for $L \ge 3$):** Upgrades the transfer-cut, joint four-corner Schur decomposition, and adjacent-slice divergence comparison (`#6371`) by resolving the $6/\bar{6}$ and $8$ $SU(3)$ irreps separately in the local cost operator $D$, upgrading the trial function $g(x, y^2)$ to degree 3, and coupling the certified $L \ge 5$ conditional neighbor/connector norms ($m_D, m_T, m_1$) directly into the adjacent-slice $G_g$ coefficient.

See [`proof.md`](proof.md) for the complete mathematical derivation and [`log.md`](log.md) for the research log.

## Reproduction

Requires Python 3.10+ standard library only (zero external packages, zero floating-point solver reliance; all inequalities checked in `fractions.Fraction`):

```bash
python3 -I -B verify_certificate.py
```

The full recorded output (`ALL CHECKS PASSED`, runtime `581.17s`) is in [`check_output.txt`](check_output.txt).

## Sources Built On

- Physics Commons PC-141 (`YM-C11`): https://openrsi.foundation/openrsi-physics/#commons/p/PC-141
- Prior accepted / in-review YM-C11 submissions on `OpenRSI-Foundation/physics-commons`:
  - `#4871`: https://github.com/OpenRSI-Foundation/physics-commons/issues/4871
  - `#5256`: https://github.com/OpenRSI-Foundation/physics-commons/issues/5256 (`Greyyy-HJC/PC-141-C11`)
  - `#6371`: https://github.com/OpenRSI-Foundation/physics-commons/issues/6371 (`DTitovAI/physics-commons-research`)
