# RMPR4-Alpha Research & Hostile Audit Log — PC-141 YM-C5

- **Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Workspace:** `/workspace/yang-mills/rmpr4/pc141/ym-c5/`
- **Date:** 2026-12-24

## Stage 1: Recon & Baseline Audit
- Read `YM-C5` node in `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
- Inspected accepted Physics Commons issues #4684 (Yu) and #6476 (Titov) and fetched all pinned proof sections of #6476.
- Analyzed the geometric obstruction to pushing single-tube Lie-algebra shifts beyond $R = \sqrt{b}$: on any 3D transverse slice of width $L_y, L_z, L_t \ge 2$, non-Abelian plaquette curvature $\|U_p - I\|_2 \sim b^{-1/2}$ forces $\mathbb{E}\|B_v - \operatorname{Ad}V B_{v'}\|^2 \ge c/b$, so the anisotropic energy cost $L_t(1 + L_y/L_x)(L_y^{-2} + L_z^{-2} + L_t^{-2} + b^{-1})$ is minimized at $L_t \sim \sqrt{b}$ with value $\ge 2 b^{-1/2}$.
- Identified five concrete advances beyond #6476 and #4684: fully explicit certified constants ($A = 2^{116}/2^{113}$, $b_* = 2^{232}/2^{226}$, $\eta > 2^{-78}$), non-dyadic scale $R$, sharper coarse grids $(7R,6R,3R)$ and $(9R,6R,3R)$, sharp all-coupling perimeter lower bounds with $2(m+n)-4$ links, and explicit $\mathbb{CP}^2$ $(7/16)$-net $M = 691{,}299$.

## Stage 2: Hostile Self-Audit Catches & Fixes
1. **Connector derivative product rule:** Caught that each connector edge $e$ appears in both $P_{ij}$ and $P_{ij}^*$ inside $P_{ij}(W_{ij} - I)P_{ij}^*$, giving factor $18 \times (2 \times 2)^2 = 288$ (not $72$).
2. **Interpolation cube vs. local tree box:** Placed the local tree gauge on $[0, 9R] \times [-R, 7R]^3$ so it contains both all squares ($y \le 5R - 1$) and the dyadic interpolation cube $[-R, -R + 4s]^3$.
3. **Exact Weyl $A_2$ root identity:** Verified $(\theta_1-\theta_2)^2(\theta_2-\theta_3)^2(\theta_3-\theta_1)^2 = 4 t^6 \cos^2(3\phi)$ and certified $C_{\mathrm{plaq}} = 55$ for all $b \ge 1$ in exact rational arithmetic.
4. **Stage 2 optimization:** Choosing $\alpha = 1/16$ and $\lambda_2 = 1/2$ reduced $C_{\mathrm{rect}}$ to $350{,}000$; small rectangles $m < 256$ are covered directly by $55 \cdot 255 n / b = 14{,}025 n / b \ll 350{,}000(m+n)/b$.
5. **Exact `fractions.Fraction` verification:** Pure integer + `Fraction` (no floats, no external deps), all 10 checks and 6 negative controls pass in 0.047s, and `python3 -O` exits with code 2.
