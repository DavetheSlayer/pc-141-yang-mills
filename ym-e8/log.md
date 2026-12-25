# RMPR4-alpha Research & Audit Log — PC-141 YM-E8

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-e8/`
- **Source Policy:** `literature_enabled` (standing owner defaults)

## Stage 1: Recon & Baseline Audit
- Read `YM-E8` node from `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
- Queried `OpenRSI-Foundation/physics-commons` for all `YM-E8` issues; identified accepted solutions `#4762` (Huai-Ming Yu & Qingyun Qian) and `#6436` (Denis Titov).
- Fetched and audited full pinned proofs from `#4762` (including Section 9, Prop 4) and `#6436` (`proof.md`, `1-levels.md`, `2-filter.md`, `3-limits.md`, `4-rate.md`).
- Initialized `rmpr4-alpha` `4.0.0-alpha.5` project in `/workspace/yang-mills/rmpr4/pc141/ym-e8/`.

## Stage 2: Target Discovery & Hostile Self-Audit
- **Caught & fixed false shortcut 1 (Finite-degree $C_{\mathrm{res},n}$ centered at $z_n$):** Initially asked whether $|\delta - W_n/V_n|^2 \le C_{\mathrm{res},n}(1/q_n - 1/V_n)$ holds directly at $z_n$; refuted immediately by testing $b \in \mathcal{P}_n$ with $C = \|b\|_2^2$ ($C_{\mathrm{res},n} = 0$ while $b(x_0) \ne b(z_n)$ when $z_n > x_0$). Corrected to the exact Christoffel–Schur inequality $|\delta - (\Pi_n b)(x_0)|^2 \le C_{\mathrm{res},n}(1/p_0 - K_n(x_0, x_0)) \le C_{\mathrm{res},n}(1/q_n - 1/V_n)$ using strict Sturm/Cauchy interlacing of orthogonal polynomial zeros to prove $K_n(x_0, x_0) \ge K_n(z_n, z_n) = 1/V_n$ and yielding the computable enclosure over $x_0 \in I_n = [1 - V_n, z_n]$.
- **Caught & fixed subtle behavior 2 (Fixed-width bracket vs. growing Chebyshev degree $k$):** In Theorem 3 ($C$-free two-sided reflected-product enclosure) and Theorem 4 Part 2 (near-degenerate cluster), verified that holding $x_- < z$ fixed while sending $k \to \infty$ causes $r_k = T_k(u_-)/T_k(u_z)$ to grow; proved the explicit non-asymptotic bound $r_k \le \exp\bigl(\frac{2k(V-q)}{(1-\xi)\sqrt{u_z^2-1}}\bigr)$ showing that pairing $k = n$ with Theorem 1's exponentially shrinking $(q_n, V_n)$ makes $n(V_n - q_n) = O(n^2 \rho_\gamma^{-4n}) \to 0$ exponentially, and in Theorem 4 Part 2 confirmed monotonic exponential decay on exact/coalescing clusters.
- **Caught & clarified edge case 3 ($M_j = R_j/Q_j^{j+1} \ge d$):** Confirmed that $M_j \ge d + (p_d/p_0)^{j+1}$ requires exact $d$-fold degeneracy ($p_0 = \dots = p_{d-1}$), whereas a near-degenerate cluster can have $M_j$ slightly below $d$ at large $j$; cleanly separated Theorem 4 Part 1 (exact $d$-fold degeneracy equivalence & sharp rate) from Theorem 4 Part 2 (arbitrary near-degenerate cluster certificate with no exact degeneracy required).
- **Verified genuine breakthroughs:**
  1. True exponential, $p_0$-independent replica convergence rate $z_n - x_0 \le (1-p_0)/T_n(2/\theta - 1)^2 \le 4(1-p_0)\bigl(\frac{1-\sqrt{\gamma}}{1+\sqrt{\gamma}}\bigr)^{2n}$ + linear-in-$\epsilon_n$ $1/q_n - 1/V_n$ bound + finite-degree Christoffel–Schur residual-variance certificate (Theorem 1).
  2. Exact replica norm identity with universal sharpness witness + $c^{-1/2}$ two-ratio isolation bound for $l \ge j$ + parameter-free three-ratio bound (Theorem 2).
  3. $C$-free two-sided exponential correspondence for all reflected products $A = F^* S^u F$ (Theorem 3).
  4. Arbitrary-multiplicity $d \ge 1$ two-ratio cluster diagnostic, sharp $d$-cluster rate, and near-degenerate cluster certificate eliminating `#6436`'s $(d-1)/(dp_*)$ obstruction for symmetry-invariant observables (Theorem 4).

## Stage 3: Exact Verification & Deliverables
- Wrote `proof.md` and `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats in mathematical checks, 4 theorem suites + 6 negative controls, `-O` guard).
- Ran `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-e8/verify_certificate.py` -> exit `0`, `ALL_CHECKS_PASSED in 0.007s`, captured to `check_output.txt`.
- Ran `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-e8/verify_certificate.py` -> exit `2`.
- Wrote `RESULTS.md` and `log.md`. All deliverables verified and ready.
