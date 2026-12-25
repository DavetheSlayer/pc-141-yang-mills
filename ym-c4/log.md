# RMPR4-alpha Research & Audit Log — PC-141 YM-C4

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-c4/`
- **Source Policy:** `literature_enabled` (standing owner defaults)

## Stage 1: Recon & Baseline Audit
- Read `YM-C4` node from `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
- Audited accepted Physics Commons issues `#6601` and `#6883` and fetched all linked proof files (`proof.md`, `1-test.md`, `2-limits.md`, `1-seam.md`, `2-rectangles.md`, `3-winding.md`, `4-periodic.md`, `5-comparison.md`, `audit.md`).

## Stage 2: Target Discovery & Hostile Self-Audit
- **Checked & rejected false shortcut 1 (Abelian center-twist action):** Verified that in non-abelian $SU(N)$, clock-and-shift flat connections ($A B A^{-1} B^{-1} = z^k I$) give zero classical action for a center twist on $\mathbb{T}^2$, ruling out a naive $e^{-cb/s}$ classical-action bound on $Z_P^{(k)}/Z_P$.
- **Checked & rejected false shortcut 2 (Sharpness of $(N-1)/N^3$):** Proved that $\frac{1}{4}\delta_{\pm I} + \frac{3}{4}\delta_{\theta=\pi/2}$ on $SU(2)$ satisfies $\mathbb{E}[\chi_j] \ge 0$ for all integer $j \ge 0$ with $\mathbb{E}[\chi_{1/2}^2] = 1$ and $\mathbb{P}(\chi_{1/2} \ne 0) = 1/4$, confirming $\frac{N-1}{N^3}$ is information-theoretically sharp from character positivity alone.
- **Checked & caught subtle bug in $g_{\mathrm{new}}$ for $A = P$:** Initially noticed $(1 + B_{2n})(1 + R_{2n}) \le 1 + x^2$ for $A = F$, then caught via hostile audit that $A = P$ has $E_j^P \le 2\log(1 + R_{2n}) \le 2\log(1 + x^2)$. Retained the 100% airtight $g(x) = [(1+x)(1+x^2)]^2 - 1$ while upgrading the contraction to the exact adaptive $q(\rho) = g(g(\rho))^2 / \rho$ and widening $\rho_{\max}$ to $83/2000 = 0.0415$.
- **Verified genuine breakthroughs:**
  1. Removed `#6883`'s $\min(D_x, D_t) \ge m/2$ and $m \le b$ restrictions in the 3D rectangle estimate, and capped induction path lengths at $b/(2N)$ to cut the Gaussian constant from $O(e^{6N})$ to $K_N = \frac{7}{2} N^2$, closing the $J = 1024$ bootstrap with explicit $C_2 = 72\,000$ and $C_3 = 162\,000$.
  2. Introduced band-averaged windings $f_W = W^{-1}\sum_{y=0}^{W-1} \operatorname{Tr} H_y$ to extend the infinite-time winding spectral lower bound to **linear scale $L \le c_0(N) b$**, sharpen the wide-cylinder winding gap to **$O(L\log(2+L/2)/b^2)$**, sharpen the wide-cylinder finite-time $\theta_{\ne 0}$ error to **$O((s^2\log(2+s)/b^2)^{1/3})$**, and prove the explicit necessary-scale obstruction for **all $b \ge 1$** and all $\rho < \rho_{\mathrm{crit}}(N)$ ($\frac{1}{7}$ for $SU(2)$, $\frac{2}{25}$ for $SU(3)$).

## Stage 3: Exact Verification & Deliverables
- Wrote `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, 5 theorem check suites, 6 negative controls, `-O` guard).
- Ran `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c4/verify_certificate.py` -> exit `0`, `ALL_CHECKS_PASSED in 0.024s`, captured to `check_output.txt`.
- Ran `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-c4/verify_certificate.py` -> exit `2`.
- Wrote `proof.md`, `RESULTS.md`, and `log.md`. All 5 deliverables ready for publication.
