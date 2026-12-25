# RMPR4-alpha Research & Hostile-Audit Log — YM-R15

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project path:** `/workspace/yang-mills/rmpr4/pc141/ym-r15`
- **Source policy:** `literature_enabled` (standing owner defaults)

## 1. Recon & Baseline Audit
- Inspected `YM-R15`, `YM-R12`, `YM-A1`, `YM-A4`, and `YM-A7` in `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
- Verified `YM-R15` has **zero** prior submissions on `OpenRSI-Foundation/physics-commons`.
- Audited `#6909` (`YM-R12`, `needs-review`) and `#4208` (roadmap challenge) to ensure zero duplication and direct alignment with `YM-R15`'s exact decompactification, sector-identification, free-gap obstruction, and `YM-A7` transfer-pairing formulation.

## 2. Target Selection & Proof Construction
Selected a unified 4-theorem architecture:
1. All-coupling twisted-vs-untwisted free-energy, single-plaquette, and local-neutral comparison (compact-direction transfer matrix $\mathcal{T}_2 \ge 0$ + commuting $\mathbb{Z}_2$ involution $C_3$; quaternion-sphere staple factorization $W = r V_0$; Riccati barrier $B_0(x)$ for $I_2(x)/I_1(x)$; Griffiths convexity).
2. Exact $\mathbb{Z}_2^2$ electric-flux decomposition + self-contained Kotecký–Preiss strong-coupling cluster expansion ($b \le 1/1000$) proving both exponential vortex decay and uniform-in-$M_1$ linear-in-$N$ winding-sector decoupling.
3. Exact polynomial-certified envelope for $\omega_0(N) = 2\operatorname{arsinh}(\sin\frac{\pi}{2N})$, unconditional no-go theorem for free-gap trajectories in both full and neutral sectors, and exact $SU(2)$ two-loop asymptotic-freedom crossover curve.
4. Discrete-to-continuum `YM-A7` GNS reconstruction and spectral-gap persistence strictly on the surviving neutral sector $e = (0,0)$.

## 3. Hostile Self-Audit Catches & Fixes
1. **Series coefficient of $\operatorname{arsinh}(\sin t)$:** Initial mental algebra gave $\frac{13}{120} t^5$; numerical check caught the missing $-\frac{1}{6}(-\frac{1}{2}) t^5$ cross term, correcting it to $\frac{1}{6} t^5$ ($\frac{\pi^5}{96 N^5}$ in $\omega_0(N)$).
2. **Upper polynomial certificate $P_{\mathrm{hi}}(u)$:** Initial 3-term upper bound for $\cos^2 t$ lacked the $-\frac{2}{45} u^3$ term; upgrading to the exact 5-term alternating Taylor bound $c_{\mathrm{ub}}(u)$ yielded exact rational positivity $Q_{\mathrm{hi}}(u) \ge \frac{5371}{10080} > \frac{1}{2}$ on $[0, \frac{5}{8}]$.
3. **Bessel series truncation at $x = 120$:** Initial 80-term float test had not converged for $x/2 = 60$; replaced with certified exact rational bracket `bessel_I_bracket` enforcing tail ratio $r < 1/2$ and exact quadratic Riccati verification $r^2 + \frac{3}{x} r - 1 < 0$.
4. **Exact rational percolation prefactor & polynomial minimum:** Exact `Fraction` verification caught $(19/18)^2 = 361/324 > 10/9$ (fixed to exact $361/324 < 9/8$, giving Kotecký–Preiss LHS $63/512 < 1/4$) and $79/45 - (493/252)(5/8) = 5371/10080$ (exact).
5. **Minimal closed surface $|S| \ge 4$ on $(\mathbb{Z}/2\mathbb{Z})^2$:** Audited edge-multiplicity on size-2 tori where two plaquettes can share 2 parallel links; proved analytically and verified exhaustively that no subset of size $1, 2, 3$ is closed, while size $4$ is closed.

## 4. Final Verification
- `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-r15/verify_certificate.py` -> exit `0`, `ALL_CHECKS_PASSED in 0.015s` (6/6 negative controls PASS).
- `python3 -O -I -B /workspace/yang-mills/rmpr4/pc141/ym-r15/verify_certificate.py` -> exit `2` (rejected as required).

## 5. Revision 1 (`#7217` `needs-changes` Audit & Fixes — 2026-12-25)
Addressed every point in collaborator review comment `#7217#issuecomment-8065012891`:
1. **Theorem 4(1)–(3) (Time-evolved Osterwalder–Schrader GNS Hilbert space):** Replaced the flawed time-zero span construction (where $S(\tau_1)S(\tau_2)=S(\tau_1+\tau_2)$ fails on multi-level spectral states such as $G(t)=(e^{-t}+e^{-2t})/2$) with the canonical time-evolved OS space $\mathcal{V}_0 = \operatorname{span}\{(\mathcal{O}, t) : \mathcal{O}\in\mathcal{D}, t\ge 0\}$ equipped with $\langle(\mathcal{O}_1, t_1), (\mathcal{O}_2, t_2)\rangle_\infty = G_\infty(\mathcal{O}_1, \mathcal{O}_2; t_1+t_2)$. Proved the one-step vanishing lemma $\|(I-\widehat{T}_k)^{1/2}\psi_k(\mathcal{O})\| \to 0$ from diagonal right-continuity at $0^+$, establishing positive semidefiniteness, exact semigroup law, contraction bound $0 \le S(\tau) \le I$, and strong continuity on the dense time-evolved subspace $D_{\mathrm{OS}} = \mathcal{V}_0/\mathcal{N}$. Adapted Part 2 (using $[E_{[0, m-\varepsilon]}, e^{-tH_\infty}]=0$ so $E_{[0, m-\varepsilon]}$ vanishes on $D_{\mathrm{OS}}$) and Part 3 (isometry $U_0(\Psi^{(1)}(\mathcal{O}, t)) := \Psi^{(0)}(\mathcal{O}, t)$ between dense subspaces $D_{\mathrm{OS}}^{(1)}$ and $D_{\mathrm{OS}}^{(0)}$).
2. **Theorem 3(2) (Conditional no-go hypothesis):** Removed "unconditional" from `proof.md`, `RESULTS.md`, and verifier output; explicitly stated the trajectory-wide hypothesis $a_k m_{\mathrm{gap}}(b_k, N_k) \le C\omega_0(N_k)$ (resp. $a_k m_{\mathrm{neutral}}(b_k, N_k) \le 2C'\omega_0(N_k)$ in the neutral sector), with an explicit scope remark that the weak-coupling limits in `arXiv:2612.00849` (`YM-R12`) are proved at fixed $N$ and are not uniform in $N$.
3. **Theorem 3(3) (Leading two-loop scaling estimate):** Reframed $N_{\mathrm{cross}}(b)$ as a leading large-$N$, two-loop asymptotic-freedom scaling estimate conditional on a positive physical gap $m_{\mathrm{phys}} = \kappa\Lambda_L > 0$, not an exact non-perturbative identity (while keeping the exact rational beta-function exponents $1/(4b_0) = 6\pi^2/11$ and $b_1/(2b_0^2) = 51/121$ certified).
4. **Verifier & Negative Controls:** Eliminated all remaining `float(...)` calls from `verify_certificate.py`, upgraded Suite 4 to certify the 2-level time-evolved OS space ($\operatorname{rank}(M_3)=2$, $\det M_2 = 1/64$, $0 < S(1) < I$, $\langle e_0, S(1)^n e_0\rangle = G(n)$), and added NC7 (time-zero-span semigroup failure $G(1)^2 = 9/64 \ne 5/32 = G(2)$) and NC8 (non-vacuousness of the Theorem 3(2) trajectory hypothesis).
5. **Re-verification:** `python3 -I -B verify_certificate.py` -> exit `0`, `ALL_CHECKS_PASSED in 0.034s` (8/8 negative controls PASS); `python3 -O -I -B verify_certificate.py` -> exit `2`.
