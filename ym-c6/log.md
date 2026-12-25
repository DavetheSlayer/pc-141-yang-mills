# RMPR4-alpha Research & Audit Log — PC-141 YM-C6

- **Project:** `/workspace/yang-mills/rmpr4/pc141/ym-c6`
- **Executing runtime:** `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Date:** 2026-12-24

## 1. Recon & Baseline Audit
- Inspected `YM-C6` in `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
- Audited accepted submissions `#4594` ($m_P(b) = O(\beta_W^{-1/20})$, all-coupling $C_b(1) > 0$, ordered limit $D = 3/(2\pi^4)$) and `#6489` ($m_P(b) = O(\beta_W^{-1/7})$, joint moving-window law up to $N = \lfloor \beta_W^{1/7} \rfloor$, one-plaquette expectation $3/4 + O(\beta_W^{-4/7})$).
- Pinpointed the exact bottleneck in `#6489`: the $\ell^1$ triangle-inequality estimate $\|B\|_p \le C_p r \sum_x w_x(|g(x)| + |l(x)|) \lesssim r L^{3/2}$ in Hodge summation by parts, plus the $O(r L^{3/2})$ frame-change estimate between coordinate orders $(1,2,3,0)$ and $(0,1,2,3)$.

## 2. Mechanism Discovery & Hostile Audits
- **Discovered mechanism:** Second-Stage Local IBP on $B = B_1 + B_2$ and on the frame-change difference $\Delta = H_0^B(L) - H_0^A(L)$, using:
  1. Exact **reverse-order local-tree cancellation** (Lemma 1): for global order $(1,2,3,0)$ and local reverse order $(0,3,2,1)$ rooted at $x$, $M_z = P_{z\to x}^{-1} \tilde{R}_z^{-1} = 1$ identically on $R_x$, forcing $(\tilde{D}_{e'}^c \operatorname{Ad}(R_x^{-1}) I_a)^c = 0$ identically and cutting Piece 1a from $O(r L)$ to $O(r^2 L)$.
  2. Exact **Bianchi quadratic orthogonal cancellation**: $\sum_{b,b',d} \epsilon_{abb'} O_{bd} O_{b'd} = 0$ identically for $O = \operatorname{Ad}(R_{u_m}) \in SO(3)$, cutting the quadratic Bianchi Piece 1a to $O(r^2 L^{3/2})$.
  3. **Anisotropic 4D strip-sum bound** (Lemma 2): every edge $e'$ on the strip $W_e$ at $y$ satisfies $1 + |e'|_1 \ge |y_{\pi_1}|$, cutting Piece 1b-ii from $r L^{1/2}$ ($\beta^{1/5}$) to $r L^{1/4}$ ($\beta^{2/9}$).
  4. **One-step bootstrap from `#6489`'s base case** ($M_0 = \lfloor \beta^{1/7} \rfloor$): remainder terms $r L^{3/2} \cdot r^{4/7} = r^{11/7} L^{3/2}$ beat $L^{-2}$ up to $\beta^{11/49} > \beta^{2/9}$ with exact rational margin $1/63 > 0$ in $r$-exponent (and $1/441 > 0$ in $\theta$).
- **Hostile checks passed:**
  - Rejected naive spatial-tree delta-function gauge-fixing inside eq. (2) (would blow up $\|f\|_2$).
  - Rejected naive $L\times L$ Stokes Hodge bound ($d S$ has area $L^2$, giving $r L^{7/2}$); bypassed completely via Second-Stage Local IBP directly on $\Delta = H_0^B(L) - H_0^A(L)$, which works even with the crude $\|\Omega_x - I\|_p \le C_p r L^{3/2}$ bound.
  - Checked forward and backward edges on $R_x$ in Lemma 1; checked mismatched global/local frames in Piece 1b-i ($\operatorname{Ad}(R_y \tilde{R}_y^{-1}) I_c$ is a unit vector, upper bound unchanged).

## 3. Exact Verification
- Wrote `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero external dependencies).
- Verified `python3 -I -B verify_certificate.py`: exit `0`, `ALL_CHECKS_PASSED in 0.064s`, 5/5 negative controls passed (including NC1 rejecting $\theta = 11/49$, just $1/441$ above $2/9$, with exact margin $-1/98$).
- Verified `python3 -O -I -B verify_certificate.py`: rejected with exit code `2`.
- Captured exact stdout to `check_output.txt`.

## 4. Revision for Collaborator Review #7218 (2026-12-25)
- **Objection resolved:** In Section 4, Proposition 2, step 1, the naive $\ell^1$ odd-reflection frame error $r\sqrt{L}$ only closed for $L \le \beta_W^{1/5}$ (at $L = \beta_W^{2/9}$, $r\sqrt{L} = \beta_W^{-7/18} \gg L^{-2} = \beta_W^{-8/18}$, margin $-1/9$).
- **Resolution (Route (a), keeping $\theta = 2/9$):**
  1. Derived and verified over $\mathbb{Q}$ the exact site-reflection identity $\theta_1(Q_{(x,12)}^{(0)}) = W_{(y,e_1)}^{-1}(Q_{(y,12)}^{(0)})^{-1} W_{(y,e_1)}$ ($y = \theta_1 x - e_1$) and linear-in-$\tilde{F}_{p'}$ rewrite $\mathcal{E}_{\mathrm{refl}}(c) = \sum_{y,d} \tilde{\Psi}_y^d \tilde{F}_{(y,12)}^d$ with $\|\tilde{\Psi}_y^d\|_{2p} \le C_p r L^{-7/2}$.
  2. Applied Second-Stage Local IBP in the reverse-order local tree at scale $M_0 = \lfloor \beta_W^{1/7} \rfloor$, obtaining $\|\mathcal{E}_{\mathrm{refl}}(c)\|_p \le C_p(r L^{-3/4} + r^{11/7} L^{1/2} + r^{3/2} L^{-1/2} + r^2) \le C_p L^{-2}(L/N)^{9/4}$ for all $8 \le L \le N = \lfloor \beta_W^{2/9} \rfloor$ (exact rational margins $4/9$, $29/63$, $5/6$, $10/9$, all $> 0$).
  3. Explicitly checked the third-difference derivative error $\|D_g^a Y - \langle dg, f \rangle\|_{p/2} \le C_p r L^{-2} \le C_p L^{-4}$ (margin $1/9 > 0$) and exact orthogonal re-rooting $\operatorname{Ad}(U_{[0\to h e_1]}) \in SO(3)$ along the first axis $e_1$.
- **Updated verification:** Added check 4b (exact odd-reflection identity on 54 sites $\times$ 3 colors), expanded the exponent certificate from 15/15 to 20/20 terms (all margins $\ge 0$), and added NC6 (confirming naive $r\sqrt{L}$ fails at $\theta = 2/9$ with margin $-1/9$ and closes only at $\theta \le 1/5$).
- **Re-verified:** `python3 -I -B verify_certificate.py` exited `0` (`ALL_CHECKS_PASSED in 0.253s`); `python3 -O -I -B verify_certificate.py` exited `2`.
