# YM-C6 Results Summary: $\beta_W^{-2/9}$ Plaquette Mass Upper Bound and Joint Moving-Window Law

**Block:** PC-141 · Track C · **YM-C6** (*4D $SU(2)$ plaquette correlation length at weak coupling*)  
**Runtime:** RMPR4-alpha (`4.0.0-alpha.5`)

## Main Theorem (Theorem 1 in `proof.md`)

For any direct subsequential local limit of 4D isotropic pure defining-action $SU(2)$ Wilson measures on periodic rectangular boxes (with all side lengths diverging at fixed $\beta = \beta_W = 2b$), or almost any $\mathbb{Z}^4$-translation-ergodic component thereof, let $C_b(t) = \operatorname{Cov}(P_0, P_t) = \int_{[0,\infty]} e^{-t E}\, d\rho_\beta(E)$ be the connected time covariance of a fixed spatial $12$-plaquette, $D = 3/(2\pi^4)$, and $N = \lfloor \beta_W^{2/9} \rfloor$. Uniformly over the state class, for all sufficiently large $\beta_W$:

1. **Joint moving-window law:** For all integers $64 \le t \le N = \lfloor \beta_W^{2/9} \rfloor$,
   $$\left|t^8 \beta_W^2 C_b(t) - \frac{3}{2\pi^4}\right| \le C\left[t^{-2} + \left(\frac{t}{N}\right)^2\right].$$
2. **Moving spectral windows:** For every fixed $0 \le u < v < \infty$, as $n \to \infty$ with $n = o(\beta_W^{2/9})$, 
   $$n^8 \beta_W^2 \rho_\beta([u/n, v/n]) \longrightarrow \frac{3}{2\pi^4}\frac{v^8 - u^8}{8!},$$
   with uniform strictly positive lower and upper bounds for $0 < u < v$, $n \ge n_0(u, v)$, and $\beta_W \ge B(u, v) n^{9/2}$.
3. **Plaquette mass upper bound:**
   $$0 \le m_P(b) = -\lim_{t\to\infty} t^{-1} \log C_b(t) \le C \beta_W^{-2/9}.$$
4. **One-plaquette expectation:** $\beta_W \mathbb{E}(1 - P_p) = \frac{3}{4} + O(\beta_W^{-8/9})$.

## Revision Note (#7218)

In Section 4, Proposition 2, step 1, the naive $\ell^1$ odd-reflection frame error $r\sqrt{L}$ (which only closes up to $L \le \beta_W^{1/5}$) has been replaced by an exact proof up to $N = \lfloor \beta_W^{2/9} \rfloor$: using the exact site-reflection identity $\theta_1(Q_{(x,12)}^{(0)}) = W_{(y,e_1)}^{-1} (Q_{(y,12)}^{(0)})^{-1} W_{(y,e_1)}$ and Second-Stage Local IBP in the reverse-order local tree at scale $M_0 = \lfloor \beta_W^{1/7} \rfloor$, the reflection frame error satisfies $\|\mathcal{E}_{\mathrm{refl}}(c)\|_p \le C_p(r L^{-3/4} + r^{11/7} L^{1/2} + r^{3/2} L^{-1/2} + r^2) \le C_p L^{-2}(L/N)^{9/4}$ for all $8 \le L \le N = \lfloor \beta_W^{2/9} \rfloor$ (all four pieces have strictly positive rational margins $\ge 4/9$).

## Quantitative Comparison vs. Accepted Baselines (#4594 and #6489)

| Metric | #4594 (accepted) | #6489 (accepted) | **This work** | Improvement vs. #6489 |
|---|---:|---:|---:|---|
| Cutoff exponent $\theta$ in $N = \lfloor \beta_W^\theta \rfloor$ | `1/20` (`0.0500`) | `1/7` (`0.1429`) | **`2/9` (`0.2222`)** | **`+5/63` (`14/9×`)** |
| Plaquette mass upper bound $m_P(b)$ | $O(\beta_W^{-1/20})$ | $O(\beta_W^{-1/7})$ | **$O(\beta_W^{-2/9})$** | Strictly sharper |
| Spectral-window threshold $\beta_W \ge B n^{1/\theta}$ | $10^{120} n^{20}$ | $B(u,v) n^7$ | **$B(u,v) n^{9/2}$** | **`-5/2`** on $n$-exponent |
| One-plaquette remainder $O(\beta_W^{-4\theta})$ | $o(1)$ | $O(\beta_W^{-4/7})$ | **$O(\beta_W^{-8/9})$** | **`+20/63`** on exponent |

## Exact Verification Output

Command: `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-c6/verify_certificate.py` (exit code `0`; with `-O` exits `2`):

```text
[PASS] 1. Exact quaternion action, orthogonality, Lie-derivative, and Bianchi identities
[PASS] 2. Reverse-order local-tree identity M_z == 1 and (Dtilde^c Ad(R_x^-1) I_a)^c == 0 (36 edges checked)
[PASS] 3. Exact 4D cubical Hodge complex, Pi norm = 1/2, one-plaquette 3/4, and cross-kernel invariance
[PASS] 4. Exact 4D anisotropic strip bound 1 + |e'|_1 >= |x_1| on [-3,3]^4 (2401 sites, 63798 strip edges)
[PASS] 4b. Exact odd site reflection identity theta_1(Q_p) == W^-1 Q_p'^-1 W and Psi rewrite (54 sites x 3 colors)
[PASS] 5. Exact rational exponent certificate for theta = 2/9 (20/20 error terms certified; margins >= 0)
[PASS] NC1: theta=11/49 (just 1/441 above 2/9) rejected as expected (B1 Piece 1b-ii (anisotropic strip: r L^(1/4)), margin=-1/98)
[PASS] NC2: Non-reversed local tree order breaks M_z == 1 as expected
[PASS] NC3: Misaligned Bianchi color sum is nonzero (8/9) as expected
[PASS] NC4: Broken quaternion action identity rejected as expected
[PASS] NC5: Insufficient shell separation (sep=2) breaks disjoint support as expected
[PASS] NC6: Naive l^1 reflection error r*sqrt(L) fails at theta=2/9 (margin=-1/9; closes only at theta<=1/5)
ALL_CHECKS_PASSED in 0.253s
```
