# YM-R15 Results Summary

**Problem:** Physics Commons PC-141, roadmap node **YM-R15** (*Decompactification of the twisted weak-coupling theory*; zero prior submissions).
**Status:** Rigorous partial result (4 self-contained theorems, pure-stdlib exact rational verification, zero floats).

## Main Theorems & Quantitative Bounds

| Theorem | Scope | Key Exact Bound / Result |
|---|---|---|
| **Theorem 1** | All $b > 0$, $M_0, M_1 \ge 2$, $N \ge 2$ (open or periodic $\Lambda_2$) | $0 < Z_b^{(1)} \le Z_b^{(0)}$; universal single-plaquette bound $\lvert\langle \zeta_p \operatorname{Tr} U_p \rangle_b^{(n)}\rvert \le 2\frac{I_2(12b)}{I_1(12b)} < \min(6b,\, 2 - \frac{1}{4b+1})$; free-energy density decompactification $0 \le f_b^{(0)} - f_b^{(1)} \le \frac{4b}{N^2}\frac{I_2(12b)}{I_1(12b)}$ ($O((\log N)/N^2) \to 0$ along asymptotic freedom); Griffiths convexity comparison $\lvert \langle \tilde{\mathcal{O}}\rangle_b^{(1)} - \langle \mathcal{O}\rangle_b^{(0)}\rvert \le \frac{4\sqrt{b\chi_{\mathcal{O}}}}{N} + \frac{2K(r+1)^2}{N^2}$. |
| **Theorem 2** | Exact $\mathbb{Z}_2^2$ sectors (all $b > 0$); Kotecký–Preiss strong coupling ($0 < b \le \frac{1}{1000}$, all $M_0, M_1, N \ge 2$) | Orthogonal decomposition $\mathcal{H}_{b,N}^{(1)} = \bigoplus_{e \in \mathbb{Z}_2^2} \mathcal{H}_{b,N}^{(1),e}$; unique vacuum $\Omega \in \mathcal{H}^{(0,0)}$; exact local-neutral decoupling for compact diameter $r < N-1$. For $b \le \frac{1}{1000}$: exponential vortex decay $0 \le f_b^{(0)} - f_b^{(1)} \le \frac{1}{2N^2}(612b)^{N^2}$ and $M_1$-uniform linear-in-$N$ winding-sector mass gap $a m_e(b, N) \ge N \log(\frac{1}{612b})$ for all $e \ne (0,0)$. |
| **Theorem 3** | All $N \ge 2$ (Part 1); trajectories obeying $a_k m \le C\omega_0(N_k)$ or $2C'\omega_0(N_k)$ (Part 2); leading 2-loop ansatz assuming $m_{\mathrm{phys}} = \kappa\Lambda_L > 0$ (Part 3) | Exact polynomial-certified envelope $\frac{\pi}{N} - \frac{\pi^3}{12N^3} < \omega_0(N) < \frac{\pi}{N} - \frac{\pi^3}{12N^3} + \frac{\pi^5}{96N^5} < \frac{\pi}{N}$ (rational brackets $\frac{3}{N} < \omega_0(N) < \frac{355}{113N}$ for $N \ge 5$); **conditional** no-go theorem under the trajectory-wide upper bound $a_k m_{\mathrm{gap}} \le C\omega_0(N_k)$ (resp. $a_k m_{\mathrm{neutral}} \le 2C'\omega_0(N_k)$ in the neutral sector — note `arXiv:2612.00849` fixed-$N$ weak-coupling limits are not uniform in $N$); leading large-$N$, two-loop $SU(2)$ scaling estimate $N_{\mathrm{cross}}(b) \approx \frac{\pi}{\kappa}\exp(\frac{6\pi^2}{11}b)(\frac{12\pi^2}{11}b)^{-51/121}$ assuming $m_{\mathrm{phys}} = \kappa\Lambda_L > 0$. |
| **Theorem 4** | Any decompactification trajectory with convergent local neutral pairings right-continuous at $0^+$ | Osterwalder–Schrader GNS reconstruction on the time-evolved Hilbert space $\mathcal{H}_\infty^\perp = \overline{\mathcal{V}_0/\mathcal{N}}$ with dense subspace $D_{\mathrm{OS}} = \operatorname{span}\{\Psi(\mathcal{O}, t) : \mathcal{O}\in\mathcal{D}, t\ge 0\}$ and inner product $G_\infty(\mathcal{O}_1, \mathcal{O}_2; t_1+t_2)$ strictly inside $e=(0,0)$; `YM-A7` equivalence proving $\liminf m_{\mathrm{neutral}}^{\mathrm{phys}} \ge m > 0$ suffices for $\sigma(H_\infty) \subset [m, \infty)$ regardless of winding-sector divergence; unitary equivalence to the untwisted continuum limit when $\lvert G_k^{(1)} - G_k^{(0)}\rvert \to 0$. |

## Exact Verification

- **Command:** `python3 -I -B /workspace/yang-mills/rmpr4/pc141/ym-r15/verify_certificate.py`
- **Exit code:** `0` (`-O` rejected with exit code `2`)
- **Runtime:** `0.034s` (pure `fractions.Fraction`, zero floats)
- **Negative controls:** `8/8` PASS (Suites 1–5 all passing in exact `fractions.Fraction` arithmetic, including NC7 time-zero-span semigroup failure and NC8 non-vacuousness of the Theorem 3(2) trajectory hypothesis).
