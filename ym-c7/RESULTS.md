# YM-C7 Results Summary

## 1. Independent Audit of Pinned Preprint & Lean Formalization (`761039e`)
- **Primary-source distinction:** Verified directly that `arXiv:2605.16162v2` is Nissim's earlier strong-coupling $SO(3)$ paper `[Nis26]` (Theorem 1.1, a.e. $\beta \in (0, \beta^*(d))$), whereas the YM-C7 all-coupling center-neutral perimeter-law paper (Theorem 1.9, Assumption 1.6, Remark 1.7, Lemma 2.20, Remark 2.26) is `paper/main.pdf` at pinned commit `761039e3179793740c887f16e8b42b4b1579ce6b`.
- **Preprint verification:** All proof steps of Theorem 1.9 (Lemmas 2.4–2.5, 2.19–2.24, Remark 2.26) are verified mathematically valid.
- **Lean 4 formalization audit (not audited by `#4243` or `#4258`):** Verified 157 modules / 2,673 declarations, zero `sorry` / custom axioms, standard 3-axiom footprint (`propext`, `Classical.choice`, `Quot.sound`), Lean Comparator `v4.30.0` pass, 5 retained Lean 4.30 native-codegen `PANIC` diagnostics on auxiliary `conjSpanTraceToDual`, and exact paper-vs-Lean constant differences ($K_{\mathrm{paper}} = 2n(8d-11)(3m+1)$ vs $K_{\mathrm{Lean}} = 20dn(3m+1)$; Lean allows $m=0$; examples 2.7–2.9 not in headline path).

## 2. New Strict Mathematical Advances
1. **Theorem 1 — Sharp Outer-Rung, Exact-Oscillation, Real-Orthogonal One-Edge Seed & $g_0$-Retaining RP Propagation:**
   - General center-neutral $(G,\sigma,\tau)$: $g_1(\beta) \ge \frac{a^2}{C_\Phi}(\kappa_\sigma \beta)^{m(m+3)} e^{-K_{\mathrm{sharp}}\beta}$ with $K_{\mathrm{sharp}} = 4\Delta_\sigma((2d-4)m+1) + 2n(3m+1) < K_{\mathrm{Nissim}} < K_{\mathrm{Lean}}$.
   - **$SO(3)$ defining ($b = 2\beta$):** $a = 1/2$, $C_\Phi = 81/2$, $\Delta_\sigma = 4$, $g_1(\beta) \ge \frac{8}{81}\beta^4 e^{-(32d-24)\beta} = \frac{1}{162} b^4 e^{-(16d-12)b}$ — **$32\times$ larger prefactor** than Nissim Remark 2.26 (**exact leading-order $\beta^4$ match** as $\beta \to 0^+$!) and **$13/3\times$** ($d=3$: $72$ vs $312$ vs Lean $720$), **$63/13\times$** ($d=4$: $104$ vs $504$ vs Lean $960$), **$6\times$** ($d \to \infty$) smaller decay rate!
   - **$SU(3)$ adjoint:** Elementary 2-line square-completion proof of $\Delta_{\mathrm{def}}(SU(3)) = 9/2$; exact $a = 8/9$, $C_\Phi = 72$, $g_1(\beta) \ge \frac{8}{729}\beta^4 e^{-(36d-30)\beta}$ (**exact $\beta^4$ match**; $78$ vs $312$ in $d=3$, $114$ vs $504$ in $d=4$).
   - **$SO(2N+1)$ defining:** $K_{\mathrm{sharp}} = 16N((2d-4)N+1) + 2(2N+1)(3N+1)$ (asymptotic $6 + 3/N$ reduction).
   - **$g_0$-retaining RP chain:** $w_{R,T} \ge \frac{g_0}{\dim\tau}(g_1/g_0)^{4\max(R,T)}$ with $g_0(\beta) \le \min(1, a e^{2\Delta_\sigma((2d-3)m+1)\beta})$ (and $g_0 \le 3(1-w_{1,1})$ for $SO(3)$), yielding up to $2^{4\max(R,T)-1}$ extra gain at small $\beta$.
2. **Theorem 2 — Exact Finite-Volume Torus RP Dichotomy & Explicit Kotecký–Preiss Strong-Coupling Threshold:**
   - Proves exact finite-volume coordinate site/bond RP + one-edge bound + straight-line propagation on cubic tori $\mathbb{T}_{2L}^d$ and exact finite-volume diagonal/anti-diagonal RP on diagonal-period tori $\mathcal{T}_L^{\mathrm{diag}}$, while proving the exact topological obstructions preventing a single 2-torus from supporting both simultaneously (`NC9`, `NC10`).
   - Discharges Assumption 1.6 (Remark 1.7) quantitatively on $0 < \beta \le \beta_0(G,\sigma,d) = \frac{1}{9\Delta_\sigma(40d-59)}$ (for $SO(3)$: $\beta_0 = \frac{1}{2196}$ in $d=3$, $\frac{1}{3636}$ in $d=4$; for $SU(3)$: $\frac{2}{4941}$ in $d=3$, $\frac{2}{8181}$ in $d=4$).

## 3. Verification Status
- `python3 -I -B verify_certificate.py`: **`ALL_CHECKS_PASSED`** in `0.0132s`, pure `fractions.Fraction` (zero floats), **10/10 negative controls** passing.
- `python3 -O -I -B verify_certificate.py`: exits with status **`2`** (refuses stripped assertions).

## 4. Caveats & Open Parts
- Assumption 1.6 at arbitrary weak coupling $\beta > \beta_0(G,\sigma,d)$ remains open (not proved here).
- No claim is made for arbitrary non-reflection-positive Gibbs states or for the continuum Yang–Mills mass gap.
