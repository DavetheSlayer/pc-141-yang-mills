# RMPR 4.0.0-alpha.5 Work Log — PC-141 / YM-C7

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project path:** `/workspace/yang-mills/rmpr4/pc141/ym-c7`.

## Chronological Trajectory

1. **Startup & Primary-Source Intake:**
   - Initialized RMPR 4.0.0-alpha.5 project in `/workspace/yang-mills/rmpr4/pc141/ym-c7`.
   - Checked existing Physics Commons issues for YM-C7 and identified prior accepted solutions `#4243` (vanishing weak-coupling $b^{-1/(d+2)}$ perimeter coefficient + mixed-period-lattice Gibbs state) and `#4258` (weak-coupling $b^{-1/3}$ in $d=3,4$ and $b^{-1/d}$ in $d \ge 5$ for $SO(3)$, explicitly noting no audit of the Lean files).
   - Downloaded and inspected both `paper/main.pdf` from pinned commit `761039e3179793740c887f16e8b42b4b1579ce6b` and `arXiv:2605.16162v2`, discovering that `arXiv:2605.16162v2` is Nissim's earlier strong-coupling $SO(3)$ paper `[Nis26]` (Theorem 1.1), while `paper/main.pdf` at `761039e` is the YM-C7 center-neutral perimeter-law paper (Theorem 1.9).
   - Directly audited the pinned Lean 4 repository (`comparison/PAPER_LEAN_COMPARISON.md`, `docs/MATHEMATICAL_ASSUMPTIONS.md`, `docs/STATUS.md`, `docs/validation/2026-11-17/`, `InfiniteVolumePerimeterLawStatement.lean`, `InfiniteVolumeQuantitative.lean`, `OneLink/CouplingLowerBound.lean`, `OneLink/CenterNeutralLowerBound.lean`).

2. **Proof Discovery & Hostile Self-Audits:**
   - **Sharpening Lemma 2.20:** Identified four independent exact improvements: (i) outer-rung conditioning on $J_{\mathrm{out}}$ ($m$ rungs, $N_{\mathrm{out}}(m) = (2d-4)m+1$ half-box plaquettes instead of $(2d-3)(3m+1)$), (ii) exact group trace oscillation $\Delta_\sigma$ ($4$ for $SO(3)$, $9/2$ for $SU(3)$ via 2-line square completion, $4N$ for $SO(2N+1)$), (iii) real-orthogonal crossing-kernel factor $2^D$ ($16\times$ for $SO(3)$), and (iv) keeping $\ge$ (removing the artificial $1/2$). Discovered that the resulting prefactors $8/81$ ($SO(3)$) and $8/729$ ($SU(3)$ adjoint) match the exact leading-order $\beta^4$ Taylor coefficient of $g_1(\beta)$ as $\beta \to 0^+$.
   - **$g_0$-retaining RP propagation:** Retained $g_0 = \langle \|\Phi_0\|^2 \rangle$ through all three RP steps ($g_n \ge g_0(g_1/g_0)^n$, $L_{n,n} \ge g_0(g_1/g_0)^{2n}$, $w_{n,n} \ge \frac{g_0}{\dim\tau}(g_1/g_0)^{4n}$), plus an exact upper bound on $g_0(\beta)$.
   - **Kotecký–Preiss self-audit catch:** Caught a missing neighborhood-size factor $(8d-11)$ before writing the proof; corrected to $(40d-59)e\varepsilon \le 1$, giving the exact rational threshold $\beta_0(G,\sigma,d) = \frac{1}{9\Delta_\sigma(40d-59)}$.
   - **Zero-trust verifier catches on torus RP topology:**
     - *Catch 1:* Initial torus script assumed no plaquette crosses the diagonal; verifier immediately caught diagonal-centered plaquettes at `L=2, (0,0)`, leading to the exact 3-way partition ($H^+$, $H^-$, and reflection-invariant positive-kernel diagonal plaquettes).
     - *Catch 2:* Second run caught that on the cubic torus $\mathbb{T}_{2L}^2$, plaquette `(0,2)` crossing $z_1 - z_2 \equiv L$ is NOT $\Theta_d$-invariant (because $\Theta_d(0,L)=(L,0) \not\equiv (0,L)$). Switching to the diagonal-period torus $\mathcal{T}_L^{\mathrm{diag}}$ restored exact diagonal and anti-diagonal RP, and checking connected-component separation revealed that coordinate bond reflection on $\mathcal{T}_L^{\mathrm{diag}}$ has only one non-separating circle — establishing the exact finite-volume torus RP dichotomy (Theorem 2(a)) and adding negative controls `NC9` and `NC10`.

3. **Final Zero-Trust Verification:**
   - `python3 -I -B verify_certificate.py > check_output.txt`: `ALL_CHECKS_PASSED` in `0.0132s`, 10/10 negative controls, zero floats.
   - `python3 -O -I -B verify_certificate.py`: exits `2`.
