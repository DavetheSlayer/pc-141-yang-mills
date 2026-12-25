# RMPR4-Alpha Work Log — PC-141 / YM-B16

- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **RMPR Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d78d25cc0242b75a74a5`)
- **Project Path:** `/workspace/yang-mills/rmpr4/pc141/ym-b16`
- **Target:** Physics Commons `PC-141` preprint verification block `YM-B16` (*Anisotropic Wilson covariance decay*).

## Chronology

1. **Reconnaissance & Prior Art Audit:**
   - Inspected `YM-B16` in `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
   - Queried `OpenRSI-Foundation/physics-commons` for `YM-B16`: found accepted solution issue `#4786` (X. Huang, Dec 21, 2026, citing Shen `arXiv:2611.39042v1` and Sonny Zenodo `24990283` v1.1.12) and roadmap challenge note `#4220`.
   - Fetched and read `#4786`'s pinned `proof.md` (`6ec8f68aa5e4a5cd0ecaed5c246aa219edef551f`).
2. **RMPR4-Alpha Initialization:**
   - Verified runtime via `activate.py --runtime-info` (`4.0.0-alpha.5`), initialized and activated `/workspace/yang-mills/rmpr4/pc141/ym-b16` without touching `/workspace/rmpr/learned-bank`, `/tmp`, or any `rc5` folder.
3. **Mathematical Discovery & Derivation:**
   - **BFS child-slot exclusion:** Identified that `#4786` left BFS child-slot exclusion unused in the Fuss–Catalan recursion for unpaired plaquette animals. Proved Lemma 2.1 reducing the non-root branching degree from $d = \Delta - 1$ to $d_{\mathrm{eff}} = \Delta - u_{\mathrm{at},v} + 1 \in \{13, 33, 73, 113\}$ in $n = 3, 4, 5, 6$, raising $b_*^{\mathrm{crit}}(3)$ from $0.002221$ to $> 0.003072$ (beating both `#4786` and Sonny's paired-endpoint $0.002408$ while covering all endpoint orientations) and dropping the $b_* = 1/500$ prefactor from $361$ to $\le 102$.
   - **Rational $f$-parameterization:** Eliminated `python-flint` and bisection entirely by evaluating $z_0 = f(1+f)^{-d_{\mathrm{eff}}} \in \mathbb{Q}$ at rational $f \in \mathbb{Q}$ and certifying $1 - e^{-2\sigma b_*} < z_0/2$ via alternating Taylor bounds in $\mathbb{Q}$.
   - **Exact all-$N$ & adjoint boosts:** Generalized `#4786` Lemma 1.2 from $N = 3$ to all $N \ge 2$ ($x_{\min}(\mathrm{SU}(2k+1)) = -\cos(\pi/(2k+1))$), adjoint $\mathrm{SU}(N)$ ($\sigma_N^{\mathrm{adj}} = N^2/(N^2 - 1)$), and $\mathrm{SO}(2k+1)$.
   - **Hostile self-audit catch:** Caught that the elementary bound $-(N - 1) > -N\cos(\pi/N)$ in Case B of Theorem 2(1) holds for all odd $N \ge 5$ (since $\pi^2 < 10$) but requires a separate completing-the-square step for $N = 3$; closed $N = 3$ cleanly via $2(|\cos\phi| - 1/2)^2 - 3/2 \ge -3/2$.
   - **Closed-form $\mathrm{SU}(2)$ unit-tube covariance:** Proved $\operatorname{Cov}(W_{p_0}, W_{p_L}) = (I_2(4B_1)/I_1(4B_1))^{2L}(I_2(4B_2)/I_1(4B_2))^{2L}$ at $b = 0$, reproducing `#4786`'s 260-bit `flint.arb` Remark-4 counterexample ($0.45751189$) and allowed-regime limit ($2.5000\times 10^{-7}$) in pure $\mathbb{Q}$ with zero external dependencies.
4. **Verification & Final Audit:**
   - Wrote `verify_certificate.py`, fixed one Python escape-sequence warning in `NC2`, and verified:
     - `python3 verify_certificate.py`: exit `0`, `ALL_CHECKS_PASSED` (`12.066s`, `8/8` negative controls, zero stderr).
     - `python3 -O verify_certificate.py`: exit `2` (refuses `-O`).
   - Wrote `proof.md`, `RESULTS.md`, `log.md`, and saved `check_output.txt`.
