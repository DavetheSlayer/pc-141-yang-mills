# Research & Verification Log — PC-141 Block `YM-R16`

**Date:** 2026-12-25 (America/Chicago, UTC-6)  
**Project directory:** `/workspace/yang-mills/rmpr4/pc141/ym-r16/`  
**RMPR runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)  
**Source policy:** `literature_enabled` (no unexecuted network probes claimed; all primary references opened directly)

## Chronological Log

1. **Prior Physics Commons check:** Queried `OpenRSI-Foundation/physics-commons` for `YM-R16`. Found accepted issue `#4873` (`type:solution, no-checker, accepted`, Xiao Huang, 2026-12-22), which audited `\Rref` labels, errata `E1–E3`, and Lean `215.md` / `ClassicalON.lean`. Scoped our contribution to build on `#4873` without duplicating its `\Rref` inventory, adding an independent theorem-pinned audit, four new self-contained quantitative theorems, and a pure-stdlib exact rational verifier.
2. **RMPR initialization:** Verified runtime via `activate.py --runtime-info` and initialized project binding in `/workspace/yang-mills/rmpr4/pc141/ym-r16/` (`goal.json`, `CLAIMS.md`, `.rmpr_work/`).
3. **Primary source acquisition (into `_scratch/` only):** Downloaded and SHA-256 hashed:
   - `massive-continuum-o3.pdf` (122 pp., `e75bfb353c2d3374503bbb899eb01dc21c94ed49fede6b3eb48f7ffce64527b2`)
   - `o4-paper.pdf` (102 pp., `e87f407df77777cadabcce10347533a68e7744be365ecd40c9602acc1129baac`)
   - `o3-particle-pole.pdf` (26 pp., `302c6b61d389fbb901805a139403c61d60aebff745f32641172a55d66788384c`)
   - `lean-215.md` (1.1 KB, `41ed31b3d5b0f9c0ce5df3604527f17b26eec23b225a7a2184f5a9c2d936ac30`)
   - `ClassicalON.lean` (2.0 KB, `c2f5f88455b811eb6b56c1ae80ff91f4e398e18e7c7fbeee6daca8da4122d696`)
   Extracted full layout text with `pdftotext -layout` (6,742 / 5,694 / 1,391 lines).
4. **Independent section-by-section audit:** Audited Theorems 1.1–1.2, Corollary 1.3, §3.4 (confirmed 163 direct `[28]` citations), §11.1–11.3 (OS reconstruction, equal-time surface removal $A_{ij}$, uniform slab clustering to full gap, separated 4-point cumulant $-2/15$), §14.5 (canonical normalization Eqs. (14.22)–(14.25)), §15.1–15.3 (Proposition 15.1, Lemma 15.2, Eq. (15.5)), `o4-paper.pdf` Theorem 1.1 Eq. (1.3), `o3-particle-pole.pdf` Theorem 1.1 Eq. (1.2), and `lean/docs/215.md` + `ClassicalON.lean`.
5. **Derivation and adversarial self-checking of Theorems 1–4:**
   - **Exact-arithmetic catch #1 (Theorem 1):** Initial test grid used $\delta = 1/200$ for $n = 5$, which the exact rational verifier rejected because $|\kappa_4^{(n)}| = 6/(n^2(n+2)) \sim 6n^{-3}$ shrinks faster than the $3\sqrt{\delta}/n$ alignment error, revealing the true $O(n^{-4})$ alignment scaling for higher $n$. Updated the certified grid to $\delta \sim n^{-4}$ and documented the sharp $O(3)$ threshold $\delta \le 1/70$.
   - **Exact-arithmetic catch #2 (Theorem 2):** Initial verifier check wrote the Jacobian of $\chi_4$ under $\phi_{b,l}(f) = b\phi(f(\cdot/l))$ as $b^4 l^{3d}$ instead of $b^4 l^{4d} \cdot l^{-3d} = b^4 l^d$. Exact rational testing caught this immediately, leading to the clean general identity $\chi_{2k;b,l} = b^{2k} l^d \chi_{2k}$ and exact invariance of all $g_{2k} = \chi_{2k}/(\chi^k \xi^{(k-1)d})$.
   - **Strengthening of Lemma 15.2 (Theorem 3):** Discovered that (a) $a_m = 5^m\cos(m\vartheta)$ obeys $a_{m+1} = 6a_m - 25a_{m-1} \implies a_m \equiv 3 \pmod 5$ for all $m \ge 1$, giving an elementary algebraic-integer-free proof that $O_\pm^{2m} \ne I$; and (b) boundedness of the continuous $\gamma$-periodic function $h(x) = \log\tilde{\ell}(x) - (\frac{\log L}{\gamma})x$ forces $d/\gamma = -\log_L 5$ and $\tilde{\ell}(x) = \tilde{\ell}(0) L^{x/\gamma}$ identically on $\mathbb{R}$.
   - **OS spectral-gap transfer & disjoint-rotation nullity (Theorem 4):** Proved prefactor-free spectral-gap transfer from dense-core uniform slab clustering, finite-time Hankel log-convexity / trace sandwich, and constructive finite-additivity nullity $\mu_k(A_{ij}) = 0$ via $K$ distinct rational Pythagorean rotations.
6. **Final verification:**
   - `python3 -I -B verify_certificate.py > check_output.txt`: exit code `0`, `3,033` exact rational/integer checks, `10/10` negative controls (`NC1`–`NC10`), runtime `27.072 ms`, ending with `ALL_CHECKS_PASSED`.
   - `python3 -O -I -B verify_certificate.py`: exit code `2` (refuses `-O`).
7. **Deliverables written:** `proof.md`, `verify_certificate.py`, `check_output.txt`, `RESULTS.md`, `log.md`, and `issue_draft.md` in `/workspace/yang-mills/rmpr4/pc141/ym-r16/`. No git push or GitHub issue creation performed (left to parent agent).
