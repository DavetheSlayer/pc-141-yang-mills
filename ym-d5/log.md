# RMPR4 Research Log — PC-141 Block YM-D5

- **Date:** 2026-12-25 (America/Chicago)
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project Path:** `/workspace/yang-mills/rmpr4/pc141/ym-d5/`
- **Source Policy:** `literature_enabled` (local feed + GitHub Physics Commons issues `#4794` and `#6872` audited directly; no writes to `/workspace/rmpr/learned-bank`, `/tmp`, or `rc5`)

## Stage 1: Literature Audit & Initialization
- Read `YM-D5` entry in `/workspace/yang-mills/rmpr4/pc141/feeds/yangmills.json`.
- Audited accepted issues `#4794` (H.-M. Yu, Dec 21, 2026) and `#6872` (D. Titov, Dec 24, 2026 — accepted Dec 25, 2026) and their full proof documents. Confirmed no newer YM-D5 issues exist.
- Initialized fresh `rmpr4-alpha` project in `/workspace/yang-mills/rmpr4/pc141/ym-d5/`.

## Stage 2: Mathematical Discovery & Hostile Audit
1. **Octahedral inverse singular values (Theorem 1):**
   - Optimizing `#4794`'s unrestricted 1-tree + 2-tree interpolation raised $58/27$ to $31/14$ ($\theta=5/7$, $\alpha \uparrow 3/2$).
   - Identified the deterministic fundamental-cut restriction $|v_{e_1}| \le C_0 b_2/b_1$ (max cut $= 8$ on $K_{2,2,2}$ and boundedness of Haar/uniform density on $|v| \le 1/2$), upgrading the $k=1$ two-tree exponent from $\alpha \to 3/2$ to $3$.
   - Minimax interpolation at $\theta = 1/2$ yields exact three-way tie $S_k = 11/4$ at $k \in \{1, 3, 12\}$, raising $p$ to $11/4 = 2.75$, mixed-moment integrability to $L^r$ ($r < 11/8$), and cutoff error to $O(\delta^p)$ ($p < 11/4$).
   - Audited truncation tail ($2^{-3M}$ still dominates $2^{-pM}$ since $11/4 < 3$) and uniform-ball regime ($\beta > 4R^2$).
2. **Diagonal readout, arithmetic obstruction, & cubature (Theorem 2):**
   - Proved Cauchy–Schwarz global minimum variance $1249/4 = 312.25$ and max weight $10$ along $\mathcal{C}_{3/5} = \{n \in S^2 : \sum n_i^4 = 3/5\}$ with symmetric readout $10(A_1+A_2+A_3) - \frac{7}{2}G$.
   - Proved no rational-node or $\mathbb{Z}^3$-lattice point lies on $\mathcal{C}_{3/5}$ via $2$-adic and $5$-adic descent on $u^2 + uv + v^2 = 10 q_1^2$.
   - Exhibited sharp lattice directions $(0,2,3)/\sqrt{13}$ and $(0,3,5)/\sqrt{34}$ and the exact 13-direction degree-7 octahedral cubature $(2/7, 16/35, 9/35)$.
3. **Sharp local probe constant (Theorem 3):**
   - Proved $\operatorname{tr}(L(D)H) \equiv 0 \implies \mathsf{M}(H) \equiv -2 L(D)H$, cutting `#6872`'s $486$ to the exact sharp constant $28$ (attained by explicit witness $H^*$).
4. **Chebyshev norms, Jensen lower bound, & 3-scale window certificates (Theorem 4):**
   - Proved exact Pell–Lucas norm $\|T_k(2t-1)\|_{\ell^1} = T_k(3) < 6^k$, Jensen convexity $O(\epsilon^{1/4})$ lower bound, $O(1/\log M)$ power-law window rate, and 3-scale Bernstein-certified exact-rational window bounds.

## Stage 3: Exact-Rational Verification & Final Deliverables
- Wrote `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math.*`, `time.monotonic_ns()`, `-O` exit code 2, 8 negative controls).
- Executed `python3 -I -B verify_certificate.py` -> `ALL_CHECKS_PASSED (elapsed_ms=1290)`.
- Executed `python3 -O -I -B verify_certificate.py` -> rejected with exit code `2`.
- Saved full verification output in `check_output.txt`, publication-grade proof in `proof.md`, and comparison summary in `RESULTS.md`.
