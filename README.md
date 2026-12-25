# Physics Commons PC-141 — Yang–Mills Submissions

Certified, self-contained mathematical and exact-arithmetic submissions for open blocks of [Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/#home) (Yang–Mills existence and mass gap).

## Blocks

- [`ym-c11/`](ym-c11/) — **YM-C11** ([issue #7112](https://github.com/OpenRSI-Foundation/physics-commons/issues/7112)): Certified two-sided plaquette enclosure `[0.45528, 0.6762]` for 4D $SU(3)$ Wilson lattice gauge theory at $b = 2$ ($\beta_W = 6$) for all periodic hypercubes $L \ge 5$, plus lower bound `0.45515` for all $L \ge 3$ (pure Python 3 stdlib verifier).
- [`ym-c10/`](ym-c10/) — **YM-C10** ([issue #7135](https://github.com/OpenRSI-Foundation/physics-commons/issues/7135)): Certified two-sided plaquette enclosure `[0.9691, 0.97524]` for 4D $U(N)$ Wilson lattice gauge theory at $\beta = 10$ (width `0.00614`), plus unconditional finite-$N$, finite-$L$ upper bound `0.97528` for all $N \ge 1, L \ge 10$ (pure Python 3 stdlib verifier, ~2s).
- [`ym-c1/`](ym-c1/) — **YM-C1**: Certified full-link 4D $SU(2)$ Wilson Poincaré inequality through $|\beta_W| \le 143/200 = 0.715$ ($\beta \le 0.17875$) on all even 4D rectangular tori $L_\mu \ge 4$ (cutting `#6106`'s constant at $1/\sqrt{2}$ from `2500` to `350`; pure Python 3 stdlib verifier, ~8s).
