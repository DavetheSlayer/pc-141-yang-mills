# Sharp Stress-Trace Spectral-Threshold Criteria, Optimal Pointwise Tail Bounds, and Time-Translation-Invariant Invisible-Shell Certificates in 4D

**PC-141 · Block YM-E2 (4D $SU(2)$ positive spectral threshold for the stress trace) · Partial result**

---

## 1. Setting, Conventions, and Honest Scope

We work in the exact single-phase continuum setting of PC-141 block **YM-E2** and accepted submission **#6421** (D. Titov, *One signed trace test, a sharp integrated decay bound and a local formula for the threshold*):

- **Space-time and metric:** Four-dimensional Minkowski space with $\eta = \operatorname{diag}(1, -1, -1, -1)$ and Euclidean temporal separation $a > 0$ at zero spatial displacement (positive-energy contraction $e^{-aH}$).
- **Hypotheses (H1)–(H4):**
  - **(H1) Single positive-metric phase:** A positive-metric Wightman / Osterwalder–Schrader (OS) vacuum sector $(\mathcal{H}, \Omega, U(a,\Lambda))$ with forward spectral condition $\operatorname{spec}(H, \mathbf{P}) \subset \overline{V}_+$ and unique translation-invariant vacuum line $\ker H = \mathbb{C}\Omega$.
  - **(H2) Conserved stress tensor:** A Hermitian, symmetric, Lorentz-covariant, conserved stress-energy tensor $T_{\mu\nu}$ ($\partial^\mu T_{\mu\nu} = 0$) and its centered metric trace $\Theta := \eta^{\mu\nu} T_{\mu\nu} - \langle \Omega, \eta^{\mu\nu} T_{\mu\nu} \Omega \rangle$.
  - **(H3) Nontrivial scalar spectral measure:** The Källén–Lehmann squared-mass measure $\rho(ds)$ of the centered two-point function of $\Theta$ is a nonzero positive tempered Borel measure on $[0, \infty)$. By (H1)–(H2), $\rho(\{0\}) = 0$ (centering and vacuum uniqueness exclude $p=0$; transversality and little-group invariance on the punctured light cone exclude the massless orbit, as in Hollenbeck #693, Rubtsov #5218, and #6421 Part I §3).
  - **(H4) Separated point correlators:** For Euclidean temporal separation $a > 0$ at zero spatial separation, define the connected kernels
    $$G(a) := \langle \Theta, \Theta \rangle_a, \qquad B(a) := -\langle T_{00}, \Theta \rangle_a, \qquad P(a) := \langle T_{00}, T_{00} \rangle_a.$$
    Let $M := \inf\{\sqrt{s} : s \in \operatorname{supp}\rho\} \in [0, \infty)$ denote the lower mass edge (spectral threshold) in the stress-trace channel.

- **Exact Källén–Lehmann representation (as in #6421 Part II, Eq. (5)):**
  Writing $d\alpha(s) := d\rho(s)/(9s^2)$ on $s > 0$ and
  $$F_j(a, m) := \int_m^\infty (E^2 - m^2)^{j+1/2} e^{-aE}\,dE = (2j+1)!!\left(\frac{m}{a}\right)^{j+1} K_{j+1}(am) \qquad (j = 0, 1, 2),$$
  where $K_\nu(x) = \int_0^\infty e^{-x\cosh v} \cosh(\nu v)\,dv$ is the modified Bessel function of the second kind, we have
  $$G(a) = \frac{2\pi}{a}\int_{s>0} \sqrt{s}\, K_1(a\sqrt{s})\,d\rho(s), \qquad B(a) = \frac{2\pi}{a^2}\int_{s>0} K_2(a\sqrt{s})\,d\rho(s), \qquad P_{\mathrm{sc}}(a) = \frac{10\pi}{3a^3}\int_{s>0} \frac{K_3(a\sqrt{s})}{\sqrt{s}}\,d\rho(s),$$
  where $P(a) = P_{\mathrm{sc}}(a) + P_{\mathrm{rem}}(a)$ with $P_{\mathrm{rem}}(a) = P_{\mathrm{sp2}}(a) + P_{\mathrm{null}}(a) \ge 0$. In particular $G(a) > 0$, $B(a) > 0$, $P(a) \ge P_{\mathrm{sc}}(a) > 0$ for all $a > 0$, and $G(a)$ is completely monotone: $G(a) = \int_0^\infty e^{-aE}\,d\mu_G(E)$ with $d\mu_G(E) = 2\pi\left(\int_{0 < s \le E^2} \sqrt{E^2 - s}\,d\rho(s)\right)dE$.

- **Honest scope:** Every theorem below holds conditionally under (H1)–(H4). **We do not prove that (H1)–(H4) hold for continuum 4D $SU(2)$ Yang–Mills theory, nor do we prove unconditionally that $M > 0$ in the physical $SU(2)$ phase.** The YM-E2 positivity question and the Clay Millennium Yang–Mills mass-gap problem remain open. What we establish is a suite of four strictly sharper, self-contained quantitative theorems that improve every major quantitative inequality and threshold test in #6421.

---

## 2. Elementary Global Bessel Lemmas (Self-Contained)

We first record three elementary properties of $K_\nu(x)$ ($x > 0$) proved directly from its integral representation, requiring no external special-function tables.

**Lemma 2.1 (Recurrence, ordering, and Turán–Bessel inequality).** For all $x > 0$:
1. $0 < K_0(x) < K_1(x) < K_2(x) < K_3(x)$.
2. $K_2(x) = K_0(x) + \frac{2}{x} K_1(x)$, $K_3(x) = K_1(x) + \frac{4}{x} K_2(x)$, $(x K_1(x))' = -x K_0(x)$, and $(x^2 K_2(x))' = -x^2 K_1(x)$.
3. $K_2(x)^2 < K_1(x) K_3(x)$, with $\lim_{x\to 0^+}\frac{K_2(x)^2}{K_1(x)K_3(x)} = \frac{1}{2}$ and $\lim_{x\to\infty}\frac{K_2(x)^2}{K_1(x)K_3(x)} = 1$.

*Proof.* (1) For $v > 0$, $1 < \cosh v < \cosh(2v) < \cosh(3v)$, so integrating against $e^{-x\cosh v}\,dv$ gives strict ordering. (2) Standard integration by parts on $K_\nu(x) = \int_0^\infty e^{-x\cosh v}\cosh(\nu v)\,dv$ (as in #6421 `audit.md`). (3) For every $v > 0$,
$$\cosh(v)\cosh(3v) - \cosh(2v)^2 = \frac{\cosh(4v) + \cosh(2v)}{2} - \frac{\cosh(4v) + 1}{2} = \frac{\cosh(2v) - 1}{2} > 0.$$
By Cauchy–Schwarz on $K_2(x) = \int_0^\infty e^{-x\cosh v}\cosh(2v)\,dv$ with $\cosh(2v) < \sqrt{\cosh(v)\cosh(3v)}$,
$$K_2(x)^2 < \left(\int_0^\infty e^{-x\cosh v}\sqrt{\cosh(v)\cosh(3v)}\,dv\right)^2 \le K_1(x) K_3(x).$$
The limits follow from $K_\nu(x) \sim (\nu-1)!\,2^{\nu-1} x^{-\nu}$ ($x \to 0^+$, $\nu \ge 1$) and $K_\nu(x) \sim \sqrt{\pi/(2x)}\,e^{-x}$ ($x \to \infty$). $\square$

**Lemma 2.2 (Strict monotonicity and elementary lower bound for $\Phi_1(x) := x K_1(x)/K_2(x)$).** For all $x > 0$:
$$\Phi_1'(x) = \frac{x\big(K_1(x)^2 - K_0(x)^2\big) + \frac{4}{x} K_1(x)^2}{K_2(x)^2} > 0, \qquad \frac{x^2}{x + 2} < \Phi_1(x) < x.$$

*Proof.* Using $(x K_1)' = -x K_0$ and $K_2' = -K_1 - \frac{2}{x} K_2$,
$$K_2^2\,\Phi_1'(x) = -x K_0 K_2 - x K_1\!\left(-K_1 - \frac{2}{x} K_2\right) = x(K_1^2 - K_0 K_2) + 2 K_1 K_2.$$
Substituting $K_2 = K_0 + \frac{2}{x} K_1$ cancels the cross terms $\pm 2 K_0 K_1$:
$$K_2^2\,\Phi_1'(x) = x(K_1^2 - K_0^2) - 2 K_0 K_1 + 2 K_1 K_0 + \frac{4}{x} K_1^2 = x(K_1^2 - K_0^2) + \frac{4}{x} K_1^2 > 0$$
by Lemma 2.1(1). For the two-sided bound, $K_1 < K_2$ gives $\Phi_1(x) < x$, while $K_2 = K_0 + \frac{2}{x} K_1 < (1 + \frac{2}{x}) K_1$ gives $\Phi_1(x) > \frac{x}{1 + 2/x} = \frac{x^2}{x + 2}$. $\square$

**Lemma 2.3 (Two-line global elementary enclosures for $K_1$ and $K_3$).** For all $y > 0$ and $x > 0$:
$$K_1(y) < \sqrt{\frac{\pi}{2y}}\,e^{-y}\!\left(1 + \frac{3}{8y}\right), \qquad K_3(x) > e^{-x}\!\left[\sqrt{\frac{\pi}{2x}}\!\left(1 + \frac{35}{8x}\right) + \frac{8}{x^3}\right].$$

*Proof.* Substituting $\cosh v = 1 + u$ ($u \ge 0$, $dv = \frac{du}{\sqrt{u(2+u)}}$) in $K_1(y) = \int_0^\infty e^{-y\cosh v}\cosh v\,dv$ yields
$$K_1(y) = e^{-y}\int_0^\infty e^{-yu} u^{-1/2}\frac{1 + u}{\sqrt{2 + u}}\,du.$$
For every $u > 0$,
$$(2 + u)\!\left(1 + \frac{3}{4} u\right)^2 - 2(1 + u)^2 = \frac{5}{8} u^2 + \frac{9}{16} u^3 > 0 \implies \frac{1 + u}{\sqrt{2 + u}} < \frac{1}{\sqrt{2}}\!\left(1 + \frac{3}{4} u\right).$$
Integrating against $u^{-1/2} e^{-yu}\,du$ using $\Gamma(1/2) = \sqrt{\pi}$ and $\Gamma(3/2) = \frac{1}{2}\sqrt{\pi}$ gives the $K_1$ upper bound.

For $K_3$, substituting $E = m(1 + u)$ ($u \ge 0$) in $F_2(a, m) = 15(m/a)^3 K_3(am) = \int_m^\infty (E^2 - m^2)^{5/2} e^{-aE}\,dE$ with $x = am$ gives
$$15 x^{-3} K_3(x) = e^{-x}\int_0^\infty e^{-xu} u^{5/2} (2 + u)^{5/2}\,du.$$
Define $h(u) := (2 + u)^{5/2} - u^{5/2} - 4\sqrt{2} - 5\sqrt{2}\,u$ for $u \ge 0$. Then $h(0) = 0$, $h'(u) = \frac{5}{2}\big[(2+u)^{3/2} - u^{3/2} - 2\sqrt{2}\big]$ has $h'(0) = 0$, and $h''(u) = \frac{15}{4}\big(\sqrt{2+u} - \sqrt{u}\big) > 0$ for all $u \ge 0$. Hence $(2 + u)^{5/2} > 4\sqrt{2} + 5\sqrt{2}\,u + u^{5/2}$ for all $u > 0$. Integrating against $u^{5/2} e^{-xu}\,du$ using $\Gamma(7/2) = \frac{15}{8}\sqrt{\pi}$, $\Gamma(9/2) = \frac{105}{16}\sqrt{\pi}$, and $\Gamma(6) = 120$, and multiplying by $x^3/15$, gives the $K_3$ lower bound. $\square$

---

## 3. Theorem 1: Sharp $3/5$ Correlation Inequality, Finite-Separation Upper Certificate on $M$, and Diagonal-Only Threshold Criterion

**Theorem 1.** Under (H1)–(H4), for every Euclidean separation $a > 0$:

1. **(Sharp $3/5$ stress-trace correlation inequality.)**
   $$B(a)^2 < \frac{3}{5}\,G(a)\,P_{\mathrm{sc}}(a) \le \frac{3}{5}\,G(a)\,P(a).$$
   The constant $3/5$ is strictly sharp in the general conserved-stress class: on a single scalar mass shell $m > 0$, $B_m(a)^2/(G_m(a)P_{\mathrm{sc},m}(a)) = \frac{3}{5}\frac{K_2(am)^2}{K_1(am)K_3(am)} \in (\frac{3}{10}, \frac{3}{5})$ increases to $\frac{3}{5}$ as $am \to \infty$.

2. **(Finite-separation upper certificate on the spectral threshold $M$.)** Writing $R(a) := G(a)/B(a) > 0$,
   $$\frac{G(a)}{a B(a)} \ge M\,\frac{K_1(aM)}{K_2(aM)} > \frac{M^2}{M + 2/a},$$
   and consequently, at every finite separation $a > 0$,
   $$M < \frac{R(a)}{2a} + \sqrt{\left(\frac{R(a)}{2a}\right)^2 + \frac{2 R(a)}{a^2}} < \frac{G(a)}{a B(a)} + \frac{2}{a}.$$

3. **(Diagonal-only local spectral-threshold criterion.)**
   $$M = \lim_{a\to\infty}\frac{G(a)}{a B(a)} = \lim_{a\to\infty}\frac{5 B(a)}{3 a P_{\mathrm{sc}}(a)} \ge \limsup_{a\to\infty}\frac{1}{a}\sqrt{\frac{5 G(a)}{3 P(a)}} \ge \limsup_{a\to\infty}\frac{5 B(a)}{3 a P(a)}.$$
   In particular, if $G(a_j) \ge \frac{3}{5} c^2 a_j^2 P(a_j)$ along any unbounded sequence $a_j \to \infty$ for some $c > 0$, then $M \ge c > 0$ — certifying a positive trace threshold from the two **diagonal** positive correlators $(G, P)$ alone, without measuring the mixed correlator $B$. Moreover, whenever the non-scalar energy density satisfies $P(a) - P_{\mathrm{sc}}(a) = o(P_{\mathrm{sc}}(a))$ as $a \to \infty$, equality holds: $\lim_{a\to\infty}\frac{1}{a}\sqrt{\frac{5 G(a)}{3 P(a)}} = M$.

4. **(Exact differential identities.)** For all $a > 0$,
   $$-\frac{d}{da}\log\big(a^4 B(a)\big) = \frac{G(a)}{a B(a)}, \qquad -\frac{d}{da}\log\big(a^6 P_{\mathrm{sc}}(a)\big) = \frac{5 B(a)}{3 a P_{\mathrm{sc}}(a)}.$$

*Proof.*
(1) By Lemma 2.1(3), $K_2(a\sqrt{s}) < \sqrt{K_1(a\sqrt{s}) K_3(a\sqrt{s})}$ for every $s > 0$. Applying Cauchy–Schwarz in $L^2(d\rho)$:
$$B(a) = \frac{2\pi}{a^2}\int_{s>0} K_2(a\sqrt{s})\,d\rho(s) < \frac{2\pi}{a^2}\int_{s>0} \big(s^{1/4}\sqrt{K_1(a\sqrt{s})}\big)\!\left(s^{-1/4}\sqrt{K_3(a\sqrt{s})}\right)d\rho(s)$$
$$\le \sqrt{\frac{2\pi}{a}\int_{s>0}\sqrt{s}\,K_1(a\sqrt{s})\,d\rho(s)}\cdot\sqrt{\frac{2\pi}{a^3}\int_{s>0}\frac{K_3(a\sqrt{s})}{\sqrt{s}}\,d\rho(s)} = \sqrt{G(a) \cdot \frac{3}{5} P_{\mathrm{sc}}(a)}.$$
Squaring and using $P_{\mathrm{sc}}(a) \le P(a)$ gives (1). Sharpness follows from Lemma 2.1(3) on a single massive scalar shell (or the conformally improved free scalar of #6421 Part I §5 as $|c| \to \infty$).

(2) If $M = 0$, the inequality is trivial ($G(a)/(a B(a)) > 0$). For $M > 0$, $\operatorname{supp}\rho \subset [M^2, \infty)$. By Lemma 2.2, $\Phi_1(x) = x K_1(x)/K_2(x)$ is strictly increasing on $(0,\infty)$, so for every $s \ge M^2$,
$$a\sqrt{s}\,K_1(a\sqrt{s}) = \Phi_1(a\sqrt{s})\,K_2(a\sqrt{s}) \ge \Phi_1(aM)\,K_2(a\sqrt{s}).$$
Integrating against $\frac{2\pi}{a^2}\,d\rho(s)$ yields $G(a) \ge \Phi_1(aM)\,B(a)$, i.e., $R(a) = G(a)/B(a) \ge \Phi_1(aM) > \frac{(aM)^2}{aM + 2}$ by Lemma 2.2. Rearranging $(aM)^2 - R(a)(aM) - 2 R(a) < 0$ gives the positive-root upper bound
$$aM < \frac{R(a)}{2} + \sqrt{\frac{R(a)^2}{4} + 2 R(a)} < R(a) + 2,$$
where the second strict inequality is equivalent to $\sqrt{\frac{R^2}{4} + 2R} < \frac{R}{2} + 2 \iff 0 < 4$.

(3) The identity $M = \lim_{a\to\infty}\frac{G(a)}{a B(a)}$ is #6421 Eq. (8). By the exact same exponential-tilting argument applied to $a^6 P_{\mathrm{sc}}(a) = \frac{5}{3}\int_a^\infty u^5 B(u)\,du$ (from #6421 Eq. (4) and $F_1, F_2$),
$$\frac{3 a P_{\mathrm{sc}}(a)}{5 B(a)} = \int_0^\infty \left(1 + \frac{u}{a}\right)^5 \frac{B(a+u)}{B(a)}\,du \xrightarrow{a\to\infty} \frac{1}{M}$$
(with $1/0 := +\infty$), since $B(a) = \int_0^\infty e^{-aE}\,d\mu_B(E)$ is a Laplace transform whose energy measure $d\mu_B(E) = 2\pi\left(\int_{0 < s \le E^2} \frac{(E^2 - s)^{3/2}}{3s}\,d\rho(s)\right)dE$ has the exact same lower edge $M$. Thus $\lim_{a\to\infty}\frac{5 B(a)}{3 a P_{\mathrm{sc}}(a)} = M$. Combining part (1) ($B(a) < \sqrt{\frac{3}{5} G(a) P(a)}$) with $P_{\mathrm{sc}}(a) \le P(a)$ gives
$$\frac{5 B(a)}{3 a P(a)} < \frac{1}{a}\sqrt{\frac{5 G(a)}{3 P(a)}} < \frac{G(a)}{a B(a)}$$
for every $a > 0$, and taking $\limsup_{a\to\infty}$ yields the full chain. When $P(a) - P_{\mathrm{sc}}(a) = o(P_{\mathrm{sc}}(a))$, $P(a)/P_{\mathrm{sc}}(a) \to 1$, so $\frac{5 B(a)}{3 a P(a)} \to M$ squeezes $\frac{1}{a}\sqrt{\frac{5 G(a)}{3 P(a)}} \to M$.

(4) Directly from $\frac{d}{da}(a^{2j+4} F_{j+1}(a,m)) = -(2j+3) m^2 a^{2j+3} F_j(a,m)$ (#6421 Part II §2) integrated against $2\pi\,d\alpha(s)$ for $j = 0, 1$. $\square$

---

## 4. Theorem 2: Optimal Pointwise & Smeared Large-Time Tail Bounds (3.70x–7.35x Sharper than #6421 Eq. (6)–(7))

In #6421 Eq. (6), monotonicity of $G$ on $[a, u]$ gave $G(u) \le \frac{72\,a^6 P(a)}{5(u^2 - a^2)^2(2u^2 + a^2)}$ ($\sim \frac{36}{5}\frac{a^6 P(a)}{u^6} = 7.2\frac{a^6 P(a)}{u^6}$ as $u/a \to \infty$). Exploiting the exact Laplace-transform and mass-shell structure yields strictly sharper bounds at **every** $u > a > 0$.

Define the two exact antiderivative polynomials for $x > 0$:
$$Q_3(x) := 6 + 6x + 3x^2 + x^3, \qquad Q_4(x) := 120 + 120x + 54x^2 + 14x^3 + 2x^4.$$

**Theorem 2.** Under (H1)–(H4), for all $u > a > 0$ with $\lambda := u/a > 1$ and $s := \lambda - 1 = (u - a)/a > 0$:

1. **(Exact energy-space Laplace-kernel bound and closed-form elementary bound.)**
   $$G(u) \le C_{\mathrm{Lap}}(\lambda)\,P_{\mathrm{sc}}(a) \le C_{\mathrm{CF}}(\lambda)\,P(a),$$
   where
   $$C_{\mathrm{Lap}}(\lambda) := \frac{6}{5}\sup_{x > 0}\frac{x^6 e^{-sx}}{Q_4(x)},$$
   and the **explicit closed-form** upper bound is
   $$C_{\mathrm{CF}}(\lambda) := \frac{6/5}{120\!\left(\frac{es}{6}\right)^6 + 120\!\left(\frac{es}{5}\right)^5 + 54\!\left(\frac{es}{4}\right)^4 + 14\!\left(\frac{es}{3}\right)^3 + 2\!\left(\frac{es}{2}\right)^2}.$$
   For **every** $\lambda > 1$, $C_{\mathrm{CF}}(\lambda)$ strictly improves on #6421 Eq. (6), with improvement factor rising monotonically from $\frac{e^2}{2} \approx 3.695\times$ (as $\lambda \to 1^+$) to $\frac{5 e^6}{324} \approx 6.226\times$ (as $\lambda \to \infty$, where $\lambda^6 C_{\mathrm{CF}}(\lambda) \to \frac{6^6}{100 e^6} \approx 1.15649$ vs. #6421's $7.2$).

2. **(Unimprovable exact mass-shell bound and certified asymptotic constant $< 1$.)**
   $$G(u) \le C_{\mathrm{MS}}(\lambda)\,P_{\mathrm{sc}}(a) \le C_{\mathrm{MS}}^{\mathrm{elem}}(\lambda)\,P(a),$$
   where
   $$C_{\mathrm{MS}}(\lambda) := \frac{3}{5\lambda}\sup_{x > 0}\frac{x^2 K_1(\lambda x)}{K_3(x)} \le C_{\mathrm{MS}}^{\mathrm{elem}}(\lambda) := \frac{3}{5\lambda}\sup_{x > 0}\frac{x^2 \sqrt{\frac{\pi}{2\lambda x}}\,e^{-(\lambda - 1)x}\!\left(1 + \frac{3}{8\lambda x}\right)}{\sqrt{\frac{\pi}{2x}}\!\left(1 + \frac{35}{8x}\right) + \frac{8}{x^3}}.$$
   The constant $C_{\mathrm{MS}}(\lambda)$ is **unimprovable** in the general conserved-stress class (saturated by single massive scalar shells). Its exact asymptotic coefficient is
   $$\lim_{\lambda\to\infty}\lambda^6 C_{\mathrm{MS}}(\lambda) = \frac{3}{40}\max_{y > 0}\big(y^5 K_1(y)\big) < \frac{3}{40}\sqrt{\frac{\pi}{2}}\,e^{-y_*}\!\left(y_*^{9/2} + \frac{3}{8} y_*^{7/2}\right) < \frac{985}{1000} < 1,$$
   where $y_* = \frac{33 + \sqrt{1425}}{16} \approx 4.4218$ (exact value $\approx 0.980105$, a **$7.346\times$** improvement over #6421's $36/5 = 7.2$, with elementary rational certification $> 7.309\times$).

3. **(New $B(a)$-based $O(u^{-4})$ pointwise bound.)** Using only the mixed correlator $B(a)$,
   $$G(u) \le \left(\sup_{x>0}\frac{x^4 e^{-sx}}{Q_3(x)}\right) B(a) \le \frac{1}{6\!\left(\frac{es}{4}\right)^4 + 6\!\left(\frac{es}{3}\right)^3 + 3\!\left(\frac{es}{2}\right)^2 + es}\,B(a),$$
   with asymptotic coefficient $\frac{4^4}{6 e^4} = \frac{128}{3 e^4} \approx 0.7815$.

4. **(Sharpened normalized smeared bound, improving #6421 Eq. (7).)** For any nonzero nonnegative $f \in C_c^\infty((0,\infty)\times\mathbb{R}^3)$ with $\tau \ge \tau_* > 0$ on $\operatorname{supp} f$ and $R := \max_{\operatorname{supp} f \times \operatorname{supp} f} \|(\tau+\tau', x-x')\|_2$, setting $u = t + 2\tau_* > a > 0$:
   $$0 \le \frac{G_f(t)}{G_f(0)} \le \min\!\left\{1,\; \frac{C_{\mathrm{MS}}(u/a)\,P(a)}{G(R)}\right\} \le \min\!\left\{1,\; \frac{C_{\mathrm{CF}}(u/a)\,P(a)}{G(R)}\right\}, \qquad \frac{G_f(t)}{G_f(0)} = o(t^{-6}).$$

*Proof.*
(1) By integration by parts on $e^{-tE}$ for any $E > 0$ and $a > 0$, writing $x = aE$:
$$\int_a^\infty t^3 e^{-tE}\,dt = e^{-aE}\sum_{k=0}^3 \frac{3!}{(3-k)!}\frac{a^{3-k}}{E^{k+1}} = \frac{a^4 e^{-x} Q_3(x)}{x^4},$$
$$\int_a^\infty t^5 e^{-tE}\,dt = e^{-aE}\sum_{k=0}^5 \frac{5!}{(5-k)!}\frac{a^{5-k}}{E^{k+1}} = \frac{a^6 e^{-x}}{x^6}(120 + 120x + 60x^2 + 20x^3 + 5x^4 + x^5).$$
Subtracting $a^2\int_a^\infty t^3 e^{-tE}\,dt$ cancels the $x^5$ term and yields
$$\int_a^\infty t^3(t^2 - a^2) e^{-tE}\,dt = \frac{a^6 e^{-x}}{x^6}(120 + 120x + 54x^2 + 14x^3 + 2x^4) = \frac{a^6 e^{-x} Q_4(x)}{x^6}.$$
Substituting $G(t) = \int_0^\infty e^{-tE}\,d\mu_G(E)$ into #6421 Eq. (4) ($\int_a^\infty t^3(t^2-a^2)G(t)\,dt = \frac{6}{5} a^6 P_{\mathrm{sc}}(a)$) via Tonelli's theorem gives
$$\frac{6}{5} P_{\mathrm{sc}}(a) = \int_0^\infty \frac{e^{-aE} Q_4(aE)}{(aE)^6}\,d\mu_G(E).$$
Since $e^{-uE} = e^{-(\lambda-1)aE} e^{-aE}$, comparing integrands pointwise at every $E > 0$ yields $G(u) \le C_{\mathrm{Lap}}(\lambda) P_{\mathrm{sc}}(a)$.

For the closed-form bound $C_{\mathrm{CF}}(\lambda)$, note that for every integer $k \ge 1$ and $s > 0$, the function $x \mapsto x^{-k} e^{sx}$ achieves its unique global minimum on $(0,\infty)$ at $x = k/s$, with minimum value $(es/k)^k$. Therefore, for every $x > 0$,
$$\frac{Q_4(x) e^{sx}}{x^6} = \frac{120 e^{sx}}{x^6} + \frac{120 e^{sx}}{x^5} + \frac{54 e^{sx}}{x^4} + \frac{14 e^{sx}}{x^3} + \frac{2 e^{sx}}{x^2} \ge 120\!\left(\frac{es}{6}\right)^6 + 120\!\left(\frac{es}{5}\right)^5 + 54\!\left(\frac{es}{4}\right)^4 + 14\!\left(\frac{es}{3}\right)^3 + 2\!\left(\frac{es}{2}\right)^2.$$
Taking reciprocals and multiplying by $6/5$ gives $C_{\mathrm{Lap}}(\lambda) \le C_{\mathrm{CF}}(\lambda)$.

(2) Since $G(u) = \frac{2\pi}{u}\int_{s>0} \sqrt{s} K_1(u\sqrt{s})\,d\rho(s)$ and $P_{\mathrm{sc}}(a) = \frac{10\pi}{3a^3}\int_{s>0} s^{-1/2} K_3(a\sqrt{s})\,d\rho(s)$ are linear functionals of the same positive measure $d\rho$, setting $x = a\sqrt{s}$ gives
$$\frac{G(u)}{P_{\mathrm{sc}}(a)} \le \sup_{x > 0}\frac{\frac{2\pi}{u}(x/a) K_1(\lambda x)}{\frac{10\pi}{3a^3}(a/x) K_3(x)} = \frac{3}{5\lambda}\sup_{x > 0}\frac{x^2 K_1(\lambda x)}{K_3(x)} = C_{\mathrm{MS}}(\lambda),$$
saturated by $d\rho = \delta_{s_0}$. Substituting Lemma 2.3 into numerator and denominator gives $C_{\mathrm{MS}}(\lambda) \le C_{\mathrm{MS}}^{\mathrm{elem}}(\lambda)$. For the asymptotic limit, set $y = \lambda x$: for fixed $y > 0$, $(y/\lambda)^3 K_3(y/\lambda) \to 8$ as $\lambda \to \infty$, while by Lemma 2.3, $(y/\lambda)^3 K_3(y/\lambda) > 8 e^{-y/\lambda}$ uniformly, giving uniform domination on $(0, \infty)$ and
$$\lim_{\lambda\to\infty}\lambda^6 C_{\mathrm{MS}}(\lambda) = \frac{3}{40}\max_{y > 0}\big(y^5 K_1(y)\big).$$
By Lemma 2.3, $\frac{3}{40} y^5 K_1(y) < \frac{3}{40}\sqrt{\frac{\pi}{2}}\,e^{-y}(y^{9/2} + \frac{3}{8} y^{7/2})$. Differentiating $g(y) := e^{-y}(y^{9/2} + \frac{3}{8} y^{7/2})$ gives
$$g'(y) = e^{-y} y^{5/2}\!\left(-y^2 + \frac{33}{8} y + \frac{21}{16}\right),$$
whose unique positive root is $y_* = \frac{33 + \sqrt{1425}}{16}$. Exact rational arithmetic (certified in `verify_certificate.py`) verifies $\frac{3}{40}\sqrt{\frac{\pi}{2}}\,g(y_*) < \frac{985}{1000}$.

(3) Identical to (1), substituting $G(t) = \int_0^\infty e^{-tE}\,d\mu_G(E)$ into $\int_a^\infty t^3 G(t)\,dt = a^4 B(a)$ (#6421 Eq. (4)) and bounding $Q_3(x) e^{sx}/x^4$ from below term-by-term.

(4) Follows immediately from #6421 Part II §3 ($G_f(0) \ge \|f\|_1^2 G(R)$ and $G_f(t) \le \|f\|_1^2 G(t + 2\tau_*)$) combined with (1)–(2). $\square$

---

## 5. Theorem 3: Time-Translation-Invariant Centroid & Blaschke Certificates for Invisible Shells

In #6421 Part I §4, the test-only lower certificate for hidden squared masses $s \in B_f = \{s \ge 0 : A_f(\omega_s(k), k) = 0\ \forall k \in \mathbb{R}^3\}$ (where $A_f(z, k) = \int f(\tau, x) e^{-z\tau + ik\cdot x}\,d\tau\,d^3x$) is $s \ge (|k_0| + |A_f(|k_0|, k_0)|/L)^2 - |k_0|^2$ with $L = \int \tau |f|$. This certificate is **not time-translation invariant**: shifting $f(\tau, x) \mapsto f(\tau - T, x)$ leaves $B_f$ unchanged while shrinking #6421's bound to $0$ as $O(1/T)$ (and by $e^{-|k_0|T}$ when $k_0 \ne 0$).

**Theorem 3.** Let $f \in C_c^\infty((0,\infty)\times\mathbb{R}^3)$ be real and nonzero with time support in $[\tau_*, \tau^*]$ ($0 < \tau_* \le \tau^*$, width $\Delta\tau := \tau^* - \tau_*$).

1. **(Time-translation-invariant centroid certificate.)** Fix $k_0 \in \mathbb{R}^3$ and $\theta \in \mathbb{R}$, and define the real projection
   $$g(\tau) := \operatorname{Re}\!\left(e^{-i\theta}\int_{\mathbb{R}^3} f(\tau, x) e^{i k_0\cdot x}\,d^3x\right) = g_+(\tau) - g_-(\tau), \qquad g_\pm(\tau) := \max(\pm g(\tau), 0).$$
   Set $J_\pm := \int_{\tau_*}^{\tau^*} g_\pm(\tau) e^{-|k_0|\tau}\,d\tau$, and assume $J_+ > J_- \ge 0$ (which holds for suitable $\theta$ whenever $A_f(|k_0|, k_0) \ne 0$). Define the tilted positive centroid and negative support onset
   $$\bar\tau_+ := \frac{1}{J_+}\int_{\tau_*}^{\tau^*} \tau\,g_+(\tau) e^{-|k_0|\tau}\,d\tau, \qquad \tau_-^* := \inf\operatorname{supp} g_- \quad (+\infty\ \text{if } J_- = 0).$$
   - If $J_- = 0$ or $\bar\tau_+ \le \tau_-^*$, then $B_f = \emptyset$ (no invisible shells at any $s \ge 0$).
   - If $J_- > 0$ and $\bar\tau_+ > \tau_-^*$, then every $s \in B_f$ satisfies
     $$s \ge \left(|k_0| + \frac{1}{\bar\tau_+ - \tau_-^*}\log\frac{J_+}{J_-}\right)^2 - |k_0|^2 \ge \left(|k_0| + \frac{1}{\Delta\tau}\log\frac{J_+}{J_-}\right)^2 - |k_0|^2.$$
   Both lower bounds are **strictly invariant under time translations** $f(\tau, x) \mapsto f(\tau - T, x)$, and strictly dominate #6421's Lipschitz certificate by at least $2(\tau_*/\Delta\tau) e^{|k_0|\tau_*}$ in $z - |k_0|$ (and diverge to $+\infty$ as $J_- \to 0^+$ or $\bar\tau_+ \to (\tau_-^*)^+$).

2. **(Quantitative Blaschke reciprocal-mass certificate, sharpening #6421 Part I §6.)** Let $D := \{\sqrt{s} : s \in B_f\}$. For any $k_0 \in \mathbb{R}^3$ and any $b > 0$ with $A_f(b, k_0) \ne 0$, setting $M_0(k_0) := \sup_{\operatorname{Re} z \ge 0} |e^{z\tau_*} A_f(z, k_0)| \le \|f\|_1$:
   $$\sum_{m \in D}\log\left|\frac{\sqrt{|k_0|^2 + m^2} + b}{\sqrt{|k_0|^2 + m^2} - b}\right| \le \log\frac{M_0(k_0)}{e^{b\tau_*}|A_f(b, k_0)|} \le \log\frac{\|f\|_1}{e^{b\tau_*}|A_f(b, k_0)|},$$
   which is strictly time-translation invariant. Moreover, whenever $k_0 \ne 0$ and $0 < b \le |k_0|$ (so $\sqrt{|k_0|^2 + m^2} \ge b$ for all $m \in D$),
   $$\sum_{m \in D}\frac{2b}{\sqrt{|k_0|^2 + m^2}} \le \log\frac{\|f\|_1}{e^{b\tau_*}|A_f(b, k_0)|}, \qquad \#\big(D \cap [0, d]\big) \le \frac{\sqrt{|k_0|^2 + d^2}}{2b}\log\frac{\|f\|_1}{e^{b\tau_*}|A_f(b, k_0)|}.$$

*Proof.*
(1) Set $\delta z := z - |k_0| \ge 0$ for $z = \omega_s(k_0) = \sqrt{|k_0|^2 + s} \ge |k_0|$. Then
$$\operatorname{Re}\big(e^{-i\theta} A_f(z, k_0)\big) = \int_{\tau_*}^{\tau^*} g_+(\tau) e^{-|k_0|\tau} e^{-\delta z\,\tau}\,d\tau - \int_{\tau_*}^{\tau^*} g_-(\tau) e^{-|k_0|\tau} e^{-\delta z\,\tau}\,d\tau.$$
Because $\tau \mapsto e^{-\delta z\,\tau}$ is convex and nonincreasing on $[\tau_*, \tau^*]$:
- By Jensen's inequality on the probability measure $J_+^{-1} g_+(\tau) e^{-|k_0|\tau}\,d\tau$, the first integral is $\ge J_+ e^{-\delta z\,\bar\tau_+}$.
- On $\operatorname{supp} g_-$, $\tau \ge \tau_-^*$, so the second integral is $\le J_- e^{-\delta z\,\tau_-^*}$ (and $0$ if $J_- = 0$).

Hence $\operatorname{Re}(e^{-i\theta} A_f(z, k_0)) \ge J_+ e^{-\delta z\,\bar\tau_+} - J_- e^{-\delta z\,\tau_-^*}$. If $J_- = 0$ or $\bar\tau_+ \le \tau_-^*$, this is strictly positive for all $\delta z \ge 0$, so $A_f(\omega_s(k_0), k_0) \ne 0$ for all $s \ge 0$. If $J_- > 0$ and $\bar\tau_+ > \tau_-^*$, it is strictly positive whenever $\delta z < \frac{1}{\bar\tau_+ - \tau_-^*}\log\frac{J_+}{J_-}$. Choosing $\theta = \arg A_f(|k_0|, k_0)$ gives $J_+ - J_- = |A_f(|k_0|, k_0)|$; since $\log\frac{J_+}{J_-} = 2\operatorname{artanh}\frac{J_+ - J_-}{J_+ + J_-} > 2\frac{J_+ - J_-}{J_+ + J_-}$, $\bar\tau_+ - \tau_-^* \le \Delta\tau$, and $L = \int \tau |f| \ge \tau_* \|f\|_1 \ge \tau_* e^{|k_0|\tau_*}(J_+ + J_-)$, we obtain
$$\frac{1}{\bar\tau_+ - \tau_-^*}\log\frac{J_+}{J_-} > \frac{2}{\Delta\tau}\frac{J_+ - J_-}{J_+ + J_-} \ge 2\frac{\tau_*}{\Delta\tau} e^{|k_0|\tau_*}\frac{|A_f(|k_0|, k_0)|}{L}.$$

(2) Define $F(z) := e^{z\tau_*} A_f(z, k_0) = \int_{\tau_*}^{\tau^*} \left(\int_{\mathbb{R}^3} f(\tau,x) e^{ik_0\cdot x}\,d^3x\right) e^{-z(\tau - \tau_*)}\,d\tau$. Since $\tau - \tau_* \ge 0$ on $\operatorname{supp} f$, $F$ is entire, bounded on $\{\operatorname{Re} z \ge 0\}$ by $M_0(k_0) \le \|f\|_1$, and invariant under $\tau \mapsto \tau + T$. Mapping $\{\operatorname{Re} z > 0\}$ to the unit disk via $w = (z - b)/(z + b)$, each $m \in D$ yields a zero $z_m = \sqrt{|k_0|^2 + m^2} \ge 0$ (if $z_m = 0$, $|w_m| = 1$ contributes $0$; for $z_m > 0$, $|w_m| = \left|\frac{z_m - b}{z_m + b}\right| < 1$). Dividing $F$ by the finite Blaschke product $\prod_{m \in S} \frac{w - w_m}{1 - w_m w}$ for any finite $S \subset D \setminus \{m : z_m = 0\}$ preserves the $H^\infty$ norm by the maximum principle, so evaluating at $w = 0$ ($z = b$) gives $|F(b)| \le M_0(k_0) \prod_{m \in S} \left|\frac{z_m - b}{z_m + b}\right|$. Taking logarithms and the supremum over finite $S$ proves the first inequality. When $k_0 \ne 0$ and $0 < b \le |k_0|$, every $m \in D$ satisfies $z_m \ge |k_0| \ge b$; setting $t := b/z_m \in (0, 1]$, we have $\log\frac{1+t}{1-t} = 2\sum_{n=0}^\infty \frac{t^{2n+1}}{2n+1} > 2t = \frac{2b}{z_m}$, yielding the reciprocal-mass and counting bounds. $\square$

---

## 6. Theorem 4: Explicit Low-Mass Spectral-Weight Certificates & Gap-Enhanced Exponential Tail Bound

**Theorem 4.** Under (H1)–(H4):

1. **(Unconditional finite-separation low-mass spectral-weight certificates.)** For every $\delta > 0$ and every $a > 0$,
   $$\int_{(0, \delta^2)} \frac{d\rho(s)}{s^2} \le \frac{3 a^3 P(a)}{10\pi \delta^3 K_3(a\delta)} < \frac{3 a^3 e^{a\delta} P(a)}{10\pi \delta^3\!\left[\sqrt{\frac{\pi}{2 a\delta}}\!\left(1 + \frac{35}{8 a\delta}\right) + \frac{8}{(a\delta)^3}\right]},$$
   and hence
   $$\rho\big((0, \delta^2)\big) \le \delta^4 \int_{(0, \delta^2)} \frac{d\rho(s)}{s^2} < \frac{3 a^3 \delta\,e^{a\delta} P(a)}{10\pi\!\left[\sqrt{\frac{\pi}{2 a\delta}}\!\left(1 + \frac{35}{8 a\delta}\right) + \frac{8}{(a\delta)^3}\right]}, \qquad \rho\big((0, \delta^2)\big) \le \frac{a^2 B(a)}{2\pi K_2(a\delta)}.$$
   Setting $a = 1/\delta$ yields the **scale-calibrated universal bound**
   $$\rho\big((0, \delta^2)\big) < \frac{3 e}{10\pi\!\left(\frac{43}{8}\sqrt{\frac{\pi}{2}} + 8\right)}\,\delta^{-2} P(1/\delta) < \frac{9}{500}\,\delta^{-2} P(1/\delta) < \frac{1}{50}\,\delta^{-2} P(1/\delta).$$
   In particular, if $\liminf_{a\to\infty} a^3 e^{a\delta} P(a) = 0$ (or $\liminf_{a\to\infty} a^2 e^{a\delta} B(a) = 0$), then $\rho((0, \delta^2)) = 0$, i.e., $M \ge \delta$.

2. **(Gap-enhanced explicit exponential tail bound.)** Suppose $M \ge \delta > 0$. Then for all $u > a > 0$ ($\lambda = u/a > 1$),
   $$G(u) \le \frac{6}{5}\left(\sup_{x \ge a\delta} \frac{x^6 e^{-(\lambda - 1)x}}{Q_4(x)}\right) P(a).$$
   Moreover, whenever $(u - a)\delta \ge 6$, the supremum is attained **at the left endpoint $x = a\delta$**, yielding the explicit exponential-decay bound with zero unspecified constants:
   $$G(u) \le \frac{6}{5}\,\frac{(a\delta)^6\,e^{-\delta(u - a)}}{120 + 120(a\delta) + 54(a\delta)^2 + 14(a\delta)^3 + 2(a\delta)^4}\,P(a) \qquad \forall\, u \ge a + \frac{6}{\delta}.$$

*Proof.*
(1) For fixed $a > 0$, $m \mapsto F_2(a, m) = \int_m^\infty (E^2 - m^2)^{5/2} e^{-aE}\,dE$ is strictly decreasing on $(0, \infty)$, so
$$P(a) \ge P_{\mathrm{sc}}(a) = 2\pi\int_{s>0} F_2(a, \sqrt{s})\,\frac{d\rho(s)}{9s^2} \ge \frac{2\pi}{9} F_2(a, \delta)\int_{(0, \delta^2)} \frac{d\rho(s)}{s^2}.$$
Using $F_2(a, \delta) = 15(\delta/a)^3 K_3(a\delta)$ and Lemma 2.3 gives the first two inequalities. The $B(a)$ bound follows identically from $B(a) = \frac{2\pi}{a^2}\int_{s>0} K_2(a\sqrt{s})\,d\rho(s)$ and strict decrease of $K_2$. Setting $a = 1/\delta$ gives the numerical prefactor $\frac{3e}{10\pi(\frac{43}{8}\sqrt{\pi/2} + 8)} \approx 0.017614 < \frac{9}{500}$ (certified in exact rational arithmetic in `verify_certificate.py`).

(2) When $M \ge \delta > 0$, $\operatorname{supp}\mu_G \subset [\delta, \infty)$, so the comparison in the proof of Theorem 2(1) restricts to $x = aE \ge a\delta$. Differentiating $\log\big(x^6 e^{-sx}/Q_4(x)\big)$ with $s = \lambda - 1 = (u-a)/a > 0$ gives
$$\frac{d}{dx}\log\!\left(\frac{x^6 e^{-sx}}{Q_4(x)}\right) = \frac{6}{x} - s - \frac{Q_4'(x)}{Q_4(x)} < \frac{6}{x} - s \le 0 \qquad \text{for all } x \ge \frac{6}{s},$$
because $Q_4'(x) = 120 + 108 x + 42 x^2 + 8 x^3 > 0$ and $Q_4(x) > 0$ on $(0, \infty)$. Since $(u - a)\delta \ge 6 \iff a\delta \ge 6/s$, the function $x \mapsto x^6 e^{-sx}/Q_4(x)$ is strictly decreasing on $[a\delta, \infty)$, attaining its maximum at $x = a\delta$. $\square$

---

## 7. Verification Summary

All algebraic identities, rational brackets for $e$ and $\pi$, pointwise improvement factors over #6421 Eq. (6), asymptotic mass-shell constant $< 985/1000 < 1$, Turán $3/5$ inequality, finite-separation upper certificate on $M$, time-translation-invariant centroid and Blaschke certificates, scale-calibrated spectral-weight constant $< 9/500$, and 6 adversarial negative controls are verified in pure Python 3 standard-library exact rational arithmetic (`fractions.Fraction`, zero floating-point operations, `-O` rejected) by `verify_certificate.py` (output recorded in `check_output.txt`).
