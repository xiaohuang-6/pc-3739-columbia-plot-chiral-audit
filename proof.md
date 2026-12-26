# PC-3739 — Complete Proofs, Archive Audit, and Primary-Source Verifications

**Claim type:** `partial result`

## Scope and Honest Boundary

Problem `PC-003739` (*Universality classes of the continuum massless chiral phase transition across the Columbia plot*) asks for the three-dimensional continuum universality classes and critical exponents of $N_c = 3$, $\mu_B = 0$ QCD along the $m_u = m_d = 0$ edge of the Columbia plot, from $m_s = \infty$ ($N_f = 2$) through intermediate $0 < m_s < \infty$ down to $m_s = 0$ ($N_f = 3$). That physical continuum problem remains **open** (see `arXiv:2111.03590`, `arXiv:2512.15418v2` Sec. 1, and `arXiv:2603.09977v3`).

The archived reference solver (`archive/solve.cpp`) and four output shards (`archive/results_0..3.json.gz`) implement a **dimensionless zero-dimensional $O(4)$ sextic reference integral** without QCD gauge fields, quark-mass matching, spatial derivatives, or $U(2)_L\times U(2)_R / U(2)_V$ and $SU(3)_L\times SU(3)_R / SU(3)_V$ matrix order parameters. Accordingly, this submission claims only a **partial result** consisting of:

1. A complete forensic audit of all `1,048,576` archived rows (`V = 32, 64, 128, 256`, `N = 512`) and a portable ISO C++17 repaired solver (`code/solve_fixed.cpp`).
2. **Theorems 1–2**: Exact closed-form theory, scaling collapse, $O(4)$ spherical-average map, $\Gamma$-function fixed-point kurtosis/Binder constants, $O(V^{-1}\ln V)$ first-order coexistence shift, and exact Challa–Landau–Binder dip asymptotics for the 0D $O(4)$ sextic reference model, certified to 80 decimal digits with `python-flint` (Arb/ACB).
3. **Theorem 3**: First-principles Wetterich-equation symbolic derivation of all six $d=3$, $\mathcal{O}(\phi^6)$ FRG $\beta$-functions for $SU(N_f)\times SU(N_f)$ ($N_f > 6$) in Fejős & Hatsuda (`arXiv:2404.00554v3`), exact large-$N_f$ reduction, 80-dps verification of all `19` published fixed points and stability counts in Tables I–II, and `6` verbatim LaTeX typos.
4. **Theorem 4**: Exact symbolic verification and 60-dps Padé–Borel resummation audit of Chen, Cherman & Pisarski (`arXiv:2603.09977v3`, PRL 137, 061903), uncovering a concrete discrepancy in Supplemental Table S2 (`0.1585` max error), plus weighted least-squares refit checks of D'Ambrosio, Fromm, Kaiser & Philipsen (`arXiv:2512.15418v2`, EPJC 86, 859) and `4` verbatim LaTeX typos in `supplemental_prl.tex`.

---

## Section 1 — Forensic Audit of the 1,048,576-Row Archive & ISO C++17 Repair

The archived program `archive/solve.cpp` evaluates, for `case 3739` ($a = 1.2(x - 1/2) \in [-0.6, 0.6]$, $b = 2y - 1 \in [-1, 1]$, $c = 0$, $h = 0$, $V \in \{32, 64, 128, 256\}$ on a $512 \times 512$ midpoint grid in $(x,y) \in (0,1)^2$), the midpoint Riemann sum over `bins = 2048` nodes on $[-2.5, 2.5]$:

$$Z_p^{\text{arch}} = \sum_{j=0}^{2047} |z_j|^3 z_j^p \exp\!\left[-V\left(\frac{a}{2}z_j^2 + \frac{b}{4}z_j^4 + \frac{1}{6}z_j^6\right) - \ell_{\max}\right], \qquad z_j = \frac{5(j+1/2)}{2048} - 2.5.$$

### Defects Identified

1. **Spurious odd-moment noise (`mean`).** Because the weight is strictly even in $z$, the exact mean is identically $0$. Floating-point asymmetry across the midpoint sum produces nonzero residuals up to `3.319e-16` across the `1,048,576` archived rows (`V=32`: `3.160e-16`, `V=64`: `3.196e-16`, `V=128`: `3.319e-16`, `V=256`: `3.286e-16`).
2. **Boundary-layer cusp quadrature error & `setprecision(11)` truncation.** Because $|z|^3$ is only $C^2$ (its third derivative jumps by $12$ at $z=0$), the composite midpoint rule loses exponential convergence whenever the distribution concentrates near $z = 0$ ($a > 0, b > 0$). Across all `1,048,576` rows, the maximum error versus our repaired solver is:
   - `max_u4_err = 1.594e-09` (rel `3.130e-09`) at `(V=256, a=0.598828125, b=0.994140625)`, growing across shards as `3.753e-11` (`V=32`), `1.167e-10` (`V=64`), `4.195e-10` (`V=128`), `1.594e-09` (`V=256`) — approaching the expected $O(V^2)$ scaling of $(\Delta z / z_0)^4$ with $z_0 \sim (Va)^{-1/2}$.
   - `max_susc_err = 2.042e-08` (rel `3.248e-09`), `max_k4_err = 8.264e-11` (rel `9.610e-09`), `max_coord_err = 1.110e-16`.
   - `max_abs_c = 0.0`, `max_abs_h = 0.0`, `max_abs_extra = 0.0` (dead columns for `id=3739`).
3. **Observable definition mismatches for an $O(4)$ order parameter.** As proved in Theorem 1 below, for an isotropic four-component field $\vec{\phi} \in \mathbb{R}^4$ with $r = |\vec{\phi}|$, the archived formulas `susceptibility = V M_2`, `cumulant4 = M_4 - 3 M_2^2`, and `Binder = 1 - M_4/(3 M_2^2)` do **not** equal the standard single-component ($\phi_1$) or connected radial ($r$) cumulants:
   - `k4_arch = M_4 - 3 M_2^2` is **strictly negative on all `1,048,576 / 1,048,576` rows** (`k4_arch_positive_rows = 0`), even in the Gaussian disordered limit where it approaches $-\frac{3}{2} M_2^2$ instead of $0$. By contrast, the true single-component fourth cumulant $\kappa_4(\phi_1) = \frac{1}{8}(M_4 - \frac{3}{2}M_2^2)$ changes sign near the first-order coexistence dip (`975,523` negative rows, `73,053` positive rows), and at the $V=256$ disordered corner `|k4_arch| / |k4_phi1| = 433.991`.
   - `U4_arch` approaches `1/2` (disordered) and `2/3` (ordered) rather than the single-component values `0` and `1/3`, with `max |U4_arch - U4_phi1| = 0.767197` at the $V=256$ dip (`U4_arch = 0.232803`, `U4_phi1 = -0.534394`).
   - `susc_arch = V M_2` is the disconnected radial second moment (equals $4 \chi_{\phi_1}$), exceeding the connected radial susceptibility $\chi_r = V(\langle r^2\rangle - \langle r\rangle^2)$ by a factor of `1896.646` at the ordered corner `(V=256, a=-0.598828125, b=-0.998046875)` (`233.59`, `471.11`, `946.28`, `1896.65` for $V=32,64,128,256$).
4. **Portability and robustness issues.** `archive/solve.cpp` uses non-standard `<bits/stdc++.h>`, unguarded `argv` indexing, fixed domain truncation `|z| <= 2.5` with no tail bound, `setprecision(11)` output, and dead branches for unrelated task IDs (`12131`, `8940`, `3742`, `2009`, `194`, `1028`, `8491`, `8502`, `15326`, `15336`).

### Repaired Solver (`code/solve_fixed.cpp`)

The replacement is pure ISO C++17 (no `<bits/stdc++.h>`, no external libraries, strict CLI validation, `setprecision(17)`), compiling cleanly under `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`. It performs the exact radial substitution $u = z^2 \in [0, \infty)$, enforces exact $\langle z \rangle = 0$, splits $[0, u_{\max}]$ at both the tightest boundary-layer scale $s_0 = \min(2/(Va), \sqrt{4/(Vb)}, (6/V)^{1/3})$ around $u=0$ and the saddle scale $w = (V f''(r_+))^{-1/2}$ around any positive stationary point $r_+$, applies composite 16-point Gauss–Legendre quadrature on each smooth panel, and computes a convexity-based analytic upper bound on the neglected tail ($f''(u) = b/2 + u > 0$ for $u > \max(0,-b/2)$). Across all `1,048,576` rows, `max_tail_bound = 6.992e-37`; panel-doubling convergence across 6 hardest `V=256` points satisfies `conv_diff_u4 <= 1.321e-13`; and direct comparison against 80-dps Arb on 7 extreme `V=256` points gives `cpp_vs_arb_max_u4_err = 3.829e-16` (`cpp_vs_arb_max_m2_rel = 4.087e-16`).

---

## Theorem 1 — Exact Reduction, Scaling Collapse, $O(4)$ Moment Map, and Fixed-Point Constants

Consider the isotropic four-component zero-dimensional partition function

$$Z(a,b,V) = \int_{\mathbb{R}^4} d^4\vec{\phi}\,\exp\!\left[-V\left(\frac{a}{2}|\vec{\phi}|^2 + \frac{b}{4}|\vec{\phi}|^4 + \frac{1}{6}|\vec{\phi}|^6\right)\right].$$

### Statement and Proof

1. **Exact $u = r^2$ reduction.** Passing to 4D spherical coordinates ($d^4\vec{\phi} = \Omega_3 r^3 dr$, $\Omega_3 = 2\pi^2$) and substituting $u = r^2$ ($r^3 dr = \frac{1}{2} u\,du$) yields

   $$M_{2k}(a,b,V) \equiv \langle |\vec{\phi}|^{2k}\rangle = \frac{I_{k+1}(a,b,V)}{I_1(a,b,V)}, \qquad I_m(a,b,V) = \int_0^\infty u^m \exp\!\left[-V f(u)\right] du,$$

   with $f(u) = \frac{a}{2}u + \frac{b}{4}u^2 + \frac{1}{6}u^3$. Note that $\int_{-\infty}^\infty |z|^3 z^{2k} e^{-Vf(z^2)} dz = 2 \int_0^\infty r^{2k+3} e^{-Vf(r^2)} dr = I_{k+1}(a,b,V)$, so the archived signed-radius integral reproduces the exact radial even moments $M_{2k}$ while removing the $|z|^3$ cusp at $z = 0$.

2. **Exact scaling collapse.** Substituting $t = V^{1/3} u$ gives $V f(u) = \frac{X}{2} t + \frac{Y}{4} t^2 + \frac{1}{6} t^3$ with scaling variables $(X, Y) = (a V^{2/3}, b V^{1/3})$. Therefore,

   $$M_{2k}(a,b,V) = V^{-k/3}\,\mathcal{M}_{2k}(a V^{2/3}, b V^{1/3}),$$

   and all dimensionless moment ratios $B_4 = M_4/M_2^2$, $U_4^{\text{arch}} = 1 - B_4/3$, and $U_4^{\phi_1} = 1 - 2B_4/3$ depend solely on $(X, Y)$. Certified at 80 dps via Arb for $(X,Y) = (0.7, -1.1)$ across $V \in \{32, 256, 2048\}$: `max diff = 5.015e-73`.

3. **Exact $O(4)$ spherical-average map.** Writing $\phi_1 = r\cos\theta$ with $S^3$ polar measure $\sin^2\theta\,d\theta$ on $[0,\pi]$,

   $$\frac{\langle \phi_1^{2k}\rangle}{\langle r^{2k}\rangle} = \frac{\int_0^\pi \cos^{2k}\theta \sin^2\theta\,d\theta}{\int_0^\pi \sin^2\theta\,d\theta} = \frac{B(k+1/2, 3/2)}{B(1/2, 3/2)} = \frac{2(2k-1)!!}{(2k+2)!!}.$$

   For $k = 1, 2, 3, 4$, this gives `1/4`, `1/8`, `5/64`, `7/128` (verified symbolically in `code/thm12_sextic_arb.py`). Consequently,

   $$\chi_{\phi_1} = \frac{1}{4} V M_2 = \frac{1}{4}\chi_{\text{arch}}, \qquad \kappa_4(\phi_1) = \frac{1}{8}\!\left(M_4 - \frac{3}{2}M_2^2\right) = \frac{1}{8}\!\left(\kappa_4^{\text{arch}} + \frac{3}{2}M_2^2\right),$$

   $$U_4^{\phi_1} \equiv 1 - \frac{\langle \phi_1^4\rangle}{3\langle\phi_1^2\rangle^2} = 1 - \frac{2}{3} B_4 = 2 U_4^{\text{arch}} - 1.$$

4. **Exact limiting kurtosis and Binder constants.** Evaluating $I_m$ explicitly in each asymptotic regime:

| Regime | Exact $B_4 = M_4/M_2^2$ | Exact $U_4^{\text{arch}} = 1 - B_4/3$ | Exact $U_4^{\phi_1} = 1 - 2B_4/3$ | 30-digit value of $B_4$ |
| :--- | :--- | :--- | :--- | :--- |
| Gaussian disordered ($a > 0, V\to\infty$) | $3/2$ | $1/2$ | $0$ | `1.500000...` |
| Pure quartic ($a = 0, b > 0, V\to\infty$) | $\Gamma(2)\Gamma(1)/\Gamma(3/2)^2 = 4/\pi$ | $1 - 4/(3\pi)$ | $1 - 8/(3\pi)$ | `1.27323954473516268615107010698` |
| Tricritical ($a = 0, b = 0$, **all** $V>0$) | $\Gamma(4/3)\Gamma(2/3)/\Gamma(1)^2 = \frac{2\pi}{3\sqrt{3}}$ | $1 - \frac{2\pi}{9\sqrt{3}}$ | $1 - \frac{4\pi}{9\sqrt{3}}$ | `1.20919957615614523372938550509` |
| Deeply ordered ($a < \frac{3}{16}b^2$ or $a<0, V\to\infty$) | $1$ | $2/3$ | $1/3$ | `1.000000...` |

For the tricritical case, substituting $w = V u^3 / 6$ yields $I_m = \frac{1}{3}(6/V)^{(m+1)/3}\Gamma((m+1)/3)$, so $B_4^{\text{tri}} = \frac{\Gamma(4/3)\Gamma(2/3)}{\Gamma(1)^2} = \frac{1}{3}\Gamma(1/3)\Gamma(2/3) = \frac{\pi}{3\sin(\pi/3)} = \frac{2\pi}{3\sqrt{3}}$ by Euler's reflection formula. At 80 dps in Arb, `|B4_arb(0,0,32) - 2*pi/(3*sqrt(3))| <= 5.359e-74`. Along the pure quartic line $a = 0, b = 1$, $B_4(0,1,V)$ approaches $4/\pi$ monotonically at $O(V^{-1/2})$: `1.2510145` ($V=32$, diff `2.223e-02`), `1.2621106` ($V=256$, diff `1.113e-02`), `1.2698352` ($V=4096$, diff `3.404e-03`).

---

## Theorem 2 — First-Order Coexistence Shift and Challa–Landau–Binder Dip Asymptotics

For $b < 0$, the reduced potential $f(u) = \frac{a}{2}u + \frac{b}{4}u^2 + \frac{1}{6}u^3$ has an upper spinodal at $a_{\text{sp}}(b) = \frac{b^2}{4}$ and a Maxwell coexistence point (where $f(u_0) = 0$ with $f'(u_0) = 0, u_0 > 0$) at

$$a_c(b) = \frac{3}{16} b^2, \qquad u_0(b) = -\frac{3}{4} b > 0, \qquad f(u)\big|_{a=a_c} = \frac{u}{6}(u - u_0)^2.$$

### Statement and Proof

Let $\delta a = a - a_c(b) > 0$ with $\delta a = O(V^{-1}\ln V)$. Then $f(u_0) = \frac{u_0}{2}\delta a$ and $f''(u_0) = \frac{u_0}{3}$. Because the $O(4)$ radial measure contributes a factor of $u$ vanishing at the disordered minimum $u = 0$, the two basin weights scale with **different powers of $V$**:

$$Z_{\text{dis}}(a,b,V) = \int_0^{u_{\text{bar}}} u e^{-V f(u)}\,du \sim \frac{1}{(Va_c/2)^2} = \frac{4}{a_c^2 V^2},$$

$$Z_{\text{ord}}(a,b,V) = \int_{u_{\text{bar}}}^\infty u e^{-V f(u)}\,du \sim u_0 e^{-V u_0 \delta a / 2}\sqrt{\frac{2\pi}{V u_0/3}} = \sqrt{\frac{6\pi u_0}{V}}\,e^{-V u_0 \delta a / 2}.$$

1. **Equal-weight coexistence shift.** Solving $Z_{\text{ord}} = Z_{\text{dis}}$ yields

   $$\delta a_{\text{eq}}(b,V) = \frac{3\ln V}{u_0 V} + \frac{2}{u_0 V}\ln\!\left(\frac{a_c^2\sqrt{6\pi u_0}}{4}\right) + O\!\left(\frac{\ln V}{V^2}\right).$$

   For $b = -1$ ($a_c = 3/16, u_0 = 3/4$), the leading term is $\frac{4\ln V}{V}$.

2. **Challa–Landau–Binder extremum.** Let $p = Z_{\text{ord}}/(Z_{\text{dis}} + Z_{\text{ord}})$. The disordered-basin mean is $m_d = \frac{I_2^{\text{dis}}}{I_1^{\text{dis}}} \sim \frac{4}{a_c V}$ with $m_{2,d} \sim \frac{3}{2}m_d^2$, so with $\varepsilon = m_d/u_0 \ll 1$,

   $$B_4(p) = \frac{p u_0^2 + (1-p)\frac{3}{2}m_d^2}{\bigl(p u_0 + (1-p)m_d\bigr)^2} = \frac{p}{\varepsilon(p+\varepsilon)^2} + O(1).$$

   Maximizing over $p \in (0,1)$ sets $p_* = \varepsilon(1 + O(\varepsilon))$, yielding the exact asymptotic peak location and depth (using $u_0 a_c = \frac{9}{64}|b|^3$):

   $$\delta a_{B_{\max}}(b,V) = \frac{5\ln V}{u_0 V} + \frac{2}{u_0 V}\ln\!\left(\frac{a_c^3 u_0 \sqrt{6\pi u_0}}{16}\right) + O\!\left(\frac{\ln V}{V^2}\right),$$

   $$B_{4,\max}(b,V) = \frac{u_0}{4 m_d} + O(1) = \frac{u_0 a_c V}{16} + O(1) = \frac{9}{1024}|b|^3 V + O(1),$$

   $$U_{4,\min}^{\text{arch}}(b,V) = 1 - \frac{3}{1024}|b|^3 V + O(1).$$

### Certified Arb Verification at $b = -1$ (`data/thm12_results.json`)

| $V$ | $\delta a_{\text{eq}}^{\text{num}}$ | $\delta a_{\text{eq}}^{\text{asy}}$ | Ratio | $\delta a_{B_{\max}}^{\text{num}}$ | $\delta a_{B_{\max}}^{\text{asy}}$ | Ratio | $B_{4,\max}^{\text{num}}$ | $B_{4,\max}^{\text{asy}}$ | Ratio | $U_{4,\min}^{\text{num}}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `256` | `0.0525425945` | `0.0511241935` | `1.027744` | `0.0954854427` | `0.0740119496` | `1.290135` | `2.308890` | `2.25` | `1.026173` | `0.230370` |
| `1024` | `0.0188798437` | `0.0181962607` | `1.037567` | `0.0291741970` | `0.0275283413` | `1.059788` | `8.703636` | `9.00` | `0.967071` | `-1.901212` |
| `4096` | `0.0059716845` | `0.0059028683` | `1.011658` | `0.0092986426` | `0.0091384238` | `1.017532` | `36.018564` | `36.00` | `1.000516` | `-11.006188` |
| `16384` | `0.0018205075` | `0.0018141678` | `1.003495` | `0.0028635795` | `0.0028486906` | `1.005227` | `144.245270` | `144.00` | `1.001703` | `-47.081757` |

*Note on the archive:* At $V=256$, $b = -0.998046875$, the archived minimum occurs at $a = 0.282421875$ ($\delta a \approx 0.09567$) with $U_{4,\min}^{\text{arch}} = 0.232803$, matching the $b=-1, V=256$ row above directly.

---

## Theorem 3 — First-Principles Wetterich Audit of `arXiv:2404.00554v3` (Fejős & Hatsuda 2024)

In the $d=3$ local potential approximation with Litim regulator, the Wetterich flow for the dimensionless anomaly-free $SU(N_f)\times SU(N_f)$ potential ($N_f > 6$), $\mathcal{V}_k = m^2 I_1 + g_1 I_1^2 + g_2 I_2 + \lambda_1 I_1^3 + \lambda_2 I_1 I_2 + g_3 I_3$, satisfies

$$k\partial_k \mathcal{V}_k = \frac{k^5}{6\pi^2}\,\operatorname{tr}\!\left[(k^2 + \mathcal{V}_k'')^{-1}\right].$$

Choosing the diagonal background $\Phi = \operatorname{diag}(x,\dots,x,y)$ ($N_f - 1$ entries $x$, one entry $y$), which is equivalent to $\Phi = s_0 T_0 + s_L T_L$, the $2N_f^2 \times 2N_f^2$ Hessian decomposes exactly under $U(N_f-1)_V \times U(1)_V$ into:

- one $2\times 2$ real diagonal block,
- one $2\times 2$ imaginary diagonal block,
- $(N_f-1)^2 - 1$ degenerate real traceless $U(N_f-1)$ scalar modes,
- $(N_f-1)^2 - 1$ degenerate imaginary traceless $U(N_f-1)$ pseudoscalar modes,
- $(N_f-1)$ identical $2\times 2$ real off-diagonal blocks mixing $\operatorname{Re}\Phi_{j,N_f}$ and $\operatorname{Re}\Phi_{N_f,j}$, and
- $(N_f-1)$ identical $2\times 2$ imaginary off-diagonal blocks.

Total dimension: $2 + 2 + 2[(N_f-1)^2 - 1] + 4(N_f-1) = 2N_f^2$ identically.

Expanding $\operatorname{tr}[(1 + \bar{m}^2 + \delta\bar{\mathcal{V}}'')^{-1}]$ to $\mathcal{O}(\epsilon^6)$ in SymPy (`code/thm3_frg_audit.py`) and comparing against Eq. (3a)–(3f) of `chiralNf_revised.tex` yields **identically zero residual** for all **7** tested values $N_f \in \{7, 8, 9, 10, 11, 12, 13\}$ (`wetterich_exact_matches = 7/7`). Because the $\beta$-function coefficients are rational functions of $N_f$ with numerator degree at most $5$ in $N_f$, exact agreement at $7$ distinct integer values certifies exact equality for **all** $N_f > 6$.

Furthermore:

- **Exact large-$N_f$ reduction.** Rescaling $(\bar{g}_1, \bar{g}_2, \bar{\lambda}_1, \bar{\lambda}_2, \bar{g}_3) \to (G_1/N_f^2, G_2/N_f, L_1/N_f^4, L_2/N_f^3, G_3/N_f^2)$, taking $N_f \to \infty$, and solving $\beta_{L_1} = \beta_{L_2} = \beta_{G_3} = 0$ reproduces Eq. (4a)–(4c) identically (`large_Nf_eq4_exact = true`). At the $O(\infty)$ fixed point, $(\bar{m}^2, G_1, G_2) = (-1/3, 4\pi^2/9, 0)$ exactly.
- **Tables I & II fixed points and stability counts.** Using pole-free numerator clearing (`sp.numer(sp.together(...))`) and backtracking damped Newton at 80 dps in exact rational $O(1)$-rescaled coordinates (essential for $\tilde{C}_1^{50}$, which lies close to a denominator pole of the eliminated $\bar{g}_3$ equation and has stiff stability eigenvalue `38178.22233`), **all `19 / 19`** fixed points in Tables I and II match to **`max_abs_diff = 4.884e-06`** (last-digit rounding) with **`0` `RD` mismatches** and original residuals `<= 1e-78` (for $\tilde{C}_1^{50}$: `m2 = -0.3334231626`, `g1 = 0.001755659088`, `g2 = -8.829078822e-5`, `eigs_re = [-1.302596, 2.303404, 38178.22233]`, `resid_orig = 8.485e-79`).
- **6 verbatim LaTeX typos recorded** in `chiralNf_revised.tex` (details in `data/thm3_frg_results.json`):
  1. Line 238: cross-references `Eq. (Eq:Vnoan)` (the $N_f=2$ anomalous potential) instead of `Eq. (Eq:Vch)`.
  2. Line 277: writes `\omega_{ij} = \partial \beta_i / \beta g_j` (missing `\partial` in denominator).
  3. Line 608: writes `d_{Lij\neq 0,8}` (hardcoded $N=3$ index `8` instead of generic $L = N^2 - 1$).
  4. Line 635: drops the factor $I_1$ in $-\frac{2}{N_f}I_1\frac{\partial^2 I_1}{\partial\phi_i\partial\phi_j}$ and switches field symbols from $\phi_i,\phi_j$ to $s_i,s_j$.
  5. Line 636: writes $+\frac{6}{N_f} I_1^2 \frac{\partial I_1}{\partial\phi_i}$ instead of $+\frac{6}{N_f^2} I_1^2 \frac{\partial I_1}{\partial\phi_i}$.
  6. Line 657: repeats `\partial A_m / \partial s_j` instead of `\partial A_m / \partial \pi_j` for the second derivative formula.

---

## Theorem 4 — Padé–Borel Audit of `arXiv:2603.09977v3` & Tricritical Refits of `arXiv:2512.15418v2`

### Part A — `arXiv:2603.09977v3` (Chen, Cherman & Pisarski, PRL 137, 061903, 2026)

1. **Exact symbolic verification (`6/6`).** From the four-loop $(2+\epsilon)$D $SU(N_f)$ principal chiral model $\beta(g^2)$ and three-loop $\gamma_U(g^2)$ in Supplemental Material Sec. S4, SymPy verifies $g_*^2(\epsilon)$, $\Delta_E(\epsilon) = 2 + \epsilon + \beta'(g_*^2)$, $\Delta_U(\epsilon) = \gamma_U(g_*^2)$, and all six rational Padé approximants (`E[3/1], E[2/2], E[1/3], U[1/1], U[2/1], U[1/2]`) to identically zero mismatch.
2. **60-dps ray-rotated Borel–Laplace integrals.** Evaluating $\Delta(\epsilon)|_{[m/n]} = \epsilon^{-1}\int_0^\infty d\delta\,e^{-\delta e^{i\theta}/\epsilon}\,\mathcal{B}[\Delta](\delta e^{i\theta})|_{[m/n]}$ along a ray slightly above the positive real axis ($\theta > 0$):
   - **Table S1 ($\Delta_E(1)$, `N_f = 2..7`, 18 entries):** matches all published values with `max_re_diff = 0.0055` and `max_im_diff = 0.0066` (noting minor truncation such as `N_f=3, [1/3]`: exact `1.7707 ± 0.0166` vs printed `1.77 ± 0.01`).
   - **Table S3 / main Table I ($\Delta_U(1)$, `N_f = 2..7`):** the exact $N_f$-independent reduced integrals are:
     - `[1/1]`: **`0.698470 ± 0.000000`**
     - `[2/1]`: **`0.730935 ± 0.000000`**
     - `[1/2]`: **`0.741473 ± 0.000032`** (positive-axis pole at $\delta \approx 15.165151$).
     Their envelope is `0.719972 ± 0.021502`, so multiplying by $(1 - 1/N_f^2)$ gives `0.5400 ± 0.0161` (`N_f=2`), `0.6400 ± 0.0191` (`N_f=3`), `0.6750 ± 0.0202` (`N_f=4`), `0.6912 ± 0.0206` (`N_f=5`), `0.7000 ± 0.0209` (`N_f=6`), `0.7053 ± 0.0211` (`N_f=7`), matching Table S3 and main Table I (`0.54, 0.64, 0.67, 0.69, 0.70, 0.71`, all `± 0.02`) cleanly!
   - **Caught discrepancy in Table S2 (`supplemental_prl.tex`, line 433):** Table S2 labels its row `$\Delta_U(1)/(1 - 1/N_f^2)$` across columns `[1/1]`, `[2/1]`, `[1/2]`, yet prints **`0.54 ± 0.02`, `0.64 ± 0.02`, `0.67 ± 0.02`** — the `N_f = 2, 3, 4` entries of Table S3 rather than the $N_f$-independent values `0.6985`, `0.7309`, `0.7415 ± 0.00003` (discrepancies **`0.1585`**, **`0.0909`**, **`0.0715`**; `max_diff = 0.1585`).
3. **Additional verbatim typos in `supplemental_prl.tex` (`4` total including Table S2):** line 188 duplicates citation key `Aoki:2012yj`; line 441 repeats `[2/1]` instead of `[1/2]`; line 443 cites `tab:Pade_sums_U` instead of `tab:Pade_sums_phi'`.

### Part B — `arXiv:2512.15418v2` (D'Ambrosio, Fromm, Kaiser & Philipsen, EPJC 86, 859, 2026)

1. **Tricritical scaling exponents.** Homogeneous scaling of the $\phi^6$ potential $V = \frac{r}{2}\phi^2 + \frac{u}{4}\phi^4 + \frac{1}{6}\phi^6 - h\phi$ in $d_u = 3$ sets $[\phi] = 1/2$, $[r] = 2$, $[u] = 1$, $[h] = 5/2$, yielding the exact invariant ratios $u / h^{2/5}$ and $r / h^{4/5}$ (`arXiv:2111.03590` Eq. (scale) and `arXiv:2512.15418v2` Eqs. (1)–(3)).
2. **Programmatic refit checks from published `amc-betac-results.tex`:**
   - All `3` $N_f^c(am)$ fits (`Nt = 4, 6, 8`) reproduce the exact published degrees of freedom (`3, 2, 2`) and consistent OLS tricritical intercepts (`1.455` vs `1.54(15)`, `2.777` vs `2.61(17)`, `3.162` vs `3.2(5)`).
   - All `6` $\beta_c(am)$ fits reproduce the exact degrees of freedom (`6, 7, 3, 4, 2, 3`) and consistent $\beta_c^{\text{tric}}$ intercepts (`5.3504` vs `5.347(7)`, `5.3207` vs `5.3204(24)`, `5.3173` vs `5.325(24)`, `5.2682` vs `5.267(4)`, `5.2846` vs `5.28(9)`, `5.2017` vs `5.200(10)`). Note that naive vertical-only WLS yields larger $\chi^2/\text{d.o.f.}$ than reported because the published table omits horizontal `amc` uncertainty propagation and `linear+corr` covariance.
   - All `6` polynomial $am_c(aT)$ fits reproduce both coefficients and $\chi^2/\text{d.o.f.}$ closely (`N_f=4`: `83.1` vs `76.4`, `0.026` vs `0.058`; `N_f=5`: `61.8` vs `63.1`, `30.5` vs `31.2`; `N_f=6`: `1.78` vs `1.87`, `103.4` vs `119`).

---

## Primary Sources Inspected Directly

- Owe Philipsen, *Lattice Constraints on the QCD Chiral Phase Transition at Finite Temperature and Baryon Density*, Symmetry **13**(11), 2079 (2021), `https://arxiv.org/abs/2111.03590` (LaTeX source inspected directly)
- G. Fejős and T. Hatsuda, *Order of the $SU(N_f)\times SU(N_f)$ chiral transition via the functional renormalization group*, `https://arxiv.org/abs/2404.00554` (`v3`, LaTeX source inspected directly)
- Alfredo D'Ambrosio, Michael Fromm, Reinhold Kaiser, and Owe Philipsen, *On the nature of the QCD chiral phase transition with imaginary chemical potential*, Eur. Phys. J. C **86**, 859 (2026), `https://arxiv.org/abs/2512.15418` (`v2`, LaTeX source inspected directly)
- Shi Chen, Aleksey Cherman, and Robert D. Pisarski, *Does hot QCD have a conformal manifold in the chiral limit?*, Phys. Rev. Lett. **137**, 061903 (2026), `https://arxiv.org/abs/2603.09977` (`v3`, main and supplemental LaTeX sources inspected directly)
