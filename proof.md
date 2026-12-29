# Proofs of Theorems 1–5 and Primary-Source Audit (`PC-1588`)

## Problem Statement and Honest Scope

In the planar circular restricted three-body problem (RPC3BP) with primary masses $1-\mu$ and $\mu$ ($0 < \mu \le 1/2$) and fixed sufficiently large Jacobi constant $J$, passing to McGehee coordinates $r = 2/x^2$ turns infinity into a degenerate parabolic fixed point $O = (0,0)$ of the return map $P_\mu$ on $\{\phi = 0\}$. Let
$$H_\mu = \overline{\{\text{transverse homoclinic points to } O\}}$$
be the homoclinic class at infinity. Garrido, Martín, and Paradela ([arXiv:2411.02761](https://arxiv.org/abs/2411.02761), *Commun. Math. Phys.* **406**, 173, 2025, DOI `10.1007/s00220-025-05299-1`) construct a Newhouse domain $\mathcal{N} \subset (0, 1/2)$ and prove (Theorem 1.3) that a **residual (dense $G_\delta$)** subset $S_{\mathrm{GMP}} \subset \mathcal{N}$ consists of parameters $\mu$ for which $H_\mu$ contains hyperbolic basic sets of Hausdorff dimension arbitrarily close to $2$ and is accumulated by elliptic periodic points that are nonresonant through order $4$ with nonzero first Birkhoff twist coefficient $\omega_1 \ne 0$.

**What remains open.** The exact 1D Lebesgue measure $\mathrm{Leb}(S_{\mathrm{GMP}})$ (and even whether $\mathrm{Leb}(S_{\mathrm{GMP}}) > 0$ or $\mathrm{Leb}(S_{\mathrm{GMP}}) = \mathrm{Leb}(\mathcal{N})$) inside $\mathcal{N}$ remains **open**. Multi-parameter Kolmogorov-typical results for symplectic families (Berger & Turaev, [arXiv:2507.11375](https://arxiv.org/abs/2507.11375), July 2025; surveyed in Berger, [arXiv:2510.12929](https://arxiv.org/abs/2510.12929), Oct 2025) do not resolve the fixed 1-parameter real-analytic RPC3BP mass-ratio family.

**What is proved here (partial result).** Theorems 1–5 combine SymPy/Arb machine verification of cited prerequisites from `arXiv:2411.02761v1` and `arXiv:1007.1474v1` (explicitly attributed in each theorem below) with new errata corrections, quantitative bounds, and exact computations: corrected off-diagonal Shilnikov partials (`AUD-04`) and Sitnikov signs/`O_6` check (`AUD-08`) in Theorem 1; corrected Lemma 5.3 calculus (`AUD-05`, `AUD-06`) and single-tangency cascade measure bounds in Theorem 2; exact limiting Hénon Birkhoff twist and generic-elliptic measure in Theorem 3; certified 120-dps Gorodetski thickness evaluations and constructive $\boldsymbol{\Pi}_2^0$ measure witnesses in Theorem 4; and an exact Newton-inverted Shilnikov-plus-fold numerical realization in Theorem 5, alongside a dynamic audit of `arXiv:2411.02761v1` and `arXiv:1007.1474v1`.

---

## Theorem 1 — McGehee Reduction, $\Lambda$-Lemma Failure, and Shilnikov Transit Map (Attribution and Corrected Off-Diagonal Partials)

*Verified in `scripts/prove_theorem_1.py` $\to$ `data/results_t1.json` (`prior_art_attribution`).*

**Prior-art attribution vs. new additions.** Parts (1), (3), and the closed-form integral $G(\sigma)$ and leading tails in part (4) **reproduce and machine-verify** computations already printed in Garrido, Martín, and Paradela ([arXiv:2411.02761](https://arxiv.org/abs/2411.02761), v1): Lemma 2.2 (p. 9, Eqs. (2.2)–(2.3); `AUD-01`), Section 2.2.1 (pp. 10–11, Eq. (2.6); `AUD-02`), and the proof of Lemma 4.5 (p. 33, Eqs. (4.13)–(4.14); `AUD-03`, together with Eq. (4.11), p. 32, and the proof of Prop. 2.4, p. 34). What is **new** in this theorem is: (a) explicit SymPy verification of the $J^2(q+p)^4/32$ centrifugal term, dipole cancellation, and order-$6$ quadrupole in (1), (b) the two sign corrections and exact $O_6$ coefficient in Sitnikov Appendix B (`AUD-08`) in (2), (c) the explicit closed-form trajectory $v(s)$, time $s(t)$, spectrum $\{-4,1\}$, 80-dps Arb enclosure of $\theta_\infty = \arctan(3/5)$, finite-$s$ evolution table, and C++17 RK4 cross-check in (3), (d) the SymPy proof, higher-order $\pm\frac{3}{5}e^{\mp 5\sigma}\mp\frac{6}{7}e^{\mp 7\sigma}$ tail coefficients, and 80-dps `mpmath.quad` cross-check of $G(\sigma)$ in (4), and (e) the **corrected off-diagonal partial derivatives** $\partial_\xi x_T \sim \frac{2}{3T^{5/3}}(\pi/16)^{2/3}\xi^{-4}\eta^{-1}$ and $\partial_\eta y_T \sim \frac{2}{3T^{5/3}}(\pi/16)^{2/3}\xi^{-1}\eta^{-4}$ replacing the printed monomial $(\xi\eta)^{-5/2}$ in Proposition 2.4 Eqs. (2.15) and (2.17) (`AUD-04`), plus the off-diagonal cancellation identity $\gamma = (\tilde a/a)^3$, $-cd\gamma = 1$.

**Statement.**
1. *McGehee reduction (pullback and Kepler core from `arXiv:2411.02761v1` Lemma 2.2, p. 9, Eqs. (2.2)–(2.3), `AUD-01`; $DP_\mu(0,0)=I_2$ from Eq. (1.3)).* Under the McGehee-plus-$\pi/4$ change of coordinates $x = (q+p)/\sqrt{2}$, $y = (p-q)/\sqrt{2}$, $r = 2/x^2 = 4/(q+p)^2$, the canonical 2-form pulls back as
   $$dr \wedge dy = -\frac{2^{7/2}}{(q+p)^3}\,dq \wedge dp,$$
   the Kepler core is $y^2/2 - 1/r = -qp$, and (explicit SymPy verification added here) the centrifugal barrier is $J^2/(2r^2) = J^2(q+p)^4/32$ (order $4$), the gravitational dipole vanishes identically in the center-of-mass frame, and the leading perturbation is the quadrupole $\frac{1}{2}\mu(1-\mu)(3\cos^2\phi - 1)\,r^{-3} = O_6(q,p)$. For the normal form $P_\mu(x,y) = (x + x^3(y + O_3),\, y - x^3(x + O_3))$, $DP_\mu(0,0) = I_2$.
2. *Sitnikov problem (compactification from `arXiv:2411.02761v1` Appendix B, p. 46; sign corrections and $O_6$ coefficient added here, `AUD-08`).* The pullback of $dz \wedge dy$ under $z = 2/x^2$ is $-\frac{4}{x^3}\,dx \wedge dy$, and the rotated Hamiltonian is
   $$K_\epsilon(q,p,t) = -qp + \frac{(q+p)^6\rho_t^2}{128} + O_8(q,p),$$
   with identically vanishing $O_4$ term. (Both minus signs are omitted on p. 46 of `arXiv:2411.02761v1`; see `AUD-08`.)
3. *$\Lambda$-lemma failure (**attributed to `arXiv:2411.02761v1` Section 2.2.1, pp. 10–11, Eq. (2.6); `AUD-02`**).* As computed in Section 2.2.1 of `arXiv:2411.02761v1`, for the parabolic Kepler vector field $\dot q = -(q+p)^3 q$, $\dot p = (q+p)^3 p$, the exact flow on $W^s_{\mathrm{loc}}(O) = \{p=0\}$ is $q(t) = q_0 (1 + 3 q_0^3 t)^{-1/3}$ (p. 10), and under reparametrization $ds/dt = q(t)^3$, the variational equation along $W^s_{\mathrm{loc}}(O)$ is $dv/ds = A v$ with the same matrix (p. 10)
   $$A = \begin{pmatrix} -4 & -3 \\ 0 & 1 \end{pmatrix}$$
   and limiting unit direction $(-3, 5)/\sqrt{34}$ as $s \to +\infty$ (p. 11), proving failure of the classical $\Lambda$-lemma. **New explicit verification added here:** SymPy verifies the variational ODE, $\mathrm{spec}(A) = \{-4, 1\}$, explicit time $s(t) = \frac{1}{3}\ln(1 + 3 q_0^3 t)$, and closed-form evolution $v(s) = \left(-\frac{3}{5}(e^s - e^{-4s}),\, e^s\right)^\top$ for $v(0) = (0,1)^\top$, while 80-dps Arb encloses the limiting angle to $W^u_{\mathrm{loc}} = \{q=0\}$ as
   $$\theta_\infty = \arctan(3/5) = 0.54041950027058415544357836460859991\dots\,\mathrm{rad} = 30.9637565320735214171076798408\dots^\circ$$
   (Arb radius $2.023\times 10^{-79}\,\mathrm{deg}$), alongside a finite-$s$ evolution table and an independent C++17 RK4 cross-check.
4. *Shilnikov transit integral $G(\sigma)$ (**closed form attributed to `arXiv:2411.02761v1`, proof of Lemma 4.5, p. 33, Eqs. (4.13)–(4.14); `AUD-03`**) and **corrected off-diagonal partials (new, `AUD-04`)**.* In the proof of Lemma 4.5 (p. 33), `arXiv:2411.02761v1` evaluates $G(\sigma) = \int_{-\infty}^\sigma (e^u + e^{-u})^{-3}\,du$ in closed form as
   $$G(\sigma) = \frac{1}{8}\!\left(\frac{e^\sigma(e^{2\sigma}-1)}{(e^{2\sigma}+1)^2} + \arctan(e^\sigma)\right),$$
   with $G(-\infty) = 0$, $G(+\infty) = \pi/16 = 0.19634954084936207740391521145496893\dots$, and leading tails $G(\sigma) = \frac{\pi}{16} - \frac{1}{3}e^{-3\sigma} + O(e^{-5\sigma})$ ($\sigma\to+\infty$, Eq. (4.13)) and $G(\sigma) = \frac{1}{3}e^{3\sigma} + O(e^{5\sigma})$ ($\sigma\to-\infty$, Eq. (4.14)). **Added here:** SymPy derivative/limit verification, explicit higher-order tail coefficients
   $$G(\sigma) = \frac{\pi}{16} - \frac{1}{3}e^{-3\sigma} + \frac{3}{5}e^{-5\sigma} - \frac{6}{7}e^{-7\sigma} + O(e^{-9\sigma}) \quad (\sigma \to +\infty),$$
   $$G(\sigma) = \frac{1}{3}e^{3\sigma} - \frac{3}{5}e^{5\sigma} + \frac{6}{7}e^{7\sigma} + O(e^{9\sigma}) \quad (\sigma \to -\infty),$$
   and an 80-dps `mpmath.quad` cross-check (`4.617e-71`). From the transit-time integral $I(\xi,\eta,s^*) = \frac{e^{3s^*/2}}{(\xi\eta)^{3/2}}\big(G(\sigma_+) - G(\sigma_-)\big) = T$ with $\sigma_\pm = \pm s^*/2 + \frac{1}{2}\ln(\eta/\xi)$ and $c(\xi,\eta) = (\eta/\xi)^{3/2} + (\xi/\eta)^{3/2}$ (proof of Lemma 4.5, p. 33; Eq. (4.11), p. 32), the proof of Proposition 2.4 (p. 34) obtains
   $$x_T(\xi,\eta) = \left(\frac{\pi}{16T}\right)^{2/3}\frac{1}{\eta}\left(1 - \frac{2\,c(\xi,\eta)}{9\,T\,(\xi\eta)^{3/2}} + O(T^{-2})\right).$$
   **New correction (`AUD-04`):** Exact differentiation of this expansion with respect to $\xi$ (and symmetrically $y_T$ with respect to $\eta$) gives the **corrected leading off-diagonal partials**
   $$\partial_\xi x_T(\xi,\eta) \sim \frac{2}{3T^{5/3}}\left(\frac{\pi}{16}\right)^{2/3}\xi^{-4}\eta^{-1}, \qquad \partial_\eta y_T(\xi,\eta) \sim \frac{2}{3T^{5/3}}\left(\frac{\pi}{16}\right)^{2/3}\xi^{-1}\eta^{-4},$$
   correcting the erroneous symmetric monomial $(\xi\eta)^{-5/2}$ printed in Proposition 2.4 Eqs. (2.15) and (2.17) (p. 13).

**Proof sketch and certification.** Every algebraic identity, Jacobian, series coefficient, matrix exponential, and limit is proved symbolically in SymPy. Note that in the expansion of $x_T$, the term $(\eta/\xi)^{3/2}/(\xi\eta)^{3/2} = \xi^{-3}$ gives $\partial_\xi(\eta^{-1}\xi^{-3}) = -3\xi^{-4}\eta^{-1}$, and multiplying by $-2/9$ yields $+2/3\,\xi^{-4}\eta^{-1}$; the companion term $(\xi/\eta)^{3/2}/(\xi\eta)^{3/2} = \eta^{-3}$ is $\xi$-independent and vanishes under $\partial_\xi$. Comparing with the monomial $(\xi\eta)^{-5/2}$ printed in `arXiv:2411.02761v1` Eqs. (2.15) and (2.17) gives ratio $(\eta/\xi)^{3/2}$: exact on the diagonal $\xi=\eta$ but wrong off diagonal. At $(\xi,\eta,T) = (0.45, 0.30, 10^6)$, 80-dps Arb root inversion and central differences yield $\partial_\xi x_T = 1.829764\times 10^{-9}$, matching the corrected formula ($1.830729\times 10^{-9}$, relative error $5.272\times 10^{-4}$) vs. the printed monomial ($3.363264\times 10^{-9}$, relative error $8.381\times 10^{-1}$). Closed-form $G(\sigma)$ agrees with 80-dps `mpmath.quad` over $[-80,\sigma]$ to max absolute error $4.617\times 10^{-71}$.

Note that at the diagonal/off-diagonal anchor points $(a, \tilde a)$ of Lemma 5.4 and Eq. (6.8), the corrected monomial $\xi^{-1}\eta^{-4}$ gives $\gamma = (\partial_\xi x_T)/(\partial_\eta y_T) \to (\tilde a / a)^3$, which combines with the fold linear factor $c = -(a/\tilde a)^3$ and $d = 1$ to satisfy $-cd\gamma = 1$ identically even when $a \ne \tilde a$ (used in Theorem 5).

---

## Theorem 2 — Secondary-Tangency Calculus and Single-Tangency Cascade Measure

*Verified in `scripts/prove_theorem_2.py` $\to$ `data/results_t2.json`.*

**Statement.**
1. **Corrected Lemma 5.3 calculus (`AUD-05`, `AUD-06`).** Starting from the leading Melnikov splitting $M_{\mathrm{lead}}(q) = \frac{\mu\sigma_J}{2q}\sin\big((4J/q)^3\big)$ of `arXiv:2411.02761v1` Lemma 5.1 Eq. (5.1) (p. 34; tangency setup in Lemma 5.3, pp. 36–37, Eqs. (5.5)–(5.9)), with phase $\Phi(q) = 64 J^3 q^{-3}$:
   $$M_{\mathrm{lead}}'(q) = -\frac{\mu\sigma_J}{2q^2}\sin\Phi - \frac{96 J^3\mu\sigma_J}{q^5}\cos\Phi, \qquad M_{\mathrm{lead}}''(q) = -\frac{18432 J^6\mu\sigma_J}{q^9}\sin\Phi + O(q^{-6}).$$
   The coefficient $-18432 = -96\times 192$ is a factor $16 = 4^2$ larger in magnitude (with opposite sign and $J^6$ factor) than the $+1152\mu\sigma_J q^{-9}\sin(4^3 q^{-3})$ printed in `arXiv:2411.02761v1` Eq. (5.9) (which matches $96\times 12$, i.e. differentiating $4q^{-3}$ instead of $4^3 q^{-3}$). The quadratic Taylor coefficient $\beta_n = \frac{1}{2}\partial_{q^2}^2\delta_n$ has leading term $-9216 J^6\mu\sigma_J q^{-9}\sin\Phi$. The leading tangency condition $M_{\mathrm{lead}}(q_0) = C/q_0$, $M_{\mathrm{lead}}'(q_0) = -C/q_0^2$ reduces to $\cos\Phi(q_0) = 0$, $\sin\Phi(q_0) = +1$, i.e. $(4J/q_0)^3 = (2m + 1/2)\pi$ (at which $\delta_n'' = M_{\mathrm{lead}}'' - 2Cq_0^{-3} < 0$). Conversely, on odd-$k$ intervals $x \in (k\pi, (k+1/2)\pi)$ cited in printed Eq. (5.7), $\tan x > 0$ and $\sin x < 0$, contradicting both $\tan x = -48x < 0$ and $\sin x \to +1$ (e.g. at $x = 3.2\pi$).
2. **Parabolic renormalization windows and Hurwitz-zeta measure bound.** Around a fixed primary tangency $\mu_n$, `arXiv:2411.02761v1` Proposition 2.6 (p. 14, Remark 7), Lemma 6.1 (p. 39), and Lemma 6.2 (pp. 40–43; `AUD-11`) establish renormalized parameter windows $I_{n,T} = \phi_T([-2,2])$ with $\phi_T(\kappa) = \mu_n + \varepsilon_{*,T} + \alpha_T^2\kappa$, where $\varepsilon_{*,T} = c_0 T^{-2/3}(1 + O(T^{-1}))$ and $\alpha_T = c_1 T^{-5/3}(1 + O(a))$. Our **new** derivation from these scalings gives:
   - Window width: $W_T = 4\alpha_T^2 = 4c_1^2 T^{-10/3} = \Theta(T^{-10/3})$.
   - Inter-window spacing: $G_T = |\varepsilon_{*,T} - \varepsilon_{*,T+1}| = \frac{2}{3}|c_0|T^{-5/3} = \Theta(T^{-5/3})$.
   - Packing fraction: $W_T / G_T = \Theta(T^{-5/3}) \to 0$ (hence windows are strictly pairwise disjoint for all $T$ exceeding an explicit threshold; for the unit box with $|c_0| = \frac{1}{2}(\pi/16)^{2/3}$, $T_{\mathrm{disj}} = \big(\frac{16}{3}(\pi/16)^{2/3}\big)^{3/5} = 1.4236760948\dots$).
   - Exact tail sum: letting $S(T_0) = \sum_{T=T_0}^\infty T^{-10/3} = \zeta(10/3, T_0)$, the integral sandwich gives
     $$\frac{3}{7}T_0^{-7/3} < S(T_0) < T_0^{-10/3} + \frac{3}{7}T_0^{-7/3}.$$
     For $T_0 = 10$, $S(10) = 0.0022341759769776432549\dots$ and the unit-box total measure is $C_W S(10) = 0.0004532815452229070650\dots$ (with $C_W = \frac{16}{9}(\pi/16)^{4/3} = 0.2028853366\dots$).
   - **Zero relative Lebesgue density at $\mu_n$:** Setting $h = T_0^{-2/3}$ so $T_0 = h^{-3/2}$, the measure of $\bigcup_{T\ge T_0} I_{n,T}$ inside $[\mu_n - h, \mu_n + h]$ is $O(T_0^{-7/3}) = O(h^{7/2})$, giving relative Lebesgue density
     $$\frac{\mathrm{Leb}\big([\mu_n - h, \mu_n + h] \cap \bigcup_{T\ge T_0} I_{n,T}\big)}{2h} = O(h^{5/2}).$$
     Both parabolic and hyperbolic cascades satisfy $W_T \asymp G_T^2$, but a hyperbolic saddle ($\varepsilon_T \sim \lambda^{-T}$, $W_T \sim \lambda^{-2T}$) produces relative density $O(h^1)$: the parabolic slowdown suppresses local single-tangency density by an extra factor $h^{3/2}$ (e.g., $10^{-9}$ at $h = 10^{-6}$).
3. **Fractal exponents and non-overlapping double sum.** The center sequence $\{T^{-2/3} : T\ge 1\}$ has box-counting dimension $\dim_B = \frac{1}{1 + 2/3} = 3/5$. The critical convergence exponent of $\sum_{T\ge 1} W_T^s$ is $s_c = 3/10$. For a self-similar Moran–Hutchinson toy cascade with contractions $r_T = \frac{1}{4}T^{-10/3}$ ($T \ge T_{\min}$), the unique similarity dimension solving $\frac{1}{4^s}\zeta(10s/3, T_{\min}) = 1$ decreases monotonically from $0.4351885166$ ($T_{\min}=2$) to $0.3711164743$ ($T_{\min}=50$), always strictly between $3/10$ and $1$. Finally, if primary cascades around $\mu_n \sim n^{-2/3}$ (spacing $\sim n^{-5/3}$) impose non-overlapping cutoffs $T_0(n) \gtrsim n^{5/2}$, then $\sum_n T_0(n)^{-7/3} \asymp \sum_n n^{-35/6} < \infty$ with $\zeta(35/6) = 1.0196297321\dots$.

**Scope note.** Theorem 2 proves zero density for a *single* primary tangency cascade (and any sufficiently sparse non-overlapping union). It does **not** prove $\mathrm{Leb}(S_{\mathrm{GMP}}) = 0$ on $\mathcal{N}$, because higher-order secondary tangencies generated *inside* each window $I_{n,T}$ form a nested overlapping cascade across all scales.

---

## Theorem 3 — Exact Birkhoff Twist and Generic-Elliptic Measure of the Limiting Hénon Map

*Verified in `scripts/prove_theorem_3.py` $\to$ `data/results_t3.json`.*

Consider the limiting conservative Hénon map of `arXiv:2411.02761v1` Proposition 2.6 (p. 14, Eq. (2.18)):
$$H_\kappa(Q, P) = (P,\; \kappa - Q - P^2), \qquad \det DH_\kappa \equiv 1.$$
(All period-1 Birkhoff twist, Sturm root, generic-elliptic measure, and period-2 results below are **new**; `arXiv:2411.02761v1` Sec. 6.2, p. 43 only treats the hyperbolic fixed point $Z_{\kappa,T}$ with the sign typo flagged in `AUD-07`.)

**Statement.**
1. **Fixed points and period-1 elliptic window.** For $\kappa > -1$, the two fixed points are $Z_\pm = (P_\pm, P_\pm)$ with $P_\pm(\kappa) = -1 \pm \sqrt{1+\kappa}$ and $\mathrm{tr}\,DH_\kappa(Z_\pm) = 2 \mp 2\sqrt{1+\kappa}$. (Sec. 6.2, p. 43 of `arXiv:2411.02761v1` prints $1-\kappa$ instead of $1+\kappa$ twice, leaving fixed-point residual $2\kappa$; see `AUD-07`.) Thus $Z_+$ is elliptic precisely on $\kappa \in (-1, 3)$ (length $4$), parametrized by $c = \cos\theta = 1 - \sqrt{1+\kappa} \in (-1, 1)$, $s = \sin\theta = \sqrt{1-c^2} > 0$, $\kappa = c^2 - 2c$. Its strong resonances through order $4$ are:
   $$\kappa_{1:1} = -1, \quad \kappa_{1:4} = 0, \quad \kappa_{1:3} = \frac{5}{4}, \quad \kappa_{1:2} = 3.$$
2. **Exact first Birkhoff twist coefficient.** Normalizing linearly to area-preserving rotation coordinates $\Delta Q = x_n/\sqrt{s}$, $\Delta P = (c x_n - s y_n)/\sqrt{s}$ and setting $z = x_n + i y_n$, $H_\kappa$ becomes $z' = \lambda z + \frac{i}{4s^{3/2}}(\lambda z + \bar\lambda \bar z)^2$ ($\lambda = e^{i\theta}$). Performing the quadratic near-identity elimination $z = \zeta + H_2(\zeta, \bar\zeta)$ gives $h_{ij} = g_{ij}/(\lambda^{i-j} - \lambda)$. Because $\zeta' = \lambda\zeta + O(|\zeta|^3)$, the term $H_2(\zeta', \bar\zeta') = H_2(\lambda\zeta, \bar\lambda\bar\zeta) + O(|\zeta|^4)$ contributes **zero** at $O(|\zeta|^3)$, yielding the exact coefficient
   $$c_{21} = 2g_{20}h_{11} + g_{11}(h_{20} + \bar h_{11}) + 2g_{02}\bar h_{20},$$
   and hence, writing $\mathrm{Arg}(\zeta'/\zeta) = \theta + \omega_1(\kappa)|\zeta|^2 + O(|\zeta|^3)$,
   $$\omega_1(\theta) = \mathrm{Im}\!\left(\frac{c_{21}}{\lambda}\right) = -\frac{4c + 1}{8\,s^2(1-c)(1+2c)}.$$
   (SymPy proves the exact rational identity $\frac{c_{21}}{i\lambda}\cdot 16 s^3 = -\frac{2i(\lambda+1)(2\lambda^2+\lambda+2)}{(\lambda-1)(\lambda^2+\lambda+1)}$ in $\mathbb{Q}(\lambda)$, verified against $\omega_1(\theta)$ at 14 exact Pythagorean triples and 6 irrational angles to $< 10^{-50}$, against an independent 80-dps Arb numerical 3-jet solver across 7 $\kappa$-values to max relative error $6.594\times 10^{-29}$, and against an independent ISO C++17 direct 100,000-iterate orbital phase-advance measurement at $\kappa = 2.0, r = 3\times 10^{-3}$.)
3. **Unique twistless zero and full generic-elliptic measure.** The numerator $P(c) = -(4c+1)$ has Sturm root count $1$ on $(-1,1)$: the unique simple nonresonant twistless zero is the exact dyadic point
   $$c_{\mathrm{twist}} = -\frac{1}{4}, \qquad \kappa_{\mathrm{twist}} = \left(-\frac{1}{4}\right)^2 - 2\left(-\frac{1}{4}\right) = \frac{9}{16} = 0.5625,$$
   with transverse derivative $\left.\frac{d\omega_1}{d\kappa}\right|_{\kappa=9/16} = \frac{-4}{75/16}\cdot\left(-\frac{2}{5}\right) = \frac{128}{375} = 0.3413333333\dots$ (Arb-certified nonzero). Removing the 3 isolated points $\{0, 9/16, 5/4\}$ from $(-1, 3)$ leaves **Lebesgue measure $4$ ($100\%$ of $[-1,3]$)** and inside the renormalization box $[-2, 2]$ leaves **Lebesgue measure $3$ ($75\%$ of $[-2,2]$)**; on $[-2, -1)$, $H_\kappa$ has no real fixed points.
4. **Period-2 elliptic bubble.** Solving $H_\kappa^2(Q,P) = (Q,P)$ with $Q\ne P$ yields $Q+P = 2$, $QP = 4-\kappa$, i.e. $1 \pm \sqrt{\kappa - 3}$ for $\kappa \ge 3$, with $\mathrm{tr}\,DH_\kappa^2 = 14 - 4\kappa$. This orbit is elliptic on $\kappa \in (3, 4)$ (length $1$), with order-4 resonances at $1:1 \to 3$, $1:4 \to 7/2$, $1:3 \to 15/4$, $1:2 \to 4$. An 80-dps Arb Birkhoff 3-jet sweep across $(3,4)$ isolates a unique nonresonant twistless zero enclosed at $\kappa_{\mathrm{twist}}^{(2)} = 3.600000000000000000000000$ (ball radius $1.939\times 10^{-30}$, $\mathrm{tr}\,DH_\kappa^2 = -0.4$).
5. **Persistence under $O(T^{-2/3})$ perturbation.** Because $\omega_1'(9/16) \ne 0$ and the resonances are simple, Proposition 2.6's $O(T^{-2/3})$ perturbation shifts each excluded point by $O(T^{-2/3})$ while preserving generic ellipticity on a subset of $\phi_T([-1, 2])$ whose relative measure is $1 - O(T^{-2/3})$ (and any countable union of point exclusions has measure $0$).

---

## Theorem 4 — Gorodetski Lateral-Thickness Bounds and $\boldsymbol{\Pi}_2^0$ Measure Independence

*Verified in `scripts/prove_theorem_4.py` $\to$ `data/results_t4.json`.*

**Statement.**
1. **Certified thickness-dimension equation.** For two Cantor sets of thicknesses $\tau_L, \tau_R > 0$, Gorodetski ([arXiv:1007.1474](https://arxiv.org/abs/1007.1474), *Commun. Math. Phys.* **309**, 155–192, 2012, Props. 2 & 4) defines the unique root $d(\tau_L, \tau_R) \in (0, 1)$ of
   $$\tau_L^d + \tau_R^d = (1 + \tau_L + \tau_R)^d.$$
   By SymPy (reproducing Gorodetski's Remark 1, p. 8, Prop. 4, p. 9, and Remark 2, p. 9; `AUD-09`), $\tau_L = \tau_R = \tau$ reduces identically to the classical Newhouse–Palis–Takens formula $\ln 2 / \ln(2 + 1/\tau)$; strict concavity of $x\mapsto x^d$ for $d\in(0,1)$ yields $d(\tau_L,\tau_R) > \max\!\big(\frac{\ln(1+\tau_R/(1+\tau_L))}{\ln(1+(1+\tau_R)/\tau_L)},\, \tau_L\leftrightarrow\tau_R\big)$; and Remark 2's limit ($\tau_R = \epsilon^{-1}, \tau_L = \epsilon^\nu$, $\epsilon \to 0^+$) yields $1/(1+\nu)$ ($3/4$ at $\nu=1/3$, $10/11$ at $\nu=1/10$). **New here:** using 120-dps internal interval-Newton certification (reported at 80 dps), all 9 grid points satisfy residuals $\le 6.653\times 10^{-81}$, including:
   - $(\tau_L,\tau_R)=(1,1)$: $d = 0.63092975357145743710\dots$ (Prop. 4 LB $0.3690702464\dots$, gap $0.26186$)
   - $(10, 0.5)$: $d = 0.73998197441561604889\dots$ (Prop. 4 LB $0.6496206936\dots$)
   - $(100, 100)$: $d = 0.99285590394896308515\dots$ ($2d = 1.9857118079\dots$)
   - $(10^6, 0.1)$: $d = 0.86054750011891837197\dots$
   - $(10^{12}, 0.05)$: $d = 0.90389196759805622239\dots$

   In the Hénon regime $\tau_L = \frac{1}{4}h^{-1}$, $\tau_R = \frac{1}{200}h^\nu$ (Gorodetski Eq. (37), setting $C_0 = 1$), the product lower bound $2d$ approaches $2/(1+\nu)$ very slowly: even at $\nu = 0.02$ and $h = 10^{-24}$ ($\tau_L = 2.5\times 10^{23}$, $\tau_R = 1.655656\times 10^{-3}$), $2d = 1.7911416395$ (deficit $0.20886$ below $2$), well below the asymptotic ceiling $2/1.02 = 1.9607843137$. Reaching $\dim_H(\Lambda) > 2 - 1/m$ requires *iterated* large-$m$ renormalizations with $\nu_m \to 0$ and doubly tiny $h_m$.
2. **Borel $\boldsymbol{\Pi}_2^0$ complexity implies zero measure constraint.** Both
   $$S_{\mathrm{dim}} = \bigcap_{m\ge 1}\{\mu \in \mathcal{N} : \exists\text{ basic set }\Lambda \subset H_\mu,\; \dim_H(\Lambda) > 2 - 1/m\}$$
   and $S_{\mathrm{ell}} = \bigcap_{s,m\ge 1} R_{s,m}$ (open conditions over countable continuation intervals and $1/m$-neighborhoods) are $\boldsymbol{\Pi}_2^0$ (dense $G_\delta$) sets, so $S_{\mathrm{GMP}} = S_{\mathrm{dim}} \cap S_{\mathrm{ell}}$ is $\boldsymbol{\Pi}_2^0$. To certify constructively that $\boldsymbol{\Pi}_2^0$ topology alone places **zero** restriction on Lebesgue measure, let $G_0 = \bigcap_{m\ge 1} \bigcup_{k\ge 1} B(q_k, 2^{-k-m-1}) \cap (0,1)$ (where $\{q_k\}$ enumerates $\mathbb{Q}\cap(0,1)$), which is dense $G_\delta$ with $\mathrm{Leb}(G_0) = 0$. For any $m^* \in (0,1)$, set $\eta = 2(1 - m^*) \in (0,2)$ and build the Smith–Volterra–Cantor set $K = \mathrm{SVC}(\eta)$ removing at stage $k\ge 1$ an open middle interval of length $\eta 4^{-k}$ from each of $2^{k-1}$ intervals (total removed $\sum_{k=1}^\infty 2^{k-1}\eta 4^{-k} = \eta/2 = 1-m^*$, so $\mathrm{Leb}(K) = m^*$, and remaining length $L_k = 2^{-k}(1 - \frac{\eta}{2}(1-2^{-k})) > 0$ at every stage, verified through stage $50$). Setting $W_m = (N_{1/m}(K) \cup U_m)\cap(0,1)$ gives decreasing open dense sets whose intersection is $G_{m^*} = K \cup G_0$ (a dense $G_\delta$ set with exact measure $m^* = \mathrm{Leb}(K) \le \mathrm{Leb}(G_{m^*}) \le \mathrm{Leb}(K) + \mathrm{Leb}(G_0) = m^*$). Together with $G_0$ ($m^*=0$) and $(0,1)\setminus\mathbb{Q}$ ($m^*=1$), witnesses span $\{0, 0.25, 0.5, 0.75, 0.99, 1\}$.

---

## Theorem 5 — Exact Area-Preserving Shilnikov-plus-Fold Model

*Verified in `scripts/prove_theorem_5.py` $\to$ `data/results_t5.json`.*

Following the renormalization composition of `arXiv:2411.02761v1` Section 6 (Eq. (6.1), Lemma 6.1, Lemma 6.2, Eq. (6.8), pp. 39–43; using the corrected off-diagonal $\gamma = (\tilde a/a)^3$ from Theorem 1 and noting the Eq. (6.8) $Q\to P$ slip in `AUD-07`), we construct a **new exact numerical realization** by composing the exact Newton-inverted McGehee–Kepler Shilnikov map $\Psi_T^{s,u}$ (inverting $I(\xi,\eta,s^*) = T$ via 80-dps Newton iteration, no asymptotic truncation) with the asymmetric canonical quadratic fold
$$\Psi_{\mathrm{glob},\varepsilon}(x,\, \tilde a + y) = \big(a + c y,\; \varepsilon + d x - y^2\big), \qquad a = 1,\;\tilde a = \frac{5}{4},\; c = -\left(\frac{a}{\tilde a}\right)^3 = -\frac{64}{125} = -0.512,\; d = 1.$$
By Theorem 1, $\gamma_{\mathrm{asym}} = (\tilde a / a)^3 = 125/64 = 1.953125$, so $-cd\gamma_{\mathrm{asym}} = 1$ identically. Solving the exact Lemma 6.1 fixed-point and vertical-tangency system $(\xi_*, \eta_*, \varepsilon_*)$ across $T \in \{10, 20, 40, 80, 160, 320, 640, 1280, 2560\}$ yields:

| Quantity | Measured Slope ($T = 640 \to 2560$) | Theoretical Exponent | $T=640$ | $T=2560$ |
| --- | --- | --- | --- | --- |
| Window width $W_T = 4\alpha_T^2$ | $3.330447$ | $10/3 \approx 3.333333$ | $1.4977\times 10^{-11}$ | $1.4801\times 10^{-13}$ |
| Spacing $G_T = \|\varepsilon_{*,T}-\varepsilon_{*,T+1}\|$ | $1.658621$ | $5/3 \approx 1.666667$ | $9.3094\times 10^{-7}$ | $9.3397\times 10^{-8}$ |
| Packing fraction $W_T / G_T$ | $1.671826$ | $5/3 \approx 1.666667$ | $1.6088\times 10^{-5}$ | $1.5848\times 10^{-6}$ |
| Determinant error $\|\det D\Psi_{\varepsilon_*,T} - 1\|$ | $0.660604$ | $2/3 \approx 0.666667$ | $1.502\times 10^{-2}$ | $6.011\times 10^{-3}$ |
| $1:3$ resonance shift $\|\kappa_{1:3}-5/4\|$ | $0.658535$ | $2/3 \approx 0.666667$ | $6.077\times 10^{-3}$ | $2.439\times 10^{-3}$ |
| $1:4$ resonance shift $\|\kappa_{1:4}\|$ | $0$ (exact pin) | $\le 2/3$ | $5.605\times 10^{-46}$ | $5.605\times 10^{-46}$ |
| Twist relative error at $\kappa = 2.0$ | $0.658980$ | $2/3 \approx 0.666667$ | $1.634\times 10^{-2}$ | $6.554\times 10^{-3}$ |

The $1:4$ resonance shift vanishes identically ($\le 5.605\times 10^{-46}$ across all $T$) because the Lemma 6.1 tangency condition sets $\mathrm{tr}\,D\Psi_{\varepsilon_*,T}(\xi_*,\eta_*) = 0$ directly at $\kappa = 0$. Using the exact area-rescaling conjugacy factor $\alpha_T^2 |c| = \alpha_T^2 \cdot \frac{64}{125}$, the finite-$T$ Birkhoff twist coefficient $\omega_1(\kappa = 2.0, T)$ converges monotonically from $-0.520039$ ($T=10$) through $-0.635506$ ($T=640$) to $-0.641831$ ($T=2560$) toward the exact Hénon limit $\omega_1^H(2.0) = -0.64606472914438062244\dots$ (Theorem 3). On $T = 10\dots 39$, all 30 consecutive windows are strictly disjoint with minimum gap-to-half-width-sum ratio $57.344323$, direct total measure $6.2490905497\times 10^{-5}$, and analytic Hurwitz-zeta sum $7.6048023930\times 10^{-5}$ over $T \in [10,\infty)$.

---

## Literature Context Matrix

| Reference | System | Object | Lebesgue Measure | Hausdorff Dimension |
| --- | --- | --- | --- | --- |
| Wang (1990) | Dissipative linear horseshoe | Inf. many simple sinks | $0$ | $(0, 1/2)$ |
| De Simoi (2013), [arXiv:1107.3518](https://arxiv.org/abs/1107.3518) | Standard map (large $K$) | Inf. many cyclicity-1 elliptic islands | $0$ | $\ge 1/4$ |
| Berger & De Simoi (2016), [arXiv:1404.2308](https://arxiv.org/abs/1404.2308) | Dissipative $C^{24}$ unfolding | Inf. many sinks (all cyclicities) | open | $\ge 1/2$ |
| Berger & Turaev (2025), [arXiv:2507.11375](https://arxiv.org/abs/2507.11375) | $C^\infty$ multi-param symp. w/ elliptic pt | Superexp. $\mathrm{Per}_k$, universality, max emergence | full (Kolmogorov-typical family pert.) | full |
| Garrido, Martín & Paradela (2025), [arXiv:2411.02761](https://arxiv.org/abs/2411.02761) | RPC3BP (1-param mass ratio $\mu$) | $\dim_H H(O,P_\mu)=2$ & gen. elliptic accum. | **open** (Thm 1.3 proves residual only) | open |
| This work (`PC-1588` partial result) | Exact Shilnikov-fold model & $H_\kappa$ | Single-tangency cascade $I_{n,T}$ & gen. elliptic | $0$ density $O(h^{5/2})$; sum $\le C T_0^{-7/3}$; full $S_{\mathrm{GMP}}$ **open** | $s_c=3/10$ (1-level); $\dim_B$ centers $=3/5$ |

---

## Primary-Source Audit Summary

The dynamic audit (`scripts/audit_literature.py` $\to$ `data/audit_report.json`) inspects 9 local primary-source PDFs (kept strictly outside the repository, never redistributed) and executes 11 symbolic/numerical checks (`5` `PASS`, `6` `FLAGGED`, zero hardcoded booleans). In addition to the PNG-verified errata `AUD-04`–`AUD-08` and journal-year update `AUD-10` tabulated in `README.md`:
- `AUD-02` (Sec. 2.2.1, pp. 10–11) and `AUD-03` (proof of Lemma 4.5, p. 33) were flagged initially by plain-text extraction (`txtwrite`), but visual inspection of rendered page PNGs confirmed the original PDFs print the exact fraction bar/numerator $q(t)=q/(1+3q^3 t)^{1/3}$ (p. 10), matrix $A$ (p. 10), limit vector $(-3,5)/\sqrt{34}$ (p. 11), and outer $1/8$ parentheses in $G(\sigma)$ (p. 33), so neither was falsely reported as an erratum; Theorem 1 explicitly attributes both to `arXiv:2411.02761v1`.
- On `arXiv:2411.02761v1` p. 43 PNG, Eq. (6.8) additionally prints $(-cd\gamma Q, \kappa - Q - P^2) + O(T^{-2/3})$ with $Q$ instead of $P$ in the first component (a notation slip relative to the limiting conservative Hénon map $(Q, P) \mapsto (P, \kappa - Q - P^2)$ used immediately below in Sec. 6.2, with $-cd\gamma = 1 + O(T^{-2/3})$).
- On p. 46 PNG, Eq. (B.2) writes $r_h(u)$ instead of $z_h(u)$ (minor notation carryover from Lemma A.1).

## Independent ISO C++17 Cross-Check

Compiling `cpp/crosscheck.cpp` with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` (zero external dependencies) and comparing via `scripts/compare_cpp.py` against the 80-dps Arb JSON outputs gives:
- `T1`: `4.91e-14` (64-panel 16-pt Gauss–Legendre $G(\sigma)$, 12,000-step RK4 $\Lambda$-lemma angle)
- `T2`: `1.39e-15` (Hurwitz $\zeta(10/3, T_0)$ for $T_0 = 10, 100, 1000$ via cutoff $10^4$ + Euler–Maclaurin tail)
- `T3_jet`: `7.62e-08` (independent finite-difference 3-jet Birkhoff normal form at $\kappa = -0.6, 0.3, 1.7, 2.0, 2.4$)
- `T3_orb`: `1.35e-05` (direct 100,000-iterate orbital phase-advance measurement at $\kappa = 2.0, r = 3\times 10^{-3}$: $-0.646073$ vs. exact $-0.646065$)
- `T4`: `1.50e-16` (Gorodetski thickness roots using `std::log1p`/`std::expm1` at $(100,100)$, $(10,0.5)$, and $(10^6,0.1)$)
- `T5`: `3.54e-13` (exact Shilnikov-plus-fold Lemma 6.1 fixed point, $\gamma$, and window width $W_T$ at $T = 320, 640$)
