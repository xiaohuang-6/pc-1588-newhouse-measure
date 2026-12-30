# PC-1588: Lebesgue Measure of Newhouse Parameters for the Homoclinic Class at Infinity

**Status: Partial result** toward OpenRSI Physics Commons problem [`PC-1588` (`PC-001588`)](https://openrsi.foundation/openrsi-physics/commons/p/PC-001588/).

For the planar circular restricted three-body problem (RPC3BP) with mass ratio $0 < \mu \le 1/2$ and sufficiently large fixed Jacobi constant $J$, Garrido, Martín, and Paradela (*arXiv:2411.02761v1*, Nov 2024; published *Commun. Math. Phys.* **406**, 173, July 2025, DOI `10.1007/s00220-025-05299-1`) prove in Theorem 1.3 that inside their Newhouse domain $\mathcal{N} \subset (0, 1/2)$ there is a **residual (dense $G_\delta$)** subset $S_{\mathrm{GMP}} \subset \mathcal{N}$ for which the homoclinic class at infinity $H_\mu = \overline{\{\text{transverse homoclinic points to } O\}}$ simultaneously:
1. contains hyperbolic basic sets of Hausdorff dimension arbitrarily close to $2$, and
2. is accumulated by elliptic periodic points that are nonresonant through order $4$ with nonzero first Birkhoff twist coefficient $\omega_1 \ne 0$.

Determining the exact 1D Lebesgue measure $\mathrm{Leb}(S_{\mathrm{GMP}})$ in $\mathcal{N}$ remains **strictly open** (confirmed through post-2024 literature including Berger & Turaev, *arXiv:2507.11375*, July 2025, and Berger's ICM 2026 survey preprint *arXiv:2510.12929*, Oct 2025).

This repository delivers **five certified analytical and numerical theorems** (`SymPy 1.14.0`, `python-flint 0.9.0` 80-dps Arb balls, `mpmath 1.4.1`), an **independent zero-dependency ISO C++17 cross-check** (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`; `T1=4.91e-14`, `T2=1.39e-15`, `T3_jet=7.62e-08`, `T3_orb=1.35e-05`, `T4=1.50e-16`, `T5=3.54e-13`), a **dynamic primary-source audit** (`12` computed checks, `6` flagged errata/metadata updates, `10` manually inspected PDFs — zero PDFs or `.tex` files redistributed), and a **36-test adversarial tamper suite** (including Revision 1 and Revision 2 prior-art attribution & case-dichotomy regression tests).

## Theorem Summary

| Theorem | Script / Data | Core Certified Result |
| --- | --- | --- |
| **T1** | `scripts/prove_theorem_1.py` / `data/results_t1.json` | **Reproduced & verified from `arXiv:2411.02761v1`:** McGehee pullback $-2^{7/2}/(q+p)^3$ and Kepler core $-qp$ (Lemma 2.2, p. 9; `AUD-01`); $\Lambda$-lemma failure computation — same matrix $A=[[-4,-3],[0,1]]$, $q(t)=q/(1+3q^3 t)^{1/3}$, and limit vector $(-3,5)/\sqrt{34}$ (Sec. 2.2.1, pp. 10–11; `AUD-02`); closed-form Shilnikov transit integral $G(\sigma)$ and leading $e^{\mp 3\sigma}$ tails (proof of Lemma 4.5, p. 33; `AUD-03`). **New / corrected here:** explicit centrifugal $J^2(q+p)^4/32$, dipole cancellation, and $O_6$ quadrupole verification; Sitnikov sign fixes & exact $O_6$ coeff (`AUD-08`); explicit $v(s)$, $s(t)$, 80-dps angle $\arctan(3/5) = 30.963756532073521417\dots^\circ$, and C++17 RK4 check; higher-order $G(\sigma)$ tails ($\pm\frac{3}{5}e^{\mp 5\sigma}\mp\frac{6}{7}e^{\mp 7\sigma}$) & 80-dps quadrature check (`4.617e-71`); and **corrected off-diagonal partials** $\partial_\xi x_T \propto \xi^{-4}\eta^{-1}$, $\partial_\eta y_T \propto \xi^{-1}\eta^{-4}$ replacing printed $(\xi\eta)^{-5/2}$ (`AUD-04`) |
| **T2** | `scripts/prove_theorem_2.py` / `data/results_t2.json` | Building on `arXiv:2411.02761v1` Lemma 5.1/5.3, Lemma 5.4, Prop. 2.6, and Lemmas 6.1–6.2 (`AUD-11`), **new / corrected:** Lemma 5.3 differentiation ($-18432 J^6 \mu \sigma_J q^{-9}\sin((4J/q)^3)$, factor $16 = 4^2$ above printed $1152$, odd-quadrant contradiction in Eq. (5.7); `AUD-05`, `AUD-06`); unconditional $W_T = 4\alpha_T^2 = \Theta(T^{-10/3})$, Hurwitz-zeta tail $\sum_{T\ge T_0} T^{-10/3} \sim \frac{3}{7}T_0^{-7/3}$, and $s_c = 3/10$; two-term Lemma 6.1 center expansion ($c_0, c_2$, noting $c_0 \ne 0$ is **not** proved for RPC3BP $\mu_n$ in Lemma 6.1): **Case 1** ($c_0\ne 0$): $G_T=\Theta(T^{-5/3})$, density $O(h^{5/2})$, $\dim_B=3/5$, $\zeta(35/6)$; **Case 2** ($c_0=0,c_2\ne 0$, incl. symmetric pure fold): $G_T=\Theta(T^{-7/3})$, density $\Theta(h^{3/4})$, $\dim_B=3/7$, $\zeta(35/12)$; **Case 3** (general $\gamma_0\in[2/3,7/3)$): density $O(h^{7/(3\gamma_0)-1})$ |
| **T3** | `scripts/prove_theorem_3.py` / `data/results_t3.json` | **Known & verified (novelty withdrawn for period-1 twist, $\kappa=9/16$, and measure):** Dullin, Meiss & Sterling (`arXiv:chao-dyn/9901025v1`, Sec. 3.1, pp. 17–18; `AUD-12`), crediting Moser (1994, *Math. Z.* **216**, 417–430), give the conjugate map $(x,y)\mapsto(y-k+x^2,-x)$, equivalent twist $\tau_0 = \omega_1/\pi$, and unique twistless zero $k=9/16$; measure `4` in `[-1,3]` (`100%`) and `3` in `[-2,2]` (`75%`) follow immediately. **Auxiliary checks / notes:** `arXiv:2411.02761v1` Sec. 6.2 sign typo (`AUD-07`), exact $\omega_1'(9/16)=128/375$ & Sturm count `1`, Arb 3-jet & 100k-iterate C++17 orbital checks, and period-2 elliptic bubble $(3,4)$ twistless zero $\approx 3.6000000000$ |
| **T4** | `scripts/prove_theorem_4.py` / `data/results_t4.json` | Verifying Gorodetski (`arXiv:1007.1474v1`, Props. 2 & 4, Remarks 1 & 2, Eq. (37); `AUD-09`), **new:** certified 80-dps (internal 120-dps Newton box) roots of $\tau_L^d + \tau_R^d = (1+\tau_L+\tau_R)^d$ (residuals $\le 6.653\times 10^{-81}$), Hénon scaling (with $C_0=1$) showing $2d = 1.7911416395$ (deficit $0.20886$) even at $\nu = 0.02, h = 10^{-24}$; exact $\boldsymbol{\Pi}_2^0$ (dense $G_\delta$) classification of $S_{\mathrm{GMP}}$ with 6 constructive Smith–Volterra–Cantor witnesses achieving every Lebesgue measure in $\{0, 0.25, 0.5, 0.75, 0.99, 1\}$ |
| **T5** | `scripts/prove_theorem_5.py` / `data/results_t5.json` | Following `arXiv:2411.02761v1` Sec. 6 (Eq. (6.1), Lemmas 6.1–6.2, Eq. (6.8)), **new numerical realization:** exact area-preserving Shilnikov-plus-fold model — **Case 1 asymmetric** $(a,\tilde a)=(1,5/4), c=-64/125, d=1, c_0=C/5>0$ over $T=10\dots 2560$ ($W_T\propto T^{-3.330447}$, $G_T\propto T^{-1.658621}$, $W_T/G_T\propto T^{-1.671826}$, $\det$ error $\propto T^{-0.660604}$, $\Delta\kappa_{1:3}\propto T^{-0.658535}$, $\Delta\kappa_{1:4}\equiv 0$, rescaled $\omega_1(\kappa=2,T)\to -0.6460647291$, $T=10\dots 39$ disjoint with min ratio $57.344323$) plus **Case 2 symmetric** $(a,\tilde a)=(1,1), b=0, c=-1, d=1, c_0=0, c_2=-C^2$ over $T=100\dots 6400$ ($\varepsilon_{*,T}\propto T^{-4/3}, G_T\propto T^{-7/3}, W_T/G_T\propto T^{-1}$) |

## Primary-Source Audit Highlights (`data/audit_report.json`)

Every audit entry evaluates a live SymPy / 80-dps Arb check against visually inspected PDF pages (`0` hardcoded `verified`/`confirmed` booleans). Summary: `12` computed checks (`6` `PASS`, `6` `FLAGGED`), `10` `manual_reading_only` papers, `0` redistributed PDFs.

| ID | Source & Location | Status | Finding |
| --- | --- | --- | --- |
| `AUD-01` | `2411.02761v1` Lemma 2.2, p. 9 | PASS | Pullback $-2^{7/2}/(q+p)^3$ and Kepler core $-qp$ exact |
| `AUD-02` | `2411.02761v1` Sec. 2.2.1, pp. 10–11 | PASS | PNG confirms $q(t)=q/(1+3q^3 t)^{1/3}$, $A$ (p. 10), and limit $(-3,5)/\sqrt{34}$ (p. 11) are exact (not an erratum; text extraction dropped numerator); attributed in T1 |
| `AUD-03` | `2411.02761v1` proof of Lemma 4.5, p. 33 | PASS | PNG confirms outer $1/8$ wraps both terms in $G(\sigma)$; $G(+\infty)=\pi/16$ exact; attributed in T1 |
| `AUD-04` | `2411.02761v1` Prop. 2.4 Eqs. (2.15),(2.17), p. 13 vs p. 34 | FLAGGED | Prints $(\xi\eta)^{-5/2}$ instead of $\xi^{-4}\eta^{-1}$ / $\xi^{-1}\eta^{-4}$; ratio $(\eta/\xi)^{3/2}$ ($83.7\%$ off-diagonal error at $(0.45,0.30)$) |
| `AUD-05` | `2411.02761v1` Lemma 5.3 Eq. (5.7), p. 37 | FLAGGED | Mixes $4$ vs $4^3=64$, drops $J^3,\sigma_J$, and $-\sin/(2q^2)$; odd-$k$ quadrant $[k\pi,(k+1/2)\pi]$ has $\tan x>0,\sin x<0$ contradicting $-48x<0$ and $\sin\to +1$ |
| `AUD-06` | `2411.02761v1` Lemma 5.3 Eqs. (5.6),(5.9), pp. 36–37 | FLAGGED | Prints $+1152\mu\sigma_J q^{-9}\sin$ instead of $-18432\mu\sigma_J J^6 q^{-9}\sin$ (factor $16=4^2$, sign, $J^6$); $\beta_n$ also omits $\frac{1}{2}$ and $\sigma_J$ |
| `AUD-07` | `2411.02761v1` Sec. 6.2, p. 43 | FLAGGED | Prints $1-\kappa$ instead of $1+\kappa$ twice in $Z_{\kappa,T}$ and $\lambda$ (residual $2\kappa$). Sec. 6 Eq. (6.8) also prints $-cd\gamma Q$ instead of $P$ in the first component |
| `AUD-08` | `2411.02761v1` Appendix B, p. 46 | FLAGGED | Sitnikov $K_\epsilon = +qp + O_6$ and pullback $+4/x^3$ both omit the minus sign |
| `AUD-09` | `1007.1474v1` Prop. 2 & 4, pp. 8–9 | PASS | Lateral-thickness concavity inequality verified strictly across grid |
| `AUD-10` | Catalogue vs *CMP* metadata | FLAGGED | Preprint v1 posted 5 Nov 2024; journal volume is *Commun. Math. Phys.* **406**, 173 (July 2025), DOI `10.1007/s00220-025-05299-1` |
| `AUD-11` | `2411.02761v1` Prop. 2.6 & Lemma 6.2, pp. 14, 40–43 | PASS | $\alpha = O(T^{-5/3}) \implies W_T = 4\alpha^2 = O(T^{-10/3})$, tail $O(T_0^{-7/3})$ unconditionally; density $O(h^{5/2})$ for $c_0\ne 0$ or $O(h^{3/4})$ for $c_0=0,c_2\ne 0$ |
| `AUD-12` | `chao-dyn/9901025v1` Sec. 3.1, pp. 17–18 | PASS | PNG confirms conjugate map $(x,y)\mapsto(y-k+x^2,-x)$, $\tau_0 = \omega_1/\pi$, and $k=9/16$ crediting Moser (1994, *Math. Z.* **216**, 417–430); minor prose exponent typo `1/4` vs `1/2` in $\omega$ |

## Reproduction

```bash
./verify.sh
```

`verify.sh` refuses `PYTHONOPTIMIZE != 0` (exit `2`), executes Theorems 1–5 and the dynamic literature audit, compiles and runs the zero-dependency ISO C++17 cross-check (`-std=c++17 -O2 -Wall -Wextra -Werror`) and compares against all JSON outputs, runs the 36-test adversarial tamper suite (`tests/test_tamper.py`), checks `manifest.json` SHA-256 digests, checks Markdown math/header/leak hygiene (`scripts/check_docs.py`), and asserts zero `.pyc`, `.pyo`, `.pdf`, or `.tex` files inside the repository.

If you have downloaded the 10 referenced arXiv PDFs locally outside the repository, set `PC1588_SOURCES_DIR=/path/to/pdfs` before running `verify.sh` to print local byte counts and SHA-256 prefixes to stdout (`data/audit_report.json` stays byte-identical regardless of `PC1588_SOURCES_DIR`).

## Repository Layout

- `proof.md` — self-contained proofs of Theorems 1–5, open-problem boundary, and audit details
- `log.md` — chronological provenance log of all bugs caught and resolved
- `scripts/` — `guard.py`, `prove_theorem_1.py`–`prove_theorem_5.py`, `audit_literature.py`, `compare_cpp.py`, `verify_manifest.py`, `check_docs.py`
- `cpp/crosscheck.cpp` — independent zero-dependency ISO C++17 cross-check (including 100k-iterate Hénon orbital twist measurement)
- `tests/test_tamper.py` — 36 adversarial tamper, attribution-regression, case-dichotomy, and invariant-rejection tests
- `data/` — deterministic canonical JSON outputs (`results_t1.json`–`results_t5.json`, `audit_report.json`, `cpp_crosscheck.json`)
- `trace/events.jsonl` — redacted `pc-trace/1` provenance trajectory
- `manifest.json` — SHA-256 digest manifest of all repository files

## License

Code is licensed under **Apache-2.0**; prose, proofs, and derived data tables are licensed under **CC BY 4.0**. See `LICENSE`. No third-party PDFs or `.tex` sources are redistributed.
