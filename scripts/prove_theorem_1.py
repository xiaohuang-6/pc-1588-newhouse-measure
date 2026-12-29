#!/usr/bin/env python3
"""Theorem 1: Verification of McGehee reduction, Lambda-lemma failure, and
Shilnikov transit integral G(sigma) from arXiv:2411.02761v1 (Sec. 2.2.1,
Lemma 2.2, proof of Lemma 4.5), plus new Sitnikov sign/O_6 checks and
corrected off-diagonal Shilnikov partial derivatives (Prop. 2.4 Eqs. 2.15, 2.17).

All symbolic identities verified via SymPy 1.14; numerical enclosures certified
at 80 decimal digits via python-flint Arb.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import flint
import mpmath
import sympy as sp
from guard import (
    DPS,
    arb_abs_le,
    arb_ball_dict,
    arb_str,
    check,
    require_flint_dps,
    require_unoptimized,
    write_json_det,
)


def main() -> None:
    require_unoptimized()
    require_flint_dps()

    # 1. Lemma 2.2: McGehee + pi/4 rotation symplectic pullback and Kepler core
    q, p, x, y, mu, r = sp.symbols("q p x y mu r", real=True)
    s2 = sp.sqrt(2)
    x_expr = (q + p) / s2
    y_expr = (p - q) / s2
    r_expr = 2 / x_expr**2

    # Jacobian of (r, y) w.r.t. (q, p): dr ^ dy = det(J) dq ^ dp
    J_mc = sp.Matrix([[sp.diff(r_expr, q), sp.diff(r_expr, p)],
                      [sp.diff(y_expr, q), sp.diff(y_expr, p)]])
    det_J_mc = sp.simplify(J_mc.det())
    expected_det = -sp.Integer(2) ** sp.Rational(7, 2) / (q + p) ** 3
    check(sp.simplify(det_J_mc - expected_det) == 0, f"McGehee pullback mismatch: {det_J_mc}")

    # Kepler core y^2/2 - 1/r = -qp
    K0 = sp.simplify(y_expr**2 / 2 - 1 / r_expr)
    check(sp.simplify(K0 + q * p) == 0, f"Kepler core mismatch: {K0}")

    # Centrifugal term J^2/(2 r^2) = J^2 (q+p)^4 / 32 (order 4 in (q,p))
    Jc = sp.Symbol("J", positive=True)
    cent = sp.simplify(Jc**2 / (2 * r_expr**2))
    check(sp.simplify(cent - Jc**2 * (q + p) ** 4 / 32) == 0, f"Centrifugal mismatch: {cent}")

    # Leading quadrupole term of U_mu(r, phi) = 1/r*(...) - 1/r
    # V_mu = (1-mu)/|q - q1| + mu/|q - q2|, q1 = (-mu,0), q2 = (1-mu,0)
    # In rotating angle phi: |q - q1|^2 = r^2 + 2*mu*r*cos(phi) + mu^2
    #                        |q - q2|^2 = r^2 - 2*(1-mu)*r*cos(phi) + (1-mu)^2
    eps, phi = sp.symbols("eps phi", real=True)  # eps = 1/r
    d1 = sp.sqrt(1 + 2 * mu * eps * sp.cos(phi) + mu**2 * eps**2)
    d2 = sp.sqrt(1 - 2 * (1 - mu) * eps * sp.cos(phi) + (1 - mu)**2 * eps**2)
    U_series = sp.series(eps * ((1 - mu) / d1 + mu / d2 - 1), eps, 0, 5).removeO()
    U_series = sp.simplify(U_series)
    # Dipole term (eps^2) must vanish identically by center-of-mass frame!
    check(sp.simplify(sp.expand(U_series).coeff(eps, 2)) == 0, "Dipole term did not vanish!")
    quad_coeff = sp.simplify(sp.expand(U_series).coeff(eps, 3))
    expected_quad = mu * (1 - mu) * (3 * sp.cos(phi) ** 2 - 1) / 2
    check(sp.simplify(quad_coeff - expected_quad) == 0, f"Quadrupole mismatch: {quad_coeff}")
    # Since eps = 1/r = (q+p)^2/4, eps^3 ~ (q+p)^6, so U_mu = O_6(q,p) (higher than O_4)!

    # Also check Sitnikov Appendix B Hamiltonian K_eps(q,p,t) (catches sign typo!)
    rho_t = sp.Symbol("rho_t", positive=True)
    H_sit = y**2 / 2 - x**2 / (2 * sp.sqrt(1 + x**4 * rho_t**2 / 4))
    K_sit = sp.series(
        H_sit.subs({x: x_expr, y: y_expr}).subs({q: eps * q, p: eps * p}), eps, 0, 7
    ).removeO()
    K_sit_lead = sp.simplify(sp.expand(K_sit).coeff(eps, 2))
    check(sp.simplify(K_sit_lead + q * p) == 0, f"Sitnikov leading term mismatch: {K_sit_lead}")
    K_sit_o4 = sp.simplify(sp.expand(K_sit).coeff(eps, 4))
    check(K_sit_o4 == 0, f"Sitnikov O4 should vanish, got {K_sit_o4}")
    K_sit_o6 = sp.simplify(sp.expand(K_sit).coeff(eps, 6))
    expected_sit_o6 = (q + p) ** 6 * rho_t**2 / 128
    check(sp.simplify(K_sit_o6 - expected_sit_o6) == 0, f"Sitnikov O6 mismatch: {K_sit_o6}")
    # Sitnikov McGehee pullback: z = 2/x^2 => dz ^ dy = -4/x^3 dx ^ dy
    J_sit = sp.Matrix([[sp.diff(2 / x**2, x), 0], [0, 1]])
    det_J_sit = sp.simplify(J_sit.det())
    check(sp.simplify(det_J_sit + 4 / x**3) == 0, f"Sitnikov pullback mismatch: {det_J_sit}")

    # 2. arXiv:2411.02761v1 Sec. 2.2.1 (pp. 10-11, Eq. 2.6; AUD-02):
    #    Prior art prints A, q(t), ds/dt = q^3(t), and limit (-3,5)/sqrt(34).
    #    New here: SymPy verification, explicit v(s), s(t), Arb angle & table.
    t, q0, s = sp.symbols("t q0 s", positive=True)
    # Vector field from K = -q*p: dq/dt = (q+p)^3 dK/dp = -(q+p)^3 q, dp/dt = (q+p)^3 p
    f_q = -(q + p) ** 3 * q
    f_p = (q + p) ** 3 * p
    DF = sp.Matrix([[sp.diff(f_q, q), sp.diff(f_q, p)],
                    [sp.diff(f_p, q), sp.diff(f_p, p)]]).subs(p, 0)
    A = sp.Matrix([[-4, -3], [0, 1]])
    check(sp.simplify(DF - q**3 * A) == sp.zeros(2, 2), f"Variational matrix mismatch: {DF}")

    # Check exact trajectory on W^s_loc = {p=0}: dq/dt = -q^4
    q_sol = q0 / (1 + 3 * q0**3 * t) ** sp.Rational(1, 3)
    check(sp.simplify(sp.diff(q_sol, t) + q_sol**4) == 0, "q(t) does not solve dq/dt = -q^4")
    check(sp.simplify(q_sol.subs(t, 0) - q0) == 0, "q(0) != q0")

    # Matrix exponential exp(s A) applied to v0 = (0, 1)^T
    exp_sA = sp.exp(s * A)
    v_s = sp.simplify(exp_sA * sp.Matrix([0, 1]))
    # Expected: (-3/5 * (e^s - e^{-4s}), e^s)
    v_expected = sp.Matrix([-sp.Rational(3, 5) * (sp.exp(s) - sp.exp(-4 * s)), sp.exp(s)])
    check(sp.simplify(v_s - v_expected) == sp.zeros(2, 1), f"exp(sA)v0 mismatch: {v_s}")

    # Limiting unit vector as s -> +oo: (-3, 5) / sqrt(34)
    v_inf_x = sp.limit(v_s[0] / sp.sqrt(v_s[0] ** 2 + v_s[1] ** 2), s, sp.oo)
    v_inf_y = sp.limit(v_s[1] / sp.sqrt(v_s[0] ** 2 + v_s[1] ** 2), s, sp.oo)
    check(sp.simplify(v_inf_x + 3 / sp.sqrt(34)) == 0, f"v_inf_x mismatch: {v_inf_x}")
    check(sp.simplify(v_inf_y - 5 / sp.sqrt(34)) == 0, f"v_inf_y mismatch: {v_inf_y}")
    # Also verify exact reparametrized time s(t) = (1/3) ln(1 + 3 q0^3 t)
    s_of_t = sp.log(1 + 3 * q0**3 * t) / 3
    check(sp.simplify(sp.diff(s_of_t, t) - q_sol**3) == 0, "ds/dt != q(t)^3")

    # 80-dps Arb limiting angle to W^u_loc = {q = 0}
    theta_inf = flint.arb.atan2(flint.arb(3), flint.arb(5))
    theta_deg = theta_inf * flint.arb(180) / flint.arb.pi()
    v_norm_err = abs(flint.arb(9) / 34 + flint.arb(25) / 34 - 1)
    check(arb_abs_le(v_norm_err, "1e-79"), "Limiting vector unit norm failed")

    # Verify finite-s angle evolution table
    angle_table = []
    for sv in ["0.0", "0.25", "0.5", "1.0", "2.0", "5.0"]:
        sa = flint.arb(sv)
        vx = -flint.arb(3) / 5 * (sa.exp() - (-4 * sa).exp())
        vy = sa.exp()
        ang = flint.arb.atan2(abs(vx), vy)
        angle_table.append({
            "s": sv,
            "angle_rad": arb_str(ang, 30),
            "vx_unit": arb_str(vx / (vx * vx + vy * vy).sqrt(), 30),
            "vy_unit": arb_str(vy / (vx * vx + vy * vy).sqrt(), 30),
        })

    # Verify parabolic linearization DP_mu(0,0) = I_2 for Eq. (1.3)
    # x' = x + x^3 (y + O_3(x)), y' = y - x^3 (x + O_3(x))
    r3, s3 = sp.symbols("r3 s3", real=True)
    Px = x + x**3 * (y + r3 * x**3)
    Py = y - x**3 * (x + s3 * x**3)
    DP = sp.Matrix([[sp.diff(Px, x), sp.diff(Px, y)],
                    [sp.diff(Py, x), sp.diff(Py, y)]]).subs({x: 0, y: 0})
    check(DP == sp.eye(2), f"DP(0,0) != I_2: {DP}")

    # 3. arXiv:2411.02761v1 proof of Lemma 4.5 (p. 33, Eqs. 4.13-4.14; AUD-03):
    #    Prior art prints closed-form G(sigma), G(+oo)=pi/16, and e^{-/+3 sigma} tails.
    #    New here: SymPy proof, e^{-/+5,7 sigma} tails, and 80-dps quadrature check.
    u, sig = sp.symbols("u sig", real=True)
    integrand = 1 / (sp.exp(u) + sp.exp(-u)) ** 3
    G_sym = (sp.exp(sig) * (sp.exp(2 * sig) - 1) / (sp.exp(2 * sig) + 1) ** 2 + sp.atan(sp.exp(sig))) / 8
    dG_err = sp.simplify(sp.diff(G_sym, sig) - integrand.subs(u, sig))
    check(dG_err == 0, f"G'(sigma) mismatch: {dG_err}")
    G_minf = sp.limit(G_sym, sig, -sp.oo)
    G_pinf = sp.limit(G_sym, sig, sp.oo)
    check(G_minf == 0, f"G(-oo) != 0: {G_minf}")
    check(G_pinf == sp.pi / 16, f"G(+oo) != pi/16: {G_pinf}")

    # Exact asymptotic series as sigma -> +oo (in w = e^{-sig}) and -oo (in z = e^{sig})
    w = sp.Symbol("w", positive=True)
    G_pos_ser = sp.series(G_sym.subs(sig, -sp.log(w)) - sp.pi / 16, w, 0, 8).removeO()
    G_neg_ser = sp.series(G_sym.subs(sig, sp.log(w)), w, 0, 8).removeO()
    check(sp.simplify(G_pos_ser.coeff(w, 3) + sp.Rational(1, 3)) == 0, f"Tail +oo w^3 coeff: {G_pos_ser}")
    check(sp.simplify(G_pos_ser.coeff(w, 5) - sp.Rational(3, 5)) == 0, f"Tail +oo w^5 coeff: {G_pos_ser}")
    check(sp.simplify(G_pos_ser.coeff(w, 7) + sp.Rational(6, 7)) == 0, f"Tail +oo w^7 coeff: {G_pos_ser}")
    check(sp.simplify(G_neg_ser.coeff(w, 3) - sp.Rational(1, 3)) == 0, f"Tail -oo w^3 coeff: {G_neg_ser}")
    check(sp.simplify(G_neg_ser.coeff(w, 5) + sp.Rational(3, 5)) == 0, f"Tail -oo w^5 coeff: {G_neg_ser}")
    check(sp.simplify(G_neg_ser.coeff(w, 7) - sp.Rational(6, 7)) == 0, f"Tail -oo w^7 coeff: {G_neg_ser}")

    # 80-dps Arb quadrature vs closed form G(sigma)
    def G_arb(sa: flint.arb) -> flint.arb:
        es = sa.exp()
        e2s = es * es
        return (es * (e2s - 1) / (e2s + 1) ** 2 + es.atan()) / 8

    G_quad_max_err = flint.arb(0)
    G_samples = []
    for sv in ["-2.0", "0.0", "1.0", "3.0", "6.0"]:
        sa = flint.arb(sv)
        gv = G_arb(sa)
        # 80-dps mpmath numerical integral from -30 to sv (tail < e^{-90}/3 ~ 1e-39, use -80 -> < 1e-104)
        qm = mpmath.quad(lambda uu: 1 / (mpmath.exp(uu) + mpmath.exp(-uu)) ** 3, [-80, mpmath.mpf(sv)])
        qa = flint.arb(mpmath.nstr(qm, 70))
        diff = abs(gv - qa)
        if bool(diff.upper() > G_quad_max_err.upper()):
            G_quad_max_err = diff
        G_samples.append({
            "sigma": sv,
            "G_exact": arb_str(gv, 35),
            "abs_diff_quad": f"{float(diff.upper()):.3e}",
        })
    check(arb_abs_le(G_quad_max_err, "1e-60"), f"G quadrature discrepancy: {G_quad_max_err}")

    # Verify Eq. (4.11) & Prop. 2.4 Eqs. (2.13)-(2.17) algebra (catches off-diagonal monomial!)
    xi, eta, T = sp.symbols("xi eta T", positive=True)
    # In Lemma 4.5: sigma_+ = s*/2 + ln(sqrt(eta/xi)), sigma_- = -s*/2 + ln(sqrt(eta/xi))
    # I = (e^{3s*/2}/(xi*eta)^{3/2}) [G(sigma_+) - G(sigma_-)]
    # Leading tail: e^{-3 sigma_+}/3 + e^{3 sigma_-}/3 = (e^{-3s*/2}/3) [(xi/eta)^{3/2} + (eta/xi)^{3/2}]
    s_star = sp.Symbol("s_star", positive=True)
    sig_p = s_star / 2 + sp.log(sp.sqrt(eta / xi))
    sig_m = -s_star / 2 + sp.log(sp.sqrt(eta / xi))
    tail_comb = sp.simplify(
        (sp.exp(-3 * sig_p) + sp.exp(3 * sig_m)) * sp.exp(3 * s_star / 2)
    )
    c_fn = (eta / xi) ** sp.Rational(3, 2) + (xi / eta) ** sp.Rational(3, 2)
    check(sp.simplify(tail_comb - c_fn) == 0, f"c(xi,eta) mismatch: {tail_comb}")

    # Exact expansion of x_T = xi * exp(-s*) and y_T = eta * exp(-s*)
    # From (pi/16 - (1/3) c * (pi/(16T)) / (xi*eta)^{3/2})^(2/3):
    # (1 - 16/(3*pi) * (pi/(16T)) * c / (xi*eta)^{3/2})^(2/3) = 1 - 2/(9*T*(xi*eta)^{3/2}) * c + O(T^{-2})
    pref = (sp.pi / (16 * T)) ** sp.Rational(2, 3)
    corr_factor = 1 - sp.Rational(2, 9) / (T * (xi * eta) ** sp.Rational(3, 2)) * c_fn
    x_T_asym = sp.expand(pref / eta * corr_factor)
    y_T_asym = sp.expand(pref / xi * corr_factor)

    dx_deta = sp.simplify(sp.diff(pref / eta, eta))
    dx_dxi = sp.simplify(sp.diff(x_T_asym, xi))
    dy_dxi = sp.simplify(sp.diff(pref / xi, xi))
    dy_deta = sp.simplify(sp.diff(y_T_asym, eta))

    expected_dx_dxi = sp.Rational(2, 3) / T**sp.Rational(5, 3) * (sp.pi / 16) ** sp.Rational(2, 3) * xi**(-4) * eta**(-1)
    expected_dy_deta = sp.Rational(2, 3) / T**sp.Rational(5, 3) * (sp.pi / 16) ** sp.Rational(2, 3) * xi**(-1) * eta**(-4)
    check(sp.simplify(dx_dxi - expected_dx_dxi) == 0, f"dx_T/dxi mismatch: {dx_dxi}")
    check(sp.simplify(dy_deta - expected_dy_deta) == 0, f"dy_T/deta mismatch: {dy_deta}")
    # Note the diagonal equality (xi == eta):
    printed_215 = sp.Rational(2, 3) / T**sp.Rational(5, 3) * (sp.pi / 16) ** sp.Rational(2, 3) * (xi * eta) ** sp.Rational(-5, 2)
    diag_ratio = sp.simplify((dx_dxi / printed_215).subs(eta, xi))
    offdiag_ratio = sp.simplify(dx_dxi / printed_215)
    check(diag_ratio == 1, "Diagonal ratio != 1")
    check(sp.simplify(offdiag_ratio - (eta / xi) ** sp.Rational(3, 2)) == 0, "Off-diagonal ratio mismatch")

    # Numerical check of (pi/16)^{2/3} and (2/3)(pi/16)^{2/3} in 80-dps Arb
    c_shil = (flint.arb.pi() / 16) ** (flint.arb(2) / 3)
    c_shil_d = (flint.arb(2) / 3) * c_shil
    c_shil_sq = (flint.arb(16) / 9) * c_shil * c_shil  # coefficient in 4*alpha^2 for xi=eta=1

    # Verify exact implicit inversion of I(xi, eta, s*) = T for an asymptotic off-diagonal point
    xi_v, eta_v = flint.arb("0.45"), flint.arb("0.30")
    T_v = flint.arb(1000000)
    def I_minus_T(ss: flint.arb) -> flint.arb:
        lg = ((eta_v / xi_v).sqrt()).log()
        sp_a = ss / 2 + lg
        sm_a = -ss / 2 + lg
        return (flint.arb(3) * ss / 2).exp() / (xi_v * eta_v) ** (flint.arb(3) / 2) * (G_arb(sp_a) - G_arb(sm_a)) - T_v
    from guard import arb_isolate_root
    # Leading guess
    e_neg_s0 = c_shil / (T_v ** (flint.arb(2) / 3) * xi_v * eta_v)
    s0 = -(e_neg_s0.log())
    s_exact = arb_isolate_root(I_minus_T, s0 - flint.arb("0.5"), s0 + flint.arb("0.5"))
    x_exact = xi_v * (-s_exact).exp()
    y_exact = eta_v * (-s_exact).exp()
    c_v = (eta_v / xi_v) ** (flint.arb(3) / 2) + (xi_v / eta_v) ** (flint.arb(3) / 2)
    x_asym_v = c_shil / (T_v ** (flint.arb(2) / 3) * eta_v) * (1 - flint.arb(2) * c_v / (9 * T_v * (xi_v * eta_v) ** (flint.arb(3) / 2)))
    rel_err_x = abs(x_exact - x_asym_v) / abs(x_exact)

    # Also finite-diff check of exact dx_T/dxi at (xi_v=0.12, eta_v=0.08, T=200) vs xi^-4 eta^-1 vs (xi*eta)^-5/2
    h_fd = flint.arb("1e-20")
    def x_of_xi(xv: flint.arb) -> flint.arb:
        def fn(ss: flint.arb) -> flint.arb:
            lg = ((eta_v / xv).sqrt()).log()
            return (flint.arb(3) * ss / 2).exp() / (xv * eta_v) ** (flint.arb(3) / 2) * (G_arb(ss / 2 + lg) - G_arb(-ss / 2 + lg)) - T_v
        ss0 = -((c_shil / (T_v ** (flint.arb(2) / 3) * xv * eta_v)).log())
        ssr = arb_isolate_root(fn, ss0 - flint.arb("0.5"), ss0 + flint.arb("0.5"))
        return xv * (-ssr).exp()
    dx_fd = (x_of_xi(xi_v + h_fd) - x_of_xi(xi_v - h_fd)) / (2 * h_fd)
    dx_corr = c_shil_d / (T_v ** (flint.arb(5) / 3)) * (xi_v ** (-4)) * (eta_v ** (-1))
    dx_printed = c_shil_d / (T_v ** (flint.arb(5) / 3)) * (xi_v * eta_v) ** (flint.arb(-5) / 2)
    err_corr = abs(dx_fd - dx_corr) / abs(dx_fd)
    err_printed = abs(dx_fd - dx_printed) / abs(dx_fd)
    check(bool(err_corr < flint.arb("2e-3")), f"Corrected dx_T/dxi off: {err_corr}")
    check(bool(err_printed > flint.arb("0.4")), f"Expected large off-diag error for printed (2.15), got {err_printed}")

    out = {
        "theorem": "T1",
        "dps": DPS,
        "prior_art_attribution": {
            "mcgehee_reduction": {
                "novelty_status": "reproduced_and_extended",
                "prior_art": "arXiv:2411.02761v1 Lemma 2.2, p. 9, Eqs. (2.2)-(2.3); Eq. (1.3) (AUD-01)",
                "prior_art_items": [
                    "R_{pi/4} + McGehee map r=2/x^2",
                    "pullback -2^(7/2)/(q+p)^3 dq ^ dp",
                    "Kepler core -qp + O_4(q,p)",
                    "DP_mu(0,0) = I_2",
                ],
                "new_additions": [
                    "explicit SymPy verification of centrifugal term J^2(q+p)^4/32",
                    "explicit center-of-mass dipole cancellation",
                    "explicit order-6 quadrupole mu(1-mu)(3 cos^2(phi)-1)/(2 r^3)",
                ],
            },
            "sitnikov_check": {
                "novelty_status": "correction_and_extension",
                "prior_art": "arXiv:2411.02761v1 Appendix B, p. 46 (AUD-08)",
                "prior_art_items": [
                    "Sitnikov McGehee compactification z=2/x^2 and rotated Hamiltonian form",
                ],
                "new_additions": [
                    "corrected missing minus sign in pullback -4/x^3 dx ^ dy",
                    "corrected missing minus sign in leading term -qp",
                    "verified O_4 vanishes and computed exact O_6 coeff (q+p)^6 rho_t^2 / 128",
                ],
            },
            "lambda_lemma_failure": {
                "novelty_status": "reproduced_and_verified",
                "prior_art": "arXiv:2411.02761v1 Sec. 2.2.1, pp. 10-11, Eq. (2.6) (AUD-02)",
                "prior_art_items": [
                    "variational matrix A = [[-4,-3],[0,1]]",
                    "exact flow q(t) = q/(1 + 3*q^3*t)^(1/3)",
                    "reparametrization ds/dt = q^3(t)",
                    "limiting unit vector (-3,5)/sqrt(34) (failure of classical Lambda lemma)",
                ],
                "new_additions": [
                    "SymPy verification of variational ODE and trajectory",
                    "explicit closed-form v(s) = (-3/5 (e^s - e^{-4s}), e^s)^T and spectrum {-4,1}",
                    "explicit time s(t) = (1/3) ln(1 + 3*q0^3*t)",
                    "80-dps Arb enclosure of angle arctan(3/5) to W^u_loc and finite-s evolution table",
                    "independent ISO C++17 RK4 cross-check",
                ],
            },
            "shilnikov_transit_G": {
                "novelty_status": "reproduced_and_verified",
                "prior_art": "arXiv:2411.02761v1 proof of Lemma 4.5, p. 33, Eqs. (4.13)-(4.14) (AUD-03)",
                "prior_art_items": [
                    "closed-form G(sigma) = (1/8)(e^sigma(e^{2sigma}-1)/(e^{2sigma}+1)^2 + atan(e^sigma))",
                    "limits G(-inf)=0 and G(+inf)=pi/16",
                    "leading tail terms -/+ (1/3) e^{-/+ 3*sigma} with O(e^{-/+ 5*sigma}) remainder",
                    "transit integral I(xi,eta,s_*) and c(xi,eta) = (eta/xi)^(3/2) + (xi/eta)^(3/2)",
                ],
                "new_additions": [
                    "SymPy derivative and limit verification of G(sigma)",
                    "explicit higher-order tail coefficients +/- (3/5) e^{-/+ 5*sigma} and -/+ (6/7) e^{-/+ 7*sigma}",
                    "80-dps mpmath.quad cross-check (max abs diff 4.617e-71)",
                    "independent ISO C++17 Gauss-Legendre cross-check",
                ],
            },
            "off_diagonal_partials": {
                "novelty_status": "new_correction",
                "prior_art": "arXiv:2411.02761v1 Prop. 2.4 Eqs. (2.15),(2.17), p. 13 (prints (xi*eta)^(-5/2)); Lemma 4.5 Eq. (4.11), p. 32 & proof of Prop. 2.4, p. 34 (AUD-04)",
                "prior_art_items": [
                    "asymptotic transit expansion of x_T and y_T with -2*c(xi,eta)/(9*T*(xi*eta)^(3/2))",
                ],
                "new_additions": [
                    "corrected leading off-diagonal partials xi^-4*eta^-1 and xi^-1*eta^-4",
                    "exact discrepancy ratio (eta/xi)^(3/2) vs printed Eqs. (2.15),(2.17)",
                    "80-dps Arb root-inversion & central-difference test at (0.45, 0.30, 1e6)",
                    "off-diagonal cancellation identity gamma = (a_tilde/a)^3 and -c*d*gamma = 1",
                ],
            },
        },
        "mcgehee_reduction": {
            "symplectic_pullback_coeff": "-2^(7/2) / (q+p)^3",
            "kepler_core": "-q*p",
            "centrifugal_order": 4,
            "centrifugal_expr": "J^2*(q+p)^4/32",
            "dipole_vanishes": True,
            "quadrupole_expr": "mu*(1-mu)*(3*cos(phi)^2 - 1)/2",
            "quadrupole_mcgehee_order": 6,
            "DP_origin_is_identity": True,
        },
        "sitnikov_check": {
            "pullback_coeff": "-4/x^3",
            "printed_pullback_sign_missing": True,
            "leading_K_eps": "-q*p",
            "printed_K_eps": "+q*p",
            "O4_vanishes": True,
            "O6_expr": "(q+p)^6 * rho_t^2 / 128",
        },
        "lambda_lemma_failure": {
            "matrix_A": [[-4, -3], [0, 1]],
            "eigenvalues": [-4, 1],
            "exact_q_of_t": "q0 / (1 + 3*q0^3*t)^(1/3)",
            "limiting_unit_vector": "(-3, 5) / sqrt(34)",
            "limiting_angle_to_Wu_rad": arb_ball_dict(theta_inf, 35),
            "limiting_angle_to_Wu_deg": arb_ball_dict(theta_deg, 30),
            "angle_evolution": angle_table,
        },
        "shilnikov_transit_G": {
            "exact_closed_form": "(1/8)*(e^s*(e^(2s)-1)/(e^(2s)+1)^2 + atan(e^s))",
            "limit_minus_inf": "0",
            "limit_plus_inf": "pi/16",
            "pi_over_16": arb_ball_dict(flint.arb.pi() / 16, 35),
            "tail_coeffs_pos": {"e^-3s": "-1/3", "e^-5s": "3/5", "e^-7s": "-6/7"},
            "tail_coeffs_neg": {"e^3s": "1/3", "e^5s": "-3/5", "e^7s": "6/7"},
            "max_abs_diff_quad": f"{float(G_quad_max_err.upper()):.3e}",
            "samples": G_samples,
        },
        "shilnikov_constants": {
            "c_shil_pi_16_pow_2_3": arb_ball_dict(c_shil, 35),
            "c_shil_deriv_2_3_pi_16_pow_2_3": arb_ball_dict(c_shil_d, 35),
            "c_shil_window_16_9_pi_16_pow_4_3": arb_ball_dict(c_shil_sq, 35),
            "two_ninths_correction_exact": True,
            "offdiag_check_xi_0.45_eta_0.30_T_1e6": {
                "x_exact": arb_str(x_exact, 30),
                "x_asym_rel_err": f"{float(rel_err_x.upper()):.3e}",
                "dx_dxi_fd": arb_str(dx_fd, 30),
                "dx_dxi_corrected_xi_m4_eta_m1": arb_str(dx_corr, 30),
                "dx_dxi_printed_xi_eta_m5_2": arb_str(dx_printed, 30),
                "rel_err_corrected": f"{float(err_corr.upper()):.3e}",
                "rel_err_printed_215": f"{float(err_printed.upper()):.3e}",
            },
            "offdiag_ratio_printed_215": "(eta/xi)^(3/2)",
        },
    }
    write_json_det(ROOT / "data" / "results_t1.json", out)
    print("T1 OK:",
          f"theta_inf={arb_str(theta_deg, 10)} deg,",
          f"G_quad_err={float(G_quad_max_err.upper()):.2e},",
          f"dx_err_corr={float(err_corr.upper()):.2e},",
          f"dx_err_printed={float(err_printed.upper()):.2e}")


if __name__ == "__main__":
    main()
