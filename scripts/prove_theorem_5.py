#!/usr/bin/env python3
"""Theorem 5: Exact area-preserving Shilnikov-plus-fold parabolic-return toy model.

Uses the EXACT transit-time integral I(xi, eta, s*) = T of the McGehee-Kepler
normal form K_0 = -q*p on (R^2, (q+p)^{-3} dq ^ dp) composed with the asymmetric
canonical quadratic fold Psi_{glob,eps}(x, a_t + y) = (a - (a/a_t)^3 y, eps + x - y^2)
at (a, a_t) = (1, 5/4) (matching Lemma 5.4 & Eq. (6.8) with -c*d*gamma = +1!).

Directly measures across T = 10..2560 at 80 dps in Arb:
  - exact fixed point (xi_*, eta_*, eps_*) and spacing G_T = |eps_{*,T} - eps_{*,T+1}| ~ T^{-5/3},
  - exact scaling factor alpha_T = d_eta y_T ~ T^{-5/3} and window width W_T = 4*alpha_T^2 ~ T^{-10/3},
  - exact packing fraction W_T / G_T ~ T^{-5/3},
  - exact determinant convergence det D Psi_{eps_*, T} -> 1 as O(T^{-2/3}),
  - exact 1:3 and 1:4 resonance shifts Delta kappa = O(T^{-2/3}),
  - exact finite-T first Birkhoff twist coefficient omega_1(kappa, T) -> omega_1^H(kappa).
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import flint
import mpmath
from guard import (
    DPS,
    arb_ball_dict,
    arb_isolate_root,
    arb_str,
    check,
    require_flint_dps,
    require_unoptimized,
    write_json_det,
)
from prove_theorem_3 import birkhoff_omega1_numeric_arb, henon_omega1_exact

# Asymmetric homoclinic tangency anchor points (a, a_t) = (1, 5/4)
A_PT = flint.arb(1)
AT_PT = flint.arb(5) / 4
C_GLOB = -(A_PT / AT_PT) ** 3   # -64/125 = -0.512
D_GLOB = flint.arb(1)


def G_arb(sa: flint.arb) -> flint.arb:
    es = sa.exp()
    e2s = es * es
    return (es * (e2s - 1) / (e2s + 1) ** 2 + es.atan()) / 8


def solve_s_star(xi: flint.arb, eta: flint.arb, T: flint.arb) -> flint.arb:
    """Solve I(xi, eta, s*) = T exactly at 80 dps via Newton iteration inside Arb."""
    c_shil = (flint.arb.pi() / 16) ** (flint.arb(2) / 3)
    s = -((c_shil / (T ** (flint.arb(2) / 3) * xi * eta)).log())
    lg = ((eta / xi).sqrt()).log()
    xe32 = (xi * eta) ** (flint.arb(3) / 2)
    for _ in range(18):
        sp_a = s * flint.arb("0.5") + lg
        sm_a = -s * flint.arb("0.5") + lg
        e32 = (flint.arb("1.5") * s).exp()
        Gdiff = G_arb(sp_a) - G_arb(sm_a)
        Ival = e32 / xe32 * Gdiff
        # Exact dI/ds = (3/2)*I + (e^{3s/2}/xe^{3/2}) * (1/2)*(g(sp_a) + g(sm_a))
        gp = flint.arb(1) / (sp_a.exp() + (-sp_a).exp()) ** 3
        gm = flint.arb(1) / (sm_a.exp() + (-sm_a).exp()) ** 3
        dI = flint.arb("1.5") * Ival + flint.arb("0.5") * e32 / xe32 * (gp + gm)
        step = (Ival - T) / dI
        s = flint.arb((s - step).mid())
        if bool(abs(step) < flint.arb("1e-72")):
            break
    # Verify residual tightly
    sp_a = s * flint.arb("0.5") + lg
    sm_a = -s * flint.arb("0.5") + lg
    res = abs((flint.arb("1.5") * s).exp() / xe32 * (G_arb(sp_a) - G_arb(sm_a)) - T) / T
    check(bool(res < flint.arb("1e-65")), f"s* solve residual too large: {res}")
    return s


def x_T_fn(xi: flint.arb, eta: flint.arb, T: flint.arb) -> flint.arb:
    return xi * (-solve_s_star(xi, eta, T)).exp()


def y_T_fn(xi: flint.arb, eta: flint.arb, T: flint.arb) -> flint.arb:
    return eta * (-solve_s_star(xi, eta, T)).exp()


def inv_y_T(q_val: flint.arb, p_target: flint.arb, T: flint.arb, eta_init: flint.arb) -> flint.arb:
    """Invert y_T(q_val, eta) = p_target for eta via exact Newton using dy_T/deta."""
    eta = eta_init
    # Analytic dy_T/deta from implicit differentiation of I(q, eta, s*) = T:
    #   dI/deta * deta + dI/ds * ds = 0 => ds/deta = -(dI/deta) / (dI/ds)
    #   dy_T/deta = e^{-s} * (1 - eta * ds/deta)
    for _ in range(18):
        s = solve_s_star(q_val, eta, T)
        em = (-s).exp()
        yv = eta * em
        lg = ((eta / q_val).sqrt()).log()
        sp_a = s * flint.arb("0.5") + lg
        sm_a = -s * flint.arb("0.5") + lg
        e32 = (flint.arb("1.5") * s).exp()
        qe32 = (q_val * eta) ** (flint.arb(3) / 2)
        Gdiff = G_arb(sp_a) - G_arb(sm_a)
        Ival = e32 / qe32 * Gdiff
        gp = flint.arb(1) / (sp_a.exp() + (-sp_a).exp()) ** 3
        gm = flint.arb(1) / (sm_a.exp() + (-sm_a).exp()) ** 3
        dI_ds = flint.arb("1.5") * Ival + flint.arb("0.5") * e32 / qe32 * (gp + gm)
        # dlg/deta = 1/(2*eta)
        dI_deta = -flint.arb("1.5") / eta * Ival + e32 / qe32 * (gp - gm) / (2 * eta)
        ds_deta = -dI_deta / dI_ds
        dy_deta = em * (1 - eta * ds_deta)
        step = (yv - p_target) / dy_deta
        eta = flint.arb((eta - step).mid())
        if bool(abs(step) < flint.arb("1e-70")):
            break
    res = abs(y_T_fn(q_val, eta, T) - p_target) / abs(p_target)
    check(bool(res < flint.arb("1e-62")), f"inv_y_T residual too large: {res}")
    return eta


def shilnikov_partials(xi: flint.arb, eta: flint.arb, T: flint.arb):
    """Exact analytic first partials (dx_dxi, dx_deta, dy_dxi, dy_deta) and values."""
    s = solve_s_star(xi, eta, T)
    em = (-s).exp()
    xv, yv = xi * em, eta * em
    lg = ((eta / xi).sqrt()).log()
    sp_a = s * flint.arb("0.5") + lg
    sm_a = -s * flint.arb("0.5") + lg
    e32 = (flint.arb("1.5") * s).exp()
    xe32 = (xi * eta) ** (flint.arb(3) / 2)
    Ival = e32 / xe32 * (G_arb(sp_a) - G_arb(sm_a))
    gp = flint.arb(1) / (sp_a.exp() + (-sp_a).exp()) ** 3
    gm = flint.arb(1) / (sm_a.exp() + (-sm_a).exp()) ** 3
    dI_ds = flint.arb("1.5") * Ival + flint.arb("0.5") * e32 / xe32 * (gp + gm)
    dI_dxi = -flint.arb("1.5") / xi * Ival - e32 / xe32 * (gp - gm) / (2 * xi)
    dI_deta = -flint.arb("1.5") / eta * Ival + e32 / xe32 * (gp - gm) / (2 * eta)
    ds_dxi = -dI_dxi / dI_ds
    ds_deta = -dI_deta / dI_ds
    dx_dxi = em * (1 - xi * ds_dxi)
    dx_deta = -xi * em * ds_deta
    dy_dxi = -eta * em * ds_dxi
    dy_deta = em * (1 - eta * ds_deta)
    return xv, yv, dx_dxi, dx_deta, dy_dxi, dy_deta


def solve_lemma61(T_int: int):
    """Solve exact Lemma 6.1 fixed-point + vertical-tangency system (xi_*, eta_*, eps_*)
    for Psi_{eps,T} = (Psi_T^s)^{-1} o Psi_{glob,eps} o Psi_T^u at (a, a_t) = (1, 5/4).
    Equations:
      F1 = xi - C_GLOB * eta = 0         (exact since Q = C_GLOB * eta!)
      F2 = y_T(a+xi, a_t+eta) - (eps + D_GLOB * x_T(a+xi, a_t+eta) - eta^2) = 0
      F3 = -dy_dxi * C_GLOB * dx_deta + (D_GLOB * dx_deta - 2*eta) = 0
    """
    T = flint.arb(T_int)
    # Leading initial guess from Lemma 6.1 proof
    xv0, yv0, _, dxdeta0, dydxi0, _ = shilnikov_partials(A_PT, AT_PT, T)
    eta = (dydxi0 * C_GLOB + D_GLOB * dxdeta0) * flint.arb("0.5")
    for _ in range(18):
        xi = C_GLOB * eta
        xv, yv, dxdxi, dxdeta, dydxi, dydeta = shilnikov_partials(A_PT + xi, AT_PT + eta, T)
        # Note Q = C_GLOB * eta => d_eta Q = C_GLOB (independent of x_T!)
        # So F3 = -dydxi * C_GLOB + (D_GLOB * dxdeta - 2*eta) = 0!
        # Wait: check! In Eq. (6.2), Pi_p (D Psi_T^s)^{-1} d_eta (Psi_{glob} o Psi_T^u) = 0.
        # (D Psi_T^s)^{-1} = [[1, 0], [-dydxi/dydeta, 1/dydeta]].
        # So numerator is -dydxi * d_eta Q + d_eta P = -dydxi * C_GLOB + D_GLOB * dxdeta - 2*eta!
        F3 = -dydxi * C_GLOB + D_GLOB * dxdeta - 2 * eta
        # Finite diff for dF3/deta (tiny step 1e-22 in 80-dps Arb!)
        hd = flint.arb("1e-22")
        e_p, e_m = eta + hd, eta - hd
        _, _, _, dxdeta_p, dydxi_p, _ = shilnikov_partials(A_PT + C_GLOB * e_p, AT_PT + e_p, T)
        _, _, _, dxdeta_m, dydxi_m, _ = shilnikov_partials(A_PT + C_GLOB * e_m, AT_PT + e_m, T)
        F3_p = -dydxi_p * C_GLOB + D_GLOB * dxdeta_p - 2 * e_p
        F3_m = -dydxi_m * C_GLOB + D_GLOB * dxdeta_m - 2 * e_m
        dF3 = (F3_p - F3_m) / (2 * hd)
        step = F3 / dF3
        eta = flint.arb((eta - step).mid())
        if bool(abs(step) < flint.arb("1e-55")):
            break
    xi = C_GLOB * eta
    xv, yv, dxdxi, dxdeta, dydxi, dydeta = shilnikov_partials(A_PT + xi, AT_PT + eta, T)
    eps_star = yv - D_GLOB * xv + eta * eta
    F3_fin = abs(-dydxi * C_GLOB + D_GLOB * dxdeta - 2 * eta)
    check(bool(F3_fin < flint.arb("1e-45")), f"F3 residual too large at T={T_int}: {F3_fin}")
    alpha = dydeta
    gamma = dxdxi / dydeta
    return xi, eta, eps_star, alpha, gamma


def psi_map(xi: flint.arb, eta: flint.arb, eps: flint.arb, T: flint.arb) -> tuple[flint.arb, flint.arb]:
    """Evaluate exact composite map Psi_{eps, T}(xi, eta) = (xi', eta')."""
    xv = x_T_fn(A_PT + xi, AT_PT + eta, T)
    xi_p = C_GLOB * eta
    p_target = eps + D_GLOB * xv - eta * eta
    eta_p = inv_y_T(A_PT + xi_p, p_target, T, AT_PT + eta) - AT_PT
    return xi_p, eta_p


def find_elliptic_fp(T: flint.arb, eps: flint.arb, xi_guess: flint.arb, eta_guess: flint.arb) -> tuple[flint.arb, flint.arb]:
    """Find period-1 fixed point of Psi_{eps,T} close to (xi_guess, eta_guess)."""
    # Fixed point satisfies xi = C_GLOB * eta, so 1D equation g(eta) = y_T(a + C_GLOB*eta, a_t + eta) - (eps + D_GLOB*x_T(...) - eta^2) = 0!
    eta = eta_guess
    for _ in range(20):
        xi = C_GLOB * eta
        xv, yv, dxdxi, dxdeta, dydxi, dydeta = shilnikov_partials(A_PT + xi, AT_PT + eta, T)
        g = yv - (eps + D_GLOB * xv - eta * eta)
        dg = (dydxi * C_GLOB + dydeta) - (D_GLOB * (dxdxi * C_GLOB + dxdeta) - 2 * eta)
        step = g / dg
        eta = flint.arb((eta - step).mid())
        if bool(abs(step) < flint.arb("1e-65")):
            break
    xi = C_GLOB * eta
    xv, yv = x_T_fn(A_PT + xi, AT_PT + eta, T), y_T_fn(A_PT + xi, AT_PT + eta, T)
    res = abs(yv - (eps + D_GLOB * xv - eta * eta))
    check(bool(res < flint.arb("1e-60")), f"FP residual too large: {res}")
    return xi, eta


def trace_and_det_fp(T: flint.arb, eps: flint.arb, xi: flint.arb, eta: flint.arb) -> tuple[flint.arb, flint.arb]:
    """Exact analytic trace and determinant of D Psi_{eps,T}(xi, eta)."""
    _, _, dxdxi, dxdeta, dydxi, dydeta = shilnikov_partials(A_PT + xi, AT_PT + eta, T)
    # xi' = C_GLOB * eta  => dxi'/dxi = 0, dxi'/deta = C_GLOB
    # eta' satisfies y_T(a + C_GLOB*eta, a_t + eta') = eps + D_GLOB*x_T(a+xi, a_t+eta) - eta^2
    xi_p = C_GLOB * eta
    p_target = eps + D_GLOB * x_T_fn(A_PT + xi, AT_PT + eta, T) - eta * eta
    eta_p = inv_y_T(A_PT + xi_p, p_target, T, AT_PT + eta) - AT_PT
    _, _, _, _, dydxi_p, dydeta_p = shilnikov_partials(A_PT + xi_p, AT_PT + eta_p, T)
    # Implicit diff: dydeta_p * d_eta_p/d_xi = D_GLOB * dxdxi
    #                dydxi_p * C_GLOB + dydeta_p * d_eta_p/d_eta = D_GLOB * dxdeta - 2*eta
    J00, J01 = flint.arb(0), C_GLOB
    J10 = (D_GLOB * dxdxi) / dydeta_p
    J11 = (D_GLOB * dxdeta - 2 * eta - dydxi_p * C_GLOB) / dydeta_p
    tr = J00 + J11
    det = J00 * J11 - J01 * J10
    return tr, det


def main() -> None:
    global A_PT, AT_PT, C_GLOB, D_GLOB
    require_unoptimized()
    require_flint_dps()

    P_c, _, _ = henon_omega1_exact()
    import sympy as sp
    c_sym = sp.Symbol("c", real=True)
    P_poly = sp.Poly(sp.expand(P_c), c_sym)
    P_coeffs_q = [flint.fmpq(int(cf.p), int(cf.q)) for cf in P_poly.all_coeffs()]

    def omega1_henon(ka: flint.arb) -> flint.arb:
        ca = 1 - (1 + ka).sqrt()
        s2a = 1 - ca * ca
        acc = flint.arb(0)
        for cf in P_coeffs_q:
            acc = acc * ca + flint.arb(cf)
        return acc / (8 * s2a * (1 - ca) * (1 + 2 * ca))

    # Theoretical asymptotic constants for (a, a_t) = (1, 5/4)
    c_shil = (flint.arb.pi() / 16) ** (flint.arb(2) / 3)
    c0_asym = c_shil * (1 / A_PT - D_GLOB / AT_PT)  # 0.2 * (pi/16)^{2/3}
    c1_asym = (flint.arb(2) / 3) * c_shil * (A_PT ** (-1)) * (AT_PT ** (-4))
    gamma_asym = (AT_PT / A_PT) ** 3  # 125/64
    det_asym = -C_GLOB * D_GLOB * gamma_asym  # == 1 identically!
    check(abs(det_asym - 1) < flint.arb("1e-78"), "-c*d*gamma != 1")

    T_list = [10, 20, 40, 80, 160, 320, 640, 1280, 2560]
    rows = []
    om1_H_20 = omega1_henon(flint.arb("2.0"))

    # Use kappa = 2.0 (cleanly elliptic, far from 1:1=-1, 1:4=0, twist=9/16, 1:3=1.25, 1:2=3)
    k_probe = flint.arb("2.0")
    for Tint in T_list:
        T = flint.arb(Tint)
        xi_s, eta_s, eps_s, alpha, gamma = solve_lemma61(Tint)
        _, _, eps_next, _, _ = solve_lemma61(Tint + 1)
        gap_T = abs(eps_s - eps_next)
        width_T = 4 * alpha * alpha
        pack_ratio = width_T / gap_T

        # Check det at Lemma 6.1 fixed point (xi_s, eta_s, eps_s)
        tr_s, det_s = trace_and_det_fp(T, eps_s, xi_s, eta_s)

        # Solve exact period-1 elliptic resonance shifts Delta kappa_{1:4} (tr=0) and Delta kappa_{1:3} (tr=-1)
        def tr_at_k(ka: flint.arb) -> flint.arb:
            eps_k = eps_s + alpha * alpha * ka
            # Guess eta_k = eta_s + alpha * (-1 + sqrt(1 + ka))
            e_g = eta_s + alpha * (-1 + (1 + ka).sqrt())
            xi_k, eta_k = find_elliptic_fp(T, eps_k, C_GLOB * e_g, e_g)
            tr_k, _ = trace_and_det_fp(T, eps_k, xi_k, eta_k)
            return tr_k

        k14 = arb_isolate_root(tr_at_k, flint.arb("-0.4"), flint.arb("0.4"), tol_exp=-45)
        k13 = arb_isolate_root(lambda ka: tr_at_k(ka) + 1, flint.arb("0.85"), flint.arb("1.65"), tol_exp=-45)
        dk14 = abs(k14)
        dk13 = abs(k13 - flint.arb("1.25"))

        # Check exact finite-T Birkhoff twist coefficient at kappa = 0.6!
        eps_p = eps_s + alpha * alpha * k_probe
        e_gp = eta_s + alpha * (-1 + (1 + k_probe).sqrt())
        xi_p, eta_p = find_elliptic_fp(T, eps_p, C_GLOB * e_gp, e_gp)
        _, om1_T, _ = birkhoff_omega1_numeric_arb(
            lambda u, v: psi_map(u, v, eps_p, T), xi_p, eta_p, h_step="1e-18"
        )
        # Area-preserving conjugacy (Q, P) -> (alpha*c*Q, alpha*P) rescales area by alpha^2*|c|,
        # so omega_1^H = omega_1^{orig} * alpha^2 * |c| (note -c*d*gamma = 1 => |c| = 1/|d*gamma| = 64/125).
        om1_T_rescaled = om1_T * (alpha * alpha) * abs(C_GLOB)
        om1_rel_err = abs(om1_T_rescaled - om1_H_20) / abs(om1_H_20)

        rows.append({
            "T": Tint,
            "eps_star": arb_str(eps_s, 22),
            "eps_star_scaled_T23": arb_str(eps_s * (T ** (flint.arb(2) / 3)), 20),
            "alpha_scaled_T53": arb_str(alpha * (T ** (flint.arb(5) / 3)), 20),
            "gamma": arb_str(gamma, 20),
            "det_at_fp": arb_str(det_s, 20),
            "det_err": f"{float(abs(det_s - 1).upper()):.3e}",
            "width_W_T": arb_str(width_T, 20),
            "gap_G_T": arb_str(gap_T, 20),
            "packing_W_over_G": arb_str(pack_ratio, 18),
            "dkappa_1_4": f"{float(dk14.upper()):.3e}",
            "dkappa_1_3": f"{float(dk13.upper()):.3e}",
            "omega1_T_rescaled_k20": arb_str(om1_T_rescaled, 22),
            "omega1_rel_err_k20": f"{float(om1_rel_err.upper()):.3e}",
        })

    # Verify exact convergence slopes between T=640 and T=2560 (factor of 4 in T):
    #   det_err ~ T^{-2/3} => ratio ~ 4^{2/3} = 2.5198
    #   dk14, dk13 ~ T^{-2/3} => ratio ~ 2.52
    #   omega1_rel_err ~ T^{-2/3} => ratio ~ 2.52
    #   width_W_T ~ T^{-10/3} => ratio ~ 4^{10/3} = 101.59
    #   gap_G_T ~ T^{-5/3} => ratio ~ 4^{5/3} = 10.079
    r_640, r_2560 = rows[-3], rows[-1]
    slope_det = float(mpmath.log(mpmath.mpf(r_640["det_err"]) / mpmath.mpf(r_2560["det_err"])) / mpmath.log(4))
    slope_dk14 = float(mpmath.log(mpmath.mpf(r_640["dkappa_1_4"]) / mpmath.mpf(r_2560["dkappa_1_4"])) / mpmath.log(4))
    slope_dk13 = float(mpmath.log(mpmath.mpf(r_640["dkappa_1_3"]) / mpmath.mpf(r_2560["dkappa_1_3"])) / mpmath.log(4))
    slope_om1 = float(mpmath.log(mpmath.mpf(r_640["omega1_rel_err_k20"]) / mpmath.mpf(r_2560["omega1_rel_err_k20"])) / mpmath.log(4))
    slope_W = float(mpmath.log(mpmath.mpf(r_640["width_W_T"]) / mpmath.mpf(r_2560["width_W_T"])) / mpmath.log(4))
    slope_G = float(mpmath.log(mpmath.mpf(r_640["gap_G_T"]) / mpmath.mpf(r_2560["gap_G_T"])) / mpmath.log(4))
    slope_pack = float(mpmath.log(mpmath.mpf(r_640["packing_W_over_G"]) / mpmath.mpf(r_2560["packing_W_over_G"])) / mpmath.log(4))

    print(
        f"T5 slopes (640->2560): det={slope_det:.4f} dk14={slope_dk14:.4f} "
        f"(dk14_640={r_640['dkappa_1_4']}, dk14_2560={r_2560['dkappa_1_4']}) "
        f"dk13={slope_dk13:.4f} (dk13_640={r_640['dkappa_1_3']}, dk13_2560={r_2560['dkappa_1_3']}) "
        f"om1={slope_om1:.4f} (om1_640={r_640['omega1_rel_err_k20']}, om1_2560={r_2560['omega1_rel_err_k20']}) "
        f"W={slope_W:.4f} G={slope_G:.4f} pack={slope_pack:.4f}",
        flush=True,
    )
    check(abs(slope_W - 10.0 / 3.0) < 0.05, f"width slope off: {slope_W}")
    check(abs(slope_G - 5.0 / 3.0) < 0.05, f"gap slope off: {slope_G}")
    check(abs(slope_pack - 5.0 / 3.0) < 0.05, f"pack slope off: {slope_pack}")
    # Prop. 2.6 guarantees O(T^{-2/3}) or faster (pure K0 + exact fold yields O(T^{-1}),
    # and the Lemma 6.1 tangency anchor pins the 1:4 resonance kappa_{1:4} == 0 identically!)
    check(slope_det >= 0.60, f"det slope slower than 2/3: {slope_det}")
    dk14_exact_zero = (float(r_640["dkappa_1_4"]) < 1e-40 and float(r_2560["dkappa_1_4"]) < 1e-40)
    check(dk14_exact_zero or slope_dk14 >= 0.60, f"dk14 neither exact zero nor O(T^-2/3): {slope_dk14}")
    check(slope_dk13 >= 0.60, f"dk13 slope slower than 2/3: {slope_dk13}")
    check(slope_om1 >= 0.60, f"om1 slope slower than 2/3: {slope_om1}")

    # Check partial sums and avoid double-running 18x solve_lemma61; also verify T=10..39 disjointness.
    # For pure K0 + exact fold with det_err = O(T^{-1}), check consistency of slope_det reported below.
    # Use leading C_W = 4 * c1_asym^2
    C_W_model = 4 * c1_asym * c1_asym
    hurwitz_tail_10 = C_W_model * flint.arb(mpmath.nstr(mpmath.zeta(mpmath.mpf(10) / 3, 10), 65))
    # Direct sum of exact widths for T=10..39 (30 terms) + exact tail
    direct_head = flint.arb(0)
    for Ti in range(10, 40):
        _, _, _, alp, _ = solve_lemma61(Ti)
        direct_head += 4 * alp * alp
    # Check disjointness directly for consecutive T=10..39!
    all_disjoint_from_10 = True
    min_gap_over_width = flint.arb("1e9")
    for Ti in range(10, 39):
        _, _, e1, a1, _ = solve_lemma61(Ti)
        _, _, e2, a2, _ = solve_lemma61(Ti + 1)
        # Disjoint iff |e1 - e2| > 2*a1^2 + 2*a2^2
        ratio_gw = abs(e1 - e2) / (2 * a1 * a1 + 2 * a2 * a2)
        if bool(ratio_gw.lower() < min_gap_over_width.lower()):
            min_gap_over_width = ratio_gw
        if bool(ratio_gw <= 1):
            all_disjoint_from_10 = False

    # Case 2 symmetric pure-fold benchmark (a = a_tilde = 1, b = 0, c = -1, d = 1, X = Y = 0):
    #   c_0 = 0 identically, c_2 = -(pi/16)^{4/3}, so eps_* ~ -C^2*T^{-4/3}, G_T ~ (4/3)*C^2*T^{-7/3},
    #   W_T ~ (16/9)*C^2*T^{-10/3}, W_T/G_T ~ (4/3)*T^{-1}.
    saved_params = (A_PT, AT_PT, C_GLOB, D_GLOB)
    sym_rows = []
    try:
        A_PT, AT_PT, C_GLOB, D_GLOB = flint.arb(1), flint.arb(1), flint.arb(-1), flint.arb(1)
        c2_sym_theory = -(c_shil * c_shil)
        for Tint in [100, 400, 1600, 6400]:
            Ta = flint.arb(Tint)
            _, _, es, alp, _ = solve_lemma61(Tint)
            _, _, es_n, _, _ = solve_lemma61(Tint + 1)
            gap_s = abs(es - es_n)
            w_s = 4 * alp * alp
            sym_rows.append({
                "T": Tint,
                "eps_star": arb_str(es, 20),
                "eps_star_scaled_T43": arb_str(es * (Ta ** (flint.arb(4) / 3)), 18),
                "gap_G_T": arb_str(gap_s, 20),
                "gap_scaled_T73": arb_str(gap_s * (Ta ** (flint.arb(7) / 3)), 18),
                "width_W_T": arb_str(w_s, 20),
                "packing_W_over_G": arb_str(w_s / gap_s, 16),
                "packing_times_T": arb_str((w_s / gap_s) * Ta, 16),
            })
        sr_lo, sr_hi = sym_rows[-2], sym_rows[-1]
        sym_slope_eps = float(mpmath.log(abs(mpmath.mpf(sr_lo["eps_star"])) / abs(mpmath.mpf(sr_hi["eps_star"]))) / mpmath.log(4))
        sym_slope_G = float(mpmath.log(mpmath.mpf(sr_lo["gap_G_T"]) / mpmath.mpf(sr_hi["gap_G_T"])) / mpmath.log(4))
        sym_slope_W = float(mpmath.log(mpmath.mpf(sr_lo["width_W_T"]) / mpmath.mpf(sr_hi["width_W_T"])) / mpmath.log(4))
        sym_slope_pack = float(mpmath.log(mpmath.mpf(sr_lo["packing_W_over_G"]) / mpmath.mpf(sr_hi["packing_W_over_G"])) / mpmath.log(4))
        check(abs(sym_slope_eps - 4.0 / 3.0) < 0.02, f"Case 2 eps slope off: {sym_slope_eps}")
        check(abs(sym_slope_G - 7.0 / 3.0) < 0.02, f"Case 2 G slope off: {sym_slope_G}")
        check(abs(sym_slope_W - 10.0 / 3.0) < 0.02, f"Case 2 W slope off: {sym_slope_W}")
        check(abs(sym_slope_pack - 1.0) < 0.02, f"Case 2 packing slope off: {sym_slope_pack}")
        # Verify asymptotic convergence to -C^2 and (4/3)*C^2 at T=6400
        eps_rel_c2 = abs(flint.arb(sr_hi["eps_star_scaled_T43"]) - c2_sym_theory) / abs(c2_sym_theory)
        gap_rel_c2 = abs(flint.arb(sr_hi["gap_scaled_T73"]) - flint.arb(4) / 3 * abs(c2_sym_theory)) / (flint.arb(4) / 3 * abs(c2_sym_theory))
        check(bool(eps_rel_c2 < flint.arb("1e-3")), f"Case 2 eps*T^{4/3} far from -C^2: {eps_rel_c2}")
        check(bool(gap_rel_c2 < flint.arb("1e-3")), f"Case 2 G*T^{7/3} far from 4C^2/3: {gap_rel_c2}")
    finally:
        A_PT, AT_PT, C_GLOB, D_GLOB = saved_params

    # Structured literature comparison matrix
    literature_matrix = [
        {"ref": "Wang (1990)", "system": "Dissipative linear horseshoe", "object": "Inf. many simple sinks", "lebesgue_measure": "0", "hausdorff_dim": "(0, 1/2)"},
        {"ref": "De Simoi (2013), arXiv:1107.3518", "system": "Standard map (large K)", "object": "Inf. many cyclicity-1 elliptic islands", "lebesgue_measure": "0", "hausdorff_dim": ">= 1/4"},
        {"ref": "Berger & De Simoi (2016), arXiv:1404.2308", "system": "Dissipative C^24 unfolding", "object": "Inf. many sinks (all cyclicities)", "lebesgue_measure": "open", "hausdorff_dim": ">= 1/2"},
        {"ref": "Berger & Turaev (2025), arXiv:2507.11375", "system": "C^inf multi-param symp. w/ elliptic pt", "object": "Superexp. Per_k, universality, max emergence", "lebesgue_measure": "full (Kolmogorov-typical family pert.)", "hausdorff_dim": "full"},
        {"ref": "Garrido, Martin & Paradela (2025), arXiv:2411.02761", "system": "RPC3BP (1-param mass ratio mu)", "object": "dim_H H(O,P_mu)=2 & gen. elliptic accum.", "lebesgue_measure": "OPEN (Thm 1.3 proves residual only)", "hausdorff_dim": "open"},
        {"ref": "This work (PC-1588 partial result)", "system": "Exact Shilnikov-fold model & H_kappa", "object": "Single-tangency cascade I_{n,T} & verified H_kappa", "lebesgue_measure": "Case 1 (c0!=0): O(h^{5/2}); Case 2 (c0=0,c2!=0): O(h^{3/4}); uncond. sum <= C T_0^{-7/3}; full S_GMP OPEN", "hausdorff_dim": "s_c = 3/10 (uncond. 1-level); dim_B centers = 3/5 (Case 1) or 3/7 (Case 2)"},
    ]

    out = {
        "theorem": "T5",
        "dps": DPS,
        "prior_art_attribution": {
            "novelty_status": "new_numerical_realization",
            "prior_art": "Renormalization composition and Lemma 6.1/6.2 setup from arXiv:2411.02761v1 Sec. 6 (Eq. 6.1, Lemma 6.1, Lemma 6.2, Eq. 6.8, pp. 39-43), corrected with Theorem 1 gamma=(a_tilde/a)^3 (AUD-04) and Eq. (6.8) Q->P note (AUD-07); limiting H_kappa period-1 twist formula and kappa=9/16 from Dullin, Meiss & Sterling arXiv:chao-dyn/9901025v1 Sec. 3.1 & Moser (1994) (AUD-12)",
            "new_additions": [
                "exact 80-dps Newton-inverted Shilnikov-plus-fold model across T=10..2560 (Case 1 asymmetric: a=1, a_tilde=5/4, c_0=C/5>0) plus Case 2 symmetric benchmark (a=a_tilde=1, b=0, c=-1, d=1, c_0=0, c_2=-C^2) across T=100..6400",
                "measured scaling slopes, exact 1:4 tangency pin, rescaled twist convergence to H_kappa, and T=10..39 disjointness check",
            ],
        },
        "model_params": {
            "a": arb_str(A_PT, 10),
            "a_tilde": arb_str(AT_PT, 10),
            "c_glob": arb_str(C_GLOB, 15),
            "d_glob": arb_str(D_GLOB, 10),
            "gamma_asym": arb_str(gamma_asym, 20),
            "neg_c_d_gamma_exact": arb_str(det_asym, 25),
            "c0_asym_eps_T23": arb_str(c0_asym, 25),
            "c1_asym_alpha_T53": arb_str(c1_asym, 25),
            "C_W_asym_4c1sq": arb_str(C_W_model, 25),
            "omega1_Henon_k20": arb_str(om1_H_20, 25),
        },
        "T_sweep": rows,
        "measured_slopes_640_to_2560": {
            "det_err_slope": round(slope_det, 6),
            "expected_det_err_slope": round(2.0 / 3.0, 6),
            "dkappa_1_4_slope": round(slope_dk14, 6),
            "dkappa_1_4_exact_zero_pinned": dk14_exact_zero,
            "dkappa_1_3_slope": round(slope_dk13, 6),
            "omega1_rel_err_slope": round(slope_om1, 6),
            "width_W_T_slope": round(slope_W, 6),
            "expected_width_slope": round(10.0 / 3.0, 6),
            "gap_G_T_slope": round(slope_G, 6),
            "expected_gap_slope": round(5.0 / 3.0, 6),
            "packing_W_over_G_slope": round(slope_pack, 6),
        },
        "disjointness_check_T10_to_39": {
            "all_disjoint": all_disjoint_from_10,
            "min_gap_over_halfwidth_sum": arb_str(min_gap_over_width, 15),
            "direct_measure_T10_to_39": arb_str(direct_head, 20),
            "analytic_hurwitz_sum_T10_to_inf": arb_str(hurwitz_tail_10, 20),
        },
        "symmetric_case2_benchmark": {
            "params": {"a": "1", "a_tilde": "1", "b": "0", "c": "-1", "d": "1", "X_Y": "0"},
            "theory_c0": "0",
            "theory_c2_neg_C2": arb_str(c2_sym_theory, 25),
            "theory_gap_coeff_4_3_C2": arb_str(flint.arb(4) / 3 * abs(c2_sym_theory), 25),
            "theory_W_over_G_times_T": "4/3",
            "sweep": sym_rows,
            "measured_slopes_1600_to_6400": {
                "eps_star_slope": round(sym_slope_eps, 6),
                "expected_eps_star_slope": round(4.0 / 3.0, 6),
                "gap_G_T_slope": round(sym_slope_G, 6),
                "expected_gap_slope": round(7.0 / 3.0, 6),
                "width_W_T_slope": round(sym_slope_W, 6),
                "expected_width_slope": round(10.0 / 3.0, 6),
                "packing_W_over_G_slope": round(sym_slope_pack, 6),
                "expected_packing_slope": 1.0,
            },
        },
        "literature_matrix": literature_matrix,
    }
    write_json_det(ROOT / "data" / "results_t5.json", out)
    print("T5 OK:",
          f"slopes: det={slope_det:.3f}, W={slope_W:.3f}, G={slope_G:.3f}, om1={slope_om1:.3f},",
          f"dk14={slope_dk14:.3f}, disjoint={all_disjoint_from_10}")


if __name__ == "__main__":
    main()
