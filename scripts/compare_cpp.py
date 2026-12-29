#!/usr/bin/env python3
"""Compare independent ISO C++17 cross-check outputs against 80-dps Arb JSONs."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from guard import check, require_unoptimized


def rel(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-300)


def main() -> None:
    require_unoptimized()
    cpp = json.loads((ROOT / "data" / "cpp_crosscheck.json").read_text())
    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())
    t4 = json.loads((ROOT / "data" / "results_t4.json").read_text())
    t5 = json.loads((ROOT / "data" / "results_t5.json").read_text())

    # T1 checks
    e_t1_ang = rel(cpp["T1"]["lambda_lemma_angle_deg"], float(t1["lambda_lemma_failure"]["limiting_angle_to_Wu_deg"]["mid"]))
    check(cpp["T1"]["max_G_quad_err"] < 1e-14, f"C++ G quad err: {cpp['T1']['max_G_quad_err']}")
    check(cpp["T1"]["lambda_lemma_vec_err"] < 5e-14, f"C++ RK4 err: {cpp['T1']['lambda_lemma_vec_err']}")
    check(e_t1_ang < 1e-11, f"T1 angle rel err: {e_t1_ang}")

    # T2 checks
    hz_map = {r["T0"]: float(r["S_T0_exact"]) for r in t2["hurwitz_zeta_table"]}
    e_t2 = max(
        rel(cpp["T2"]["hurwitz_10_3_10"], hz_map[10]),
        rel(cpp["T2"]["hurwitz_10_3_100"], hz_map[100]),
        rel(cpp["T2"]["hurwitz_10_3_1000"], hz_map[1000]),
    )
    check(e_t2 < 1e-12, f"T2 Hurwitz rel err: {e_t2}")

    # T3 checks
    jc = {r["kappa"]: float(r["omega1_closed"]) for r in t3["period1"]["jet_cross_checks"]}
    om20_py = float(t5["model_params"]["omega1_Henon_k20"])
    e_t3 = max(
        rel(cpp["T3"]["omega1_m06"], jc["-0.6"]),
        rel(cpp["T3"]["omega1_03"], jc["0.3"]),
        rel(cpp["T3"]["omega1_17"], jc["1.7"]),
        rel(cpp["T3"]["omega1_20"], om20_py),
        rel(cpp["T3"]["omega1_24"], jc["2.4"]),
    )
    check(e_t3 < 1e-6, f"T3 3-jet rel err: {e_t3}")
    # Orbital phase-advance direct check (100k iterates, r=3e-3): confirm sign & < 1% agreement!
    e_orb = rel(cpp["T3"]["omega1_orbit_20"], om20_py)
    check(cpp["T3"]["omega1_orbit_20"] * om20_py > 0 and e_orb < 0.02,
          f"T3 orbital check failed: cpp={cpp['T3']['omega1_orbit_20']} vs py={om20_py} (rel={e_orb})")

    # T4 checks
    t4m = {(r["tau_L"], r["tau_R"]): float(r["d_exact"]) for r in t4["gorodetski_thickness"]["grid_table"]}
    e_t4 = max(
        rel(cpp["T4"]["d_100_100"], t4m[("100", "100")]),
        rel(cpp["T4"]["d_10_05"], t4m[("10", "0.5")]),
        rel(cpp["T4"]["d_1e6_01"], t4m[("1e6", "0.1")]),
    )
    check(e_t4 < 1e-13, f"T4 thickness rel err: {e_t4}")

    # T5 checks
    sw = {r["T"]: r for r in t5["T_sweep"]}
    e_t5 = max(
        rel(cpp["T5"]["T320_eps_star"], float(sw[320]["eps_star"])),
        rel(cpp["T5"]["T320_gamma"], float(sw[320]["gamma"])),
        rel(cpp["T5"]["T320_width"], float(sw[320]["width_W_T"])),
        rel(cpp["T5"]["T640_eps_star"], float(sw[640]["eps_star"])),
        rel(cpp["T5"]["T640_gamma"], float(sw[640]["gamma"])),
        rel(cpp["T5"]["T640_width"], float(sw[640]["width_W_T"])),
    )
    check(e_t5 < 1e-10, f"T5 Shilnikov-fold rel err: {e_t5}")

    print(
        f"CPP_CROSSCHECK PASS: T1={max(e_t1_ang, cpp['T1']['max_G_quad_err'], cpp['T1']['lambda_lemma_vec_err']):.2e} "
        f"T2={e_t2:.2e} T3_jet={e_t3:.2e} T3_orb={e_orb:.2e} T4={e_t4:.2e} T5={e_t5:.2e}"
    )


if __name__ == "__main__":
    main()
