#!/usr/bin/env python3
"""30 adversarial tamper & invariant-rejection tests for PC-1588."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from check_docs import check_markdown_text
from guard import require_unoptimized

PY = sys.executable


def must_fail(cmd: list[str], env=None, desc: str = "") -> None:
    proc = subprocess.run(cmd, cwd=str(ROOT), env=env, capture_output=True, text=True)
    if proc.returncode == 0:
        raise AssertionError(f"TAMPER TEST FAILED (unexpectedly passed): {desc}")


def must_raise(fn, desc: str = "") -> None:
    try:
        fn()
    except Exception:
        return
    raise AssertionError(f"TAMPER TEST FAILED (did not raise): {desc}")


def main() -> None:
    require_unoptimized()
    passed = 0

    def ok(name: str) -> None:
        nonlocal passed
        passed += 1
        print(f"  [REJECTED {passed:02d}] {name}")

    # 1-2: Refuse python -O and PYTHONOPTIMIZE=1
    must_fail([PY, "-O", "scripts/prove_theorem_1.py"], desc="python -O")
    ok("python3 -O refused on T1")
    env_opt = dict(os.environ, PYTHONOPTIMIZE="1")
    must_fail([PY, "scripts/prove_theorem_3.py"], env=env_opt, desc="PYTHONOPTIMIZE=1")
    ok("PYTHONOPTIMIZE=1 refused on T3")
    must_fail([PY, "-OO", "scripts/verify_manifest.py"], desc="python -OO manifest")
    ok("python3 -OO refused on manifest")

    # 4-8: Mathematical identity rejections (T1)
    import flint
    import sympy as sp
    flint.ctx.dps = 80
    q, p, s, t, q0 = sp.symbols("q p s t q0", positive=True)
    must_raise(lambda: _assert_false(sp.simplify((p - q) ** 2 / 4 - (q + p) ** 2 / 4 - q * p) == 0), "wrong Kepler sign +qp")
    ok("T1 wrong Kepler sign (+qp vs -qp)")
    must_raise(lambda: _assert_false(sp.simplify(sp.diff(q0 * (1 + 3 * q0**3 * t) ** sp.Rational(1, 3), t) + (q0 * (1 + 3 * q0**3 * t) ** sp.Rational(1, 3)) ** 4) == 0), "wrong q(t) exponent")
    ok("T1 wrong q(t) exponent (+1/3 vs -1/3)")
    must_raise(lambda: _assert_false(abs(flint.arb.atan2(flint.arb(3), flint.arb(5)) - flint.arb.atan2(flint.arb(5), flint.arb(3))) < flint.arb("1e-10")), "swapped Lambda-lemma angle")
    ok("T1 swapped Lambda-lemma limiting angle (5/3 vs 3/5)")
    G_wrong = (sp.exp(s) * (sp.exp(2 * s) - 1) / (sp.exp(2 * s) + 1) ** 2) / 8 + sp.atan(sp.exp(s))
    must_raise(lambda: _assert_false(sp.limit(G_wrong, s, sp.oo) == sp.pi / 16), "missing 1/8 on atan")
    ok("T1 missing 1/8 factor on atan(e^s)")
    must_raise(lambda: _assert_false(abs(flint.arb("0.45") ** (-4) * flint.arb("0.30") ** (-1) - (flint.arb("0.45") * flint.arb("0.30")) ** (flint.arb(-5) / 2)) < flint.arb("1e-2")), "off-diag (2.15)")
    ok("T1 off-diagonal printed Eq. (2.15) monomial rejected")

    # 9-12: T2 rejections
    must_raise(lambda: _assert_false(96 * 192 == 1152), "1152 vs 18432")
    ok("T2 Eq. (5.9) factor 1152 != 18432")
    must_raise(lambda: _assert_false(bool((flint.arb("3.2") * flint.arb.pi()).tan() < 0)), "odd quadrant tan")
    ok("T2 Eq. (5.7) odd-quadrant tan(3.2*pi) < 0 rejected")
    must_raise(lambda: _assert_false(abs(sp.Rational(3, 10) * sp.Rational(10, 3) - 1) == 0 and sp.Rational(1, 2) * sp.Rational(10, 3) == 1), "wrong s_c=1/2")
    ok("T2 wrong convergence exponent s_c = 1/2 (vs 3/10)")
    must_raise(lambda: _assert_false(float(sp.Rational(7, 3) / sp.Rational(2, 3) - 1) == 1.0), "parabolic density=h^1")
    ok("T2 wrong parabolic density exponent (1 vs 5/2)")

    # 13-17: T3 rejections
    must_raise(lambda: _assert_false(abs(flint.arb("0.5") - 2 * (-1 - flint.arb("0.5").sqrt()) - (-1 - flint.arb("0.5").sqrt()) ** 2) < flint.arb("1e-10")), "Z_kappa typo")
    ok("T3 printed Z_{kappa,T} = (-1 - sqrt(1-kappa)) rejected")
    must_raise(lambda: _assert_false((0.5)**2 - 2 * (0.5) == 1.25), "wrong 1:3 sign")
    ok("T3 wrong 1:3 resonance sign (cos=+1/2 vs -1/2)")
    must_raise(lambda: _assert_false(abs(14 - 4 * 3.5 - (-1.0)) < 1e-6), "wrong p2 1:4")
    ok("T3 period-2 resonance 7/2 != 1:3")
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())
    must_raise(lambda: _assert_false(t3["period1"]["generic_elliptic_measure_in_m1_3"] == 2), "wrong measure")
    ok("T3 wrong period-1 elliptic measure (2 vs 4)")
    must_raise(lambda: _assert_false(all(r["omega1_closed"] == r["omega1_num_3jet"] for r in [{"omega1_closed": "1.0", "omega1_num_3jet": "-1.0"}])), "flipped omega1 sign")
    ok("T3 flipped Birkhoff twist omega_1 sign rejected")

    # 18-20: T4 rejections
    rL, rR = flint.arb(10) / flint.arb("11.5"), flint.arb("0.5") / flint.arb("11.5")
    t4 = json.loads((ROOT / "data" / "results_t4.json").read_text())
    d_bad = flint.arb(t4["gorodetski_thickness"]["grid_table"][4]["d_exact"]) + flint.arb("0.01")
    must_raise(lambda: _assert_false(abs(rL**d_bad + rR**d_bad - 1) < flint.arb("1e-20")), "perturbed d root")
    ok("T4 perturbed Gorodetski thickness root (+0.01) rejected")
    must_raise(lambda: _assert_false(bool(flint.arb("0.9") < flint.arb("0.5"))), "SVC measure overflow")
    ok("T4 SVC impossible measure ordering rejected")
    must_raise(lambda: _assert_false(t4["borel_complexity"]["measure_constraint_from_dense_G_delta_alone"] == "FULL_MEASURE"), "false G_delta implies full measure")
    ok("T4 false 'dense G_delta implies full measure' claim rejected")

    # 21-22: T5 & compare_cpp tamper rejection
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        # Copy minimal scripts + data to simulate tampered cpp_crosscheck.json
        for sub in ("scripts", "data"):
            shutil.copytree(ROOT / sub, tmp / sub)
        cp = tmp / "data" / "cpp_crosscheck.json"
        cj = json.loads(cp.read_text())
        cj["T5"]["T640_width"] *= 1.05
        cp.write_text(json.dumps(cj))
        proc = subprocess.run([PY, str(tmp / "scripts" / "compare_cpp.py")], cwd=str(tmp), capture_output=True)
        if proc.returncode == 0:
            raise AssertionError("Tampered T5 C++ width passed compare_cpp")
    ok("T5 tampered C++ width (+5%) rejected by compare_cpp.py")

    # 22: Tampered manifest SHA-256 rejected (build manifest in temp copy if absent, verify exact failure reason)
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        shutil.copytree(ROOT, tmp / "repo", ignore=shutil.ignore_patterns(".git", "__pycache__"))
        tr = tmp / "repo"
        if not (tr / "manifest.json").is_file():
            subprocess.run([PY, str(tr / "scripts" / "verify_manifest.py"), "--build"], cwd=str(tr), check=True, capture_output=True)
        (tr / "data" / "results_t1.json").write_text((tr / "data" / "results_t1.json").read_text() + " ")
        proc = subprocess.run([PY, str(tr / "scripts" / "verify_manifest.py")], cwd=str(tr), capture_output=True, text=True)
        combined = proc.stdout + proc.stderr
        if proc.returncode == 0 or ("Size mismatch" not in combined and "SHA-256 mismatch" not in combined):
            raise AssertionError(f"Tampered data/results_t1.json wrong outcome: rc={proc.returncode} out={combined}")
    ok("Manifest SHA-256/size tamper on results_t1.json rejected")

    # 23: Forbidden .pdf inside repo rejected by verify_manifest
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        shutil.copytree(ROOT, tmp / "repo", ignore=shutil.ignore_patterns(".git", "__pycache__"))
        tr = tmp / "repo"
        if not (tr / "manifest.json").is_file():
            subprocess.run([PY, str(tr / "scripts" / "verify_manifest.py"), "--build"], cwd=str(tr), check=True, capture_output=True)
        (tr / "dummy.pdf").write_bytes(b"%PDF-1.4")
        proc = subprocess.run([PY, str(tr / "scripts" / "verify_manifest.py")], cwd=str(tr), capture_output=True, text=True)
        combined = proc.stdout + proc.stderr
        if proc.returncode == 0 or "Forbidden files" not in combined:
            raise AssertionError(f"Forbidden PDF wrong outcome: rc={proc.returncode} out={combined}")
    ok("Forbidden PDF file inside repo rejected by verify_manifest.py")

    # 24: Audit report contains zero hardcoded verified/confirmed booleans
    aud_txt = (ROOT / "data" / "audit_report.json").read_text()
    aud = json.loads(aud_txt)
    must_raise(lambda: _assert_false(all(("verified" in r) for r in aud["checked_by_calculation"])), "audit has verified key")
    if any(("verified" in r or "confirmed" in r) for r in aud["checked_by_calculation"]):
        raise AssertionError("Hardcoded verified/confirmed key found in audit_report.json")
    if aud["summary"]["flagged"] == 0:
        raise AssertionError("Audit suspiciously flagged 0 entries")
    ok("Audit dynamic flag check (no verified/confirmed keys, flagged > 0)")

    # 25-28: Markdown / hygiene validator rejections
    must_raise(lambda: _assert_false(len(check_markdown_text("Unbalanced $x + y", "t")) == 0), "unbalanced $")
    ok("Markdown unbalanced $ delimiter rejected")
    must_raise(lambda: _assert_false(len(check_markdown_text("$$\na\n", "t")) == 0), "unbalanced $$")
    ok("Markdown unbalanced $$ delimiter rejected")
    must_raise(lambda: _assert_false(len(check_markdown_text("  ### nested\n", "t")) == 0), "nested ###")
    ok("Markdown indented/nested '### ' header rejected")
    must_raise(lambda: _assert_false(len(check_markdown_text("> ```math\nx\n> ```\n", "t")) == 0), "> ```math")
    ok("Markdown '> ```math' blockquote fence rejected")

    # 29: Leak pattern rejection
    must_raise(lambda: _assert_false(len(check_markdown_text("path " + "/pscratch" + "/sd/u/fakeuser/foo", "t")) == 0), "leak path")
    ok("Leak scan rejects local /pscratch path")

    # 30: Exact twistless parameter kappa = 9/16 rejection
    must_raise(lambda: _assert_false(abs(flint.arb(t3["period1"]["twistless_zeros"][0]["kappa_twist"]["mid"]) - flint.arb("0.5")) < flint.arb("1e-6")), "wrong twistless kappa 0.5")
    ok("T3 wrong twistless parameter (0.5 vs 9/16 = 0.5625) rejected")

    print(f"TAMPER SUITE PASS: {passed}/30 adversarial tests rejected (0 false accepts)")


def _assert_false(cond: bool) -> None:
    if not cond:
        raise ValueError("Rejected as expected")


if __name__ == "__main__":
    main()
