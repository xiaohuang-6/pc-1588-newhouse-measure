"""Runtime guards and deterministic high-precision helpers for PC-1588."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

import flint
import mpmath

DPS = 80
flint.ctx.dps = DPS
mpmath.mp.dps = DPS


def require_unoptimized() -> None:
    """Refuse execution under python -O / -OO / PYTHONOPTIMIZE (exit code 2)."""
    env_opt = os.environ.get("PYTHONOPTIMIZE", "")
    if (not __debug__) or sys.flags.optimize > 0 or (env_opt not in ("", "0")):
        sys.stderr.write(
            "ERROR: Refusing optimized Python execution (-O / -OO / PYTHONOPTIMIZE != 0).\n"
        )
        sys.exit(2)


def check(cond: bool, msg: str) -> None:
    """Explicit runtime check (never stripped unlike bare assert)."""
    if not cond:
        raise ValueError(f"VERIFICATION_FAILED: {msg}")


def arb_str(x: flint.arb, digits: int = 35) -> str:
    """Deterministic decimal midpoint string from an Arb ball (parseable by float/mpf)."""
    return x.str(digits, radius=False)


def arb_err_bound(x: flint.arb) -> float:
    """Upper bound on ball radius as a plain float."""
    return float(x.rad())


def arb_ball_dict(x: flint.arb, digits: int = 40) -> dict[str, str]:
    """Return midpoint and rigorous radius string for an Arb enclosure."""
    mid = x.mid()
    rad = x.rad()
    return {
        "mid": flint.arb(mid).str(digits, radius=False),
        "rad": flint.arb(rad).str(10, radius=False),
    }


def arb_abs_le(x: flint.arb, bound: str | float) -> bool:
    """Return True iff the entire Arb ball |x| <= bound."""
    b = flint.arb(str(bound))
    return bool(abs(x) <= b)


def arb_isolate_root(f, a: flint.arb, b: flint.arb, tol_exp: int = -70) -> flint.arb:
    """Certified bisection isolation of a simple root of f in [a, b] using Arb."""
    fa = f(a)
    fb = f(b)
    check(not fa.contains(0) and not fb.contains(0), "Endpoint ball contains zero")
    check(bool(fa * fb < 0), "Endpoints do not strictly bracket a root")
    tol = flint.arb(10) ** tol_exp
    lo, hi = a, b
    flo = fa
    for _ in range(400):
        mid = (lo + hi) * flint.arb("0.5")
        if bool(hi - lo <= tol):
            return lo.union(hi)
        fmid = f(mid)
        if fmid.contains(0):
            # Shrink via narrow sub-probe or widen return only if already tight
            if bool(hi - lo <= flint.arb(10) ** (tol_exp + 15)):
                return lo.union(hi)
            # Perturb probe slightly to avoid sitting exactly on the root ball
            p = lo + (hi - lo) * flint.arb("0.4999999999")
            fp = f(p)
            if not fp.contains(0):
                mid, fmid = p, fp
            else:
                return lo.union(hi)
        if bool(flo * fmid < 0):
            hi = mid
        else:
            lo = mid
            flo = fmid
    return lo.union(hi)


def arb_newton_certify(f, df, x0: flint.arb, half_width: str = "1e-65") -> flint.arb:
    """Krawczyk / interval-Newton existence & uniqueness certification on a tiny ball."""
    h = flint.arb(half_width)
    # Build narrow interval enclosure centered at midpoint of x0
    c = flint.arb(x0.mid())
    box = c + flint.arb(0, h)
    fc = f(c)
    dfb = df(box)
    check(not dfb.contains(0), "Derivative ball contains zero in Newton certification")
    img = c - fc / dfb
    # Strict containment inside box proves unique simple root in box
    check(bool(img.lower() > box.lower()) and bool(img.upper() < box.upper()),
          f"Interval Newton failed contraction: img={img}, box={box}")
    return img


def write_json_det(path: Path, obj: Any) -> None:
    """Write deterministic canonical UTF-8 JSON (sorted keys, trailing newline)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    path.write_text(text, encoding="utf-8")


def require_flint_dps() -> None:
    flint.ctx.dps = DPS
    mpmath.mp.dps = DPS
