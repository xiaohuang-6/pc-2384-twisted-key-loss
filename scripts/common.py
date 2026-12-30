"""Shared strict runtime checks, exact 80-dps Arb/mpmath helpers, and canonical JSON I/O."""

import json
import os
import sys
from pathlib import Path

# Refuse Python optimization flags unconditionally (literal exit 2).
def enforce_no_optimize() -> None:
    if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "").strip() not in ("", "0"):
        sys.stderr.write("ERROR: refusing to run under python3 -O or PYTHONOPTIMIZE.\n")
        sys.exit(2)


enforce_no_optimize()

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

ARB_DPS = 80
flint.ctx.dps = ARB_DPS
mp.mp.dps = ARB_DPS

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"


def arb_log2(x: flint.arb) -> flint.arb:
    return x.log() / flint.arb(2).log()


def arb_h2(x: flint.arb) -> flint.arb:
    """Binary Shannon entropy in bits on [0, 1] using 80-dps Arb."""
    if x < 0 or x > 1:
        raise ValueError(f"h2 argument out of [0, 1]: {x}")
    if x == 0 or x == 1:
        return flint.arb(0)
    ln2 = flint.arb(2).log()
    omx = flint.arb(1) - x
    return -(x * x.log() + omx * omx.log()) / ln2


def arb_g(x: flint.arb) -> flint.arb:
    """Winter bosonic entropy function g(x) = (1+x) h2(x/(1+x)) in bits."""
    if x < 0:
        raise ValueError(f"g argument negative: {x}")
    if x == 0:
        return flint.arb(0)
    return (flint.arb(1) + x) * arb_h2(x / (flint.arb(1) + x))


def arb_D2(x: flint.arb, y: flint.arb) -> flint.arb:
    """Binary KL divergence D2(x || y) in bits."""
    if x < 0 or x > 1 or y < 0 or y > 1:
        raise ValueError(f"D2 arguments out of [0, 1]: {x}, {y}")
    ln2 = flint.arb(2).log()
    res = flint.arb(0)
    if x > 0:
        if y == 0:
            raise ValueError("D2 diverges: x > 0, y == 0")
        res = res + x * (x / y).log()
    omx = flint.arb(1) - x
    omy = flint.arb(1) - y
    if omx > 0:
        if omy == 0:
            raise ValueError("D2 diverges: 1-x > 0, 1-y == 0")
        res = res + omx * (omx / omy).log()
    return res / ln2


def arb_delta_cmi(iota: flint.arb) -> flint.arb:
    """Recovery trace-distance bound delta(iota) = min(1, sqrt((ln2/2)*iota), sqrt(1-2^-iota))."""
    if iota < 0:
        raise ValueError(f"CMI negative: {iota}")
    if iota == 0:
        return flint.arb(0)
    ln2 = flint.arb(2).log()
    b1 = flint.arb(1)
    b2 = (ln2 * iota / flint.arb(2)).sqrt()
    b3 = (flint.arb(1) - (-ln2 * iota).exp()).sqrt()
    return min_arb(min_arb(b1, b2), b3)


def min_arb(a: flint.arb, b: flint.arb) -> flint.arb:
    """Conservative min returning a when upper(a) <= upper(b) (or midpoint tie-break)."""
    if a.mid() <= b.mid():
        return a
    return b


def arb_kappa_ss(delta: flint.arb, d: int) -> flint.arb:
    """Schmitt-Sutter (arXiv:2610.35722, Eq. 9) rate kappa_{delta, d} for delta in [0, 1/16)."""
    if delta < 0:
        raise ValueError(f"delta negative: {delta}")
    if delta == 0:
        return flint.arb(0)
    if delta >= flint.arb(1) / flint.arb(16):
        raise ValueError("kappa_ss requires delta < 1/16")
    x = delta / (flint.arb(1) + delta)
    sx = x.sqrt()
    e = flint.arb(1).exp()
    pi = flint.arb.pi()
    logd = arb_log2(flint.arb(d))
    c_x = (
        pi * sx * arb_log2(flint.arb(4) * e * flint.arb(d) / sx)
        + flint.arb(3) / flint.arb(2) * x * logd
        - flint.arb(3) / flint.arb(4) * x * arb_log2(flint.arb(16) * e / x)
    )
    return delta * logd + (flint.arb(1) + delta) * c_x


def arb_b_ss(delta: flint.arb, d: int) -> flint.arb:
    """Schmitt-Sutter (arXiv:2610.35722, Eq. 51) closed bound 4 sqrt(delta) log2 d + 4 h2(sqrt(delta))."""
    sd = delta.sqrt()
    return flint.arb(4) * sd * arb_log2(flint.arb(d)) + flint.arb(4) * arb_h2(sd)


def arb_str(x: flint.arb, digits: int = 16) -> str:
    """Deterministic decimal string from Arb midpoint (fixed scientific format)."""
    with mp.workdps(max(ARB_DPS, digits + 20)):
        s = x.mid().str(digits + 12, radius=False).strip()
        val = mp.mpf(s)
        return mp.nstr(val, digits)


def arb_rad_str(x: flint.arb) -> str:
    return f"{float(x.rad()):.3e}"


def arb_to_float(x: flint.arb) -> float:
    return float(mp.mpf(x.mid().str(30, radius=False).strip()))


def write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, sort_keys=True) + "\n"
    path.write_text(text, encoding="utf-8")


def require_true(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"CHECK FAILED: {msg}")
