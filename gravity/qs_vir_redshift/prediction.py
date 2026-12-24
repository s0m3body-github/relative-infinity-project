"""Enclose the shared static shift and leading Roche and motion terms."""

import csv
import math
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.hajduch_spherical import vacuum_shells

HERE = Path(__file__).resolve().parent
C = F("299792.458")
GM = F(132712440000)
RS = F(695700)
SCALE = 10**17


def values():
    with (HERE / "inputs/geometry.csv").open() as f:
        rows = list(csv.DictReader(f))
    return [{r["key"]: F(r[k]) for r in rows} for k in ("value", "sigma")]


def model(p, position):
    mw, ms, rw, a = (p[k] for k in ("mw", "ms", "rw", "a"))
    r = p[position]
    # Lengths in solar radii. omega² = GM_tot/a³ for the circular orbit.
    wd_arm = a * ms / (mw + ms)
    m_arm = a - wd_arm
    wd_q = GM * mw / (C * C * RS)
    wd, _ = vacuum_shells([rw, 2 * rw], wd_q)
    low, high = root_bounds(1 / wd.clock_squared, SCALE)
    wd_lo, wd_hi = C * (low - 1), C * (high - 1)
    dx = {"nose": -r, "back": r, "pole": 0, "volume": 0}[position]
    height = r if position == "pole" else 0
    inv_d_lo, inv_d_hi = root_bounds(1 / ((a + dx) ** 2 + height**2), SCALE)
    unit = GM / (RS * C)
    own_m = unit * ms / r
    companion_w = unit * ms / a
    companion_m = unit * mw * inv_d_lo
    transverse = unit * (mw + ms) / (2 * a**3) * (wd_arm**2 - (m_arm + dx) ** 2)
    correction = companion_w - own_m + transverse
    lo = wd_lo + correction - unit * mw * inv_d_hi
    hi = wd_hi + correction - companion_m
    assert 0 <= hi - lo < F("1e-10")
    return {
        "wd_self": wd_lo,
        "m_self": own_m,
        "wd_companion": companion_w,
        "m_companion": companion_m,
        "transverse_difference": transverse,
        "lower": lo,
        "upper": hi,
    }


def gr_reference(p, position):
    """Conventional Schwarzschild redshift plus weak-field binary corrections in km/s."""

    def decimal(q):
        return Decimal(q.numerator) / Decimal(q.denominator)

    # Re-evaluate in kilometres with a separate decimal square-root implementation.
    gm1, gm2 = (decimal(GM * p[k]) for k in ("mw", "ms"))
    rw, a, r = (decimal(RS * p[k]) for k in ("rw", "a", position))
    c = decimal(C)
    wd = c * (1 / (1 - 2 * gm1 / (rw * c * c)).sqrt() - 1)
    x1 = -a * gm2 / (gm1 + gm2)
    displacement = {"back": r, "nose": -r, "pole": 0, "volume": 0}[position]
    x2 = x1 + a + displacement
    z = r if position == "pole" else 0
    separation = ((x2 - x1) ** 2 + z**2).sqrt()
    omega2 = (gm1 + gm2) / a**3
    return (
        wd
        + (gm2 / a - gm2 / r - gm1 / separation + omega2 * (x1 * x1 - x2 * x2) / 2) / c
    )


def prediction(out):
    p, errors = values()
    with (out / "prediction.csv").open("w", newline="") as f:
        writer = None
        for pos in ("pole", "back", "nose", "volume"):
            m = model(p, pos)
            reference = gr_reference(p, pos)
            assert m["lower"] <= F(reference) <= m["upper"]
            row = dict(
                gr_reference_kms=str(reference),
                position=pos,
                **{k: float(v) for k, v in m.items()},
                lower_exact=str(m["lower"]),
                upper_exact=str(m["upper"]),
            )
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
    effects = {}
    for k, s in errors.items():
        hi = model(dict(p, **{k: p[k] + s}), "pole")["lower"]
        lo = model(dict(p, **{k: p[k] - s}), "pole")["lower"]
        effects[k] = float((hi - lo) / 2)
    with (out / "geometry_sensitivity.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["parameter", "signed_kms_per_quoted_sigma"])
        writer.writerows(effects.items())
        writer.writerow(
            ["independent_quadrature_scenario", math.hypot(*effects.values())]
        )
    return float(model(p, "pole")["lower"])
