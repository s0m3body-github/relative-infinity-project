"""Projection of a local microwave field onto resolved hyperfine transitions."""

import cmath
import csv
from math import atan2, cos, hypot, sin, sqrt
from pathlib import Path

from ..angular import weight
from ..coupling import MU_B_OVER_H

HERE = Path(__file__).resolve().parent
SOURCE = "https://arxiv.org/pdf/1807.03619"
# PE1 and the coil parameters come from S1–S3. S4 supplies the rate records.
FIELD = tuple(
    a * cmath.exp(-1j * p)
    for a, p in zip((5.023, 5.757, 1.600), (-1.941, -1.873, 0), strict=True)
)
RB_GS, RB_GI = 2.0023, -0.000995141
MAGNETON_KHZ_UT = float(MU_B_OVER_H / 10**9)
HYPERFINE_KHZ = 6834682.611


def readings():
    with (HERE / "rates.csv").open() as f:
        return list(csv.DictReader(f))


def bias(axis, calibrated=True):
    if axis not in ("x", "z"):
        raise ValueError("Use one of the two measured coil settings.")
    if not calibrated:
        return (300.0, 0.0, 0.0) if axis == "x" else (0.0, 0.0, 300.0)
    if axis == "z":
        return (-6.05, 0.14, 302.0 - 1.12)
    x = 302.0 * 1.001
    return (x * cos(0.0013) - 6.05, 0.14, -x * sin(0.0013) - 1.12)


def basis(direction):
    length = hypot(*direction)
    if length == 0:
        raise ValueError("The quantization axis must be nonzero.")
    x, y, z = (v / length for v in direction)
    s = hypot(x, z)
    u = (z / s, 0.0, -x / s) if s else (1.0, 0.0, 0.0)
    v = (y * u[2], z * u[0] - x * u[2], -y * u[0])
    return u, v, (x, y, z)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def component(field, direction, q, *, erase_handedness=False):
    u, v, n = basis(direction)
    if q == 0:
        return abs(dot(n, field))
    a, b = dot(u, field), dot(v, field)
    if erase_handedness:
        return hypot(abs(a), abs(b)) / sqrt(2)
    return abs(a - 1j * q * b) / sqrt(2)


def spherical_reference(direction, q):
    """Paper Eq. 2 in polar/azimuthal angles, independent of the transverse basis."""
    x, y, z = direction
    alpha, beta = atan2(y, x), atan2(hypot(x, y), z)
    nx, ny, nz = sin(beta) * cos(alpha), sin(beta) * sin(alpha), cos(beta)
    bx, by, bz = (abs(v) for v in FIELD)
    px, py = (-cmath.phase(v) for v in FIELD[:2])
    parallel = (
        (nx * bx) ** 2
        + (ny * by) ** 2
        + (nz * bz) ** 2
        + 2 * nx * ny * bx * by * cos(px - py)
        + 2 * nx * nz * bx * bz * cos(px)
        + 2 * ny * nz * by * bz * cos(py)
    )
    if q == 0:
        return sqrt(max(0.0, parallel))
    handed = (
        nz * bx * by * sin(px - py) - ny * bx * bz * sin(px) + nx * by * bz * sin(py)
    )
    return sqrt(max(0.0, (bx**2 + by**2 + bz**2 - parallel) / 2 + q * handed))


def spin_moment(q, bias_ut):
    """Rb moment in Bohr magnetons using I=3/2, S=1/2, including static-field mixing."""

    # Product basis |m-1/2,up>, |m+1/2,down>. The table starts at F=1,m=1.
    def upper(m):
        if m == 2:
            return 1.0, 0.0
        a = HYPERFINE_KHZ / 2
        angle = atan2(
            a * sqrt(4 - m * m), a * m + (RB_GS - RB_GI) * MAGNETON_KHZ_UT * bias_ut
        )
        return cos(angle / 2), sin(angle / 2)

    up, down = upper(1)
    g = (-down, up)
    e = upper(1 + q)
    if q == 0:
        op = ((RB_GS + RB_GI) / 2 * g[0], (-RB_GS + 3 * RB_GI) / 2 * g[1])
    elif q == 1:
        op = ((RB_GS * g[1] + sqrt(3) * RB_GI * g[0]) / sqrt(2), 0.0)
    elif q == -1:
        op = (
            2 * RB_GI * g[0] / sqrt(2),
            (RB_GS * g[0] + sqrt(3) * RB_GI * g[1]) / sqrt(2),
        )
    else:
        raise ValueError("A magnetic vector has q = -1, 0, +1.")
    return abs(dot(e, op))


def response(axis, q, model="vector", calibrated=True):
    direction = bias(axis, calibrated)
    if model in ("reference", "mixed"):
        static = hypot(*direction) if model == "mixed" else 0
        return spin_moment(q, static) * spherical_reference(direction, q)
    if model not in ("vector", "no handedness", "equal strengths"):
        raise ValueError("Unknown response model.")
    strength = 1 if model == "equal strengths" else sqrt(weight(1, 1, q))
    return strength * component(
        FIELD, direction, q, erase_handedness=model == "no handedness"
    )


def transfer(rows, model="vector", calibrated=True):
    anchor = next(r for r in rows if (r["axis"], r["q"]) == ("z", "-1"))
    scale = float(anchor["effective_khz"]) / response("z", -1, model, calibrated)
    return [scale * response(r["axis"], int(r["q"]), model, calibrated) for r in rows]
