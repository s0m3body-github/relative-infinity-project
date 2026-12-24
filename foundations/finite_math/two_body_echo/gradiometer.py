"""Moody–Paik three-orientation trace from their surveyed pendulum and proof-mass geometry."""

import json
from fractions import Fraction as F
from math import asin, cos, pi, radians, sin, sqrt
from functools import lru_cache

from gravity.tungsten_phase.apparatus import G
from gravity.static_fields.compare_static_gravity import root_bounds

from .extract import DATA

MEASUREMENT = json.loads((DATA / "lead_pendulum.json").read_text())
GEOMETRY = MEASUREMENT["geometry"]
PIVOT_X, PIVOT_Z, ARM = (
    F(GEOMETRY[key]) for key in ("pivot_horizontal_m", "pivot_vertical_m", "arm_m")
)
BASELINE = F(GEOMETRY["baseline_m"])
SOURCE_KG, ANGLE_DEG = GEOMETRY["mass_kg"], GEOMETRY["angle_deg"]


def spatial_bound():
    """Uniform Eötvös error after keeping degree four in the three-axis trace."""
    lower_r = root_bounds(PIVOT_X**2 + PIVOT_Z**2, 10**12)[0] - ARM
    q = BASELINE / (2 * lower_r)
    tail = q**4 * (6 / (1 - q * q) + 2 * q * q / (1 - q * q) ** 2)
    return 3 * F(str(G)) * SOURCE_KG * 10**9 / lower_r**3 * tail


@lru_cache
def prediction(phases=1024):
    if phases < 8 or phases % 4:
        raise ValueError(
            "Use a positive multiple of four with at least eight phase nodes"
        )
    k = sin(radians(ANGLE_DEG) / 2)
    s = float(BASELINE) / 2
    scale = G * SOURCE_KG * 1e9
    # One upward sensitive axis points away from the pendulum. The other two
    # are rotations by 120 degrees about the vertical. The source moves in x,z.
    directions = [-sqrt(2 / 3) * cos(j * 2 * pi / 3) for j in range(3)]
    records, time = [], [0.0]
    for i in range(phases):
        u = 2 * pi * i / phases
        ang = 2 * asin(k * cos(u))
        x = float(PIVOT_X) - float(ARM) * sin(ang)
        z = float(PIVOT_Z) - float(ARM) * cos(ang)
        r = sqrt(x * x + z * z)
        full = leading = 0.0
        for nx in directions:
            proj = nx * x + z / sqrt(3)
            outer = (proj - s) / (r * r - 2 * s * proj + s * s) ** 1.5
            inner = (proj + s) / (r * r + 2 * s * proj + s * s) ** 1.5
            full += (outer - inner) / (2 * s)
            u_axis = proj / r
            p4 = (35 * u_axis**4 - 30 * u_axis**2 + 3) / 8
            leading += 4 * s * s * p4 / r**5
        records.append((full * scale, leading * scale))
        mid = u + pi / phases
        time.append(time[-1] + 1 / sqrt(1 - k * k * cos(mid) ** 2))
    # RMS in-phase Fourier amplitudes, positive phase toward the detector.
    weights = [
        sqrt(2)
        * cos(2 * pi * t / time[-1])
        / sqrt(1 - k * k * cos(2 * pi * i / phases) ** 2)
        for i, t in enumerate(time[:-1])
    ]
    return {
        key: sum(w * row[j] for w, row in zip(weights, records, strict=True)) / time[-1]
        for j, key in enumerate(("full_E", "leading_E"))
    }
