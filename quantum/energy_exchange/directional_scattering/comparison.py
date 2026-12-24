"""Four separately calibrated microwave ports, scored at the remaining phase settings."""

from collections import defaultdict
from fractions import Fraction
from math import radians
from statistics import mean

from gravity.spherical_collapse.material_mirror.contact import phase_power

from . import data
from .floquet import stokes


def predictions():
    rows = data.scan()
    values = []
    controls = defaultdict(list)
    for r in rows:
        reflected = r.port[1] == r.port[2]
        p = stokes(radians(r.alpha), reverse=r.port in ("S11", "S21"))
        powers = (
            r.power,
            p[0 if reflected else 1],
            r.reference,
            phase_power(Fraction(r.alpha, 360), reflected),
        )
        values.append(powers)
        if r.split == "calibration":
            controls[r.port].append(powers)
    scale = {
        p: [mean(col) for col in zip(*v, strict=True)] for p, v in controls.items()
    }
    return [
        (r, *[x / z for x, z in zip(v, scale[r.port], strict=True)])
        for r, v in zip(rows, values, strict=True)
    ]
