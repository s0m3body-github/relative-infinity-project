"""Outward arithmetic for the Rayleigh quotient of the deposited molecular trial states."""

import argparse
import csv
import json
from fractions import Fraction as F
from functools import cache, lru_cache
from math import ceil, factorial, floor
from pathlib import Path

from .constants import DATA, MASS_RATIO


@lru_cache(maxsize=8192)
def integral_terms(f, start, end, k):
    """Analytic perimetric moments after the angle coordinate is integrated on [0,1]."""
    delta = end - start

    @cache
    def uniform(exponent):
        if not delta:
            return start ** (-exponent)
        return (start ** (1 - exponent) - end ** (1 - exponent)) / (
            delta * (exponent - 1)
        )

    def angular(exponent, z_power):
        if not delta:
            return start ** (-exponent) / (1 + z_power)
        if not z_power:
            return uniform(exponent)
        if z_power == 1:
            return (uniform(exponent - 1) - start * uniform(exponent)) / delta
        return (
            uniform(exponent - 2)
            - 2 * start * uniform(exponent - 1)
            + start**2 * uniform(exponent)
        ) / delta**2

    overlap = []
    cp = []
    cd = []
    for inv_r in range(3):

        def part(j, t, radial_order=inv_r):
            exponent = k + 5 - radial_order - j
            return (
                factorial(j)
                * factorial(exponent - 1)
                * angular(exponent, t)
                / f ** (j + 1)
            )

        t0 = part(0, 1) - part(0, 2)
        s = part(1, 0)
        s2 = part(2, 0)
        overlap.append(s2 + s + t0)
        # cos(angle at p) times (s+z)(s+1-z).
        cp.append(2 * part(2, 1) - s2 + 4 * part(1, 1) - 2 * part(1, 2) - s + t0)
        cd.append(s2 - 2 * part(2, 1) + s - 2 * part(1, 2) + t0)
        if inv_r == 0:
            ce = s2 + s - t0
        if inv_r == 1:
            potential = overlap[1] - 2 * s - part(0, 0)
    return overlap, cp, cd, ce, potential


def element(left, right):
    a, b, c, k = left
    d, e, f, j = right
    ov, cp, cd, ce, v = integral_terms(
        a + b + d + e, c + f + b + e, c + f + a + d, k + j
    )
    nuc = c * f * ov[0] - (c * j + k * f) * ov[1] + k * j * ov[2]
    te = ((a * d + b * e) * ov[0] + (a * e + b * d) * ce) / 2
    tp = (a * d * ov[0] + nuc + (a * f + c * d) * cp[0] - (a * j + k * d) * cp[1]) / 2
    td = (b * e * ov[0] + nuc + (b * f + c * e) * cd[0] - (b * j + k * e) * cd[1]) / 2
    return ov[0], te, tp, td, v


def certify(ion, directory=DATA):
    with (directory / (ion[:-1] + "_trial.csv")).open() as f:
        rows = list(csv.DictReader(f))
    states = [(F(r["ep"]), F(r["ed"]), F(r["pd"]), int(r["power"])) for r in rows]
    weights = [F(r["coefficient"]) for r in rows]
    # Round each weighted exact summand outward before accumulation to avoid explosive denominators.
    unit = 10**22
    low = [0] * 5
    high = [0] * 5
    for i, left in enumerate(states):
        for j in range(i + 1):
            factor = weights[i] * weights[j] * (1 if i == j else 2) * unit
            for h, val in enumerate(element(left, states[j])):
                low[h] += floor(factor * val)
                high[h] += ceil(factor * val)
    assert 0 < low[0] and high[4] < 0 and min(low[1:4]) > 0
    masses = MASS_RATIO[ion]
    t = [v[1] + v[2] / masses[0] + v[3] / masses[1] for v in (low, high)]
    # Minimize over a common spatial dilation, E = -V²/(4 S T). All three sums are unnormalized.
    energy = [-F(low[4] ** 2, 4 * low[0]) / t[0], -F(high[4] ** 2, 4 * high[0]) / t[1]]
    labels = (
        "norm",
        "electron_kinetic",
        "proton_kinetic_unit_mass",
        "second_kinetic_unit_mass",
        "potential",
    )
    return {
        "ion": ion,
        "basis_size": len(rows),
        "sums": {
            label: [str(F(a, unit)), str(F(b, unit))]
            for label, a, b in zip(labels, low, high, strict=True)
        },
        "rayleigh_interval_hartree": [str(v) for v in energy],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trials", type=Path, default=DATA)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    result = {ion: certify(ion, args.trials) for ion in MASS_RATIO}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
