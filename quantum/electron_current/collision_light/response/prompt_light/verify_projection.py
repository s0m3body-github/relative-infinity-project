"""Cross-check each magnetic population by integrating positive angular intensities directly."""

import json
from math import pi, sqrt
import numpy as np
from scipy.special import roots_legendre, spherical_jn
from ... import readout
from ..material_channels import born, integrals, measurements, model
from ..orbital_mixing import quench
from . import detector


def integrate(count, energy, order=640):
    d = born.calculate(count, detector.DATA, energy)
    g = measurements.calibration(count, "mixed")
    key = str(float(energy))
    at55 = energy == 55
    data = quench.extra(count) if at55 else model.material(count)
    ki = d["ki"]
    x, w = roots_legendre(order)
    harm = {}
    # Accumulate full amplitudes at each angle, then square and integrate per spin.
    amps = {}
    for a, (l, _) in d["targets"].items():
        k = d["k"][a]
        q = np.sqrt((ki - k) ** 2 + 2 * ki * k * (1 - x))
        z = (ki - k * x) / q
        r = np.array(d["edge"])
        moment = spherical_jn(l, q[:, None] * r) @ np.array(d["overlaps"][a])
        for m in range(l + 1):
            direct = (
                -2
                * 1j**l
                * sqrt(4 * pi)
                * readout.sign(m)
                * integrals.harmonic(l, m, z)
                * moment
                / q**2
            )
            amps[a, m] = np.stack([direct, direct]).astype(complex)
    for J, rows in d["born"].items():
        if at55:
            waves, _ = model.update(
                data,
                data["partials"][key][str(J)],
                "mixed",
                g,
                dipole=data["dipoles"][str(J)],
            )
        else:
            waves, _ = model.update_sector(data, key, str(J), "mixed", g)
        for a, j, first in rows:
            l, _ = d["targets"][a]
            for m in range(min(l, j) + 1):
                if (j, m) not in harm:
                    harm[j, m] = integrals.harmonic(j, -m, x)
                basis = detector.coefficient(l, m, J, j, ki, d["k"][a]) * harm[j, m]
                for spin, s in enumerate(waves[a, j]):
                    amps[a, m][spin] += (s - 1j * first) * basis
    result = {}
    for a, (l, idx) in d["targets"].items():
        result[f"{l+idx+1}{'spd'[l]}"] = [
            float(
                2
                * pi
                * d["k"][a]
                / ki
                * np.dot(
                    w,
                    np.average(
                        abs(amps[a, m]) ** 2, axis=0, weights=readout.SPIN_WEIGHTS
                    ),
                )
            )
            for m in range(l + 1)
        ]
    return result


if __name__ == "__main__":
    from argparse import ArgumentParser

    p = ArgumentParser(description=__doc__)
    p.add_argument("count", type=int, choices=(34, 36))
    count = p.parse_args().count
    out = {e: integrate(count, e) for e in (50, 54.4, 55, 100, 200)}
    (detector.DATA / f"direct-check{count}.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
