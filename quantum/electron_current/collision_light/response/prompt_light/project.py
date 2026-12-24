"""Prepare the finite Born top-up separately for each magnetic substate."""

import argparse
import json
from math import pi, sqrt
import numpy as np
from scipy.special import roots_legendre, spherical_jn
from ..material_channels import born, integrals
from ... import readout
from .detector import DATA


def projected(d, order):
    ki = d["ki"]
    x, w = roots_legendre(order)
    out = {}
    for key, (l, _) in d["targets"].items():
        k = d["k"][key]
        q = np.sqrt((ki - k) ** 2 + 2 * ki * k * (1 - x))
        z = (ki - k * x) / q
        r = np.array(d["edge"])
        moment = spherical_jn(l, q[:, None] * r) @ np.array(d["overlaps"][key])
        entries = []
        js = {j for rows in d["born"].values() for a, j, _ in rows if str(a) == key}
        for m in range(l + 1):
            B = (
                -2
                * 1j**l
                * sqrt(4 * pi)
                * readout.sign(m)
                * integrals.harmonic(l, m, z)
                * moment
                / q**2
            )
            coeff = []
            for j in range(max(js) + 1):
                v = (
                    2 * pi * np.dot(w, integrals.harmonic(j, -m, x) * B)
                    if j >= m
                    else 0j
                )
                coeff.append([float(v.real), float(v.imag)])
            entries.append(
                dict(total=float(2 * pi * np.dot(w, abs(B) ** 2)), waves=coeff)
            )
        out[key] = entries
    return out


def hydrogen_born(energy, order):
    """Exact 1s and 2p hydrogen radial functions in the plane-wave Born approximation."""
    ki = sqrt(2 * energy / readout.HARTREE_EV)
    k = sqrt(ki**2 - 0.75)
    x, w = roots_legendre(order)
    q = np.sqrt((ki - k) ** 2 + 2 * ki * k * (1 - x))
    z = (ki - k * x) / q
    moment = 12 * q / (sqrt(6) * (2.25 + q * q) ** 3)
    return [
        float(
            2
            * pi
            * k
            / ki
            * np.dot(
                w,
                abs(2 * sqrt(4 * pi) * integrals.harmonic(1, m, z) * moment / q**2)
                ** 2,
            )
        )
        for m in (0, 1)
    ]


def generate(count, energy):
    original = json.loads(json.dumps(born.calculate(count, DATA, energy)))
    record = {k: original[k] for k in ("targets", "born", "ki", "k", "energy")}
    record["projectors"] = {str(n): projected(original, n) for n in (144, 224, 384, 512)}
    record["hydrogen_born"] = {
        str(n): hydrogen_born(energy, n) for n in (144, 224, 320, 512)
    }
    return record


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int, choices=(34, 36))
    p.add_argument("energy", type=float)
    a = p.parse_args()
    (DATA / f"magnetic{a.count}-{a.energy:g}.json").write_text(
        json.dumps(generate(a.count, a.energy), separators=(",", ":"), allow_nan=False)
        + "\n"
    )
