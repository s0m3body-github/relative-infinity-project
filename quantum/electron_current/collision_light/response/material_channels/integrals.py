"""Project the same analytic Born top-up onto finite partial waves for the total detector."""

import argparse
from functools import cache
from math import factorial, pi, sqrt
import numpy as np
from scipy.special import lpmv, roots_legendre, spherical_jn
from ... import generate, readout
from . import model


def harmonic(l, m, x):
    if abs(m) > l:
        return np.zeros_like(x)
    a = abs(m)
    norm = sqrt((2 * l + 1) * factorial(l - a) / (4 * pi * factorial(l + a)))
    return (readout.sign(a) if m < 0 else 1) * norm * lpmv(a, l, x)


def generate_projector(d, n):
    x, w = roots_legendre(n)
    @cache
    def angular_harmonic(l, m):
        return harmonic(l, m, x)

    ki = d["ki"]
    born = {}
    total = {}
    for key, (l, index) in d["targets"].items():
        k = d["k"][key]
        q = np.sqrt((ki - k) ** 2 + 2 * ki * k * (1 - x))
        moment = spherical_jn(l, q[:, None] * np.array(d["edge"])) @ np.array(
            d["overlaps"][key]
        )
        born[key] = [
            -2
            * 1j**l
            * sqrt(4 * pi)
            * readout.sign(m)
            * harmonic(l, m, (ki - k * x) / q)
            * moment
            / q**2
            for m in range(l + 1)
        ]
        total[key] = float(
            2
            * pi
            * k
            / ki
            * sum(
                (1 if m == 0 else 2) * np.dot(w, abs(b) ** 2)
                for m, b in enumerate(born[key])
            )
        )
    projections = {}
    for name, row in d["born"].items():
        J = int(name)
        weight = pi * (2 * J + 1) / ki**2
        proj = []
        for a, j, first in row:
            key = str(a)
            k = d["k"][key]
            l = d["targets"][key][0]
            number = 0j
            for m, b in enumerate(born[key]):
                basis = (
                    sqrt(pi * (2 * J + 1))
                    / (1j * sqrt(ki * k))
                    * 1j ** (J - j)
                    * readout.cg(l, m, j, -m, J)
                    * angular_harmonic(j, -m)
                )
                number += (
                    (1 if m == 0 else 2)
                    * (2 * pi * k / ki)
                    / weight
                    * np.dot(w, np.conj(basis) * b)
                )
            proj.append([a, j, float(number.real), float(number.imag)])
        projections[name] = proj
    return dict(order=n, born_totals=total, projected=projections)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int)
    args = p.parse_args()
    d = readout.archive(model.DATA / f"born{args.count}.json")
    result = {str(n): generate_projector(d, n) for n in (144, 224)}
    generate.save_json(model.DATA / f"integral{args.count}.json", result)
