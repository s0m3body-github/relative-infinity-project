"""Project the direct 2s–2p dipole inside the already specified material sphere."""

import argparse
from math import sqrt
import numpy as np
from scipy.special import spherical_jn
from ... import angular, generate, readout
from ..material_channels import capture, model
from .contact import DATA


def calculate(count, data=None):
    if data is None:
        data = model.material(count)
    generate.initialize(capture.configuration(count, DATA, 1))
    grid, targets = generate.GRID, generate.TARGET
    low, s, p = data["visible"]
    if list(generate.LOW) != data["visible"]:
        raise ValueError("Target orbitals have changed")
    w = capture.weights(grid, data["radius"])
    field = generate.GREEN.field(s, p, 1)
    strengths = {}
    for e, blocks in data["partials"].items():
        incoming = targets[low].energy + float(e) / readout.HARTREE_EV
        ki = sqrt(2 * float(e) / readout.HARTREE_EV)
        ks, kp = [sqrt(2 * (incoming - targets[a].energy)) for a in (s, p)]
        strengths[e] = {}
        for key, row in blocks.items():
            J = int(key)
            b, _ = model.split(data, row)
            if b[0][:2] != [s, J] or any(c[0] != p for c in b[1:]):
                raise ValueError("Unexpected dipole channels")
            first = grid.r * sqrt(ks) * spherical_jn(J, ks * grid.r)
            d = []
            for _, j, *_ in b[1:]:
                final = grid.r * sqrt(kp) * spherical_jn(j, kp * grid.r)
                angular_factor = angular.coulomb(0, J, 1, j, J, 1)
                d.append(float(-4 * angular_factor * np.dot(w * first * final, field)))
            incident = grid.r * sqrt(ki) * spherical_jn(J, ki * grid.r)
            ground = []
            for a, j, *_ in b:
                k = ks if a == s else kp
                l = targets[a].l
                v = angular.coulomb(l, j, 0, J, J, l) * generate.GREEN.field(a, low, l)
                final = grid.r * sqrt(k) * spherical_jn(j, k * grid.r)
                ground.append(float(-4 * np.dot(w * incident * final, v)))
            strengths[e][key] = dict(dipole=d, ground=ground)
    return strengths


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int, choices=(34, 36))
    a = p.parse_args()
    generate.save_json(DATA / f"dipole{a.count}.json", calculate(a.count))
