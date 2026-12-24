"""Generate the direct-wave subtraction for each measured bound state at the specified impact energy."""

import argparse
from math import sqrt
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn
from ... import angular, generate, readout, scattering
from .capture import configuration

STATES = ((0, 1), (1, 0), (0, 2), (1, 1), (2, 0))


def calculate(count, folder, energy=54.4, *, config=None, ionization=False):
    config = configuration(count, folder, 1) if config is None else config
    generate.initialize(config)
    grid, orbitals, potential = generate.GRID, generate.TARGET, generate.GREEN
    if ionization:
        available = orbitals[0].energy + energy / readout.HARTREE_EV
        selected = [a for a, o in enumerate(orbitals) if 0 < o.energy < available]
    else:
        selected = [
            next(i for i, o in enumerate(orbitals) if (o.l, o.index) == key)
            for key in STATES
        ]
    region = grid.r < max(config.inner, getattr(config, "bound_radius", None) or config.inner)
    ki = sqrt(2 * energy / readout.HARTREE_EV)
    k = {
        a: sqrt(ki**2 + 2 * (orbitals[0].energy - orbitals[a].energy)) for a in selected
    }
    radial = {
        a: (orbitals[0].wave * orbitals[a].wave)[region].tolist() for a in selected
    }
    blocks = {}
    for J in range(113):
        first = grid.r * sqrt(ki) * spherical_jn(J, ki * grid.r)
        row = []
        for a, j in scattering.channel_list(orbitals, J):
            if a not in selected:
                continue
            l = orbitals[a].l
            v = angular.coulomb(l, j, 0, J, J, l) * potential.field(a, 0, l)
            final = grid.r * sqrt(k[a]) * spherical_jn(j, k[a] * grid.r)
            row.append([a, j, float(-4 * np.dot(grid.w * first * final, v))])
        blocks[J] = row
    return dict(
        energy=energy,
        ki=ki,
        k=k,
        edge=grid.r[region].tolist(),
        overlaps=radial,
        targets={a: [orbitals[a].l, orbitals[a].index] for a in selected},
        born=blocks,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    generate.save_json(
        args.folder / f"born{args.count}.json", calculate(args.count, args.folder)
    )
