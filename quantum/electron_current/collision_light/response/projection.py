"""One-kick radial and angular strength in each selected finite hydrogen space."""

import argparse
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn
from .. import radial, records
from . import experiment, reproduce


def populations(grid, states, q):
    incident = 2 * grid.r * np.exp(-grid.r) * np.sqrt(grid.w)
    factors = {l: incident * spherical_jn(l, q * grid.r) for l in {o.l for o in states}}
    pop = {l: 0.0 for l in factors}
    for o in states:
        pop[o.l] += (2 * o.l + 1) * float(o.wave @ factors[o.l]) ** 2
    return pop


def dipole(grid, states):
    ground = states[0]
    strength = grid.r * ground.wave
    alpha, osc = 0.0, 0.0
    for state in states:
        if state.l == 1:
            gap = state.energy - ground.energy
            radial_strength = (2 / 3) * float(state.wave @ strength) ** 2
            alpha += radial_strength / gap
            osc += radial_strength * gap
    return alpha, osc


def results():
    angular = records.rows(experiment.HERE / "return.csv")
    for name, counts in (
        (reproduce.TARGETS[0][0], (8, 7, 5, 4)),
        (experiment.F_TARGET, (10, 9, 8, 7)),
        (experiment.D_TARGET, (13, 12, 11)),
    ):
        for step in (2, 1):
            grid = radial.mesh(120, step, 10)
            states = radial.target(grid, counts, 28, 1)
            alpha, osc = dipole(grid, states)
            for row in angular:
                if int(row["target_lmax"]) != len(counts) - 1:
                    continue
                q = float(row["momentum_au"])
                p = populations(grid, states, q)
                tail = float(row["omitted_upper"])
                yield dict(
                    target=name,
                    step_bohr=step,
                    energy_eV=int(row["energy_eV"]),
                    angle_deg=int(row["angle_deg"]),
                    momentum_au=q,
                    retained=sum(p.values()),
                    omitted_angular=tail,
                    estimated_omitted_radial=1 - tail - sum(p.values()),
                    dipole_polarizability=alpha,
                    oscillator_sum=osc,
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    reproduce.save(parser.parse_args().output, results())
