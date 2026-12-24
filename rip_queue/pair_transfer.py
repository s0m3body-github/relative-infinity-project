"""Interior response when an incoming electron shares a radial or directional mode."""

import sys
from pathlib import Path

import numpy as np

from quantum.electron_current.collision_light import generate, readout, scattering
from quantum.electron_current.collision_light.response.spectral_target import solve

from .pair_occupation import interpolate, response_pole
from .science import evidence, verdict
from .target_response import COUNTS, outgoing, settings


def effective_slope(law, diagonal, total_energy):
    if law == "occupation":
        return 1.0
    if law == "transfer":
        return diagonal - total_energy
    raise ValueError(law)


def sector(model, energy, mode):
    cfg = (
        settings(COUNTS[model])
        if model in COUNTS
        else solve.configuration(int(model), 40, Path("."))
    )
    generate.initialize(cfg)
    atom = generate.TARGET
    k = generate.LOW[{"2s": 1, "2p": 2}[mode]]
    j = atom[k].l
    total = atom[0].energy + energy / readout.HARTREE_EV
    green = generate.GREEN
    a, b = atom[0], atom[k]
    direct = b.wave**2 @ green.field(0, 0, 0)
    exchange = (a.wave * b.wave) @ green.field(0, k, j) / (2 * j + 1)
    diagonal = [a.energy + b.energy + direct + sign * exchange for sign in (1, -1)]
    runs = {}
    waves = {}
    for g in (0.0, 1.0, 2.0, 0.125, -0.125):
        raw = scattering.partial(
            generate.GRID,
            atom,
            energy,
            j,
            poisson=green,
            direct_exchange=True,
            factorize=generate.FACTORIZE,
            excited_pair=(k, g, g),
        )
        runs[str(g)] = outgoing(raw, atom, generate.LOW, total)
        waves[g] = raw["S"]
    poles = [
        response_pole(waves[0.0][i], waves[1.0][i], waves[2.0][i]) for i in range(2)
    ]
    err = max(
        float(
            np.max(abs(interpolate(waves[0.0][i], waves[1.0][i], h, g) - waves[g][i]))
        )
        for i, h in enumerate(poles)
        for g in (0.125, -0.125, 2.0)
    )
    if err > 1e-8:
        raise ArithmeticError("Unresolved interior pair response")
    return {
        "model": model,
        "energy": energy,
        "mode": mode,
        "j": j,
        "total_energy": total,
        "diagonal": diagonal,
        "poles": [[z.real, z.imag] for z in poles],
        "runs": runs,
        "defect": err,
    }


if __name__ == "__main__":
    evidence("pair-transfer", sector(sys.argv[1], float(sys.argv[2]), sys.argv[3]))
    verdict("diagnostic")
