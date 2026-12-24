"""Interior energy cost for simultaneous occupation of the atomic 1s mode."""

import sys
from pathlib import Path

import numpy as np

from quantum.electron_current.collision_light import generate, readout, scattering
from quantum.electron_current.collision_light.response.spectral_target import solve

from .science import evidence, verdict
from .target_response import COUNTS, outgoing, settings


def response_pole(zero, one, two):
    # Sherman–Morrison gives S(U) = S(0) + U A / (1 + U h).
    delta = one - zero
    i = np.argmax(abs(delta))
    if abs(delta[i]) < 1e-12:
        raise ArithmeticError("Unresolved 1s pair response at one Hartree")
    ratio = (two[i] - zero[i]) / delta[i]
    return (2 - ratio) / (2 * (ratio - 1))


def interpolate(zero, one, pole, strength):
    return zero + (one - zero) * strength * (1 + pole) / (1 + strength * pole)


def sector(model, energy):
    cfg = (
        settings(COUNTS[model])
        if model in COUNTS
        else solve.configuration(int(model), 40, Path("."))
    )
    generate.initialize(cfg)
    total = generate.TARGET[0].energy + energy / readout.HARTREE_EV
    records = {}
    waves = {}
    for strength in (0.0, 1.0, 2.0, 0.125):
        raw = scattering.partial(
            generate.GRID,
            generate.TARGET,
            energy,
            0,
            poisson=generate.GREEN,
            direct_exchange=True,
            factorize=generate.FACTORIZE,
            pair_1s_cost=strength,
        )
        r = outgoing(raw, generate.TARGET, generate.LOW, total)
        records[str(strength)] = r
        waves[strength] = raw["S"][0]
    pole = response_pole(waves[0.0], waves[1.0], waves[2.0])
    defect = max(
        float(np.max(abs(interpolate(waves[0.0], waves[1.0], pole, g) - waves[g])))
        for g in (0.125, 2.0)
    )
    if defect > 1e-8:
        raise ArithmeticError("Rank-one response fails direct collision solves")
    return {
        "model": model,
        "energy_eV": energy,
        "pole": [pole.real, pole.imag],
        "interpolation_defect": defect,
        "runs": records,
    }


if __name__ == "__main__":
    evidence("pair-occupation", sector(sys.argv[1], float(sys.argv[2])))
    verdict("diagnostic")
