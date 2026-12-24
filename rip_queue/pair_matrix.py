"""A local radial exchange or quadrupole interaction during a hydrogen encounter."""

from pathlib import Path
import sys
import numpy as np
from quantum.electron_current.collision_light import generate, readout, scattering
from quantum.electron_current.collision_light.response.spectral_target import solve
from .interior_detector import encode
from .science import evidence, verdict
from .target_response import COUNTS, settings, outgoing


def change(record, k):
    g = record["green"]
    source = np.linalg.solve(np.eye(len(g)) + k @ g, k @ record["incident"])
    return -record["outgoing"] @ source


def sector(model, energy, j, *, cfg=None):
    if cfg is None:
        cfg = (
            settings(COUNTS[model])
            if model in COUNTS
            else solve.configuration(int(model), 40, Path("."))
        )
    generate.initialize(cfg)
    atom = generate.TARGET
    total = atom[0].energy + energy / readout.HARTREE_EV
    modes = tuple(
        next(i for i, o in enumerate(atom) if (o.l, o.index) == (j, n - j - 1))
        for n in range(max(2, j + 1), 4)
    )
    if any(atom[k].energy >= 0 or atom[k].wave[0] < 0 for k in modes):
        raise ValueError("Missing signed bound orbital")
    options = dict(
        direct_exchange=True,
        poisson=generate.GREEN,
        factorize=generate.FACTORIZE,
        pair_modes=modes,
    )
    raw = scattering.partial(generate.GRID, atom, energy, j, **options)
    n = len(modes)
    k = np.full((n, n), 0.19)
    np.fill_diagonal(k, np.linspace(-0.11, 0.16, n))
    direct = scattering.partial(
        generate.GRID, atom, energy, j, **options, pair_matrices=(k, -k)
    )
    base = outgoing(raw, atom, generate.LOW, total)
    check = outgoing(direct, atom, generate.LOW, total)
    spins = []
    defect = 0.0
    for i, r in enumerate(raw["pair_response"]):
        diff = raw["S"][i] + change(r, k if i == 0 else -k) - direct["S"][i]
        defect = max(
            defect, float(max(abs(diff))), float(np.max(abs(r["green"] - r["green"].T)))
        )
        spins.append({name: encode(a) for name, a in r.items()})
    if defect > 1e-8:
        raise ArithmeticError("Direct matrix response mismatch")
    visible = [
        (c, generate.LOW.index(a), ell)
        for c, (a, ell) in enumerate(raw["channels"])
        if a in generate.LOW and atom[a].energy < total
    ]
    return dict(
        model=model,
        energy=energy,
        j=j,
        mode_indices=modes,
        mode_energies=[atom[i].energy for i in modes],
        target=generate.low_target(max(cfg.inner, cfg.bound_radius)),
        visible=visible,
        spins=spins,
        base=base,
        check=check,
        defect=defect,
    )


if __name__ == "__main__":
    evidence("pair-matrix", sector(sys.argv[1], float(sys.argv[2]), int(sys.argv[3])))
    verdict("diagnostic")
