"""Form measured electron and photon readouts for the frozen finite pair-density law."""

import argparse
from pathlib import Path
from ... import generate, readout
from ..spectral_target import reduce
from . import fit, model


def run(n, energy, work, training):
    strength = training["primary"]["strength"]
    scale = training["scale"]

    def collide(data, direct, g):
        return model.outgoing(model.sectors(data, direct), direct, g, scale)

    return reduce.calculate(
        n, 40, float(energy), work, {"pair": strength}, outgoing_rule=collide
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("states", type=int)
    p.add_argument("energies", type=float, nargs="+")
    p.add_argument("--work", type=Path, default=reduce.WORK)
    p.add_argument("--out", type=Path, default=fit.DATA)
    a = p.parse_args()
    training = readout.archive(a.out / "fit.json")
    for e in a.energies:
        result = run(a.states, e, a.work, training)
        generate.save_json(a.out / f"n{a.states}-{e}.json", result)
        print(f"{a.states} states at {e} eV", flush=True)
