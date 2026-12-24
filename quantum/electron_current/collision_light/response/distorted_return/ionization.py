"""Count escaping positive-energy target states separately for the two incident spins."""

if __name__ == "__main__":
    from simulator.job_budget import enter

    enter(exclusive=True)

import argparse
import json
from math import pi

import numpy as np

from ... import generate, readout
from ..material_channels import born, capture, integrals
from ..spectral_target import solve
from . import model, spin


def reading(pair):
    singlet, triplet = map(float, pair)
    return dict(
        singlet=singlet, triplet=triplet, asymmetry=spin.asymmetry(singlet, triplet)
    )


def calculate(count, energy, *, field=None, strengths=None):
    if field is None:
        field = model.FIELDS["channel"]
        source = model.WORK / "collision"
    else:
        source = field.source(count, energy)
    directory = source / f"n{count}-r40"
    cfg = solve.configuration(count, 40, directory)
    direct = json.loads(
        json.dumps(
            born.calculate(count, directory, energy, config=cfg, ionization=True)
        )
    )
    data = capture.read_sectors(count, directory, [energy], compare_old=False)
    sectors = field.sectors(count, direct, data)
    projections = {
        order: integrals.generate_projector(direct, order) for order in (144, 224)
    }
    target = generate.TARGET
    positive = list(map(int, direct["targets"]))
    excess = energy / readout.HARTREE_EV + target[0].energy
    slow = [a for a in positive if target[a].energy <= excess / 2]
    if strengths is None:
        strengths = dict(incident=0.0, transferred=model.PRIOR_G,
                         distorted=model.load_fit(field)["primary"]["strength"])
    laws = {}
    weight = pi / direct["ki"] ** 2
    for name, g in strengths.items():
        by_state = np.zeros((count, 2))
        cuts = {}
        # Begin with the full angular Born integral for each orbital and spin.
        completed = {order: np.zeros((count, 2)) for order in projections}
        for order, p in projections.items():
            for a in positive:
                completed[order][a] = p["born_totals"][str(a)]
        max_defect = 0.0
        for j in range(113):
            sec = sectors[0][j]
            updated = sec.incident.copy()
            for s in (0, 1):
                updated[:, s] += sectors[s][j].change(g, model.SCALE)
            max_defect = max(
                max_defect,
                float(
                    max(abs(abs(sec.ground) ** 2 + (abs(updated) ** 2).sum(axis=0) - 1))
                ),
            )
            after = dict(zip(sec.labels, updated, strict=True))
            wj = weight * (2 * j + 1)
            for i, (a, ell, first) in enumerate(direct["born"][str(j)]):
                z = after[a, ell]
                by_state[a] += wj * abs(z) ** 2
                delta = z - 1j * first
                for order, p in projections.items():
                    a2, l2, re, im = p["projected"][str(j)][i]
                    if (a2, l2) != (a, ell):
                        raise ArithmeticError(
                            "Angular and finite ionization channels differ"
                        )
                    completed[order][a] += wj * (
                        abs(delta) ** 2 + 2 * (complex(re, -im) * delta).real
                    )
            if j in (32, 80, 96, 112):
                cuts[j] = reading(by_state[positive].sum(axis=0))
        if max_defect > 2e-6:
            raise ArithmeticError(f"Open-channel flux error {max_defect}")
        laws[name] = dict(
            strength=g,
            finite=cuts[112],
            angular_cuts=cuts,
            lower_half=reading(by_state[slow].sum(axis=0)),
            completed={
                order: reading(v[positive].sum(axis=0))
                for order, v in completed.items()
            },
            by_state={a: by_state[a].tolist() for a in positive},
            flux_defect=max_defect,
        )
    return dict(
        states=count,
        energy_eV=energy,
        excess_eV=excess * readout.HARTREE_EV,
        open_positive_energies_eV={
            a: target[a].energy * readout.HARTREE_EV for a in positive
        },
        lower_half_orbitals=slow,
        sectors=113,
        laws=laws,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("states", type=int, choices=(12, 34, 36))
    parser.add_argument("energies", type=float, nargs="+")
    args = parser.parse_args()
    for energy in args.energies:
        result = calculate(args.states, energy)
        generate.save_json(model.DATA / f"ion-{args.states}-{energy:g}.json", result)
        print(
            args.states,
            energy,
            result["laws"]["distorted"]["finite"]["asymmetry"],
            flush=True,
        )
