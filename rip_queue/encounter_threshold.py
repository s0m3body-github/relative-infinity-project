"""Use the slow outgoing electron to select access to the frozen Lyman-alpha time."""

import sys
from math import sqrt
from .encounter_spectrum import DONORS, ENERGIES, law, parents, score, totals, training
from .science import evidence, verdict


def run(kind, ell):
    packets, hashes = parents("hydrogen-encounter-fractions")
    ((_, files),) = packets
    panels = files["encounter-fractions.json"]["panels"]
    trials = []
    for donor in DONORS:
        fit = training(panels, donor)
        for radius in (1.0, 1.5, sqrt(3), 2.0):
            for sign in (-1, 1):
                values = law.gated_clock(kind, ell, radius, fit, sign, ENERGIES)
                g = {f"{e:g}": float(p) for e, p in zip(ENERGIES, values, strict=True)}
                scores = score(panels, donor, g)
                trials.append(
                    dict(
                        donor=donor,
                        kind=kind,
                        ell=ell,
                        radius=radius,
                        sign=sign,
                        fractions=g,
                        panels=scores,
                        central=totals(scores, (50.0, 54.4), "protected"),
                        protected=totals(scores, ENERGIES, "protected"),
                        williams_reference=totals(scores, (54.4,), "reference"),
                    )
                )
    evidence("encounter-threshold", dict(inputs=hashes, trials=trials))
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
