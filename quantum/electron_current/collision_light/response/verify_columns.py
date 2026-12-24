"""Recompute selected production waves in a fresh solve and compare all detected amplitudes."""

from simulator.job_budget import solver_workers

if __name__ == "__main__":
    from simulator.job_budget import enter
    enter(exclusive=True)


import argparse
from pathlib import Path

from .. import generate, readout
from . import isolated, reproduce


def verify(job):
    name, folder, energy, angular, archive = job
    settings = isolated.configuration(name, folder, 1, False)
    settings.checkpoint = None
    generate.initialize(settings)
    _, _, measured, flux, _ = generate.solve((energy, angular))
    expected = readout.archive(archive)["partials"][str(energy)][str(angular)][
        "columns"
    ]
    errors = []
    for new, old in zip(measured, expected, strict=True):
        if new[:2] != old[:2]:
            raise ValueError("Outgoing channel labels differ")
        for spin in (2, 3):
            errors.append(abs(complex(*old[spin]) - complex(*new[spin])))
        errors.append(abs(old[4] - new[4]))
    if max(errors) > 1e-8:
        raise ArithmeticError(
            f"Stored and repeated columns differ at {name}, {energy}, {angular}"
        )
    return dict(
        target=name,
        energy_eV=energy,
        J=angular,
        maximum_column_difference=max(errors),
        repeated_flux_error=flux,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    jobs = [
        (name, args.folder, e, j, args.folder / f"target{name}.json")
        for name in ("34", "36")
        for e, j in (
            (100.0, 0),
            (100.0, 1),
            (100.0, 32),
            (100.0, 97),
            (200.0, 33),
            (200.0, 112),
        )
    ]
    reproduce.save(args.output, generate.map_sectors(verify, jobs, solver_workers(args.workers)))
