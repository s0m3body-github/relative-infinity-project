"""Private Brain recipes for the first Williams debugging batch."""

from math import fsum, isfinite
from pathlib import Path
import json
import sys
from .science import dataset, evidence, verdict, williams_detector

BASES = {"primary": 34, "control": 36}
COLUMN_TOLERANCE = 1e-8
FLUX_TOLERANCE = 2e-6


def disposition(methods, error, flux, born_error):
    if not all(map(isfinite, (error, flux, born_error))):
        raise ArithmeticError("The audit requires finite columns and flux")
    if error > COLUMN_TOLERANCE or flux >= FLUX_TOLERANCE or born_error != 0:
        return "numerical discrepancy"
    if methods != ["gmres", "gmres"]:
        return "shared direct solve for at least one spin"
    return "independent columns agree"


def solve_audit(n, j):
    from quantum.electron_current.collision_light import generate, scattering
    from quantum.electron_current.collision_light.response.distorted_return import (
        recovery,
    )
    from quantum.electron_current.collision_light.response.spectral_target import solve
    import numpy as np

    if n not in BASES.values() or not 5 <= j <= 16:
        raise ValueError("This audit covers J=5..16 on the two frozen targets")
    energy = 54.4
    folder = Path("build/hydrogen-spectral-target") / f"n{n}-r40"
    path = dataset("williams-inputs") / folder / f"{energy}-{j}.json"
    generate.initialize(solve.configuration(n, 40, folder))
    old_defect, _ = recovery.read_sector(path, energy, j)
    old = json.loads(path.read_bytes())["open"]
    trials = []
    for direct in (True, False):
        r = scattering.partial(
            generate.GRID,
            generate.TARGET,
            energy,
            j,
            poisson=generate.GREEN,
            exchange=True,
            direct_exchange=direct,
            factorize=generate.FACTORIZE,
        )
        if not (np.isfinite(r["S"]).all() and np.isfinite(r["born"]).all()):
            raise ArithmeticError("Nonfinite numerical column")
        if direct and r["methods"] != ["direct", "direct"]:
            raise ArithmeticError("Forced direct solver changed")
        lookup = {tuple(label): i for i, label in enumerate(r["channels"])}
        indices = [lookup[tuple(c[:2])] for c in old]
        if indices[0] != 0 or old[0][:2] != [0, j]:
            raise ValueError("Incident label changed")
        columns = r["S"][:, indices].T.copy()
        columns[0] += 1
        trials.append((r, columns))
    direct, iterative = trials
    reference = np.array([[complex(*c[2]), complex(*c[3])] for c in old])

    def largest(delta):
        return float(np.max(np.abs(delta)))

    between = largest(direct[1] - iterative[1])
    archived = [largest(cols - reference) for _, cols in trials]
    flux = [
        max(abs(fsum(abs(z) ** 2 for z in col) - 1) for col in cols.T)
        for _, cols in trials
    ]
    born = largest(direct[0]["born"] - iterative[0]["born"])
    outcome = disposition(
        iterative[0]["methods"], max(between, *archived), max(*flux, old_defect), born
    )
    # Corrections plus the immutable input reconstruct the forced-direct result for a detector reduction.
    compact = [
        [int(c[0]), int(c[1]), *[[float(z.real), float(z.imag)] for z in delta]]
        for c, delta in zip(old, direct[1] - reference, strict=True)
    ]
    evidence(
        f"exchange-{n}-{j}",
        dict(
            orbitals=n,
            energy_eV=energy,
            J=j,
            outcome=outcome,
            methods=[r["methods"] for r, _ in trials],
            iterations=[r["iterations"] for r, _ in trials],
            maximum_direct_minus_default=between,
            maximum_difference_from_archive=archived,
            maximum_flux_defects=flux,
            archive_flux_defect=old_defect,
            maximum_born_difference=born,
            archive_member=str(folder / path.name),
            direct_minus_archive=compact,
        ),
    )
    verdict("gap" if outcome == "numerical discrepancy" else "diagnostic")
    print(outcome, flush=True)


def phase_panel(n):
    from quantum.electron_current.collision_light.response.distorted_return.band_phase import (
        panel,
        preflight,
    )

    low, strength = williams_detector(n)
    result = panel(low)
    expected = preflight()["targets"][str(n)]["allowed_degrees"]
    got = result["anchor_degrees"]
    if len(got) != len(expected) or any(
        abs(u - v) > 1e-5 for x, y in zip(got, expected) for u, v in zip(x, y)
    ):
        raise ArithmeticError("The reconstructed 100 degree window changed")
    evidence(
        f"phase-{n}", dict(orbitals=n, energy_eV=54.4, strength=strength, **result)
    )
    verdict("diagnostic")
    print(
        "Angles allowed by the two anchor readings and the original joint controls:",
        result["anchor_and_joint_control_degrees"],
        flush=True,
    )


if __name__ == "__main__":
    task, basis, *args = sys.argv[1:]
    if task == "exchange":
        solve_audit(BASES[basis], int(args[0]))
    elif task == "phase":
        phase_panel(BASES[basis])
    else:
        raise SystemExit("Unknown Williams task")
