"""Prepare and score the same coupled pair encounter across the staged collision sectors."""

import json
from pathlib import Path
import shutil
import sys

from .data import sha
from .science import dataset, evidence, verdict
from quantum.electron_current.collision_light.response.distorted_return import (
    coupled_exit,
    model,
)
from quantum.electron_current.collision_light.response.separated_pair import (
    material as shell,
)


ROOT = Path("build/coupled-exit")
MATRIX = Path("repo/continuity/brain-campaign.json")
GRIDS = {
    "primary": ((120, 2, 10), (8, 6)),
    "fine": ((120, 1, 12), (12, 10)),
    "extended": ((240, 1, 12), (12, 10)),
}
LITERAL = model.load_fit(model.FIELDS["channel"])["primary"]["strength"]


def groups():
    matrix = json.loads(MATRIX.read_bytes())["conditional_validation"]
    inventory = list(matrix["groups"])
    for e in (*model.ION, 16.5, 19.6, 50.0, 54.0, 54.4, 55.0, 100.0, 200.0):
        source = model.FIELDS["channel"].source(12, e) / "n12-r40"
        inventory.append(
            dict(
                orbitals=12,
                energy_eV=e,
                directory=str(source),
                datasets=["hydrogen-twelve"],
            )
        )
    return {f"n{g['orbitals']}-e{g['energy_eV']:g}": g for g in inventory}


class Field(model.Field):
    def source(self, n, e):
        return ROOT / "incident"

    @property
    def cache(self):
        return ROOT / self.name

    def cache_file(self, n, energy):
        return (
            self.cache
            / f"kernel-{n}-{energy:g}-d1-r{self.orders[0]}-a{self.orders[1]}.npz"
        )

    def sectors(self, n, direct, data):
        def factory(states, energy, distance, orders):
            return coupled_exit.Kernel(states, energy, distance, orders, mesh=self.mesh)

        return shell.eigensystems(
            data,
            direct,
            1,
            self.orders,
            n,
            cache_dir=self.cache,
            kernel_factory=factory,
        )


def stage(group):
    n, e = group["orbitals"], group["energy_eV"]
    source = Path(group["directory"])
    destination = ROOT / "incident" / source.name
    destination.mkdir(parents=True, exist_ok=True)
    for j in range(113):
        relative = source / f"{e}-{j}.json"
        choices = [dataset(key) / relative for key in group["datasets"]]
        found = [p for p in choices if p.is_file()]
        if len(found) != 1:
            raise ValueError(f"Expected one verified incident column at {relative}")
        dest = destination / relative.name
        if not dest.exists():
            dest.symlink_to(found[0])
    return n, e


def prepare(group, field):
    from quantum.electron_current.collision_light.response.spectral_target import reduce

    n, e = stage(group)
    _, direct, data = reduce.load(n, 40, e, field.source(n, e))
    sectors = field.sectors(n, direct, data)
    if any(set(s) != set(range(113)) for s in sectors):
        raise ValueError("Incomplete angular momentum coverage")
    _, defect = shell.outgoing(sectors, direct, LITERAL, model.SCALE)
    if defect > 2e-6:
        raise ArithmeticError(f"Open-channel flux defect {defect}")
    file = field.cache_file(n, e)
    evidence(
        "matrices",
        dict(
            orbitals=n,
            energy_eV=e,
            partial_waves=113,
            mesh=field.mesh,
            pair_orders=field.orders,
            literal_strength=LITERAL,
            maximum_flux_defect=defect,
            file=str(file),
            sha256=sha(file),
            bytes=file.stat().st_size,
        ),
    )
    if (n, e) == (34, 100):
        fit = field.train()
        if len(fit["training"]) != 25:
            raise ArithmeticError("Incomplete original training set")
        evidence("fit", fit)
    verdict("diagnostic")


def restore(group, field):
    n, e = stage(group)
    cache_file = field.cache_file(n, e)
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(dataset("coupled-exit-matrices") / cache_file, cache_file)
    return n, e


def score(group, field):
    from quantum.electron_current.collision_light.response.distorted_return import (
        build,
        ionization,
    )
    from quantum.electron_current.collision_light.response.separated_pair import (
        spin_room,
    )
    import numpy as np

    n, e = restore(group, field)
    packet = json.loads(
        (Path(__file__).parent / "datasets/coupled-exit-fit.json").read_bytes()
    )
    fit = packet["fit"]
    if e in (*model.ION, 55.4, 58.6):
        result = ionization.calculate(
            n,
            e,
            field=field,
            strengths=dict(
                incident=0.0, transferred=LITERAL, distorted=fit["primary"]["strength"]
            ),
        )
    else:
        result = build.calculate(field, n, e, fit, True, transferred_strength=LITERAL)
    if e in (16.5, 54.4):

        def sample(energy, angles, centres, radius, training):
            detector, *_ = field.prepare(n, energy, angles)
            spins = [
                (
                    d.base[:, :, i] + d.change(centres),
                    d.slope * radius + d.remainder,
                    weight,
                )
                for i, (d, weight) in enumerate(
                    zip(detector.spin, (0.25, 0.75), strict=True)
                )
            ]
            return detector, spins

        cells = 1024
        centres = np.linspace(-1 + 1 / cells, 1 - 1 / cells, cells)
        enclose = spin_room.backward if e == 54.4 else spin_room.magnetic
        result["independent_spin_strengths"] = enclose(
            centres, 1 / cells, fit, sample=sample
        )
        if (
            e == 54.4
            and abs(
                result["independent_spin_strengths"]["diagonal_check"]
                - result["laws"]["distorted"]["low"][100]["excitation"]
            )
            > 1e-10
        ):
            raise ArithmeticError(
                "The direct and strength-series 100 degree detectors disagree"
            )
    evidence("detectors", result)
    verdict(
        "diagnostic"
    )  # The measured panels use multiple energies and common calibration.


if __name__ == "__main__":
    task, label, resolution = sys.argv[1:]
    mesh, orders = GRIDS[resolution]
    field = Field(resolution, mesh=mesh, orders=orders)
    {"prepare": prepare, "score": score}[task](groups()[label], field)
