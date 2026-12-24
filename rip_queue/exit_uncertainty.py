"""Carry the archived optical calibration errors through the integrated 2p detector."""

import json
from pathlib import Path
import sys

from .exit_campaign import Field, GRIDS, groups, restore
from .science import evidence, verdict
from quantum.electron_current.collision_light.response.material_channels import (
    calibration,
    integrals,
    n3,
)
from quantum.electron_current.collision_light.response.pair_contact import uncertainty
from quantum.electron_current.collision_light.response.separated_pair import material


def run(n):
    rows = list(calibration.targets())
    fit = json.loads(
        (Path(__file__).parent / "datasets/coupled-exit-fit.json").read_bytes()
    )["fit"]
    mesh, orders = GRIDS["primary"]
    field = Field("primary", mesh=mesh, orders=orders)
    inventory = groups()
    restore(inventory["n34-e100"], field)
    detector, *_ = field.prepare(34, 100.0, [r["angle_deg"] for r in rows])
    restore(inventory[f"n{n}-e54.4"], field)
    _, sectors, direct, *_ = field.prepare(n, 54.4, [100])
    blocks, defect = material.outgoing(
        sectors, direct, fit["primary"]["strength"], fit["scale"]
    )
    if defect > 2e-6:
        raise ArithmeticError("Flux failed before absolute-light comparison")
    projected = integrals.generate_projector(direct, 224)
    saved = n3.projected_totals(direct, projected, blocks)["2p"]
    curve = uncertainty.projected_curve(direct, sectors, fit["scale"])
    result = uncertainty.enclose(detector, rows, fit, 8192, curve, saved)
    evidence(
        "optical-calibration",
        dict(orbitals=n, training_orbitals=34, nominal_2p_bohr2=saved, **result),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run({"small": 12, "primary": 34, "control": 36}[sys.argv[1]])
