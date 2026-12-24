"""Frozen hydrogen contact distances and arrival-time alternatives with one 100 eV calibration."""

from math import sqrt
import sys
import numpy as np
from scipy.special import roots_genlaguerre
from . import exit_campaign as campaign
from .science import evidence, verdict
from quantum.electron_current.collision_light.response.distorted_return import (
    build,
    coupled_exit,
    ionization,
    model,
)
from quantum.electron_current.collision_light.response.separated_pair import material


def separations(law):
    if law == "mean":
        return [(1.5, 1.0)]
    order = {"cloud2": 2, "cloud3": 3}[law]
    nodes, weights = roots_genlaguerre(order, 2)
    return list(zip(nodes / 2, weights / 2, strict=True))


def strengths(frozen, energy):
    return frozen, frozen * sqrt(100 / energy)


class CloudKernel:
    def __init__(self, atom, energy, orders, law, mesh):
        self.parts = [
            (w, coupled_exit.Kernel(atom, energy, r, orders, mesh=mesh))
            for r, w in separations(law)
        ]

    def matrices(self, j, labels):
        # Average the local generators before applying the common unitary return.
        values = [w * np.asarray(k.matrices(j, labels)) for w, k in self.parts]
        return sum(values)


class CloudField(campaign.Field):
    def sectors(self, n, direct, data):
        def make(atom, energy, distance, orders):
            return CloudKernel(atom, energy, orders, self.name, self.mesh)

        return material.eigensystems(
            data, direct, 1, self.orders, n, cache_dir=self.cache, kernel_factory=make
        )


def run(law, n, panel):
    inventory = campaign.groups()
    field = CloudField(law, mesh=campaign.GRIDS["primary"][0])
    campaign.stage(inventory["n34-e100"])
    fit = field.train()
    if len(fit["training"]) != 25:
        raise ValueError("The 100 eV training set changed")
    strength = fit["primary"]["strength"]
    panel_energies = {
        "angles": (16.5, 50.0, 54.4),
        "excitation": (19.6, 54.0, 55.0, 100.0, 200.0),
        "spin": (*model.ION, 55.4, 58.6) if n == 34 else model.ION,
    }[panel]
    for e in panel_energies:
        campaign.stage(inventory[f"n{n}-e{e:g}"])
        fixed, transit = strengths(strength, e)
        if panel == "spin":
            record = ionization.calculate(
                n,
                e,
                field=field,
                strengths={"distorted": fixed, "transit": transit, "incident": 0.0},
            )
        else:
            record = build.calculate(
                field, n, e, fit, True, transferred_strength=transit
            )
            record["laws"]["transit"] = record["laws"].pop("transferred")
        if any(
            "flux_error" in v and v["flux_error"] > 2e-6
            for v in record["laws"].values()
        ):
            raise ArithmeticError("Unbalanced exit population")
        evidence(f"cloud-{e:g}", record)
    evidence(
        "calibration",
        dict(law=law, target=n, panel=panel, nodes=separations(law), fit=fit),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), sys.argv[3])
