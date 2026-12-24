"""Absolute excitation constraints when the three frozen collision paths have arbitrary probabilities."""

import json
import sys
import numpy as np
from quantum.electron_current.collision_light.response.distorted_return import grafe30
from .encounter_eighth import CALIBRATION, branch_endpoints
from .encounter_forecast import SECTORS, eighth_readout, reconstruct, sphere_integral
from .grafe_integrals import BOHR_ANGSTROM, DATA
from .parallel_reductions import parents
from .science import evidence, verdict
from .spin_energy import ORIGIN


def path_bounds(values, g):
    """The extrema of a linear count on a probability simplex occur at its vertices."""
    bare, dipole, singlet = (
        np.asarray(values[k]) for k in ("bare", "dipole", "singlet")
    )
    table = np.array([bare, dipole, singlet])
    if not np.allclose(table[:, 0] + table[:, 1], table[:, 2], rtol=1e-12, atol=1e-14):
        raise ValueError("Inconsistent orbital sum")
    return dict(
        paths=values,
        frozen=eighth_readout(bare, dipole, singlet, g).tolist(),
        total_interval=[float(min(table[:, 2])), float(max(table[:, 2]))],
        two_p_interval=[float(min(table[:, 1])), float(max(table[:, 1]))],
    )


def run(atom, energy):
    packets, hashes = parents(
        (
            *SECTORS,
            "hydrogen-eighth-transfer",
            "hydrogen-encounter-fractions",
            "hydrogen-paired-phases",
        ),
        revision_group=lambda p: "waves" if "block" in p else tuple(sorted(p)),
    )
    control = {
        k: d
        for _, files in packets
        for k, d in files.items()
        if k != "forecast-waves.json"
    }
    forecast = control["eighth-forecast.json"]
    if (forecast["atom"], forecast["energy"]) != (atom, energy) or not {
        CALIBRATION,
        ORIGIN,
    } <= hashes.keys():
        raise ValueError("Changed forecast or calibration")
    if len(set(hashes) - set(forecast["inputs"])) != 1 or any(
        h != forecast["inputs"][i] for i, h in hashes.items() if i in forecast["inputs"]
    ):
        raise ValueError("Mismatch with frozen wave receipts")
    packet, strength, flux = reconstruct(atom, energy, packets)
    if (
        strength != forecast["normalization_100"]
        or flux != forecast["flux_error"]
        or flux > 2e-6
    ):
        raise ValueError("Absolute normalization or incident flux changed")
    g = forecast["active_fraction"]
    coords = control["joint-orbital-phases.json"]["results"]["with_protected"][
        "separate"
    ]["point"]
    anchor = control["encounter-fractions.json"]["panels"][f"{atom}@50"]

    def density(angles):
        return branch_endpoints(packet, energy, anchor, coords, angles)

    data = grafe30.readings()
    angles = [r["angle_deg"] for r in data]
    angular = density(angles)
    paths = {"bare": angular["bare"], **angular["active"]}
    rows = []
    replay = 0.0
    for i, angle in enumerate(angles):
        row = path_bounds({k: v[i] for k, v in paths.items()}, g)
        orig = forecast["predicted"][forecast["angles"].index(angle)]
        replay = max(replay, max(abs(np.asarray(row["frozen"]) - orig)))
        if energy == 30.0:
            obs = data[i]
            row.update(
                measured=obs["observed"],
                printed=[obs["lower"], obs["upper"]],
                outer=[obs["lower_outer"], obs["upper_outer"]],
            )
        rows.append(dict(angle_deg=angle, **row))
    if replay > 1e-10:
        raise ArithmeticError("Frozen 7:1 forecast failed independent replay")
    integrals = {}
    for order in (128, 256):
        counts = sphere_integral(density, order)
        integrals[str(order)] = path_bounds(
            {k: (BOHR_ANGSTROM**2 * np.asarray(v)).tolist() for k, v in counts.items()},
            g,
        )
    source = json.loads(DATA.read_text())
    marker = next(p["angstrom2"] for p in source["points"] if p["energy_eV"] == energy)
    evidence(
        "path-bounds",
        dict(
            atom=atom,
            energy_eV=energy,
            inputs=hashes,
            active_fraction=g,
            columns=forecast["columns"],
            angular_units=forecast["units"],
            angular=rows,
            maximum_replay_change=replay,
            integral_units="angstrom^2",
            integrals=integrals,
            marker=marker,
            experimental_error=source["experimental_error_angstrom2"],
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(int(sys.argv[1]), float(sys.argv[2]))
