"""Blind transfer of the simplest two-branch replacement for the Williams 120-degree ratio."""

import sys
import numpy as np
from quantum.electron_current.collision_light.response.distorted_return import grafe30
from .encounter_forecast import SECTORS, reconstruct, curves, eighth_readout
from .encounter_grafe import grade
from .parallel_reductions import parents
from .science import evidence, verdict
from .spin_energy import ORIGIN, prepared_packet

BRANCHES = ("dipole/1/-2.875", "singlet-ground/1/5.75")
GATE = "ed254364ab2a4f35b7568d22329f80e4"
CALIBRATION = "d5cb1bc00fbe433a8fbd6223e6d3e335"


def branch_endpoints(packet, energy, anchor, coords, angles):
    states = [
        curves(packet, energy, anchor, coords, angles, s)
        for s in (("dipole", -2.875), ("singlet-ground", 5.75))
    ]
    if states[0]["bare"] != states[1]["bare"]:
        raise ValueError("Different bare controls")
    return dict(
        bare=states[0]["bare"],
        active=dict(
            dipole=states[0]["active"]["singlet-ground"],
            singlet=states[1]["active"]["singlet-ground"],
        ),
    )


def predict(atom, energy):
    archive = energy in (50.0, 54.4)
    recipes = (
        "hydrogen-encounter-threshold",
        "hydrogen-encounter-fractions",
        "hydrogen-paired-phases",
    )
    packets, hashes = parents(
        (*recipes, *(("hydrogen-mixture-counts",) if archive else SECTORS)),
        revision_group=lambda p: (
            "waves"
            if "block" in p
            else (
                "phase"
                if "group" in p
                else "gate" if "kind" in p else "counts" if "atom" in p else "fractions"
            )
        ),
    )
    if not {GATE, CALIBRATION, ORIGIN} <= hashes.keys():
        raise ValueError("Wrong threshold, phase or detector")
    look = {
        k: v
        for _, files in packets
        for k, v in files.items()
        if k != "forecast-waves.json"
    }
    (gate,) = [
        t
        for t in look["encounter-threshold.json"]["trials"]
        if t["protected"] == [246, 246]
        and t["radius"] == 1.5
        and t["sign"] == -1
        and t["donor"] == "singlet-ground"
    ]
    g = gate["fractions"][f"{energy:g}"]
    anchor = look["encounter-fractions.json"]["panels"][f"{atom}@50"]
    coords = look["joint-orbital-phases.json"]["results"]["with_protected"]["separate"][
        "point"
    ]
    if archive:
        a = look["middle-return.json"]
        if a["atom"] != str(atom) or a["energy"] != energy:
            raise ValueError("Wrong independent replay")
        packet, strength, flux = prepared_packet(atom, energy)
        angles = sorted({r["angle"] for r in a["rows"]})
    else:
        packet, strength, flux = reconstruct(atom, energy, packets)
        angles = list(range(5, 161))
    if flux > 2e-6 or len(coords) != 8:
        raise ArithmeticError("Incomplete wave calibration")
    branches = branch_endpoints(packet, energy, anchor, coords, angles)
    y = eighth_readout(
        np.asarray(branches["bare"]),
        np.asarray(branches["active"]["dipole"]),
        np.asarray(branches["active"]["singlet"]),
        g,
    )
    delta = None
    if archive:
        v = (
            7 * np.array(a["variants"][BRANCHES[0]]["counts"])
            + np.array(a["variants"][BRANCHES[1]]["counts"])
        ) / 8
        delta = 0.0
        for i, r in enumerate(a["rows"]):
            s, p, total = y[angles.index(r["angle"])]
            if r["channel"] in ("two_s", "two_p", "excitation", "s_over_p"):
                actual = dict(two_s=s, two_p=p, excitation=total, s_over_p=s / p)[
                    r["channel"]
                ]
                delta = max(delta, abs(actual - v[i, 0] / v[i, 1]))
        if delta > 1e-8:
            raise ArithmeticError(f"Absolute count or ratio replay failed by {delta}")
    evidence(
        "eighth-forecast",
        dict(
            atom=atom,
            energy=energy,
            inputs=hashes,
            active_fraction=g,
            flux_error=flux,
            normalization_100=strength,
            replay_error=delta,
            angles=angles,
            columns=["two_s", "two_p", "excitation"],
            units="a0^2/sr",
            predicted=y.tolist(),
        ),
    )
    verdict("diagnostic")


def validate(atom):
    packets, hashes = parents("hydrogen-eighth-transfer")
    runs = {
        f["eighth-forecast.json"]["energy"]: f["eighth-forecast.json"]
        for p, f in packets
        if p["atom"] == atom
    }
    if (
        set(runs) != {30, 40, 50, 54.4}
        or len(packets) != 4
        or max(runs[e]["replay_error"] for e in (50, 54.4)) > 1e-8
    ):
        raise ValueError("Missing either control or blind prediction")
    r = runs[30]
    rows = grafe30.readings()
    result = grade(
        [r["predicted"][r["angles"].index(t["angle_deg"])][2] for t in rows], rows
    )
    evidence(
        "eighth-validation",
        dict(
            atom=atom,
            inputs=hashes,
            michigan_30=result,
            references={
                k: grade(
                    [t[k] for t in rows],
                    rows,
                    [(t[k + "_low"], t[k + "_high"]) for t in rows],
                )
                for k in ("ccc", "pecs")
            },
            prediction_40=runs[40],
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    if len(sys.argv) == 2:
        validate(sys.argv[1])
    else:
        predict(int(sys.argv[1]), float(sys.argv[2]))
