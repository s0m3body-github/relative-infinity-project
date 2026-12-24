"""Measure which Hex partial waves move a fixed detector when refining its grid."""

import json
import tempfile
from pathlib import Path

from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.distorted_return import grafe30

from .extended_beam_audit import REGISTER, bundle, hex_packet, native_packet
from .field_activation import splice


def replay():
    groups = json.loads((REGISTER / "suspension-experiments.json").read_bytes())[
        "groups"
    ]
    forecasts = json.loads((REGISTER / "hydrogen-encounter-runs.json").read_bytes())[
        "groups"
    ]["forecast"]
    angles = [r["angle_deg"] for r in grafe30.readings()]
    result = {}
    with tempfile.TemporaryDirectory(dir="build") as tmp:
        for energy, cutoff in ((30.0, 18), (40.0, 17)):
            control = groups["surfaces"]["jobs"][f"surface-phase-34-{energy:g}"]
            source = bundle(control)[1]["surface-counts.json"]
            packet = native_packet(34, energy, forecasts, source["inputs"], Path(tmp))
            grids = {
                grid: hex_packet(
                    packet, energy, grid, groups["independent-waves"]["jobs"], cutoff
                )
                for grid in ("base", "radial", "angular")
            }
            all_j = set(range(cutoff + 1))
            masks = {
                "none": set(),
                "all": all_j,
                "J<=1": {0, 1},
                "J=2": {2},
                "J=3": {3},
                "J=4": {4},
                "J=2..4": {2, 3, 4},
                "J<=4": set(range(5)),
                "J>4": all_j - set(range(5)),
            }
            for grid in ("radial", "angular"):
                curves = {}
                for name, selected in masks.items():
                    p = splice(grids["base"], grids[grid], energy, selected)
                    curves[name] = [
                        readout.intensities(p, energy, a, lmax=cutoff, topup=True)[
                            "excitation"
                        ]
                        for a in angles
                    ]
                result[f"{grid}@{energy:g}"] = {
                    "cutoff": cutoff,
                    "angles": angles,
                    "curves": curves,
                }
    return result


if __name__ == "__main__":
    print(json.dumps(replay(), allow_nan=False))
