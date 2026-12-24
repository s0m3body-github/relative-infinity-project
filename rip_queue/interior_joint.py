"""Look for a shared strength across collision preparations and alternative targets."""

import sys
import numpy as np
from .parallel_reductions import parents
from .science import evidence, verdict

ENERGIES = {
    "12": (16.5, 50.0, 54.0, 54.4, 100.0),
    **{m: (16.5, 30.0, 40.0, 50.0, 54.0, 54.4, 100.0, 200.0) for m in ("34", "36")},
    **{m: (30.0, 50.0, 54.4) for m in ("angular", "radial")},
}


def run(scope):
    packets, hashes = parents("hydrogen-interior-detector")
    panels = [f["interior-detector.json"] for _, f in packets]
    needed = {
        (m, e)
        for m, energies in ENERGIES.items()
        for e in energies
        if scope == "all"
        or scope == m
        or (scope == "williams" and e == 54.4 and m != "12")
    }
    if not needed or {(p["model"], p["energy"]) for p in panels} != needed:
        raise ValueError("Missing or mixed detector panels")
    levels = panels[0]["levels"]
    if any(p["levels"] != levels for p in panels):
        raise ValueError("Different strength grids")
    # Preserve each target's outcome separately. Target repeats use the same observations.
    result = {}
    for family in panels[0]["profiles"]:
        compatible = np.ones(len(levels), bool)
        ratios = compatible.copy()
        retained = compatible.copy()
        per_panel = {}
        for p in panels:
            profile = p["profiles"][family]
            needed_count = p["priority_count"]
            compatible &= np.array(profile["priority"]) == needed_count
            if "both_ratios" in profile:
                ratios &= profile["both_ratios"]
            retained &= (np.array(profile["protected"]) == p["protected_count"]) & (
                np.array(profile["prior_joint"]) == p["prior_joint_count"]
            )
            per_panel[f"{p['model']}@{p['energy']:g}"] = {
                "priority_at_zero": profile["priority"][0],
                "priority_required": needed_count,
                "most_priority_reached": max(profile["priority"]),
                "ratio_pass_levels": sum(profile["both_ratios"])
                if "both_ratios" in profile
                else None,
            }
        result[family] = dict(
            all_priority_levels=np.flatnonzero(compatible).tolist(),
            ratio_levels=np.flatnonzero(ratios).tolist(),
            ratio_and_protection_levels=np.flatnonzero(ratios & retained).tolist(),
            panels=per_panel,
        )
    evidence(
        "interior-joint",
        dict(scope=scope, inputs=hashes, levels=levels, families=result),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1])
