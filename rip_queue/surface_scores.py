"""Transfer one common 2p response to measured angles, energies and target bases."""

import sys
import numpy as np
from quantum.electron_current.collision_light.response.distorted_return import (
    backward_exchange as law,
)
from .encounter_fractions import PANELS
from .backward_comparison import intervals
from .parallel_reductions import parents
from .science import evidence, verdict

DEGREES = np.arange(-180.0, 180.01, 0.5)


def summarize(kind, group):
    packets, hashes = parents("hydrogen-surface-counts")
    by = {
        (p["model"], p["energy"]): f["surface-counts.json"]
        for p, f in packets
        if p["kind"] == kind
    }
    core = {tuple(k.split("@")) for k in PANELS}
    core |= {(m, e) for m in ("34", "36") for e in ("30", "40")}
    expected = (
        core
        if group == "core"
        else {
            (m, e)
            for m in ("34", "36", "radial", "angular")
            for e in ("16.5", "30", "40", "50", "54", "54.4", "100")
        }
    )
    if set(by) != expected or len(packets) != len(expected):
        raise ValueError("Incomplete matched angular records")
    keys = next(iter(by.values()))["coefficients"].keys()
    report = {}
    for band in keys:
        for clock in ("fixed", "travel-time", "travel-phase"):
            names = (
                "protected",
                "old_williams",
                "williams",
                "old_michigan",
                "michigan",
                "new_target_old",
                "new_target_all",
            )
            scores = {k: np.zeros(len(DEGREES), dtype=int) for k in names}
            for (model, energy), v in by.items():
                if energy == "40":
                    continue
                e = float(energy)
                ratio = np.sqrt((e - 10.2) / (54.4 - 10.2))
                scale = {"fixed": 1.0, "travel-time": 1 / ratio, "travel-phase": ratio}[
                    clock
                ]
                n, d = np.moveaxis(
                    np.asarray(v["coefficients"][band])
                    @ law.basis(np.deg2rad(DEGREES) * scale).T,
                    1,
                    0,
                )
                lo, hi = intervals(v["rows"])
                ok = (d > 0) & (lo[:, None] * d <= n) & (n <= hi[:, None] * d)
                old = (lo <= v["zero_values"]) & (v["zero_values"] <= hi)
                if (model, energy) not in core:
                    scores["new_target_old"] += ok[old].sum(axis=0)
                    scores["new_target_all"] += ok.sum(axis=0)
                    continue
                if energy == "30":
                    scores["old_michigan"] += ok[old].sum(axis=0)
                    scores["michigan"] += ok.sum(axis=0)
                else:
                    scores["protected"] += ok[v["selections"]["protected"]].sum(axis=0)
                    if energy == "54.4":
                        ids = np.asarray(v["selections"]["reference"], dtype=int)
                        scores["williams"] += ok[ids].sum(axis=0)
                        scores["old_williams"] += ok[ids[old[ids]]].sum(axis=0)
            iz = len(DEGREES) // 2
            baseline = {k: int(a[iz]) for k, a in scores.items()}
            if (
                baseline["protected"],
                baseline["old_williams"],
                baseline["old_michigan"],
            ) != (246, 108, 22):
                raise ValueError(f"Zero response lost frozen controls: {baseline}")
            keep = (
                (scores["protected"] == 246)
                & (scores["old_williams"] == 108)
                & (scores["old_michigan"] == 22)
            )
            if group == "all":
                keep &= scores["new_target_old"] == baseline["new_target_old"]
            eligible = np.flatnonzero(keep)
            if len(eligible) == 0:
                raise ValueError("Lost zero-angle control")
            idx = max(
                eligible,
                key=lambda j: (
                    scores["michigan"][j],
                    scores["williams"][j],
                    scores["new_target_all"][j],
                    -abs(DEGREES[j]),
                ),
            )
            report[band + "/" + clock] = dict(
                baseline=baseline,
                retained=len(eligible),
                michigan_first=dict(
                    degrees=DEGREES[idx],
                    scores={k: int(a[idx]) for k, a in scores.items()},
                ),
                protected_grid={k: a[eligible].tolist() for k, a in scores.items()},
                degrees=DEGREES[eligible].tolist(),
            )
    evidence(
        "surface-transfer",
        dict(inputs=hashes, kind=kind, group=group, phase_step_deg=0.5, report=report),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    summarize(*sys.argv[1:])
