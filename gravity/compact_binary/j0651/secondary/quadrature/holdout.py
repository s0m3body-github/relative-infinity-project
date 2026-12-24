"""Predict complete reserved Gemini orbital cycles from the remaining exposures."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from . import geometry


def run(out):
    data = geometry.Photometry(out / "gemini-photometry.csv")
    valid = data.use.copy()
    held = valid & (data.cycle % 4 == 0)
    train = valid & ~held
    data.use = train
    for j in range(len(data.groups)):
        group = data.block == j
        scale = np.median(data.y[group & train])
        data.y[group] /= scale
        data.initial_sd[group] /= scale
    levels = data.calibrate_noise({})
    cycles = np.unique(data.cycle[held])
    fits = {}
    predictions = {}
    for name, variant in (("roche", {}), ("free_modulation", {"extra": True})):
        for label, k2 in (("free", None), ("low", 318.43147), ("high", 346.33479)):
            key = name + "/" + label
            fit = geometry.fit(data, k2, variant)
            matrix = data.design_matrix(np.array(fit["theta"]), fit["k2"], variant)
            predictions[key] = matrix @ fit["coeff"]
            squared = ((data.y - predictions[key]) / data.sd) ** 2
            scores = [float(squared[held & (data.cycle == c)].sum()) for c in cycles]
            fits[key] = dict(
                calibration=fit,
                held_chi2=sum(scores),
                by_cycle=scores,
                held_flux_rms=float(
                    np.sqrt(np.mean((data.y[held] - predictions[key][held]) ** 2))
                ),
            )
    contrasts = {}
    for name in ("roche", "free_modulation"):
        diff = np.subtract(
            fits[name + "/high"]["by_cycle"], fits[name + "/low"]["by_cycle"]
        )
        contrasts[name] = dict(
            high_minus_low=float(diff.sum()),
            cluster_scatter=float(np.std(diff, ddof=1) * np.sqrt(len(diff))),
        )
    split = dict(
        training=int(train.sum()),
        held=int(held.sum()),
        held_cycles=cycles.tolist(),
        noise_scales=levels,
        fits=fits,
        contrasts=contrasts,
    )
    (out / "held-cycles.json").write_text(json.dumps(split, indent=2) + "\n")
    theta = np.array(fits["roche/free"]["calibration"]["theta"])
    phase = (data.phase - theta[5:8][data.night] / geometry.P + 0.15) % 1 - 0.15
    with (out / "cycle-predictions.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "filename",
                "cycle",
                "band",
                "sample",
                "phase",
                "relative_flux",
                "error",
                *predictions,
            ]
        )
        for i in np.flatnonzero(valid):
            writer.writerow(
                [
                    data.names[i],
                    data.cycle[i],
                    data.filter[i],
                    "held" if held[i] else "train",
                    phase[i],
                    data.y[i],
                    data.sd[i],
                    *[p[i] for p in predictions.values()],
                ]
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args().out)
