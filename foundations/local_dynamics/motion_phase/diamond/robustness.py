"""Acquisition-block errors and a separate Ramsey calibration transfer."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import model
from .study import HALF, HERE, TARGET, TIME, rank_contrast, rms

METHODS = ["doubling", "half", "spin", "zero_detuning"]


def metrics(rabi, ramsey, extra, fits, retrain=True):
    observed = [model.normalized(a[TARGET])[0] for a in (rabi, extra)]
    x = model.normalized(rabi[HALF])[0]
    forecasts = [4 * x * (1 - x), np.full(len(x), 0.5)]
    for k in METHODS[2:]:
        a = fits[k]["params"]
        if retrain:
            a = model.fit(k, rabi[:50], ramsey, a)[0]
        forecasts.append(model.populations(a, TIME[TARGET], [])[0])
    scores = []
    for y in observed:
        errors = [rms(f - y) for f in forecasts]
        scores.extend(errors)
        scores.extend([errors[0] - errors[2], errors[3] - errors[2]])
        for i in [0, 2]:
            scores.append(rank_contrast(forecasts[i], y))
    return np.array(scores)


def run(out):
    fits = json.loads((out / "training.json").read_text())
    with np.load(HERE / "counts.npz") as data:
        raw = [data["rabi"][:400], data["ramsey"], data["rabi"][400:]]
    totals = [v.sum(axis=0) for v in raw]
    values = metrics(*totals, fits, retrain=False)
    variance = np.zeros_like(values)
    for i, scans in enumerate(raw):
        # Ten consecutive equal blocks of 40 for each main record. The 83 extra
        # files divide into eight blocks of ten or eleven.
        groups = np.array_split(scans, 8 if i == 2 else 10)
        pseudovalues = []
        for batch in groups:
            args = list(totals)
            args[i] = totals[i] - batch.sum(axis=0)
            deleted = metrics(*args, fits, retrain=i != 2)
            weight = len(batch) / len(scans)
            pseudovalues.append(values + (values - deleted) * (1 - weight) / weight)
        variance += np.var(pseudovalues, axis=0, ddof=1) / len(groups)
    names = METHODS + [
        "doubling_minus_spin",
        "zero_detuning_minus_spin",
        "doubling_rank_contrast",
        "spin_rank_contrast",
    ]
    pairs = zip(values.reshape(2, -1), np.sqrt(variance).reshape(2, -1))
    result = {
        label: {k: [float(v), float(s)] for k, v, s in zip(names, *pair)}
        for label, pair in zip(["published", "additional"], pairs)
    }
    # Retrospective transfer: learn on the first 200 acquisitions of each scan,
    # repeat the entire Ramsey curve in the other 200. No late Rabi enters.
    first_r = raw[0][:200, :50].sum(axis=0)
    first_w = raw[1][:200].sum(axis=0)
    second_w = raw[1][200:].sum(axis=0)
    observed, se = model.normalized(second_w)
    waits = np.arange(1, 201) * 0.01
    transfer = {}
    for kind in ["spin", "zero_detuning", "resonant_coherent", "one_sector"]:
        # Fresh multistart optimization uses only first-200 measurements.
        a, train_loss, _ = model.fit(kind, first_r, first_w)
        p = model.populations(a, [], waits)[1]
        transfer[kind] = {
            "params": a.tolist(),
            "train_chi2": train_loss,
            "rms": rms(p - observed),
            "mean_squared_standardized_error": float(
                np.mean(((p - observed) / se) ** 2)
            ),
        }
    result["second_200_ramsey"] = transfer
    (out / "robustness.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/pulse-references"))
    run(parser.parse_args().out)
