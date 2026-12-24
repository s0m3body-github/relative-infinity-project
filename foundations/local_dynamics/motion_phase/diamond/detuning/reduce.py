"""Small measured records for the standard-library evidence runner."""

import argparse
import json
from pathlib import Path

import numpy as np

from .chevrons import HERE, TARGET, at, best_centre, prediction, write_csv
from .ramsey import fit
from .rephasing import FREQ


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    data = np.load(HERE / "chevrons.npz")
    t = data["pulse_ns"]
    mask = (t >= 130) & (t <= 1990)
    z = data["signal"][:, :, mask]
    center = best_centre(z[::2])
    held = z[1::2]
    # The simulator scores mean fluorescence across the eleven test angles.
    cols = [
        at(held, TARGET),
        prediction(held, center, TARGET, "mirror"),
        prediction(held, center, TARGET, "invariant"),
    ]
    cols = [(v - v.mean(axis=-1, keepdims=True)).mean(axis=0) for v in cols]
    rows = []
    for i, f in enumerate(TARGET):
        for j, tj in enumerate(t[mask]):
            rows.append(
                {
                    "setting": f"{f:g} MHz, {tj} ns",
                    "observed": cols[0][i, j],
                    "transferred": cols[1][i, j],
                    "control": cols[2][i, j],
                }
            )
    write_csv(out / "mirror.csv", rows)
    data = np.load(HERE / "rephasing.npz")
    j = np.where(data["wait_ns"] == 1250)[0].item()
    mask = data["pulse_ns"] <= 150
    rows = []
    for v in np.unique(data["volts"]):
        group = [
            data["signal"][(data["volts"] == v) & (data["freq_khz"] == f)] for f in FREQ
        ]
        if any(len(g) == 0 for g in group):
            continue
        low, mid, high = [g[:, j, mask].mean(axis=0) for g in group]
        for tj, a, b, c in zip(
            data["pulse_ns"][mask],
            high - high.mean(),
            low - low.mean(),
            mid - mid.mean(),
        ):
            rows.append(
                {
                    "setting": f"{v:g} V, {tj} ns",
                    "observed": a,
                    "transferred": b,
                    "control": c,
                }
            )
    write_csv(out / "rephased.csv", rows)
    a = np.genfromtxt(
        HERE / "vetter.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    controls = {}
    for protocol in sorted(set(a["protocol"])):
        g = a[a["protocol"] == protocol][:50]
        t, y, bar = (
            g[k] for k in ["separation_us", "displayed_fluorescence", "plotted_error"]
        )
        se = np.where(np.isfinite(bar), bar, 1.0)
        f, d, coef = fit(t, y, se, True)
        controls[str(protocol)] = {
            "decay": d,
            "coefficients": coef.tolist(),
            "early_level": float(np.average(y, weights=1 / se**2)),
        }
    (out / "early.json").write_text(json.dumps(controls, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/diamond-detuning"))
    run(parser.parse_args().out)
