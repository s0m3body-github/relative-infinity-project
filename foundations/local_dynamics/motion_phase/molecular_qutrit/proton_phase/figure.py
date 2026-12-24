"""Static figure of the two cycles, a reserved waveform, and a near-zero carrier."""

import argparse
import csv
import gzip
from math import tau
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from . import study


def draw(out):
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
    colors = ("#174c69", "#b54325")
    for run, g, color, label in (
        ("ethanol-fid-1", 8, colors[0], "Single pulse"),
        ("ethanol-echo-1", 1, colors[1], "Echo"),
    ):
        s = np.asarray(study.readings()[run][g, 0][0])
        z = s - s.mean()
        z = z / z[0]
        ax[0].plot(z.real, z.imag, "o-", color=color, label=label, alpha=0.85)
        for j in (0, 1, 2, 3):
            if run == "ethanol-fid-1":
                ax[0].annotate(
                    str(j + 1),
                    (z[j].real, z[j].imag),
                    xytext=(4, 4),
                    textcoords="offset points",
                    size=8,
                )
    ax[0].set(
        xlabel="In phase, relative",
        ylabel="Quadrature, relative",
        aspect="equal",
        title="Four acquired settings",
    )
    ax[0].legend(frameon=False, fontsize=9)
    with gzip.open(study.HERE / "echo_samples.csv.gz", "rt") as f:
        samples = list(csv.DictReader(f))
    pick = [
        r for r in samples if r["run"] == "ethanol-echo-1" and int(r["group"]) == 19
    ]
    t = np.arange(32) * 0.2
    ax[1].plot(
        t, [float(r["q"]) for r in pick], ".", color="#242825", label="Measured Q"
    )
    for key, color, label in [
        ("hz", colors[0], "Tracked frequency"),
        ("frozen_hz", colors[1], "First frequency"),
    ]:
        pred = study.waveform(
            [float(r["i"]) for r in pick], tau * 0.0002 * float(pick[0][key]), "i"
        )
        ax[1].plot(t, pred, color=color, lw=1.5, label=label)
    ax[1].set(
        xlabel="Time in echo window (ms)",
        ylabel="Receiver units",
        title="Ethanol, reserved Q",
    )
    ax[1].legend(frameon=False, fontsize=9)
    pts = {}
    for r in samples:
        if r["run"] == "crotonate-echo-2":
            pts.setdefault(int(r["group"]), []).append(r)
    for key, color, label in [
        ("hz", colors[0], "FFT bin"),
        ("refined_hz", colors[1], "Sub-bin estimate"),
    ]:
        a, b = [], []
        for group in pts.values():
            freq = float(group[0][key])
            if not freq:
                continue
            _, gain = study.time_forecast(
                [float(r["i"]) for r in group], tau * 0.0002 * freq, "i"
            )
            a.append(freq)
            b.append(gain)
        ax[2].scatter(
            a, np.maximum(b, 1e-5), s=13, color=color, label=label, alpha=0.75
        )
    ax[2].set(
        xlabel="Reference frequency (Hz)",
        ylabel="Noise gain for the mean",
        yscale="log",
        title="Crotonate near zero frequency",
    )
    ax[2].axhline(1, color="#777777", lw=0.8, ls="--")
    ax[2].legend(frameon=False, fontsize=9)
    for a in ax:
        a.spines[["right", "top"]].set_visible(False)
    fig.savefig(out, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    draw(p.parse_args().out)
