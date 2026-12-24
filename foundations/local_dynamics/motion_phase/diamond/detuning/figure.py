"""Plot the measured changes with carrier frequency in the two experiments."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .chevrons import rms


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def draw(folder):
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
    r = read(folder / "angle_scores.csv")
    r = [
        v
        for v in r
        if (v["centre"], v["region"], v["window"]) == ("trained", "outer", "early")
    ]
    for ax, key, title in zip(
        axes[:2],
        ["rms", "shape_rms"],
        ["Absolute fluorescence", "Time-dependent fluorescence"],
    ):
        x, y = [
            [float(v[key]) for v in r if v["law"] == k] for k in ["invariant", "mirror"]
        ]
        lim = max(x + y) * 1.06
        ax.plot([0, lim], [0, lim], ls=":", color="gray")
        ax.scatter(x, y, s=28, color="#006f70")
        ax.set(
            xlim=(0, lim),
            ylim=(0, lim),
            title=title,
            xlabel="Centre-trace RMS error",
            ylabel="Mirror-trace RMS error",
        )
        ax.set_aspect("equal", adjustable="box")
    r = read(folder / "phase_scores.csv")
    ax = axes[2]
    w = [620, 1250, 1880, 2510, 3740]
    for k, color, title, mark in [
        ("low_late_subtracted_shape", "#006f70", "Outer carrier", "o"),
        ("mid_late_subtracted_shape", "#ae521c", "Middle carrier", "s"),
        ("no_fringe_shape", "#4d4d4d", "No fringe", "^"),
    ]:
        y = [
            rms(
                np.array(
                    [
                        float(v[k])
                        for v in r
                        if v["window"] == "short" and int(v["wait_ns"]) == t
                    ]
                )
            )
            for t in w
        ]
        ax.plot(np.array(w) / 1000, y, marker=mark, color=color, label=title)
    ax.set(
        title="Paired pulses",
        xlabel="Wait between pulses (µs)",
        ylabel="RMS error after background removal",
    )
    ax.legend(frameon=False, fontsize=9)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(folder / "detuning.png", dpi=165)
    plt.close(fig)

    r = read(folder / "ramsey_forecasts.csv")
    fig, axes = plt.subplots(3, 1, figsize=(9, 6.6), sharex=True, layout="constrained")
    for ax, protocol, title in zip(
        axes,
        ["standard", "optimal", "ldd"],
        ["Standard pulses", "Optimized pulse pairs", "Low-field decoupling pulses"],
    ):
        for k, col, lab in [
            ("nominal", "#006f70", "Nominal 8 MHz"),
            ("early_frequency", "#ae521c", "Frequency from first half"),
        ]:
            s = [v for v in r if v["protocol"] == protocol and v["law"] == k]
            t = [float(v["separation_us"]) for v in s]
            if k == "nominal":
                ax.plot(
                    t,
                    [float(v["measured"]) for v in s],
                    "o",
                    color="#202020",
                    ms=3,
                    label="Measured",
                )
            ax.plot(t, [float(v["predicted"]) for v in s], color=col, lw=1.3, label=lab)
        ax.set_title(title, loc="left", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(
        frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.08)
    )
    axes[-1].set_xlabel("Held-out pulse separation (µs)")
    fig.supylabel("Displayed fluorescence (offsets from source figure)")
    fig.savefig(folder / "ramsey.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/diamond-detuning"))
    draw(parser.parse_args().out)
