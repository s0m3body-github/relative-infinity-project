"""Plot measured repeat ranges and three room-temperature forecasts."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from foundations.local_dynamics.phase_carrier.study import table


def plot(out):
    cold = table(out / "cold_contrasts.csv")
    warm = table(out / "warm_predictions.csv")
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for channel, label, offset, color in [
        ("mechanical_Hz", "Mechanical", -0.3, "#1b6956"),
        ("cavity_MHz", "Microwave", 0.3, "#9c3c38"),
    ]:
        rows = [r for r in cold if r["channel"] == channel]
        v, y, low, high = np.array(
            [
                [float(r[k]) for k in ("abs_bias_V", "ratio", "min_pass", "max_pass")]
                for r in rows
            ]
        ).T
        left.errorbar(
            v + offset,
            y,
            yerr=[y - low, high - y],
            fmt="o",
            label=label,
            capsize=3,
            color=color,
        )
    left.set(
        title="Cryogenic resonances",
        xlabel="Magnitude of gate bias (V)",
        ylabel="Positive / negative shift ratio",
        xticks=[10, 15, 20],
        ylim=(0.25, 1),
    )
    left.legend(frameon=False)
    for voltage, color in [(0.5, "#27766c"), (1.25, "#a56416"), (2, "#394f9c")]:
        rows = [
            r
            for r in warm
            if float(r["drive_V"]) == voltage and r["model"] == "static force"
        ]
        f, y, p = np.array(
            [
                [float(r[k]) for k in ("frequency_Hz", "observed_nm", "predicted_nm")]
                for r in rows
            ]
        ).T
        right.plot(f, p, color=color, lw=1.5, label=f"{voltage:g} V")
        right.plot(f, y, ".", color=color, ms=3)
    right.set(
        title="Room-temperature laser sweeps",
        xlabel="Drive frequency (Hz)",
        ylabel="Oscillation amplitude (nm)",
    )
    right.ticklabel_format(useOffset=False, axis="x")
    right.legend(frameon=False)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.17)
    fig.savefig(out / "membrane_checks.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/supported-capacitor"))
    plot(parser.parse_args().out)
