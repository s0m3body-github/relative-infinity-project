"""Plot the independently controlled position and spin comparisons."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(out):
    def read(name):
        with (out / name).open() as f:
            return list(csv.DictReader(f))

    panel = read("predictions.csv")
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
    for ax, key, title in zip(
        axes,
        ("1E", "3c"),
        ("Position after six steps", "Position and +x spin"),
        strict=False,
    ):
        for model, label, colour in [
            ("standard", "Local scattering", "#126758"),
            ("lost phase", "Lost phase", "#ad6929"),
        ]:
            rows = [r for r in panel if r["panel"] == key and r["model"] == model]
            x, z, y, e = np.array(
                [
                    [float(r[k] or 0) for k in ("site", "predicted", "observed", "se")]
                    for r in rows
                ]
            ).T
            ax.plot(x, z, label=label, color=colour)
        ax.errorbar(x, y, yerr=e, fmt="o", color="black", ms=4, label="Measured")
        ax.set(xlabel="Site displacement (433 nm)", ylabel="Probability", title=title)
    ax = axes[-1]
    rows = [r for r in read("correlations.csv") if r["model"] == "pulse and shift"]
    x, y, e, dx = np.array(
        [
            [float(r[k]) for k in ("angle_pi", "K", "stat_se", "angle_sys_pi")]
            for r in rows
        ]
    ).T
    angles = np.linspace(0, 1, 101)
    ax.plot(
        angles,
        1 + 0.5 * np.sin(angles * np.pi) ** 4,
        color="#126758",
        label="Pulse and shift",
    )
    ax.axhline(1, color="#ad6929", linestyle=":", label="Equal returns")
    ax.errorbar(x, y, yerr=e, xerr=dx, fmt="o", color="black", ms=4, label="Measured")
    ax.set(
        title="Fixed spatial shift",
        xlabel="Pulse angle (units of π)",
        ylabel="Four-step correlation",
    )
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(out / "walk.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/karski/results"))
    plot(p.parse_args().out)
