"""Replay the pulse study and export the paired readings. Matplotlib is optional."""

import argparse
import csv
from pathlib import Path

from simulator import evidence

from . import coupling, fountain


def plot_fountain(rows, times, out):
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained", sharey=True)
    for ax, h in zip(axes, (32, 45), strict=True):
        samples = [r for r in rows if r.height == h]
        power = np.linspace(0, 270, 720)
        theta = np.pi / 2 * float(times[h] / times[32]) * np.sqrt(power / 4.16)
        ax.plot(power, np.sin(theta) ** 2, color="#216357", label="Ideal exchange")
        ax.scatter(
            [float(1000 * r.root_power**2) for r in samples],
            [float(r.fraction) for r in samples],
            c="#242833",
            s=19,
            label="Measured",
        )
        ax.set(title=f"{h} cm launch", xlabel="Incident power (nW)", ylim=(-0.04, 1.04))
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Fraction in F = 4")
    axes[0].legend(frameon=False)
    fig.savefig(out / "fountain.png", dpi=155)
    plt.close(fig)


def report(out, figure=False):
    out.mkdir(parents=True, exist_ok=True)
    for function in (
        evidence.caesium_pulse_walk,
        evidence.caesium_fountain_power,
        evidence.caesium_reversal,
    ):
        result = function()
        points = result["comparison"]["points"]
        with (out / (result["case"] + ".csv")).open("w") as f:
            w = csv.DictWriter(f, points[0], lineterminator="\n")
            w.writeheader()
            w.writerows(points)
        print(
            result["case"],
            result["status"],
            result["comparison"]["hajduch_rmse"],
            result["metrics"],
        )
    rows = fountain.readings()
    times = fountain.transit_times(rows)
    peak32 = fountain.FIRST_PEAK_NW[32][1]
    lo32, hi32 = fountain.transit_bounds(rows, 32)
    lo45, hi45 = fountain.transit_bounds(rows, 45)
    print("Transit times (ms)", {h: float(t) for h, t in times.items()})
    print("45 cm first peak (nW)", float(peak32 * (times[32] / times[45]) ** 2))
    print(
        "Peak range from axis reading (nW)",
        float(peak32 * (lo32 / hi45) ** 2),
        float(peak32 * (hi32 / lo45) ** 2),
    )
    for h, (atomic, meter) in fountain.FIRST_PEAK_NW.items():
        print(h, "cm absolute power residual (%)", float(100 * (atomic / meter - 1)))
    lo, hi = coupling.moment_hz_per_tesla()
    print(
        "Equivalent linear walk field (µT)",
        float(2 * coupling.WALK_HOPPING_HZ * 10**6 / hi),
        float(2 * coupling.WALK_HOPPING_HZ * 10**6 / lo),
    )
    if figure:
        plot_fountain(rows, times, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/caesium-coupling/results"))
    p.add_argument("--figure", action="store_true")
    args = p.parse_args()
    report(args.out, args.figure)
