"""Plot the measured-port pulse and the late-emission readout of the simulated apparatus."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .echo import CLOCK, _flight


def reproduce(folder):
    with (folder / "waveforms.csv").open() as fp:
        traces = list(csv.DictReader(fp))
    with (folder / "falling.csv").open() as fp:
        falls = list(csv.DictReader(fp))
    fig, (echo, bars) = plt.subplots(
        1, 2, figsize=(11.4, 4.35), width_ratios=(1.65, 1), layout="constrained"
    )
    colors = ("#155b81", "#b34e22")
    for (mirror, port, label), color in zip(
        (
            ("point", "fast", "One-site mirror"),
            ("matched", "ordinary", "Balanced mirror"),
        ),
        colors,
        strict=True,
    ):
        rows = [
            r
            for r in traces
            if r["cells_between_stations"] == "2048"
            and r["load_slots"] == "exact"
            and r["mirror"] == mirror
            and r["receiver"] == port
        ]
        t = [float(r["station_tick"]) for r in rows]
        measured = [float(r["power_on"]) for r in rows]
        echo.plot(t, measured, c=color, lw=2.3, label=label)
        echo.axvline(_flight()[port] * CLOCK, c=color, ls=":", lw=1.5)
    echo.plot([], [], ":", color="0.35", label="Flight time alone")
    echo.set(
        xlim=(0, 1710),
        ylim=(0, None),
        xlabel="Supported station clock (ticks)",
        ylabel="Received power per unit network time",
    )
    echo.set_title(
        "A   Reflected pulse outside the horizon",
        loc="left",
        weight="bold",
        fontsize=12,
    )
    echo.legend(frameon=False, fontsize=9)
    x = np.arange(2)
    for i, (layout, label, color) in enumerate(
        zip(("bulk", "terminal"), ("Along guide", "At guide end"), colors, strict=True)
    ):
        fractions = []
        for port in ("even", "odd"):
            (r,) = [
                r
                for r in falls
                if r["layout"] == layout
                and r["receiver"] == port
                and r["source_tick"] == "197000"
                and r["launch"] == "point"
                and r["cells_per_Rs"] == "16"
                and float(r["detector_width"]) == 4
                and float(r["proper_frequency"]) == 0
                and float(r["sample_step"]) == 0.125
            ]
            fractions.append(100 * float(r["detection_probability"]))
        group = bars.bar(
            x + (i - 0.5) * 0.37, fractions, 0.36, color=color, label=label
        )
        bars.bar_label(
            group, labels=[f"{v:.2f}%" for v in fractions], padding=3, fontsize=9
        )
    bars.set(
        xticks=x,
        xticklabels=("Even", "Odd"),
        ylim=(0, 7.3),
        ylabel="Excitation collected by the deadline (%)",
        xlabel="Receiving electrode pattern",
    )
    bars.set_title(
        "B   Falling one-site emitter", loc="left", weight="bold", fontsize=12
    )
    bars.legend(frameon=False, fontsize=9, loc="upper center", ncol=2)
    for ax in (echo, bars):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(folder / "material_echo.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    reproduce(p.parse_args().folder)
