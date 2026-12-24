"""Draw the published anomaly-drive controls from the recovered numerical tables."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / name).open() as source:
        return list(csv.DictReader(source))


def main():
    axial = rows("fan_axial.csv")
    cyclotron = [r for r in rows("fan_power.csv") if r["drive"] == "anomaly"]
    fits = rows("results/weighted_fits.csv")
    figure, axes = plt.subplots(1, 2, figsize=(8.3, 2.7), layout="constrained")
    for ax, records, panel, title in zip(
        axes,
        [axial, cyclotron],
        ["4.29", "4.30"],
        ["Axial motion", "Cyclotron motion"],
    ):
        x = [float(r["relative_power"]) for r in records]
        y = [float(r["shift_ppb"]) for r in records]
        error = [float(r["plotted_error_ppb"]) for r in records]
        coeff = {r["term"]: float(r["estimate"]) for r in fits if r["fit"] == panel}
        xp = [min(x), max(x)]
        ax.axhline(0, color="#a0aaba", linewidth=0.8)
        ax.plot(
            xp,
            [coeff["intercept"] + coeff["relative_power"] * v for v in xp],
            color="#b45e23",
            linewidth=1.4,
        )
        ax.errorbar(
            x, y, yerr=error, fmt="o", color="#155269", markersize=4, elinewidth=1.1, capsize=2.5
        )
        ax.set(title=title, xlabel="Relative anomaly-drive power", ylabel="Frequency shift (ppb)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.15)
    figure.savefig(HERE / "drive_response.svg", metadata={"Date": None})


if __name__ == "__main__":
    main()
