"""Draw the PTB annual fit and the effect of omitting each calendar year."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def table(name):
    with (HERE / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


data = table("waveform")
fits = {r["fit"]: r for r in table("fits")}
phi, y, err = (
    np.array([float(r[col]) for r in data])
    for col in ["phase", "centered_measurement_e18", "error_e18"]
)
fig, (ax, bx) = plt.subplots(
    1, 2, figsize=(9.0, 3.65), gridspec_kw={"width_ratios": [1.2, 1]}
)
fig.subplots_adjust(left=0.085, right=0.983, bottom=0.18, top=0.85, wspace=0.49)
blue, rust, ink = "#165e79", "#ad4e30", "#263746"
ax.plot(phi, y, ".", ms=3.8, color="#a6b1b8", label="Published points")
ax.axhline(0, color=ink, lw=1, ls=":", label="Common process rate")
t = np.linspace(0, 1, 300)
ax.plot(
    t,
    float(fits["annual"]["amplitude_e18"]) * np.cos(2 * np.pi * t),
    color=blue,
    lw=1.7,
    label="Fit to all 69 points",
)
model = table("models")[1]
# Display the leading harmonic for readability. Fits to the law use the ephemeris.
ax.plot(
    t,
    float(model["amplitude_e18"]) * np.cos(2 * np.pi * t),
    color=rust,
    lw=1.6,
    ls="--",
    label="Clock–ruler first harmonic",
)
# Center of each bin is its weighted mean date. Bins only summarize the plot.
for k in range(8):
    mask = (phi >= k / 8) & (phi < (k + 1) / 8)
    if np.any(mask):
        w = err[mask] ** -2
        ax.errorbar(
            np.average(phi[mask], weights=w),
            np.average(y[mask], weights=w),
            yerr=w.sum() ** -0.5,
            fmt="o",
            ms=3.7,
            capsize=2,
            color=ink,
        )
ax.set(
    xlim=(-0.025, 1.025),
    xticks=[0, 0.25, 0.5, 0.75, 1],
    xlabel="Orbital phase (0 at perihelion)",
    ylabel="Fractional ratio change (10⁻¹⁸)",
)
ax.set_title(
    "Ytterbium measurements", loc="left", fontweight="bold", color=ink, fontsize=11
)
ax.legend(loc="best", frameon=True, framealpha=0.95, fontsize=6.9, handlelength=1.9)

labels = ["All years"] + [
    name.replace("omit_", "Omit ") for name in fits if name.startswith("omit_")
]
rr = [fits["annual"]] + [v for k, v in fits.items() if k.startswith("omit_")]
bx.axvline(0, color=ink, ls=":", lw=1)
bx.axvline(float(model["amplitude_e18"]), color=rust, ls="--", lw=1.4)
for i, row in enumerate(rr):
    bx.errorbar(
        float(row["amplitude_e18"]),
        i,
        xerr=1.96 * float(row["se_e18"]),
        fmt="o",
        color=blue if i == 0 else "#637683",
        lw=1.4,
        ms=4,
        capsize=2.8,
    )
bx.set(
    yticks=range(len(labels)), yticklabels=labels, xlabel="Annual semiamplitude (10⁻¹⁸)"
)
bx.set_ylim(len(labels) - 0.5, -0.5)
bx.set_title(
    "Year-by-year sensitivity", loc="left", fontweight="bold", color=ink, fontsize=11
)
for a in (ax, bx):
    a.spines[["right", "top"]].set_visible(False)
    a.tick_params(labelsize=8, color="#70828b")
    a.grid(axis="y", color="#d8e0e4", lw=0.5)
    a.set_axisbelow(True)
plt.rcParams["svg.hashsalt"] = "yb-solar"
fig.savefig(HERE / "annual_ratio.svg", metadata={"Date": None})
