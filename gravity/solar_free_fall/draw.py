"""Plot the recovered two-day measurements and the independent bulk-force comparison."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


obs = rows("two_day_points")
mean = rows("segment_means")[0]
ind = rows("torque_fits")[0]
theory = next(float(r["low"]) for r in rows("predictions") if r["unit"] == "fm_s2")
fig, (ax, bx) = plt.subplots(
    1, 2, figsize=(9, 3.4), gridspec_kw={"width_ratios": [1, 1.15]}
)
fig.subplots_adjust(left=0.085, right=0.98, bottom=0.17, top=0.84, wspace=0.66)
colors = ["#236f82", "#a85a30"]
for pol, c in zip(["0", "180"], colors):
    v = [r for r in obs if r["orientation_deg"] == pol]
    ax.scatter(
        [float(r["sun_fm_s2"]) for r in v],
        [float(r["quadrature_fm_s2"]) for r in v],
        s=13,
        facecolor="none",
        edgecolor=c,
        alpha=0.85,
        lw=0.85,
        label=f"{pol}° orientation",
    )
ax.axvline(0, color="#83949d", lw=0.6)
ax.axhline(0, color="#83949d", lw=0.6)
ax.set(
    xlabel="Toward the Sun (fm/s²)",
    ylabel="Quadrature (fm/s²)",
    title="Published two-day fits",
    aspect="equal",
)
ax.legend(fontsize=7, frameon=False, loc="upper right")
bx.axvline(0, color="#7b8790", lw=1, ls="--")
bx.plot(theory, 0, marker="D", color=colors[1], ms=6)
mu = float(mean["mean_fm_s2"])
bx.errorbar(
    mu, 1, xerr=1.96 * float(mean["se_high_fm_s2"]), color=colors[0], capsize=4, fmt="o"
)
v = float(ind["sun_fm_s2"])
bx.errorbar(
    v,
    2,
    xerr=[[v - float(ind["lo95"])], [float(ind["hi95"]) - v]],
    color=colors[0],
    capsize=4,
    fmt="o",
)
bx.set(
    yticks=[0, 1, 2],
    yticklabels=["Bulk law", "Published fit", "Distance-dependent fit"],
    xticks=[-30, -20, -10, 0],
    xlim=(-34, 5),
    ylim=(-0.55, 2.65),
    xlabel="Differential acceleration (fm/s²)",
    title="Measured and predicted",
)
bx.tick_params(axis="y", length=0)
for a in (ax, bx):
    a.spines[["top", "right"]].set_visible(False)
    a.tick_params(labelsize=8)
plt.rcParams["svg.hashsalt"] = "solar-free-fall"
fig.savefig(HERE / "solar_test.svg", metadata={"Date": None})
