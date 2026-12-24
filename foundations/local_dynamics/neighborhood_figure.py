"""Plot the measured laboratory records and the consequences of the two neighborhood laws."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from gravity.tungsten_phase.curvature import gravity, records as clouds, source
from gravity.tungsten_phase import apparatus, newtonian
from quantum.energy_exchange.simultaneous_drives import records as gates


def draw(output):
    cloud, gate = clouds.report(), gates.report()
    field, _ = gravity.published_inputs()
    calibration = cloud["field_calibration"]
    depths = calibration["layer_heights_m"]
    cols = newtonian.cylinder_columns(1.0, 3)
    dark, blue, rust = "#243648", "#226b86", "#af5030"
    fig, grid = plt.subplots(
        2,
        2,
        figsize=(11.4, 7.0),
        layout="constrained",
        gridspec_kw={"height_ratios": [1.35, 1]},
    )
    ax, bx = grid[0]
    cx, dx = grid[1]
    observed = cloud["comparison"]["points"][0]
    x = np.asarray(field.z)
    fit = [
        sum(source.layer_field(z - d, cols, apparatus.NOMINAL) for d in depths)
        + calibration["downward_background_micro_m_s2_at_half_metre"]
        + calibration["background_gradient_micro_per_s2"] * (z - 0.5)
        for z in x
    ]
    ax.plot(
        x, np.array(field.a) * 1e6, color=dark, lw=2.7, label="Published field profile"
    )
    ax.plot(x, fit, color=rust, linestyle="--", lw=1.6, label="Reconstructed sources")
    t = source.training_fields(field)
    ax.scatter(*zip(*t), s=10, color=blue, zorder=4, label="Height calibration")
    ax.set(
        title="Florence · field along the three clouds",
        xlabel="Height (m)",
        ylabel="Downward acceleration (µm/s²)",
    )
    ax.legend(frameon=False, fontsize=9)
    cx.axvspan(
        observed["observed"] - observed["observed_se"],
        observed["observed"] + observed["observed_se"],
        color=blue,
        alpha=0.16,
        label="Measured ± 1 statistical error",
    )
    cx.axvline(observed["observed"], color=blue, lw=1.2)
    labels = ["Source reconstruction", "Traced field", "Authors’ simulation"]
    v = [
        observed["hajduch"],
        cloud["alternative_reductions"]["traced_field_action_rad"],
        cloud["alternative_reductions"]["published_full_apparatus_rad"],
    ]
    for y, value in enumerate(v):
        cx.plot(value, y, "o", color=dark)
        cx.annotate(
            f"{value:.5f}",
            (value, y),
            xytext=(5, 4),
            textcoords="offset points",
            fontsize=8,
        )
    cx.set(
        yticks=range(3),
        yticklabels=labels,
        ylim=(2.65, -0.6),
        xlabel="Upper minus lower phase (rad)",
        xlim=(min(v) - 0.0007, observed["observed"] + 0.0016),
        title="One measured double difference",
    )
    cx.ticklabel_format(useOffset=False, axis="x")
    cx.legend(loc="lower left", frameon=False, fontsize=8)

    p = gate["comparison"]["points"]
    amp = np.array([r["amplitude"] for r in p])
    measured = np.array([r["observed"] for r in p]) * 1000
    predicted = np.array([r["hajduch"] for r in p]) * 1000
    bx.plot(amp, predicted, color=blue, lw=1.8, label="Sum of separate drives")
    bx.plot(
        amp,
        [r["equal_slots_rad"] * 1000 for r in p],
        color=rust,
        ls="--",
        label="Equal time-sharing",
    )
    bx.errorbar(
        amp,
        measured,
        yerr=[r["observed_se"] * 1000 for r in p],
        fmt="o",
        ms=4,
        color=dark,
        capsize=3,
        label="Both drives measured",
    )
    bx.set(
        title="Silicon spin Q3 · phase from two neighbors",
        ylabel="Phase (mrad/gate)",
        xlabel="Programmed drive amplitude (apparatus units)",
    )
    bx.legend(frameon=False, fontsize=9)
    diff = measured - predicted
    dx.axhline(0, color=dark, lw=1)
    dx.errorbar(
        amp,
        diff,
        yerr=[r["simultaneous_marginal_half_width_rad"] * 1000 for r in p],
        fmt="none",
        ecolor="#a4bdc8",
        capsize=4,
        lw=2.5,
        label="Conservative simultaneous 95% intervals",
    )
    dx.errorbar(
        amp,
        diff,
        yerr=[r["total_conditional_se_rad"] * 1000 for r in p],
        fmt="o",
        ms=4,
        color=dark,
        capsize=3,
        label="Independent-fit standard errors",
    )
    dx.set(
        xlabel="Programmed drive amplitude (apparatus units)",
        ylabel="Excess phase (mrad/gate)",
        title="Measured phase minus the sum of separate drives",
    )
    dx.legend(frameon=False, fontsize=8)
    for axis in grid.flat:
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=0.15)
        axis.set_axisbelow(True)
    fig.savefig(output, dpi=185, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    draw(parser.parse_args().output)
