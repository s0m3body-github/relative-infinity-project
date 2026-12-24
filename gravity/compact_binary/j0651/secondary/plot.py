"""Keck's primary velocity control and the independent secondary velocities needed by the clock."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def draw(out):
    primary = json.loads((out / "profiles.json").read_text())["esi-default-linear"]
    pred = json.loads((out / "optical-forecast.json").read_text())
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    nightly = list(primary["primary_by_night"].values())
    values = [(616.9, 5.0)] + [
        (r["amplitude"], r["cluster_sd"]) for r in [*nightly, primary["primary"]]
    ]
    left.axvspan(611.9, 621.9, color="#cacfd2", alpha=0.6)
    for i, (v, s) in enumerate(values):
        left.errorbar(
            v,
            i,
            xerr=s,
            fmt="o",
            capsize=4,
            lw=2,
            color="#596572" if i == 0 else "#12716b",
        )
    left.set(
        yticks=range(4),
        yticklabels=["Published MMT", "Keck, Sept 3", "Keck, Sept 4", "Keck, combined"],
        xlabel="Primary orbital speed (km/s)",
        title="Measured motion of the brighter star",
        ylim=(3.6, -0.6),
    )
    for j, (key, label, color) in enumerate(
        [
            ("reference", "Prompt GR", "#415e99"),
            ("candidate", "Revised Hajduch", "#a64e18"),
            ("quarter", "Old quarter rule", "#757575"),
        ]
    ):
        x1, x2 = pred["velocity_windows_kms"][key]
        right.plot([x1, x2], [j, j], lw=6, color=color, solid_capstyle="butt")
        right.text(
            (x1 + x2) / 2,
            j - 0.15,
            f"{x1:.1f}–{x2:.1f}",
            ha="center",
            va="bottom",
            fontsize=9,
        )
    right.set(
        yticks=range(3),
        yticklabels=["Prompt GR", "Revised Hajduch", "Old quarter rule"],
        ylim=(2.65, -0.65),
        xlim=(300, 453),
        xlabel="Secondary orbital speed (km/s)",
        title="Speeds compatible with the eclipse clock",
    )
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", alpha=0.2)
    fig.savefig(out / "velocity-test.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    draw(parser.parse_args().out)
