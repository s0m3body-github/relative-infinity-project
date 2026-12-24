"""Show the raw holdout predictions and the loop launch independent of the branch score."""

import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from foundations.local_dynamics.phase_carrier.study import table


def plot(folder):
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    blind = [
        r
        for r in table(folder / "blind_corridor.csv")
        if r["model"] == "four settings" and abs(float(r["setting"]) - 0.47) < 0.0001
    ]
    cavity = [
        r
        for r in table(folder / "cavity_predictions.csv")
        if r["calibration"] == "bare median 200"
    ]
    t = [float(r["ns"]) for r in blind]
    a.errorbar(
        t,
        [float(r["observed"]) for r in blind],
        yerr=[float(r["block_sem"]) for r in cavity],
        fmt="o",
        ms=3,
        color="#333333",
        label="Held-out readout",
    )
    a.plot(
        t,
        [float(r["predicted"]) for r in blind],
        color="#13636c",
        label="Four off-resonant settings",
    )
    a.plot(
        t,
        [float(r["predicted"]) for r in cavity],
        color="#ba5c2c",
        ls="--",
        label="Six static shifts¹",
    )
    a.set(
        xlabel="Pulse duration (ns)", ylabel="Excited fraction", title="Cavity returns"
    )
    branches = table(folder / "branch_predictions.csv")
    for name, color in (
        ("black", "#333333"),
        ("olive", "#837016"),
        ("orange", "#ae4f14"),
    ):
        rows = [
            r for r in branches if r["branch"] == name and r["model"] == "nominal 4 MHz"
        ]
        x = [float(r["turns"]) for r in rows]
        b.scatter(
            x,
            [float(r["observed"]) for r in rows],
            s=14,
            facecolor="white",
            edgecolor=color,
            label="Tomography" if name == "black" else None,
        )
        b.plot(
            x,
            [float(r["prediction"]) for r in rows],
            ls="--",
            lw=1.3,
            color=color,
            label="Nominal square pulse" if name == "black" else None,
        )
        cal = [
            float(r["prediction"])
            for r in branches
            if r["branch"] == name and r["model"] == "one seed population"
        ]
        b.plot(
            x,
            cal,
            color=color,
            lw=1.25,
            label="One seed population" if name == "black" else None,
        )
    b.set(
        xlabel="Flux (turns)",
        ylabel="Interaction energy (link units)",
        title="Three prepared loop branches",
    )
    for axis in (a, b):
        axis.grid(axis="y", alpha=0.18)
        axis.spines[["top", "right"]].set_visible(False)
        axis.legend(
            frameon=False,
            fontsize=8,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.20),
            ncol=2,
        )
    fig.text(
        0.01,
        -0.05,
        "¹ The static-shift curve uses the early central detector calibration. The four-setting curve uses only off-resonant data.",
        fontsize=8,
    )
    fig.savefig(folder / "prepared_exchange.png", dpi=175, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/prepared-exchange"))
    plot(p.parse_args().out)
