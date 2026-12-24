"""Plot only the later forecasts and the observed output on the scored durations."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .analyse import read


def main(out):
    atomic = read(out / "atomic_predictions.csv")
    circuit = [
        r for r in read(out / "circuit_predictions.csv") if r["split"] == "time_forward"
    ]
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 6.4), layout="constrained")
    for ax, panel in zip(axes.flat, ["circuit", "B", "C", "D"], strict=True):
        if panel == "circuit":
            data = circuit
            t = [int(r["ns"]) for r in data]
            ax.errorbar(
                t,
                [float(r["observed"]) for r in data],
                yerr=[float(r["block_sem"]) for r in data],
                fmt="o",
                ms=3.5,
                capsize=2,
                color="#272733",
                label="Measured",
            )
            ax.set(
                title="One photon returning to the circuit",
                xlabel="Interaction duration (ns)",
                ylabel="Excited transmon fraction",
            )
        else:
            data = [
                r
                for r in atomic
                if r["panel"] == panel
                and r["preparation"] == "early"
                and r["variant"] == "primary"
                and r["window"] == "late"
            ]
            t = [float(r["effective_us"]) for r in data]
            ax.scatter(
                t,
                [float(r["observed"]) for r in data],
                s=13,
                color="#272733",
                label="Measured",
                zorder=3,
            )
            ax.set(
                title=f"Moving atoms · Brune panel {panel}",
                xlabel="Effective interaction duration (µs)",
                ylabel="Ground-state transfer fraction",
                ylim=(0.28, 0.72),
            )
        for k, color, style, label in (
            ("retained", "#006f66", "-", "Keep exchange phase"),
            ("erased", "#b15021", "--", "Erase phase once"),
        ):
            ax.plot(
                t,
                [float(r[k]) for r in data],
                color=color,
                lw=1.9,
                ls=style,
                label=label,
            )
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.16)
        ax.set_axisbelow(True)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", frameon=False, ncol=3)
    fig.savefig(out / "cavity_returns.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/cavity-memory"))
    main(parser.parse_args().out)
