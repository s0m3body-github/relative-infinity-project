"""Compare the controller predictions on the archived waveform time axis."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot(directory):
    curves = {}
    with (directory / "waveform_residuals.csv").open() as source:
        for r in csv.DictReader(source):
            if r["site"] != "3" or r["observable"] != "population":
                continue
            curves.setdefault(r["model"], []).append(
                tuple(float(r[k]) for k in ("ns", "observed", "finite", "classical"))
            )
    fig, axes = plt.subplots(
        3, 1, sharex=True, figsize=(8.2, 6.5), layout="constrained"
    )
    for ax, root, other, title in zip(
        axes,
        ("locked-N24-w24-root", "locked-N576-w24-root", "coherent-N576-root"),
        ("locked-N24-w24-flat", "locked-N576-w24-flat", None),
        (
            "Broad triangular supply, N = 24",
            "Narrower relative spread, N = 576",
            "Coherent supply, N = 576",
        ),
    ):
        t, obs, p, classic = zip(*curves[root])
        ax.plot(t, obs, ".", c="#59616a", ms=2.6, label="Published bright marks")
        ax.plot(t, p, color="#ae4b28", lw=1.6, label="Square-root exchange")
        if other:
            ax.plot(
                t,
                [a[2] for a in curves[other]],
                "--",
                color="#175e80",
                lw=1.3,
                label="Flat exchange",
            )
        else:
            ax.plot(
                t,
                classic,
                "--",
                color="#175e80",
                lw=1.3,
                label="Prescribed cosine drive",
            )
        ax.set(ylim=(-0.05, 1.05), ylabel="Q3 population", xlim=(0, 1400))
        ax.set_title(title, loc="left", fontsize=10)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].legend(
        ncol=3, bbox_to_anchor=(0, 1.12), loc="lower left", frameon=False, fontsize=9
    )
    axes[-1].legend(
        handles=[axes[-1].lines[-1]], loc="upper right", frameon=False, fontsize=8
    )
    axes[-1].set_xlabel("Time from preparation (ns)")
    fig.savefig(directory / "waveforms.png", dpi=170)
    plt.close(fig)


def link_plot(directory):
    keys = {
        "locked-N24-root": "Broad triangle",
        "locked-N576-root": "Narrow triangle",
        "coherent-N576-root": "Coherent oscillator",
    }
    curves = {k: [] for k in keys}
    with (directory / "single_link_residuals.csv").open() as f:
        for r in csv.DictReader(f):
            if (
                r["calibration"] == "static_control"
                and r["panel"] == "modulated"
                and r["model"] in keys
            ):
                curves[r["model"]].append(
                    tuple(float(r[k]) for k in ("ns", "observed", "prediction"))
                )
    fig, ax = plt.subplots(figsize=(8.2, 3.35), layout="constrained")
    t, obs, _ = zip(*curves["locked-N24-root"])
    ax.plot(t, obs, ".", ms=3.4, color="#373e45", label="Modulated-link data")
    for (key, label), color, style in zip(
        keys.items(), ("#ad4b28", "#176281", "#5e8048"), ("-", "--", "-.")
    ):
        x, _, y = zip(*curves[key])
        ax.plot(x, y, style, color=color, lw=1.35, label=label)
    ax.set(
        xlim=(0, 1450),
        ylim=(-0.05, 1.05),
        xlabel="Transfer time (ns)",
        ylabel="Q1 population",
    )
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(
        loc="lower left", bbox_to_anchor=(0, 1.01), ncol=4, frameon=False, fontsize=8.5
    )
    fig.savefig(directory / "single_link.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    directory = p.parse_args().directory
    plot(directory)
    link_plot(directory)
