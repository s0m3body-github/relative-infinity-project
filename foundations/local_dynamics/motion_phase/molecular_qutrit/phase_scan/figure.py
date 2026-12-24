"""Plot the complete molecular holdouts and the errors of each population scan."""

import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from .scans import counts, parity, interpolate
from .comparison import score_sets


def draw(path):
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
    results = score_sets(
        counts(), "scan", lambda x: abs(x["phase_pi"]) < 1 / 3, "prediction", "constant"
    )
    panel = ax[0]
    for scope, color, marker in [
        ("all", "#137382", "o"),
        ("central arc", "#b65d26", "x"),
    ]:
        r = [v for v in results if v["scope"] == scope]
        panel.scatter(
            [v["baseline_rms"] for v in r],
            [v["rms"] for v in r],
            s=20,
            marker=marker,
            color=color,
            label=scope.capitalize(),
        )
    panel.plot([40, 2200], [40, 2200], ls="--", color="0.5", lw=1)
    panel.set(
        xscale="log",
        yscale="log",
        xlabel="Constant forecast RMS (molecules)",
        ylabel="Phase forecast RMS (molecules)",
        title="38 population scans",
    )
    panel.legend(loc="upper left", fontsize=8, frameon=False)
    for a, p, title in zip(
        ax[1:], "ef", ("Spin-exchange pair", "Microwave-prepared pair")
    ):
        points = parity(p)
        ctr = [r for r in points if r["role"] == "control3"]
        x = [r["phase_rad"] for r in ctr]
        y = [r["observed"] for r in ctr]
        t = np.linspace(-3.7, 3.7, 300)
        a.axvspan(-np.pi / 3, np.pi / 3, color="#e7f0ef")
        a.plot(
            t,
            [interpolate(x, y, v, 2) for v in t],
            color="#137382",
            label="Three-setting forecast",
        )
        a.plot(
            [r["phase_rad"] for r in points],
            [r["standard"] for r in points],
            ls="--",
            color="#755882",
            label="Published simulation",
        )
        for role, marker, color in [
            ("held", "o", "#303c42"),
            ("extra2", "s", "#557079"),
            ("control3", "D", "#b65d26"),
        ]:
            rr = [r for r in points if r["role"] == role]
            a.errorbar(
                [v["phase_rad"] for v in rr],
                [v["observed"] for v in rr],
                yerr=[[v[key] for v in rr] for key in ("lower", "upper")],
                fmt=marker,
                ms=3.5,
                color=color,
                lw=0.8,
            )
        a.set(
            title=title,
            xlabel="Readout phase (radians)",
            ylabel="Two-molecule parity",
            xlim=(-3.85, 3.85),
        )
    ax[2].legend(
        loc="lower center",
        bbox_to_anchor=(0.5, -0.38),
        fontsize=8,
        frameon=False,
        ncol=2,
    )
    for a in ax:
        a.spines[["right", "top"]].set_visible(False)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    arg = p.parse_args()
    draw(arg.out)
