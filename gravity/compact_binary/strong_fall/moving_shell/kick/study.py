"""Reproduce the two pressure pulses, the material calibration and the binary measurements."""

import argparse
import json
from pathlib import Path

from ..study import stored
from . import optical, radiation, response


def study():
    shell = {}
    for storage in (0, 1):
        early, late = [response.solve(storage, later) for later in (False, True)]
        shell[str(storage)] = {
            "early": early,
            "late": late,
            "late_minus_early": late["echo"] - early["echo"],
            "separate_end_of_pulse_strain": late["local_strain"],
        }
    return {
        "shell": shell,
        "common_prediction_minimum_worst_error": (
            shell["0"]["late_minus_early"].low - shell["1"]["late_minus_early"].high
        )
        / 2,
        "pulse_width": response.WIDTH,
        "momentum_cut": response.CUT,
        "settled_reading_over_empty": response.shell.equal_echo(None),
        "scalar_fraction": radiation.circular_fraction(),
        "optical_velocities": optical.reductions(),
        "j1738": radiation.pulsar_report(),
        "j0651": radiation.eclipse_report(),
    }


def plot(data, path):
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.ticker import MaxNLocator

    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    fig = plt.figure(figsize=(10.8, 7.8), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.08])
    clock = fig.add_subplot(gs[0, 0])
    pulsar = fig.add_subplot(gs[0, 1])
    wd = fig.add_subplot(gs[1, :])
    trial = "#a23f16"
    standard = "#176d76"
    ink = "#25334c"
    for k, color, name, mark in [
        ("0", trial, "Zero storage", "o"),
        ("1", standard, "Unit storage", "s"),
    ]:
        vals = [data["shell"][k][pulse]["echo"] for pulse in ("early", "late")]
        mid = [1e3 * radiation.midpoint(v) for v in vals]
        err = [5e2 * float(v.high - v.low) for v in vals]
        clock.errorbar(
            [0, 1], mid, err, label=name, color=color, marker=mark, lw=2, capsize=4
        )
    clock.set(
        xlim=(-0.28, 1.28),
        ylim=(0, 22),
        xticks=[0, 1],
        xticklabels=["Earlier kick", "Later kick"],
        ylabel="Echo slope × 1,000 (empty-clock units)",
    )
    clock.set_title("A   Simulated central clock", loc="left", fontweight="bold")
    clock.legend(frameon=False, loc="center left", bbox_to_anchor=(0, 0.5))
    psr = data["j1738"]
    readings = psr["comparison"]["points"]
    m = psr["metrics"]
    ref = psr["standard"]["metrics"]
    values = [p["observed"] for p in readings] + [
        readings[0]["hajduch"],
        readings[0]["standard"],
    ]
    for i, (center, color) in enumerate(
        zip(values, [ink, ink, trial, standard], strict=True)
    ):
        lo, hi = (
            [center - readings[i]["observed_se"], center + readings[i]["observed_se"]]
            if i < 2
            else [
                (m if i == 2 else ref)["two_error_mass_low"],
                (m if i == 2 else ref)["two_error_mass_high"],
            ]
        )
        pulsar.errorbar(
            center,
            3 - i,
            xerr=[[center - lo], [hi - center]],
            color=color,
            marker="o" if i < 2 else "s",
            capsize=4,
        )
    pulsar.set(
        yticks=[3, 2, 1, 0],
        yticklabels=["2012 timing", "2026 timing", "Single scalar", "Tensor"],
        ylim=(-0.6, 3.55),
        xlabel="Intrinsic orbital decay (fs/s)",
    )
    pulsar.set_xlim(-37, 0)
    pulsar.set_title("B   Radio timing of J1738+0333", loc="left", fontweight="bold")
    pulsar.xaxis.set_major_locator(MaxNLocator(5))
    e = data["j0651"]
    points = e["comparison"]["points"]
    days = [float(p["setting"].rsplit(" ", 1)[1]) for p in points]
    idx = np.argsort(days)
    days = np.asarray(days)[idx]
    for row, col, name in [
        ("tensor_late", standard, "Tensor"),
        ("scalar_late", trial, "Single scalar"),
    ]:
        z = e[row]
        p = np.asarray(z["predictions_s"])[idx]
        sd = np.asarray(
            [
                (z["covariance_s2"][i][i] - t["observed_se"] ** 2) ** 0.5
                for i, t in enumerate(points)
            ]
        )[idx]
        wd.plot(days, p, color=col, label=name, lw=1.8)
        wd.fill_between(days, p - sd, p + sd, alpha=0.14, color=col, lw=0)
    wd.errorbar(
        days,
        np.asarray([p["observed"] for p in points])[idx],
        yerr=np.asarray([p["observed_se"] for p in points])[idx],
        fmt="o",
        ms=4,
        color=ink,
        label="Later eclipse",
        capsize=3,
    )
    wd.set(
        xlabel="Days after the early reference eclipse",
        ylabel="Arrival relative to early linear ephemeris (s)",
    )
    wd.set_title("C   Eight later eclipses of J0651", loc="left", fontweight="bold")
    wd.legend(frameon=False, ncol=3, loc="lower left")
    for ax in (clock, pulsar, wd):
        ax.grid(axis="x" if ax is pulsar else "y", alpha=0.16)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    data = study()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(data, default=stored, indent=2, allow_nan=False) + "\n"
    )
    if args.figure:
        plot(data, args.figure)
