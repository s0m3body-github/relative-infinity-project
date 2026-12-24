"""Reproduce the two polarization experiments and the absolute-scale discrepancy."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from . import later, study
from .detector import HERE
from ..orbital_mixing import ccc


def draw():
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
    navy = "#1b4e79"
    red = "#a34b27"
    green = "#25705e"
    for axis, case in ((ax, study.RATIO), (bx, study.POLARIZATION)):
        rows = study.report(case)["comparison"]["points"]
        e = [int(r["setting"].split()[0]) for r in rows]
        o = [r["observed"] for r in rows]
        error = [
            [abs(r[key] - r["observed"]) for r in rows]
            for key in ("observed_lower", "observed_upper")
        ]
        axis.errorbar(
            e,
            o,
            yerr=error,
            fmt="o",
            ms=5,
            capsize=4,
            color=navy,
            label="Kauppila et al." if axis is ax else "Ott et al.",
        )
        axis.plot(
            e,
            [r["hajduch"] for r in rows],
            "-s",
            ms=4,
            color=red,
            label="Finite collision",
        )
        axis.set(xlabel="Incident electron energy (eV)", xticks=e)
    ax.set(ylabel="Delayed / prompt counts", title="Counted light at 90°")
    ax.plot(
        [55, 100, 200],
        [r["standard"] for r in study.report(study.RATIO)["comparison"]["points"]],
        ":^",
        ms=4,
        color=green,
        label="Published Born curve",
    )
    rs = later.report("ccc")["comparison"]["points"]
    bx.errorbar(
        [v["energy"] + 3 for v in rs],
        [v["observed"] for v in rs],
        yerr=[v["reported_width_range"][1] for v in rs],
        fmt="D",
        ms=4,
        capsize=3,
        color=green,
        label="James et al., JPL",
    )
    bx.axhline(0, color=".65", linewidth=0.7)
    bx.set(ylabel="Linear polarization fraction", title="Prompt light at 90°")
    r = study.report(study.OPTICAL)
    q = r["absolute_calibration"]
    cx.errorbar(
        [q["james"]],
        [1],
        xerr=[0.1 * q["james"]],
        fmt="o",
        color=green,
        capsize=4,
        label="James fit, 10% scale",
    )
    cx.errorbar(
        [2.79],
        [2],
        xerr=[0.24],
        fmt="o",
        color=navy,
        capsize=4,
        label="Williams, printed width",
    )
    cx.axvline(
        r["comparison"]["points"][0]["hajduch"], color=red, label="Finite collision"
    )
    cx.plot(
        [ccc.interpolation(54.4)["linear"]["2p"], 2.8526],
        [1, 2],
        "x",
        color=".2",
        label="CCC / Kingston",
    )
    cx.set(
        ylabel="",
        xlabel="Direct 2p cross section (Bohr radii²)",
        yticks=[],
        ylim=(0.3, 2.6),
        title="Absolute strength at 54.4 eV",
    )
    for axis in (ax, bx, cx):
        axis.spines[["right", "top"]].set_visible(False)
        axis.legend(frameon=False, fontsize=8, loc="best")
    fig.savefig(HERE / "hydrogen-light.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    draw()
