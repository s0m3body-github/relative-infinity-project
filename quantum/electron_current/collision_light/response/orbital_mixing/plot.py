"""Reproduce the two measured observables with different stated error conventions."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ..material_channels import measurements
from . import quench
from .contact import HERE


def plot():
    orbital = measurements.williams_ratios("s-over-p", "mixed")["comparison"]["points"]
    q = quench.report("ccc")["comparison"]["points"]
    born = quench.report()["comparison"]["points"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    fig.set_constrained_layout_pads(w_pad=0.09, h_pad=0.07, wspace=0.07)
    blue, teal, gold = "#165994", "#178570", "#aa5822"
    ax = axes[0]
    x = [int(r["setting"].split()[0]) for r in orbital]
    ax.errorbar(
        x,
        [p["observed"] for p in orbital],
        yerr=[2 * p["observed_se"] for p in orbital],
        color="#20252a",
        fmt="o",
        ms=4,
        capsize=3,
        label="Williams, printed 2 SD",
        zorder=4,
    )
    ax.plot(
        x,
        [p["hajduch"] for p in orbital],
        "s-",
        color=blue,
        ms=4,
        label="Finite contact",
    )
    ax.plot(
        x,
        [p["standard"] for p in orbital],
        "^--",
        color=teal,
        ms=4,
        label="Kingston et al.",
    )
    ax.set(
        title="Orbital excitation at 54.4 eV",
        xlabel="Electron scattering angle (degrees)",
        ylabel="2s / 2p differential cross section",
    )
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    ax = axes[1]
    x = [p["nominal_energy"] for p in q]
    ax.errorbar(
        x,
        [p["observed"] for p in q],
        yerr=[
            [p["observed"] - p["observed_lower"] for p in q],
            [p["observed_upper"] - p["observed"] for p in q],
        ],
        color="#20252a",
        fmt="o",
        capsize=4,
        ms=4,
        label="Kauppila et al., 1 statistical SD",
        zorder=4,
    )
    for data, key, color, mark, off, label in (
        (q, "hajduch", blue, "s", -2.5, "Finite contact"),
        (q, "standard", teal, "^", 2.5, "Curtin close coupling"),
        (born, "standard", gold, "x", 0, "Published Born curve"),
    ):
        ax.scatter(
            [v + off for v in x],
            [p[key] for p in data],
            marker=mark,
            color=color,
            s=32,
            label=label,
        )
    ax.set(
        title="Metastable hydrogen yield",
        xlabel="Nominal incident energy (eV)",
        ylabel="Integrated yield ($\\pi a_0^2$)",
        xticks=x,
        xlim=(38, 217),
        ylim=(0.033, 0.153),
    )
    ax.legend(loc="upper right", frameon=False, fontsize=8.5)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#dce2e6", lw=0.6)
        ax.set_axisbelow(True)
    fig.savefig(HERE / "hydrogen-readings.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    plot()
