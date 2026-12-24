"""Plot the measured timing comparison from the checked aggregate."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator
from .review import result, arrival, BUILD


def plot(data):
    fig, ax = plt.subplots(figsize=(10.2, 5.7))
    fig.subplots_adjust(left=0.1, right=0.965, bottom=0.22, top=0.76)
    x = np.arange(401) / 200
    ax.set_facecolor("#fafbfb")
    ax.axhspan(0, 1, color="#e1f3eb")
    ax.axhline(1, color="#296955", lw=1, ls="--")
    ax.axvline(1, color="#555c64", ls=":", lw=1.5)
    for k, color in zip(("1", "2", "4"), ("#063f79", "#b25315", "#7657a4")):
        ref = data["light_speed"]["tensor"][k]
        y = np.array(data["profiles"]["tensor"][k]["distances"]) / ref["threshold"]
        ax.plot(x, y, color=color, lw=2 if k == "1" else 1.4, label=f"{3*int(k)} bands")
        ax.scatter(1, y[200], color=color, s=42, edgecolors="white", zorder=4)
    for lo, hi in arrival(data)["tensor"]["shared"]:
        ax.plot([lo, hi], [-0.07, -0.07], color="#147652", lw=5, solid_capstyle="butt")
    ax.set_xlim(0, 2)
    ax.set_ylim(-0.12, None)
    ax.xaxis.set_major_locator(MultipleLocator(0.25))
    ax.set_xlabel(
        "Interferometer arrival delay relative to light   (c / v)", labelpad=9
    )
    ax.set_ylabel("Squared discrepancy / 95% threshold", labelpad=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#818d98")
    ax.tick_params(length=3, color="#929aa0")
    ax.legend(
        loc="lower left", bbox_to_anchor=(0, 1), ncol=3, frameon=False, borderaxespad=0
    )
    fig.text(
        0.10,
        0.915,
        "GW170817 fits several delays, including the light travel time",
        fontsize=16,
        weight="bold",
        color="#152934",
    )
    fig.text(
        0.10,
        0.852,
        "One sky position and two tensor components predict the Hanford signal from Livingston and Virgo.",
        fontsize=10.4,
    )
    fig.text(
        0.10,
        0.055,
        "Green bars mark delays that pass all three frequency splits. The splits reuse data. Zero means instantaneous arrival.",
        fontsize=9.4,
        color="#294637",
    )
    fig.savefig(BUILD / "timing.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    plot(result("arrival"))
