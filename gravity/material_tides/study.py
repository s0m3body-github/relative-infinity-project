"""Reproduce the shape, exterior tide and held-out lunar orbit comparisons."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
from . import arc_forecast, drops, lunar
from .surface import exterior_order
from simulator.evidence import evaluate

CASES = (
    "molten-drop-shape-modes",
    "lunar-tide-height",
    "lunar-tide-degree-three",
    "lunar-tide-angular-orders",
    "lunar-tide-april-arcs",
)


def serialize(v):
    if isinstance(v, Fraction):
        return str(v)
    raise TypeError(type(v).__name__)


def plot(out, liquid, moon, arc):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    fg = "#233247"
    teal = "#00766c"
    amber = "#af571a"
    violet = "#655195"
    with plt.rc_context(
        {
            "font.size": 10.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelcolor": fg,
            "text.color": fg,
            "axes.titleweight": "semibold",
            "figure.facecolor": "white",
        }
    ):
        fig, p = plt.subplot_mosaic(
            [["liquid", "moon"], ["date", "date"]],
            figsize=(11.6, 7.3),
            layout="constrained",
        )
        ax = p["liquid"]
        ax.axhline(1, color=fg, lw=1, ls="--")
        for l, shift, color, mark in [(3, -0.10, teal, "o"), (4, 0.10, amber, "s")]:
            vals = []
            lower = []
            upper = []
            for sample in liquid["samples"]:
                f = float(sample[f"f{l}"])
                s = float(sample[f"step{l}"])
                base = float(sample["f2"])
                step = float(sample["step2"])
                pred = sample[f"prediction{l}"]
                ratio = f / pred
                vals.append(ratio)
                lower.append(ratio - (f - s) * base / (base + step) / pred)
                upper.append((f + s) * base / (base - step) / pred - ratio)
            ax.errorbar(
                np.arange(1, 7) + shift,
                vals,
                yerr=[lower, upper],
                fmt=mark,
                color=color,
                capsize=3,
                ms=5,
                label=f"Degree {l}",
            )
        ax.set(
            xticks=range(1, 7),
            xticklabels=["Sn 1", "In 2", "Sn 3", "Sn 4", "Sn 5", "Sn 6"],
            ylabel="Measured / predicted frequency",
            title="Two modes predicted for each drop",
            xlabel="Specimen (bars include both scan increments)",
        )
        ax.legend(frameon=False, ncol=2, loc="upper right")
        ax = p["moon"]
        m = np.arange(4)
        ax.errorbar(
            m,
            moon["degrees"],
            yerr=moon["se"],
            fmt="o",
            color=fg,
            ms=6,
            capsize=4,
            label="GRAIL",
        )
        for key, label, color, marker, off in [
            (moon["primary"], "Near–far response", teal, "D", -0.09),
            ("published_layered", "Layered reference", amber, "s", 0.09),
            ("one_common", "One common value", violet, "_", 0),
        ]:
            v = moon["scenarios"][key]
            ax.plot(
                m[1:] + off,
                v["predictions"],
                marker=marker,
                color=color,
                ls="none",
                ms=9 if marker == "_" else 5,
                label=label,
            )
        ax.axhline(
            moon["third_prediction"],
            color="#68747e",
            ls=":",
            lw=1.3,
            label="Homogeneous, from degree 2",
        )
        ax.set(
            xticks=m,
            xticklabels=["0 (cal.)", "1", "2", "3"],
            ylabel="Potential Love number",
            xlabel="Order within degree 3",
            title="Three lunar tidal responses held in reserve",
            ylim=(0.0094, 0.0224),
        )
        ax.legend(
            frameon=False, ncol=2, fontsize=8.5, loc="upper left", columnspacing=1.2
        )
        ax = p["date"]
        days = np.array(arc["reserved_days"])
        for key, label, clr, marker, off in [
            ("centered_2d", "Near–far response", teal, "D", -0.18),
            ("constant", "One common value", violet, "o", 0.18),
        ]:
            v = arc["scenarios"][key]
            z = np.array(v["signed_differences"]) / v["predictive_widths"]
            ax.plot(days + off, z, marker=marker, ms=6, color=clr, lw=0, label=label)
        ax.axhspan(-1, 1, color="#e9f1f0", zorder=-2)
        ax.axhline(0, color=fg, lw=0.8)
        ax.set(
            xticks=days,
            xlabel="April 2012, day of published arc estimate",
            ylabel="Forecast residual /\ncombined width",
            title="Seven later lunar arcs predicted from six early-April arcs",
            ylim=(-1.8, 1.8),
            yticks=[-1.5, -1, 0, 1, 1.5],
        )
        ax.legend(frameon=False, ncol=2, loc="lower left")
        fig.savefig(out / "material_tides.png", dpi=180)
        plt.close(fig)


def run(out, make_plot=False):
    out.mkdir(parents=True, exist_ok=True)
    liquid = drops.experiment()
    moon = lunar.experiment()
    arc = arc_forecast.experiment()
    records = [evaluate("ideal", case)[0] for case in CASES]
    # Rational bounds at a stated tolerance in units of G times moved-mass variation / radius.
    tails = {
        str(r): exterior_order(r, Fraction(1, 1000))[0]
        for r in (Fraction(1, 2), Fraction(1738, 1788))
    }
    result = dict(
        liquid=liquid,
        lunar=moon,
        april=arc,
        orders_for_one_thousandth=tails,
        records=records,
    )
    (out / "comparison.json").write_text(
        json.dumps(result, default=serialize, indent=2, allow_nan=False) + "\n"
    )
    if make_plot:
        plot(out, liquid, moon, arc)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--plot", action="store_true")
    args = p.parse_args()
    run(args.out, args.plot)
