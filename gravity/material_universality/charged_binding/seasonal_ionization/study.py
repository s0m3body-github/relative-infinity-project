"""Reproduce the two-site laboratory comparison and conditional seasonal sensitivities."""

import argparse
import json
from datetime import date
from pathlib import Path

from .records import (
    circular_analysis,
    circular_report,
    clock_transfer,
    field_analysis,
    field_report,
    rows,
    scan_analysis,
    series_analysis,
    series_report,
)
from .response import circular_gain, optical_gains, parabolic_state, two_level_limit


def sensitivity():
    result = {}
    for n in (20, 24):
        g = optical_gains(n)
        full = optical_gains(n, min_ell=0)
        coefficients = [
            sum(w * x for w, x in zip(parabolic_state(n, k, 1)[0], g, strict=True))
            for k in (-2, 0, 2)
        ]
        result[str(n)] = {
            "fixed_abs_m1": [float(min(g)), float(max(g))],
            "including_s": [float(min(full)), float(max(full))],
            "parabolic_minus_central_plus": list(map(float, coefficients)),
        }
    g20, g24 = optical_gains(20), optical_gains(24)
    result["two_level_range_abs_m1"] = [
        float(two_level_limit(max(g20), min(g24))),
        float(two_level_limit(min(g20), max(g24))),
    ]
    result["circular_fractional_gain"] = {
        str(n): float(circular_gain(n)) for n in (27, 29)
    }
    return result


def figure(out):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import FormatStrFormatter

    fig, (fields, mit, zurich) = plt.subplots(
        3, 1, figsize=(8.5, 8.6), layout="constrained"
    )
    peaks = rows("stark_peaks.csv")
    for k, color in [(2, "#226a82"), (0, "#556168"), (-2, "#ac5027")]:
        r = [r for r in peaks if int(r["k"]) == k]
        fields.plot(
            [float(p["nominal_v_cm"]) for p in r],
            [float(p["midpoint_mhz"]) for p in r],
            marker="o",
            color=color,
            label=f"k = {k:+d}" if k else "k = 0",
        )
    fields.set(
        xlabel="Nominal electric field (V/cm)",
        ylabel="Midpoint (MHz)",
        title="Zürich   •   Measured midpoints of the three Stark branches",
    )
    fields.legend(loc="upper left", ncols=3, fontsize=8)
    fields.set_xticks([0.4, 0.8, 1.2, 1.6])
    data = rows("mit_circular.csv")
    dates = sorted({r["local_date"] for r in data})
    days = {
        value: (date.fromisoformat(value) - date.fromisoformat(dates[0])).days
        for value in dates
    }
    for low, color in [(False, "#535d65"), (True, "#147f79")]:
        for positive, marker in [(False, "v"), (True, "^")]:
            r = [
                p
                for p in data
                if bool(int(p["low_density"])) == low
                and (float(p["bias_v"]) > 0) == positive
            ]
            offset = (0.38 if low else -0.38) + (0.16 if positive else -0.16)
            mit.errorbar(
                [days[p["local_date"]] + offset for p in r],
                [float(p["cRinf_minus_3289841960000_khz"]) for p in r],
                yerr=[float(p["se_khz"]) for p in r],
                fmt=marker,
                capsize=2,
                color=color,
                label=f"{'Low' if low else 'High'} density, {'+' if positive else '−'} bias",
            )
    mit.set_xticks(
        list(days.values()), [date.fromisoformat(d).strftime("%b %-d") for d in dates]
    )
    mit.set(
        xlabel="Acquisition date in 2000",
        ylabel="Reduced cR∞ offset (kHz)",
        title="MIT   •   Circular transitions relative to caesium",
    )
    mit.legend(ncols=2, fontsize=8, loc="upper left")
    data = rows("zurich_scans.csv")
    for n, f, color in [(20, 0, "#397caf"), (20, 1, "#b55b2b"), (24, 1, "#26845e")]:
        r = [p for p in data if (int(p["upper_n"]), int(p["initial_f"])) == (n, f)]
        zurich.scatter(
            [int(p["plot_index"]) for p in r],
            [float(p["offset_khz"]) for p in r],
            color=color,
            s=6,
            alpha=0.72,
            label=f"n={n}, F={f}",
        )
    zurich.axhline(0, linewidth=0.7, color="#555555")
    zurich.set(
        xlabel="Published scan index grouped by atomic preparation",
        ylabel="Threshold offset (kHz)",
        title="Zürich   •   525 individual 2S threshold estimates",
    )
    zurich.legend(ncols=3, fontsize=8, loc="upper right")
    for ax in (fields, mit, zurich):
        ax.spines[["right", "top"]].set_visible(False)
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.0f"))
    fig.savefig(out, dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--plot", action="store_true")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    results = {
        "zurich": scan_analysis(),
        "mit": circular_analysis(),
        "optical_spacing": series_analysis(),
        "stark_controls": field_analysis(),
        "threshold_sensitivity": sensitivity(),
        "optical_reference": clock_transfer(),
        "measured_cases": [series_report(), circular_report(), field_report()],
    }
    (args.out / "results.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    if args.plot:
        figure(args.out / "hydrogen-spectroscopy.png")


if __name__ == "__main__":
    main()
