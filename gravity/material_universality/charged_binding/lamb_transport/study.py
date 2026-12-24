"""Reproduce the York reversal spectroscopy, finite material response and Paris control."""

import argparse
import csv
import json
from fractions import Fraction as F
from pathlib import Path

from ..hydrogen_continuum.records import ION_HZ
from ..rydberg_transport.response import blind_tests
from .controls import calibrations
from .finite import ground_curvature, ground_remainder, line_remainder_khz
from .optical import comparison, report as optical_report
from .records import analysis, local_transport, report, solar_potential
from .response import blind_extension
from .spectra import audit, installations, reversals
from .spin import spin_gains


def finite_checks():
    six, seven = blind_tests()[1], blind_extension()
    max_u = F("1.7e-10")
    strength = F("0.001") * max_u / abs(six["threshold"])
    return {
        "reference_range_au": 1,
        "target_beta": 0.001,
        "max_abs_u": float(max_u),
        "max_abs_strength": float(strength),
        "ground_second_order_magnitude": list(map(float, ground_curvature())),
        "max_two_epoch_orbital_error_khz": float(2 * line_remainder_khz(strength, six)),
        "max_two_epoch_ionization_error_hz": float(
            4 * ION_HZ * ground_remainder(strength)
        ),
        "six_threshold_derivative": float(six["threshold"]),
        "seven_threshold_derivative": float(seven["threshold"]),
        "seven_inverse_ranges": list(map(str, seven["inverse_ranges"])),
        "seven_weights": list(map(str, seven["weights"])),
    }


def figure(path, results):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MultipleLocator

    data = results["york"]
    fig, (a, b) = plt.subplots(2, 1, figsize=(8.5, 6.7), layout="constrained")
    labels = ["June − March\n8 V/cm", "May − March\n18 V/cm", "July − March\n18 V/cm"]
    c = data["contrasts"]
    values = [r["observed_khz"] for r in c]
    a.axhline(0, color="#80878a", lw=0.8)
    a.errorbar(
        range(3),
        values,
        yerr=[r["repeat_scatter_se_khz"] for r in c],
        fmt="none",
        ecolor="#a4bdc4",
        elinewidth=5,
        label="Repeat-scatter error",
    )
    a.errorbar(
        range(3),
        values,
        yerr=[r["se_khz"] for r in c],
        fmt="o",
        capsize=4,
        color="#164b61",
        label="Measurement and phase-fit error",
    )
    a.scatter(
        [0, 1, 2],
        [r["target_khz"] for r in c],
        marker="D",
        s=32,
        color="#ad522c",
        label="Six-term interaction, β = +0.001",
    )
    a.set(
        xticks=range(3),
        xticklabels=labels,
        xlim=(-0.5, 2.5),
        ylim=(-20, 109),
        ylabel="Frequency change (kHz)",
        title="York hydrogen resonance after a return to the 4 cm spacing",
    )
    a.legend(loc="upper left", ncols=2, fontsize=8, frameon=False)
    keys = ["repeat_scatter", "repeat_scatter_time_drift", "visit_repeat_scatter"]
    names = [
        "Stable setting offsets",
        "Also fit a linear frequency drift",
        "New offsets after each installation",
        "Cancel a shared return offset",
    ]
    fits = [data["fits"][k] for k in keys]
    double = data["double_difference"]
    fits.append({"slope": double["slope"], "se": double["repeat_se"]})
    for i, f in enumerate(fits):
        b.errorbar(
            f["slope"] * 1000,
            i,
            xerr=f["se"] * 1000,
            fmt="o",
            capsize=4,
            color="#164b61",
        )
    b.axvline(0, color="#80878a", lw=0.8)
    b.axvline(1, color="#ad522c", ls="--", lw=1.2)
    b.set(
        yticks=range(4),
        yticklabels=names,
        xlim=(-0.68, 1.35),
        ylim=(3.55, -0.55),
        xlabel="Threshold response coefficient β  (units of 0.001)",
        title="What can be inferred when apparatus offsets are allowed to change",
    )
    b.xaxis.set_major_locator(MultipleLocator(0.25))
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=165)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    results = {
        "archive_check": audit(),
        "installations": installations(),
        "york": analysis(),
        "local_transport": local_transport(),
        "independent_controls": calibrations(),
        "finite_check": finite_checks(),
        "spin": spin_gains(),
        "paris": comparison(),
        "measured_cases": [report(), optical_report()],
    }
    with (args.out / "reversals.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "spacing_cm",
                "speed_mm_per_ns",
                "rf_field_v_per_cm",
                "first_start",
                "second_start",
                "carrier_count",
                "offset_from_909mhz_khz",
                "se_khz",
                "slope_mrad_per_khz",
                "reduced_chi2",
                "solar_u_relative_to_1au",
            ]
        )
        for p in reversals():
            writer.writerow(
                [
                    *p.setup,
                    p.first.isoformat(),
                    p.second.isoformat(),
                    p.grid_size,
                    *p.fit,
                    solar_potential(p.epoch),
                ]
            )
    (args.out / "results.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    if args.plot:
        figure(args.out / "york-hydrogen.png", results)


if __name__ == "__main__":
    main()
