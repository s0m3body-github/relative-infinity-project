"""Write the study tables from the nominal geometry and the separately published comparison."""

import csv
import sys
from dataclasses import replace
from fractions import Fraction as Q
from math import hypot
from pathlib import Path

from . import action, newtonian
from . import apparatus as a

MEASURED, STAT_ERROR = 0.547870, 0.000063


def published_transfer():
    # Prevedelli §4g and Table 1. Scale gravity terms, retain additive ellipse-fit bias.
    factor = a.G / 6.67384e-11
    source_phase = 0.548105 - 0.000050 - 0.000033
    pred = source_phase * factor + 0.000007
    sigma_g = source_phase * factor * a.G_SIGMA / a.G
    return pred, hypot(STAT_ERROR, 0.000051, sigma_g)


def truncation_bound(panels, time_panels):
    """Rational upper bounds (rad), quadrature truncation only at the nominal inputs."""
    if min(panels, time_panels) < 1:
        raise ValueError("Positive panel counts required")
    # Upper bounds on G*m_atom/hbar and pi for this apparatus.
    coupling = Q("6.68e-11") * Q("1.38e9")
    pi_hi = Q(22, 7)
    total_weight = 8 * Q("0.320")  # two arms, two clouds and two configurations
    mt = coupling * 2 * 600 / Q("0.047")
    ms = (
        coupling
        * 24
        * 18263
        * 4
        * Q("0.5")
        * Q("0.24")
        * Q("0.05")
        * Q("1.04")
        * Q("0.151")
        / Q("0.047")
    )
    time = total_weight * mt / 44100 * (Q("0.160") * 80 / time_panels) ** 8
    space = total_weight * pi_hi * ms / 44100 * (4 * pi_hi / panels) ** 8
    return time, space


def write(directory, name, headers, rows):
    with (directory / name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(headers)
        writer.writerows(rows)


def main(directory):
    directory.mkdir(parents=True, exist_ok=True)
    base = a.Setup()
    nominal = action.phase()
    refined = []
    for p, t in [(2, 2), (4, 4), (6, 6), (12, 12), (96, 96)]:
        parts = action.contributions(panels=p, time_panels=t)
        et, es = truncation_bound(p, t)
        refined.append([p, t, *parts, sum(parts), float(et), float(es)])
    write(
        directory,
        "quadrature.csv",
        [
            "disk_panels",
            "panels_per_pulse_interval",
            "cylinders_rad",
            "supports_rad",
            "other_rad",
            "total_rad",
            "time_trunc_bound_rad",
            "disk_trunc_bound_rad",
        ],
        refined,
    )
    write(
        directory,
        "force_check.csv",
        ["panels", "acceleration_phase_rad"],
        [(n, newtonian.phase(panels=n)) for n in (2, 3, 4, 6)],
    )
    cases = [
        ("Nominal", base),
        (
            "Published density moment, negative 8.8 g at each cylinder center",
            replace(base, center_mass_shift_kg=-0.0088),
        ),
        ("Both apex heights +1 mm", replace(base, apex_offset=0.001)),
        ("Cloud separation +1 mm", replace(base, cloud_separation=0.329)),
        ("Middle pulse 1 ms earlier relative to apex", replace(base, apex_delay=0.007)),
        (
            "Inner cylinder circle +0.1 mm; outer scaled equally",
            replace(base, cylinder_circle_scale=1 + 0.0001 / (2 * a.RADIUS)),
        ),
        (
            "Hardware centers 50 mm above platforms",
            replace(base, hardware_above_platform=0.05),
        ),
        (
            "Hardware centers 50 mm below platforms",
            replace(base, hardware_above_platform=-0.05),
        ),
        (
            "Remove middle 24 microseconds of action integration",
            replace(base, half_middle_gap=12e-6),
        ),
    ]
    write(
        directory,
        "sensitivity.csv",
        ["change", "phase_rad", "change_microrad"],
        [
            (name, phi, (phi - nominal) * 1e6)
            for name, setup in cases
            for phi in [action.phase(setup)]
        ],
    )
    pub, sigma = published_transfer()
    write(
        directory,
        "comparison.csv",
        [
            "calculation",
            "phase_rad",
            "measured_rad",
            "stat_sigma_rad",
            "residual_rad",
            "scope",
        ],
        [
            (name, phi, MEASURED, STAT_ERROR, phi - MEASURED, scope)
            for name, phi, scope in (
                ("Hajduch potential", nominal, "nominal geometry"),
                ("Newtonian force", newtonian.phase(), "same nominal geometry"),
                (
                    "Published apparatus transfer",
                    pub,
                    "collaboration simulation transferred to torsion-balance G",
                ),
            )
        ],
    )

    print(f"Nominal {nominal:.9f} rad; measured {MEASURED:.6f} ± {STAT_ERROR:.6f} rad.")
    print(
        f"Published apparatus transfer {pub:.9f} rad; residual {(pub - MEASURED) / sigma:.3f} combined uncertainties."
    )
    print(
        f"Refined nominal {refined[-1][5]:.10f} rad; truncation bound {sum(refined[-1][-2:]):.3g} rad."
    )


if __name__ == "__main__":
    main(
        Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("results")
    )
