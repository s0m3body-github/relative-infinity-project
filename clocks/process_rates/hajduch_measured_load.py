"""Finite arithmetic for published Penning-trap controls and a clock boost constraint."""

import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from quantum.electron_current.field_analysis import decimal, dot, outward, solve, write

HERE = Path(__file__).resolve().parent


def read_table(name):
    with (HERE / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def line_fit(rows, covariates, response, error):
    """Fit an intercept and specified slopes with diagonal plotted-error weights."""
    columns = [[F(1)] * len(rows)] + [[F(r[c]) for r in rows] for c in covariates]
    y = [F(r[response]) for r in rows]
    w = [1 / F(r[error]) ** 2 for r in rows]
    weighted = [[a * b for a, b in zip(col, w)] for col in columns]
    normal = [[dot(lhs, rhs) for rhs in columns] for lhs in weighted]
    targets = [
        [dot(lhs, y)] + [F(i == j) for j in range(len(columns))] for i, lhs in enumerate(weighted)
    ]
    solved = solve(normal, targets)
    beta = [s[0] for s in solved]
    cov = [s[1:] for s in solved]
    res = [yi - dot(beta, x) for x, yi in zip(zip(*columns), y)]
    assert all(dot(res, col) == 0 for col in weighted)
    return beta, cov, sum(wi * ri**2 for wi, ri in zip(w, res))


def ratio_contrast(anomaly, cyclotron, z):
    """Bounds in ppb on 10^9 times the relative change in the anomaly/cyclotron ratio."""
    a, ua = map(F, anomaly)
    c, uc = map(F, cyclotron)
    n = 10**9
    assert n + c - z * uc > 0 and n + a - z * ua > 0
    return n * ((n + a - z * ua) / (n + c + z * uc) - 1), n * (
        (n + a + z * ua) / (n + c - z * uc) - 1
    )


def run(output=None):
    power = read_table("fan_power")
    peaks = read_table("fan_peaks")
    axial = read_table("fan_axial")
    fits = []

    def record(label, rows, x, y, s, unit):
        beta, cov, chi = line_fit(rows, x, y, s)
        for i, (name, b) in enumerate(zip(["intercept", *x], beta)):
            lo, hi = root_bounds(cov[i][i], 10**12)
            fits.append(
                [
                    label,
                    len(rows),
                    len(rows) - len(x) - 1,
                    name,
                    decimal(b, 8),
                    *outward(lo, hi, 8),
                    unit if i else unit.split("_per_")[0],
                    decimal(chi, 7),
                ]
            )
        return beta, cov, chi

    summaries = {r["figure"]: r for r in read_table("fan_published")}
    observed = []
    for drive, fig in [("cyclotron", "4.27"), ("anomaly", "4.30")]:
        observations = [r for r in power if r["drive"] == drive]
        result = record(
            fig,
            observations,
            ["relative_power"],
            "shift_ppb",
            "plotted_error_ppb",
            "ppb_per_nominal_power",
        )
        observed.append((fig, result))
    for x, fig in [("p_c", "4.28"), ("p_a", "4.31")]:
        observed.append(
            (
                fig,
                record(
                    fig, peaks, [x], "g2_offset_ppt", "plotted_error_ppt", "ppt_per_probability"
                ),
            )
        )
    for fig, (beta, cov, _) in observed:
        source = summaries[fig]
        scale = F(source["standard_error"])
        assert abs(beta[1] - F(source["slope"])) < scale / 30
        assert abs(root_bounds(cov[1][1], 10**12)[1] - scale) < scale / 30
    b_ax, c_ax, _ = record(
        "4.29", axial, ["relative_power"], "shift_ppb", "plotted_error_ppb", "ppb_per_nominal_power"
    )
    _, _, flat_chi = record("peak_constant", peaks, [], "g2_offset_ppt", "plotted_error_ppt", "ppt")
    b, cov, chi = record(
        "peaks_joint",
        peaks,
        ["p_c", "p_a"],
        "g2_offset_ppt",
        "plotted_error_ppt",
        "ppt_per_probability",
    )
    print(
        "Joint slopes (absolute g/2 in ppt per probability unit):",
        *(f"{float(b[i]):.4f} +/- {float(root_bounds(cov[i][i],10**12)[1]):.4f}" for i in [1, 2]),
    )
    print(f"Joint vs constant: chi² = {float(chi):.5f} vs {float(flat_chi):.5f}")
    print(
        f"Axial shift {float(b_ax[1]):.5f} +/- {float(root_bounds(c_ax[1][1],10**12)[1]):.5f} ppb per nominal anomaly power."
    )
    # Unknown covariance between the line controls: project simultaneous marginal intervals.
    z = F(9, 4)
    controls = {
        r["readout"]: (r["shift_ppb"], r["standard_error_ppb"])
        for r in read_table("hanneke_controls")
        if r["drive"] == "anomaly" and r["power_multiplier"] == "2"
    }
    central, _ = ratio_contrast(controls["anomaly"], controls["cyclotron"], F(0))
    d_lo, d_hi = ratio_contrast(controls["anomaly"], controls["cyclotron"], z)
    assert d_lo < 0 < d_hi
    a_fit, c_fit, _ = dict(observed)["4.30"]
    delta = b_ax[1] - a_fit[1]
    width = z * (root_bounds(c_ax[1][1], 10**12)[1] + root_bounds(c_fit[1][1], 10**12)[1])
    assert delta - width > 0
    derived = [
        [
            "hanneke_double_anomaly",
            decimal(central, 8),
            *outward(d_lo, d_hi, 8),
            "ppb_ratio_change",
        ],
        [
            "fan_axial_minus_cyclotron",
            decimal(delta, 8),
            *outward(delta - width, delta + width, 8),
            "ppb_per_nominal_power",
        ],
    ]
    combined = next(
        row for row in read_table("tobar_boost") if row["component"] == "combined_published"
    )
    coefficient = F(combined["p_kt_in_1e_minus8"])
    half_width = F("1.96") * F(combined["standard_error_in_1e_minus8"])
    derived.append(
        [
            "tobar_boost",
            decimal(coefficient, 1),
            *outward(coefficient - half_width, coefficient + half_width, 1),
            "coefficient_in_1e_minus8",
        ]
    )
    print(*derived, sep="\n")
    if output:
        output.mkdir(parents=True, exist_ok=True)
        write(output, "weighted_fits", "fit n dof term estimate u_lo u_hi units chi2", fits)
        write(output, "contrasts", "comparison estimate lower upper units", derived)
        write(
            output,
            "joint_covariance",
            "term intercept p_c p_a",
            [
                [key, *[decimal(v, 10) for v in row]]
                for key, row in zip(["intercept", "p_c", "p_a"], cov)
            ],
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write the three analysis tables.")
    run(parser.parse_args().output)
