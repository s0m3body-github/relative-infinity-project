"""Forecast the visible late-April GRAIL arc solutions from the early-April lunar responses."""

from functools import lru_cache
import json
from math import hypot, sqrt
from .drops import rows
from .extract_tables import DATA

SOURCE = "https://www.nature.com/articles/s41586-025-08949-5/figures/13"


def fit(template, baseline, values, errors, train, test):
    precision = sum((template[i] / errors[i]) ** 2 for i in train)
    gain = (
        sum(template[i] * (values[i] - baseline) / errors[i] ** 2 for i in train)
        / precision
    )
    gain_se = 1 / sqrt(precision)
    prediction = [baseline + gain * template[i] for i in test]
    diff = [p - values[i] for p, i in zip(prediction, test)]
    cross = sum(d * template[i] / errors[i] ** 2 for d, i in zip(diff, test))
    diagonal = sum((d / errors[i]) ** 2 for d, i in zip(diff, test))
    shared = precision + sum((template[i] / errors[i]) ** 2 for i in test)
    widths = [hypot(errors[i], gain_se * template[i]) for i in test]
    return dict(
        gain=gain,
        gain_se=gain_se,
        predictions=prediction,
        predictive_widths=widths,
        chi2=diagonal - cross**2 / shared,
        worst_pull=max(abs(d) / e for d, e in zip(diff, widths)),
        signed_differences=diff,
    )


@lru_cache
def experiment():
    marks = rows("grail_april.csv")
    ranged = json.loads((DATA / "range_geometry.json").read_text())
    if ranged["april_dates"] != [r["date"] for r in marks]:
        raise ValueError("Per-arc epochs do not match")
    baseline = float(rows("grail_figure1.csv")[3]["spherical"])
    day = [int(r["date"][-2:]) for r in marks]
    train = [i for i, d in enumerate(day) if d <= 15]
    test = [i for i, d in enumerate(day) if d > 15]
    values = [float(r["k3"]) for r in marks]
    bars = [float(r["bar_half_width"]) for r in marks]
    widths = [hypot(e, float(r["two_pixel_readout"])) for e, r in zip(bars, marks)]
    scenarios = {
        key: fit(t, baseline, values, widths, train, test)
        for key, t in ranged["april_transfer"].items()
    }
    unit = [1] * len(day)
    scenarios["constant"] = fit(unit, 0, values, widths, train, test)
    for key, template, b in [
        ("centered", ranged["april_transfer"]["centered_2d"], baseline),
        ("constant", unit, 0),
    ]:
        scenarios[key + "_without_covered"] = fit(
            template, b, values, widths, [i for i in train if day[i] != 12], test
        )
        scenarios[key + "_plot_width_only"] = fit(
            template, b, values, bars, train, test
        )
    return dict(
        rows=marks,
        calibration_days=[day[i] for i in train],
        reserved_days=[day[i] for i in test],
        scenarios=scenarios,
        baseline=baseline,
        template=ranged["april_transfer"]["centered_2d"],
    )


def report():
    from simulator.evidence import Reading, Score, paired_report

    r = experiment()
    indices = [
        i for i, m in enumerate(r["rows"]) if int(m["date"][-2:]) in r["reserved_days"]
    ]
    obs = [Reading(r["rows"][i]["date"], float(r["rows"][i]["k3"])) for i in indices]

    def score(key):
        entry = r["scenarios"][key]
        return Score(
            entry["predictions"],
            entry["chi2"] <= 14.067,
            dict(
                predictive_chi2=entry["chi2"],
                maximum_standardized_residual=entry["worst_pull"],
                calibration_gain=entry["gain"],
                calibration_width=entry["gain_se"],
                early_arcs=len(r["calibration_days"]),
            ),
        )

    result = paired_report(
        "lunar-tide-april-arcs",
        SOURCE,
        "Learn one amplitude on six visible early-April arcs. Compare seven later arcs at descriptive quadratic threshold 14.067 using plotted widths and shared calibration.",
        "Spherical effective tide with one constant calibrated on the same six early arcs",
        "dimensionless Love number",
        obs,
        score("centered_2d"),
        score("constant"),
        family="Elastic tides",
    )
    for p, i in zip(result["comparison"]["points"], indices):
        row = r["rows"][i]
        p["plotted_half_width"] = float(row["bar_half_width"])
        p["two_pixel_readout"] = float(row["two_pixel_readout"])
    return result
