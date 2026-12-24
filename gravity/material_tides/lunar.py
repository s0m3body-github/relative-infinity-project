"""Lunar altimetric displacement and two reductions of GRAIL's monthly time-variable gravity."""

from fractions import Fraction as F
from functools import lru_cache
import json
from math import hypot, sqrt
from statistics import fmean

from .drops import rows
from .extract_tables import DATA
from .solid import love, reference_love, rigidity_from_k2

PARK = "https://www.nature.com/articles/s41586-025-08949-5/tables/1"
THOR = "https://doi.org/10.1007/s00190-020-01455-8"


def transfer(baseline, template, observed, se):
    gain = (observed[0] - baseline[0]) / template[0]
    ratios = [v / template[0] for v in template[1:]]
    predictions = [b + gain * t for b, t in zip(baseline[1:], template[1:])]
    diffs = [p - y for p, y in zip(predictions, observed[1:])]
    widths = [hypot(err, a * se[0]) for a, err in zip(ratios, se[1:])]
    # The reference order was measured once. Its error is shared by all three forecasts.
    diagonal = sum((d / e) ** 2 for d, e in zip(diffs, se[1:]))
    cross = sum(d * a / e**2 for d, a, e in zip(diffs, ratios, se[1:]))
    inv = 1 / se[0] ** 2 + sum((a / e) ** 2 for a, e in zip(ratios, se[1:]))

    # Vary a common correlation among the four published order estimates.
    def inner(x, y):
        return sum(a * b / e**2 for a, b, e in zip(x, y, se[1:]))

    def independent_inverse(x, y):
        return inner(x, y) - inner(x, ratios) * inner(ratios, y) / inv

    direction = [se[0] * a - e for a, e in zip(ratios, se[1:])]
    correlated = {}
    for rho in (-0.25, 0, 0.25, 0.5, 0.75, 0.9):
        # C(rho)=(1-rho) C(0)+rho*(s0*a-s)*(s0*a-s)^T.
        chi = (
            independent_inverse(diffs, diffs)
            - rho
            * independent_inverse(diffs, direction) ** 2
            / (1 - rho + rho * independent_inverse(direction, direction))
        ) / (1 - rho)
        correlated[str(rho)] = chi
    return dict(
        gain=gain,
        correlation_sensitivity=correlated,
        predictions=predictions,
        errors=widths,
        chi2=diagonal - cross**2 / inv,
        rms=sqrt(fmean(d * d for d in diffs)),
        worst_pull=max(abs(d) / e for d, e in zip(diffs, widths)),
    )


def identifiability(template, observed, se):
    w = [1 / e**2 for e in se]
    sw = sum(w)
    t = sum(a * b for a, b in zip(w, template)) / sw
    y = sum(a * b for a, b in zip(w, observed)) / sw
    var = sum(a * (b - t) ** 2 for a, b in zip(w, template))
    slope = sum(a * (b - t) * (c - y) for a, b, c in zip(w, template, observed)) / var
    return dict(
        common=y,
        common_chi2=sum(a * (b - y) ** 2 for a, b in zip(w, observed)),
        cosine=t / sqrt(sum(a * b * b for a, b in zip(w, template)) / sw),
        slope=slope,
        slope_se=1 / sqrt(var),
        intercept=y - slope * t,
        intercept_se=sqrt(1 / sw + t * t / var),
    )


@lru_cache
def experiment():
    values = {
        (r["case"], r["parameter"]): (F(r["value"]), F(r["error_15x"]))
        for r in rows("grail_love.csv")
    }
    cal, cal_se = values["1", "k20"]
    third, third_se = values["1", "k3"]
    controls = {
        r["observable"]: (float(r["value"]), float(r["uncertainty"]))
        for r in rows("lunar_controls.csv")
    }
    rigidity = rigidity_from_k2(cal)
    h2 = float(love(2, rigidity)[0])
    k3 = float(love(3, rigidity)[1])
    d3 = (
        abs(
            float(
                love(3, rigidity_from_k2(cal + cal_se))[1]
                - love(3, rigidity_from_k2(cal - cal_se))[1]
            )
        )
        / 2
    )
    measured, errors = zip(*(map(float, values["2", f"k3{m}"]) for m in range(4)))
    bars = rows("grail_figure1.csv")[3:]
    baseline = [float(r["spherical"]) for r in bars]
    published = [float(r["one_percent"]) - b for r, b in zip(bars, baseline)]
    geom = json.loads((DATA / "geometry.json").read_text())
    ranged = json.loads((DATA / "range_geometry.json").read_text())
    templates = {key: fit["k3"] for key, fit in geom["fits"].items()}
    templates.update({key: v["k3"] for key, v in ranged["fits"].items()})
    primary = "range_2d_empirical"
    # Modelled angular contrast and the published positive 1% forward perturbation each get just k30.
    prescriptions = {
        name: transfer(baseline, shape, measured, errors)
        for name, shape in templates.items()
        if abs(shape[0]) > 1e-8
    }
    prescriptions["published_layered"] = transfer(baseline, published, measured, errors)
    prescriptions["one_common"] = transfer(baseline, [1] * 4, measured, errors)
    prescriptions["homogeneous_baseline"] = transfer(
        [k3] * 4, templates[primary], measured, errors
    )
    best = prescriptions[primary]
    second, second_se = zip(*(map(float, values["2", f"k2{m}"]) for m in range(3)))
    second_template = ranged["fits"][primary]["k2"]
    offsets = [best["gain"] * (z - second_template[0]) for z in second_template[1:]]
    reciprocal = dict(
        predictions=[second[0] + z for z in offsets],
        observations=second[1:],
        marginal_errors=second_se,
        baseline_fig1=float(rows("grail_figure1.csv")[0]["spherical"]),
        calibration_k20=second[0],
    )
    from .shear_work import kernel, radial_moment, shear_gain

    oriented = prescriptions["homogeneous_baseline"]["gain"]
    profile_gain = float(shear_gain(2, 3, rigidity, 1))
    max_gain = abs(float(shear_gain(2, 3, rigidity, 0)))
    template = templates[primary]
    shear_work = dict(
        kernel={str(j): str(c) for j, c in kernel(2, 3).items()},
        total_work=str(radial_moment(kernel(2, 3))),
        gain_per_linear_contrast=profile_gain,
        required_linear_contrast=oriented / profile_gain,
        linear_contrast_width=errors[0] / abs(template[0] * profile_gain),
        minimum_peak_contrast=abs(oriented) / max_gain,
        minimum_peak_width=errors[0] / abs(template[0] * max_gain),
        forecasts_one_percent_softening=[
            k3 - 0.01 * profile_gain * t for t in template
        ],
        linear_coefficient_inner_half=oriented
        / float(shear_gain(2, 3, rigidity, 1, outer=F(1, 2))),
        linear_coefficient_outer_tenth=oriented
        / float(shear_gain(2, 3, rigidity, 1, inner=F(9, 10))),
    )
    clock = []
    for r in rows("clock_days.csv"):
        n, m = float(r["native_fraction"]), float(r["mixed_fraction"])
        scalar = measured[0] * n
        finite = baseline[0] * n + best["gain"] * m
        clock.append((float(r["jd_tdb_start"]), finite, scalar, finite - scalar))
    return dict(
        k2=float(cal),
        k2_se=float(cal_se),
        rigidity=float(rigidity),
        height_prediction=h2,
        height_reference=float(reference_love(2, rigidity)[0]),
        height_cal_se=float(5 * cal_se / 3),
        height_obs=controls["h2 Thor LOLA"][0],
        height_se=controls["h2 Thor LOLA"][1],
        controls=controls,
        third_prediction=k3,
        third_reference=float(reference_love(3, rigidity)[1]),
        third_obs=float(third),
        third_se=float(third_se),
        third_cal_se=d3,
        third_pull=(k3 - float(third)) / hypot(d3, float(third_se)),
        baseline=baseline,
        degrees=list(measured),
        se=list(errors),
        orders=["k31", "k32", "k33"],
        primary=primary,
        scenarios=prescriptions,
        shear_work=shear_work,
        reciprocal_degree_two=reciprocal,
        degeneracy=identifiability(templates[primary], measured, errors),
        clock_rms_fraction=sqrt(fmean(v[3] ** 2 for v in clock)),
        clock_max=max(clock, key=lambda v: abs(v[3])),
        rate_remaining_nm_s=abs(best["gain"])
        * ranged["fits"][primary]["unresolved_rate_m_s"]
        * 1e9,
        common_rate_remaining_nm_s=abs(best["gain"])
        * ranged["fits"][primary]["common_rate_m_s"]
        * 1e9,
    )


def spherical_record(key):
    from simulator.evidence import Reading, Score, paired_report

    r = experiment()
    height = key == "height"
    name = "height" if height else "third"
    y, e, ce = [r[name + k] for k in ("_obs", "_se", "_cal_se")]

    def score(p):
        pull = (p - y) / hypot(e, ce)
        return Score(
            [p],
            abs(pull) <= 1.96,
            dict(
                pull=pull,
                k2_calibration=r["k2"],
                calibration_se=ce,
                pull_maximal_variance=(p - y) / (e + ce),
            ),
        )

    return paired_report(
        "lunar-tide-" + ("height" if height else "degree-three"),
        THOR if height else PARK,
        "Within 1.96 combined quoted errors at a single homogeneous rigidity calibrated only on GRAIL k2.",
        "Classical homogeneous incompressible elastic tide",
        "dimensionless Love number",
        [Reading("LOLA h2" if height else "GL1800F pooled k3", y, e)],
        score(r[name + "_prediction"]),
        score(r[name + "_reference"]),
        family="Elastic tides",
    )


def angular_record():
    from simulator.evidence import Reading, Score, paired_report

    r = experiment()
    sc = r["scenarios"]

    def score(v):
        return Score(
            v["predictions"],
            v["chi2"] <= 7.815,
            dict(
                predictive_chi2=v["chi2"],
                rms=v["rms"],
                common_chi2=sc["one_common"]["chi2"],
                worst_pull=v["worst_pull"],
                calibration_k30=r["degrees"][0],
            ),
        )

    return paired_report(
        "lunar-tide-angular-orders",
        PARK,
        "Forecast the three other k3 orders after k30 calibration. Descriptive chi-square <= 7.815 with shared calibration and the published 15x formal errors.",
        "Park et al. layered elastic Fig. 1a perturbation with the same k30 calibration",
        "dimensionless Love number",
        [
            Reading(k, y, e)
            for k, y, e in zip(r["orders"], r["degrees"][1:], r["se"][1:])
        ],
        score(sc[r["primary"]]),
        score(sc["published_layered"]),
        family="Elastic tides",
    )
