"""Measure solar slopes with separate apparatus offsets and carry the clock reference to the threshold."""

import itertools
from datetime import date
from fractions import Fraction
from functools import lru_cache
from math import hypot, sqrt
from statistics import mean

from clocks.solar_potential.hajduch_yb_solar import MASS_AU
from quantum.electron_current.field_analysis import solve

from .inputs import GROUPS, campaign_dates, rows
from .response import cone_certificate, scalar_slopes, spectrum

NU12 = 2_466_061_413_187_000
HYPERFINE_1S_HZ = Fraction("1420405751.7667")
IONIZATION_F0_HZ = Fraction("3288087922407200")
NU26 = {"G1": 730_690_111_486_300, "G7": 730_690_516_650_910}
ASHBY = (2.24e-7, 2.48e-7)
PAIRS = (("G1B", "G1A"), ("G1C", "G1A"), ("G7B", "G7A"))


def estimate(values, errors):
    weights = [1 / s**2 for s in errors]
    return sum(v * w for v, w in zip(values, weights, strict=True)) / sum(
        weights
    ), 1 / sqrt(sum(weights))


def fit(design, observed, covariance):
    """Generalized least squares for a small design with known absolute uncertainties."""
    rhs = [[y, *row] for row, y in zip(design, observed, strict=True)]
    inv_rhs = solve(covariance, rhs)
    p = len(design[0])
    product = [
        [
            sum(row[i] * v[j] for row, v in zip(design, inv_rhs, strict=True))
            for j in range(p + 1)
        ]
        for i in range(p)
    ]
    solution = solve(
        [r[1:] for r in product],
        [[r[0], *(int(i == j) for j in range(p))] for i, r in enumerate(product)],
    )
    return [{"value": r[0], "se": sqrt(r[i + 1])} for i, r in enumerate(solution)]


def diagonal(errors):
    return [
        [s**2 if i == j else 0 for j in range(len(errors))]
        for i, s in enumerate(errors)
    ]


def potential_by_day():
    return {
        date.fromisoformat(r["utc_date"]): float(MASS_AU)
        * (1 - 1 / float(r["range_au"]))
        for r in rows("earth_sun.csv")
    }


def optical(potential):
    epochs = []
    for r in rows("campaigns.csv"):
        days = campaign_dates(r)
        u = [potential[d] for d in days]
        epochs.append(
            {
                "epoch": r["epoch"],
                "hz": float(r["centroid_minus_origin_hz"]),
                "se": float(r["total_se_hz"]),
                "u": mean(u),
                "u_min": min(u),
                "u_max": max(u),
                "mean_day": mean(d.toordinal() for d in days),
            }
        )
    early, late = [y["hz"] - x["hz"] for x, y in (epochs[:2], epochs[2:])]
    # Fischer et al. report the difference uncertainty as 57 Hz.
    e, l = epochs[2:]
    errors = [57.0, hypot(e["se"], l["se"])]

    def differences(items):
        return [items[j + 1] - items[j] for j in (0, 2)]

    x = [NU12 * d for d in differences([e["u"] for e in epochs])]
    dt = [d / 365.25 for d in differences([e["mean_day"] for e in epochs])]
    deltas = [early, late]
    cov = diagonal(errors)

    def slope(x, cov):
        return fit([[v] for v in x], deltas, cov)[0]

    primary = slope(x, cov)
    drift = fit(list(zip(x, dt, strict=True)), deltas, cov)
    day_envelope = []
    for ends in itertools.product(*[(r["u_min"], r["u_max"]) for r in epochs]):
        day_envelope.append(slope([NU12 * d for d in differences(ends)], cov))
    shared_limit = sqrt((e["se"] ** 2 - 6.3**2) * (l["se"] ** 2 - 3.3**2))
    common = [
        slope(x, diagonal([errors[0], sqrt(errors[1] ** 2 - 2 * rho * shared_limit)]))
        for rho in (-1, 0, 1)
    ]
    return {
        "epochs": epochs,
        "early_hz": early,
        "late_hz": late,
        "errors_hz": errors,
        "hz_per_unit": x,
        "years": dt,
        "slope": primary["value"],
        "slope_se": primary["se"],
        "late_only": late / x[1],
        "late_only_se": errors[1] / abs(x[1]),
        "free_drift_slope": drift[0]["value"],
        "free_drift_se": drift[0]["se"],
        "drift_hz_yr": drift[1],
        "timing_slope_range": [
            min(r["value"] for r in day_envelope),
            max(r["value"] for r in day_envelope),
        ],
        "timing_se_range": [
            min(r["se"] for r in day_envelope),
            max(r["se"] for r in day_envelope),
        ],
        "systematic_correlation_extremes": common,
    }


def six_p(potential):
    cycles = rows("cycles.csv")
    published = {r["group"]: r for r in rows("figure4.csv")}
    groups = {}
    within = []
    for group in GROUPS:
        subset = [r for r in cycles if r["group"] == group]
        nu = NU26[group[:2]]
        err = [float(r["scaled_se_hz"]) for r in subset]
        y = [float(r["corrected_hz"]) for r in subset]
        days = [date.fromisoformat(r["date"]) for r in subset]
        xs = [nu * potential[d] for d in days]
        center, stat = estimate(y, err)
        xbar = estimate(xs, err)[0]
        excess = sum(((v - center) / s) ** 2 for v, s in zip(y, err, strict=True)) / (
            len(y) - 1
        )
        within.extend(
            [(x - xbar, v - center, s) for x, v, s in zip(xs, y, err, strict=True)]
        )
        p = published[group]
        groups[group] = {
            "raw_hz": center,
            "stat_se_hz": stat,
            "hz": float(p["published_hz"]),
            "se": float(p["total_se_hz"]),
            "unadjusted_hz": float(p["without_corrections_hz"]),
            "x": xbar,
            "mean_day": estimate([d.toordinal() for d in days], err)[0],
            "first": str(min(days)),
            "last": str(max(days)),
            "n": len(days),
            "scan_count": sum(int(r["scans"]) for r in subset),
            "n_dates": len(set(days)),
            "between_cycle_chi2_dof": excess,
        }

    def diff(key):
        return [groups[g][key] - groups[a][key] for g, a in PAIRS]

    x = diff("x")
    y = diff("hz")

    def covariance(rho):
        # The unknown non-counting component is allowed to be shared within a hardware setting.
        groups_cov = {}
        for g in GROUPS:
            for a in GROUPS:
                if g == a:
                    c = groups[g]["se"] ** 2
                elif g[:2] == a[:2]:
                    c = rho * sqrt(
                        (groups[g]["se"] ** 2 - groups[g]["stat_se_hz"] ** 2)
                        * (groups[a]["se"] ** 2 - groups[a]["stat_se_hz"] ** 2)
                    )
                else:
                    c = 0.0
                groups_cov[g, a] = c
        return [
            [
                groups_cov[g, h]
                - groups_cov[g, b]
                - groups_cov[a, h]
                + groups_cov[a, b]
                for h, b in PAIRS
            ]
            for g, a in PAIRS
        ]

    cov = covariance(0)
    design = [[t] for t in x]
    primary = fit(design, y, cov)[0]
    # The rank-two G1 contrast retains its common A anchor. G7 has a separate anchor.
    contrasts = [
        {
            "setting": f"{g} minus {a}",
            "hz": v,
            "se": sqrt(cov[i][i]),
            "pull": v / sqrt(cov[i][i]),
            "raw_hz": raw,
            "without_corrections_hz": uncorrected,
            "hz_per_unit": x[i],
        }
        for i, ((g, a), v, raw, uncorrected) in enumerate(
            zip(PAIRS, y, diff("raw_hz"), diff("unadjusted_hz"), strict=True)
        )
    ]
    inv_y = solve(cov, [[v] for v in y])
    chi2 = sum(v * r[0] for v, r in zip(y, inv_y, strict=True))
    within_den = sum((x / s) ** 2 for x, _, s in within)
    within_value = sum(x * y / s**2 for x, y, s in within) / within_den
    within_scatter = sum(((y - within_value * x) / s) ** 2 for x, y, s in within) / (
        len(within) - len(groups) - 1
    )
    # Forecast the G1 C center from the spring A and late-spring B measurements of that setting only.
    ratio = x[1] / x[0]
    cs = groups["G1C"]["se"]
    prediction = (1 - ratio) * groups["G1A"]["hz"] + ratio * groups["G1B"]["hz"]
    forecast_se = hypot(
        cs, (1 - ratio) * groups["G1A"]["se"], ratio * groups["G1B"]["se"]
    )
    # Profile a separate common offset in run B and a possible linear drift over the three runs.
    extra = lambda t: fit(list(zip(x, t, strict=True)), y, cov)
    prep = {(r["group"], r["cycle"]): r for r in rows("preparation.csv")}
    design_cycle = []
    centers = []
    for cycle in cycles:
        g = cycle["group"]
        day = date.fromisoformat(cycle["date"])
        control = prep[g, cycle["cycle"]]
        design_cycle.append(
            [
                1.0 if g[:2] == "G1" else 0.0,
                1.0 if g[:2] == "G7" else 0.0,
                NU26[g[:2]] * potential[day],
                float(control["power_w"]) - 1,
                float(control["detuning_hz"]) / 1000 - 1,
            ]
        )
        centers.append(
            float(cycle["corrected_hz"]) - groups[g]["raw_hz"] + groups[g]["hz"]
        )
    # The published remaining correction is shared by every cycle in each group.
    cycle_cov = diagonal([float(c["scaled_se_hz"]) for c in cycles])
    for i, c in enumerate(cycles):
        g = c["group"]
        for j, d in enumerate(cycles):
            if d["group"] == g:
                cycle_cov[i][j] += groups[g]["se"] ** 2 - groups[g]["stat_se_hz"] ** 2
    adjusted = fit(design_cycle, centers, cycle_cov)
    prep_fit = {
        "slope": adjusted[2],
        "power_hz_per_w": adjusted[3],
        "detuning_hz_per_khz": adjusted[4],
    }
    return {
        "groups": groups,
        "contrasts": contrasts,
        "preparation_fit": prep_fit,
        "cycle_count": len(cycles),
        "scan_count": sum(r["scan_count"] for r in groups.values()),
        "covariance": cov,
        "joint_chi2": chi2,
        "slope": primary["value"],
        "slope_se": primary["se"],
        "slope_raw": fit(design, diff("raw_hz"), cov)[0],
        "slope_uncorrected": fit(design, diff("unadjusted_hz"), cov)[0],
        "max_difference_hz": max(abs(r["hz"] - r["raw_hz"]) for r in contrasts),
        "shared_systematics": fit(design, y, covariance(1))[0],
        "drift": extra([d / 365.25 for d in diff("mean_day")]),
        "free_run_b": extra([1, 0, 1]),
        "within_setting": {
            "value": within_value,
            "se": 1 / sqrt(within_den),
            "chi2_dof": within_scatter,
            "scaled_se": sqrt(max(1, within_scatter) / within_den),
        },
        "c_forecast": {
            "prediction_hz": prediction,
            "observation_hz": groups["G1C"]["hz"],
            "predicted_minus_observed_hz": prediction - groups["G1C"]["hz"],
            "se_hz": forecast_se,
        },
    }


def transfer(first, second, w):
    return {
        "value": (1 - w) * first["value"] + w * second["value"],
        "se": hypot((1 - w) * first["se"], w * second["se"]),
    }


def independent_combination(coefficients, values):
    return {
        "value": sum(k * v for k, (v, s) in zip(coefficients, values, strict=True)),
        "se": hypot(*(k * s for k, (v, s) in zip(coefficients, values, strict=True))),
    }


@lru_cache(maxsize=1)
def analysis():
    potential = potential_by_day()
    o = optical(potential)
    p = six_p(potential)
    masers = rows("masers.csv")
    maser_check = estimate(
        [float(r["beta_h_minus_cs_1e7"]) * 1e-7 for r in masers],
        [float(r["se_1e7"]) * 1e-7 for r in masers],
    )
    sat = rows("galileo.csv")[-1]
    galileo = (float(sat["beta_1e5"]) * 1e-5, float(sat["total_se"]) * 1e-5)
    optical_fit = {"value": o["slope"], "se": o["slope_se"]}
    second = {"value": p["slope"], "se": p["slope_se"]}
    w = float(spectrum(4)["weight"])
    primary = transfer(optical_fit, second, w)
    weights = cone_certificate()
    edge = [
        transfer(optical_fit, second, float(weights[k]))
        for k in ("lower_weight", "upper_weight")
    ]
    # The two envelope endpoints suffice: the upper Gaussian limit is convex in w and the lower concave.
    envelope = [
        min(r["value"] - 1.96 * r["se"] for r in edge),
        max(r["value"] + 1.96 * r["se"] for r in edge),
    ]
    joint = {
        "weight": w,
        "threshold": primary["value"],
        "threshold_se": primary["se"],
        "class_95": envelope,
        "with_free_run_b": transfer(optical_fit, p["free_run_b"][0], w),
        "within_setting": transfer(optical_fit, p["within_setting"], w),
    }
    # Inputs in order: H 1S–2S/Cs (solar), H-maser/Cs (solar), H-maser redshift (terrestrial).
    v = [(o["slope"], o["slope_se"]), ASHBY, galileo]
    cesium = independent_combination([0, -1, 1], v)
    cross_source = {
        "cs": cesium,
        "threshold": {
            "value": primary["value"] + cesium["value"],
            "se": hypot(primary["se"], cesium["se"]),
        },
    }
    unit = {k: float(a) for k, a in scalar_slopes(strength=1).items()}
    determinant = unit["maser"] - 2 * unit["optical_12"]
    c = [-2 / determinant, 2 / determinant, -1 / determinant]

    def propagated(offset, coefficient):
        return independent_combination(
            [a + coefficient * b for a, b in zip(offset, c, strict=True)], v
        )

    restricted = {
        "strength": independent_combination(c, v),
        "threshold": propagated([1, -1, 1], unit["ionization"] - unit["optical_12"]),
        "kappa": propagated([0.5, -0.5, 0.5], -0.5 * unit["optical_12"]),
        "forecast_six_p": propagated(
            [1, 0, 0], unit["optical_26"] - unit["optical_12"]
        ),
    }
    return {
        "optical": o,
        "six_p": p,
        "joint": joint,
        "maser_summary_check": maser_check,
        "galileo": galileo,
        "cross_source": cross_source,
        "restricted": restricted,
    }


def report(case):
    from simulator.evidence import Reading, Score, paired_report

    r = analysis()
    # The shared lapse multiplies the whole Hamiltonian. Ratio and excess-redshift readings
    # subtract that common response. Hold the electric strength and magnetic moment fixed.
    h = scalar_slopes()
    if case == "hydrogen-optical-season":
        o = r["optical"]
        obs = [
            Reading(n, y, e)
            for n, y, e in zip(
                ("2003 minus 1999", "Nov minus May/June 2010"),
                (o["early_hz"], o["late_hz"]),
                o["errors_hz"],
                strict=True,
            )
        ]
        wire = o["hz_per_unit"]
        beta = h["optical_12"]
        source = "https://doi.org/10.1103/PhysRevLett.110.230801"
        unit = "Hz"
    elif case == "hydrogen-6p-seasonal-lines":
        p = r["six_p"]
        obs = [Reading(a["setting"], a["hz"], a["se"]) for a in p["contrasts"]]
        wire = [a["hz_per_unit"] for a in p["contrasts"]]
        beta = h["optical_26"]
        source = "https://doi.org/10.1038/s41586-026-10124-3"
        unit = "Hz"
    elif case == "hydrogen-maser-caesium-season":
        obs = [Reading("Four masers against Cs fountains", *ASHBY)]
        wire = [1]
        beta = h["maser"]
        source = "https://doi.org/10.1038/s41567-018-0156-2"
        unit = "fractional ratio change per unit potential/c²"
    elif case == "galileo-hydrogen-redshift":
        obs = [Reading("GSAT0201 and GSAT0202 joint solution", *r["galileo"])]
        wire = [1]
        beta = h["maser"]
        source = "https://doi.org/10.1103/PhysRevLett.121.231101"
        unit = "fractional excess over gravitational redshift"
    else:
        raise ValueError(f"Unknown hydrogen case {case!r}")

    def score(b):
        predictions = [float(b) * t for t in wire]
        pulls = [
            (v - a.value) / a.standard_error
            for a, v in zip(obs, predictions, strict=True)
        ]
        metrics = {f"pull_{i}": v for i, v in enumerate(pulls, 1)}
        if case == "hydrogen-6p-seasonal-lines":
            residual = [[v - a.value] for a, v in zip(obs, predictions, strict=True)]
            solution = solve(p["covariance"], residual)
            metrics.update(
                chi2_3=sum(
                    x[0] * z[0] for x, z in zip(residual, solution, strict=True)
                ),
                joint_95_cutoff=7.815,
            )
        return Score(predictions, max(map(abs, pulls)) <= 1.96, metrics)

    return paired_report(
        case,
        source,
        "Every listed signed contrast within 1.96 reported or propagated standard errors.",
        "General relativity with local atomic physics",
        unit,
        obs,
        score(beta),
        score(0),
        family="General relativity",
    )
