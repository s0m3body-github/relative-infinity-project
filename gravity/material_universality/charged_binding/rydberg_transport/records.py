"""Dated 2S–8D line centers and the transfer of their solar response to binding work."""

import csv
from datetime import date
from fractions import Fraction as F
from functools import lru_cache
from math import hypot, sqrt
from pathlib import Path

from clocks.solar_potential.hajduch_yb_solar import MASS_AU
from quantum.electron_current.field_analysis import solve

from ..constants import ELECTRON_U, EV_PER_U, PROTON_U
from ..dynamics import dilation
from ..hydrogen_height.records import (
    HYPERFINE_1S_HZ,
    IONIZATION_F0_HZ,
    NU12,
    diagonal,
    estimate,
    fit,
    independent_combination,
)
from ..hydrogen_height.records import analysis as earlier
from .response import (
    UPPER_TRANSFER,
    blind_tests,
    envelopes,
    observations,
    one_sign_transfers,
)

DATA = Path(__file__).parent / "data"
CARRIER_KHZ = 770_649_561_570.9
BATCHES = ("A", "B", "C")
DC_KHZ = dict(zip(BATCHES, (-1.92, -5.45, -4.43), strict=True))
DC_SE_KHZ = dict(zip(BATCHES, (0.32, 0.54, 0.37), strict=True))


def rows(filename):
    with (DATA / filename).open() as stream:
        return list(csv.DictReader(stream))


def average(values, errors):
    value, se = estimate(values, errors)
    scatter = sum(((v - value) / s) ** 2 for v, s in zip(values, errors, strict=True))
    return {
        "value": value,
        "se": se,
        "reduced_chi2": scatter / (len(values) - 1),
        "n": len(values),
    }


def series_checks():
    data = rows("bullis.csv")
    results = []
    for n, scatter in zip((8, 9, 10), (1.06, 0.94, 1.04), strict=True):
        subset = [r for r in data if int(r["upper_n"]) == n]
        info = average(
            [float(r["offset_khz"]) for r in subset],
            [float(r["stat_khz"]) for r in subset],
        )
        results.append({"upper_n": n, **info, "published_chi2": scatter})
    return results


def repeated_lines():
    """Compare two direct centroids in each laboratory, all relative to 770649 GHz."""
    data = rows("absolute_lines.csv")

    def values(name):
        return [float(r[name]) for r in data]

    paris, modern = values("paris_se_khz"), values("colorado_se_khz")
    cov = diagonal([hypot(p, m) for p, m in zip(paris, modern, strict=True)])
    cov[0][1] = cov[1][0] = (
        0.4532 * paris[0] * paris[1]
    )  # CODATA 2022 Table XIII, A10/A12
    old, new = [
        [F(r[name]) for r in data]
        for name in ("paris_offset_khz", "colorado_offset_khz")
    ]
    diff = [float(b - a) for a, b in zip(old, new, strict=True)]
    joint = sum(
        y * z[0] for y, z in zip(diff, solve(cov, [[v] for v in diff]), strict=True)
    )
    variance = cov[0][0] + cov[1][1] - 2 * cov[0][1]
    extra = [
        sqrt(m * m - s * s)
        for m, s in zip(modern, values("colorado_stat_khz"), strict=True)
    ]
    return {
        "changes_khz": diff,
        "covariance": cov,
        "joint_chi2": joint,
        "paris_splitting_khz": float(old[1] - old[0]),
        "colorado_splitting_khz": float(new[1] - new[0]),
        "splitting_change_khz": diff[1] - diff[0],
        "splitting_se_khz": sqrt(variance),
        "splitting_se_modern_correlation_range": [
            sqrt(variance + sign * 2 * extra[0] * extra[1]) for sign in (-1, 1)
        ],
        "8d_rounding_pull_range": [
            (abs(diff[1]) - 0.1) / hypot(paris[1] + 0.05, modern[1] + 0.05),
            (abs(diff[1]) + 0.1) / hypot(paris[1] - 0.05, modern[1] - 0.05),
        ],
    }


def repetition_report():
    from simulator.evidence import Reading, Score, paired_report

    r = repeated_lines()
    obs = [
        Reading(name, v, sqrt(r["covariance"][i][i]))
        for i, (name, v) in enumerate(
            zip(
                ("Colorado minus Paris, 2S–8S", "Colorado minus Paris, 2S–8D"),
                r["changes_khz"],
                strict=True,
            )
        )
    ]

    def score(predictions):
        residuals = [[p - v.value] for p, v in zip(predictions, obs, strict=True)]
        pulls = [a[0] / v.standard_error for a, v in zip(residuals, obs, strict=True)]
        weighted = solve(r["covariance"], residuals)
        chi2 = sum(v[0] * w[0] for v, w in zip(residuals, weighted, strict=True))
        return Score(
            predictions,
            max(map(abs, pulls)) <= 1.96,
            {"pull_8s": pulls[0], "pull_8d": pulls[1], "chi2_2": chi2},
        )

    # The Coulomb action gives E(N)/E(1)=N at fixed impedance, so this
    # normalized ratio is lapse-independent. Its rational evaluation supplies
    # no acquisition potential. The fine and hyperfine terms use fixed constants.
    energy = dilation()
    proper_ratio = energy["balanced_ratio"] / energy["lapse"]
    h = [
        float((proper_ratio - 1) * (770_649_000_000 + F(line["paris_offset_khz"])))
        for line in rows("absolute_lines.csv")
    ]
    return paired_report(
        "hydrogen-8s-8d-repetition",
        "https://doi.org/10.1103/lgl2-6cb8",
        "Each repeated direct centroid within 1.96 combined published standard errors.",
        "General relativity with local atomic physics",
        "kHz",
        obs,
        score(h),
        score([0.0, 0.0]),
        family="General relativity",
    )


def batch_covariance(labels, errors, field_errors, daily_reference=0):
    cov = diagonal([hypot(s, daily_reference) for s in errors])
    for i, b in enumerate(labels):
        for j, c in enumerate(labels):
            if b == c:
                cov[i][j] += field_errors[b] ** 2
    return cov


def slope_weights(x, cov):
    """Coefficients of the observed frequencies in the solar slope after fitting an intercept."""
    inv = solve(cov, [[1, v] for v in x])
    mean = sum(r[1] for r in inv) / sum(r[0] for r in inv)
    weights = [b - mean * a for a, b in inv]
    norm = sum(w * t for w, t in zip(weights, x, strict=True))
    return [w / norm for w in weights]


@lru_cache(maxsize=1)
def analysis():
    data = rows("brandt.csv")
    eph = {r["local_date"]: r for r in rows("earth_sun.csv")}
    dates = [r["local_date"] for r in data]
    assert dates == sorted(eph) and len(dates) == len(set(dates))
    days = [(date.fromisoformat(d) - date.fromisoformat(dates[0])).days for d in dates]
    labels = [r["batch"] for r in data]

    def column(name):
        return [float(r[name]) for r in data]

    def carrier(key):
        return [
            CARRIER_KHZ * float(MASS_AU) * (1 - 1 / float(eph[d][key])) for d in dates
        ]

    x = carrier("noon_au")
    y, e = column("frequency_khz"), column("stat_khz")
    f, fs = column("field_v_m"), column("field_se_v_m")
    cov = batch_covariance(labels, e, DC_SE_KHZ)

    def solar(values=y, potential=x, covariance=cov, controls=()):
        design = [[1, v, *(c[i] for c in controls)] for i, v in enumerate(potential)]
        return fit(design, values, covariance)[1]

    batch = []
    field_residual = [0.0] * len(data)
    for name in BATCHES:
        indices = [i for i, b in enumerate(labels) if b == name]

        centers, errors, fields, field_errors, potential = (
            [column[i] for i in indices] for column in (y, e, f, fs, x)
        )
        freq, field = average(centers, errors), average(fields, field_errors)
        mean_square = estimate([v * v for v in fields], errors)[0]
        for i in indices:
            field_residual[i] = f[i] ** 2 - mean_square
        batch.append(
            {
                "name": name,
                "n": len(indices),
                "center": freq["value"],
                "stat_se": freq["se"],
                "se": hypot(freq["se"], DC_SE_KHZ[name]),
                "x": estimate(potential, errors)[0],
                "field_v_m": field["value"],
                "field_se_v_m": field["se"],
                "field_chi2_dof": field["reduced_chi2"],
                "dc_khz": DC_KHZ[name],
                "dc_se_khz": DC_SE_KHZ[name],
            }
        )
    a, b, c = batch
    anchor_variance = a["se"] ** 2
    contrast_cov = [
        [anchor_variance + (r["se"] ** 2 if i == j else 0) for j in range(2)]
        for i, r in enumerate((b, c))
    ]
    contrasts = [
        {
            "name": r["name"] + " minus A",
            "khz": r["center"] - a["center"],
            "se": sqrt(contrast_cov[i][i]),
            "khz_per_unit": r["x"] - a["x"],
        }
        for i, r in enumerate((b, c))
    ]
    # Fit the 2S–8D solar slope using only A and B centers, then withhold C.
    extrap = (c["x"] - a["x"]) / (b["x"] - a["x"])
    pred = (1 - extrap) * a["center"] + extrap * b["center"]
    forecast_se = hypot((1 - extrap) * a["se"], extrap * b["se"], c["se"])
    cub, model = column("thesis_cubic_khz"), column("thesis_model_khz")
    # Add the paired difference to the final article calibration for each day.
    alt = [v + m - t for v, m, t in zip(y, model, cub, strict=True)]
    dc_free = [v - DC_KHZ[b] for v, b in zip(y, labels, strict=True)]
    w = slope_weights(x, cov)
    sensitivity, worst_variance = 0.0, 0.0
    for name in BATCHES:
        ids = [i for i, b in enumerate(labels) if b == name]
        shared = abs(sum(w[i] for i in ids))
        sensitivity += shared
        worst_variance += (
            hypot(*(w[i] * e[i] for i in ids)) + shared * DC_SE_KHZ[name]
        ) ** 2
    fits = {
        "nominal": solar(),
        "counting_only": solar(covariance=diagonal(e)),
        "free_batches": solar(
            controls=[[float(b == name) for b in labels] for name in ("B", "C")]
        ),
        "free_drift": solar(controls=[days]),
        "free_batches_and_drift": solar(
            controls=[[float(b == name) for b in labels] for name in ("B", "C")]
            + [days]
        ),
        "daily_reference": solar(
            covariance=batch_covariance(labels, e, DC_SE_KHZ, CARRIER_KHZ * 3e-13)
        ),
        "without_batch_dc_correction": solar(dc_free),
        "numerical_power_model": solar(
            alt,
            covariance=batch_covariance(
                labels, column("thesis_model_se_khz"), DC_SE_KHZ
            ),
        ),
        "within_batch_field_control": solar(controls=[field_residual]),
        "local_midnight_start": solar(potential=carrier("start_au")),
        "local_midnight_end": solar(potential=carrier("end_au")),
    }
    nominal = fits["nominal"]
    # Intercept projection is a contraction. V >= diag(e²), so independent
    # shifts anywhere inside the logged dates obey this weighted norm bound.
    dx = [
        max(abs(v - a), abs(v - b))
        for v, a, b in zip(x, carrier("start_au"), carrier("end_au"), strict=True)
    ]
    radius = hypot(*(t / s for t, s in zip(dx, e, strict=True)))
    xnorm = 1 / nominal["se"]
    centered = [v - nominal["value"] * k for v, k in zip(y, x, strict=True)]
    offset = fit([[1]] * len(data), centered, cov)[0]["value"]
    err = [[v - offset] for v in centered]
    norm_error = sqrt(
        sum(v[0] * t[0] for v, t in zip(err, solve(cov, err), strict=True))
    )
    assert radius < xnorm
    min_norm = xnorm - radius
    calendar = {
        "max_slope_change": radius * norm_error / min_norm**2
        + abs(nominal["value"]) * radius / min_norm,
        "se_range": [1 / (xnorm + radius), 1 / min_norm],
    }
    return {
        "pooled": average(y, e),
        "batches": batch,
        "contrasts": contrasts,
        "contrast_covariance": contrast_cov,
        "fits": fits,
        "calendar_window": calendar,
        "power_check": {
            "max_publication_difference_khz": max(
                abs(v - t) for v, t in zip(y, cub, strict=True)
            ),
            "max_paired_change_khz": max(
                abs(t - m) for t, m in zip(cub, model, strict=True)
            ),
        },
        "offset_sensitivity_per_khz": sensitivity,
        "worst_field_correlation_se": sqrt(worst_variance),
        "c_forecast": {
            "prediction_khz": pred,
            "observed_khz": c["center"],
            "prediction_minus_observed_khz": pred - c["center"],
            "combined_se": forecast_se,
        },
        "span_du": (max(x) - min(x)) / CARRIER_KHZ,
    }


def excitation_transport(o, d):
    """Matched hydrogen excitation and Cs energy at the same reference potential."""
    nu8 = F(str(CARRIER_KHZ)) * 1000
    ion = IONIZATION_F0_HZ - F(3, 4) * HYPERFINE_1S_HZ
    nu = NU12 + nu8
    planck_ev_s = F("6.62607015e-34") / F("1.602176634e-19")
    mass_ev = (PROTON_U + ELECTRON_U) * EV_PER_U - ion * planck_ev_s
    mass_fraction = float(nu * planck_ev_s / mass_ev)
    slope = independent_combination([float(NU12 / nu), float(nu8 / nu)], [o, d])
    return {
        "energy_coverage": float(nu / ion),
        "excitation_ev": float(nu * planck_ev_s),
        "excitation_mass_fraction": mass_fraction,
        "slope": slope,
        "excess_weight_fraction": {k: v * mass_fraction for k, v in slope.items()},
        "triplet_fractional_slope_multiplier": float(nu / (nu - HYPERFINE_1S_HZ / 4)),
    }


def interpretation():
    prior = earlier()
    o, p = [(prior[k]["slope"], prior[k]["slope_se"]) for k in ("optical", "six_p")]
    r = analysis()
    d = r["fits"]["nominal"]
    data = [o, p, (d["value"], d["se"])]
    old, _ = blind_tests()
    gain = float(old["responses"][2] / old["threshold"])
    cone = one_sign_transfers()

    def combine(weights, inputs=data):
        return independent_combination(list(map(float, weights)), inputs)

    def bounds(estimates):
        return [
            min(v["value"] - 1.96 * v["se"] for v in estimates),
            max(v["value"] + 1.96 * v["se"] for v in estimates),
        ]

    def threshold_band(inputs):
        return bounds(
            [combine((1 - w, w / 3, 2 * w / 3), inputs) for w in cone["threshold"]]
        )

    tolerances = [combine((1 - k, k, -1)) for k in cone["forecast"]]
    transfers = {}
    for name, result in r["fits"].items():
        inputs = [o, p, (result["value"], result["se"])]
        transfers[name] = {
            "measured_excitation": excitation_transport(o, inputs[2]),
            "blind_component": combine((-1 / gain, 0, 1 / gain), inputs),
            "blind_family_threshold": combine((1 - 1 / gain, 0, 1 / gain), inputs),
            "one_sign_95": threshold_band(inputs),
        }
    p_controls = prior["six_p"]
    earlier_controls = {
        "free_6p_run_b": p_controls["free_run_b"][0],
        "fit_6p_preparation": p_controls["preparation_fit"]["slope"],
        "within_6p_runs": {
            "value": p_controls["within_setting"]["value"],
            "se": p_controls["within_setting"]["scaled_se"],
        },
    }
    sensitivity = {
        name: threshold_band([o, (v["value"], v["se"]), data[2]])
        for name, v in earlier_controls.items()
    }
    sensitivity["equal_6p_8d_weight"] = bounds(
        [
            combine((1 - w, w / 2, w / 2))
            for w in one_sign_transfers(F(1, 2))["threshold"]
        ]
    )
    sensitivity["unknown_within_batch_field_correlation"] = threshold_band(
        [o, p, (d["value"], r["worst_field_correlation_se"])]
    )
    # Different spectral campaigns retain separate time-drift coefficients.
    od, pd, dd = prior["optical"], p_controls["drift"][0], r["fits"]["free_drift"]
    sensitivity["separate_drift_all_campaigns"] = threshold_band(
        [
            (od["free_drift_slope"], od["free_drift_se"]),
            (pd["value"], pd["se"]),
            (dd["value"], dd["se"]),
        ]
    )
    return {
        "optical_inputs": {"1s_2s": o, "2s_6p": p, "2s_8d": data[2]},
        "old_null_gain": gain,
        "by_control": transfers,
        "earlier_controls": sensitivity,
        "old_null_predicted_6p_minus_observed": combine((1, -1, 0)),
        "one_sign_predicted_8d_minus_observed": tolerances,
        "signed_shape_estimate": combine(envelopes(4)["weights"]),
        "upper_only_estimate": combine(UPPER_TRANSFER),
    }


def report():
    from simulator.evidence import Reading, Score, paired_report

    r = analysis()
    obs = [Reading(v["name"], v["khz"], v["se"]) for v in r["contrasts"]]

    def score(beta):
        predictions = [float(beta) * v["khz_per_unit"] for v in r["contrasts"]]
        residuals = [[v - a.value] for v, a in zip(predictions, obs, strict=True)]
        weighted = solve(r["contrast_covariance"], residuals)
        chi2 = sum(v[0] * w[0] for v, w in zip(residuals, weighted, strict=True))
        return Score(
            predictions,
            chi2 <= 5.991,
            {
                "chi2_2": chi2,
                "joint_95_cutoff": 5.991,
                "shared_anchor_covariance_khz2": r["contrast_covariance"][0][1],
            },
        )

    hydrogen, _ = observations([0] * 4)
    return paired_report(
        "hydrogen-8d-seasonal-line",
        "https://doi.org/10.1103/PhysRevLett.128.023001",
        "Joint chi-square of the two batch changes at most 5.991 for two degrees of freedom.",
        "General relativity with local atomic physics",
        "kHz",
        obs,
        score(hydrogen[2]),
        score(0),
        family="General relativity",
    )
