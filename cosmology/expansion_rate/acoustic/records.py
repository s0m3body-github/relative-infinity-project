"""Score the two frozen forecasts and, separately, infer the scale preferred by DESI."""

import json
from math import hypot, sqrt

from quantum.electron_current.field_analysis import dot, solve
from simulator.comparison import Reading, Score, paired_report

from . import distances as d

THRESHOLD = 22.362032494826934  # 95th percentile, 13 degrees of freedom


def forecast(rows, measurement_cov, parameters, parameter_cov):
    rate, _, ruler = parameters
    predicted = d.predictions(rows, parameters)
    slopes = d.shape_derivative(rows, parameters)
    jacobian = [
        [-p / rate, slope, -p / ruler]
        for p, slope in zip(predicted, slopes, strict=True)
    ]
    cal_cov = d.propagate(jacobian, parameter_cov)
    total = [
        [a + b for a, b in zip(row, other, strict=True)]
        for row, other in zip(measurement_cov, cal_cov, strict=True)
    ]
    residual = [p - row.value for p, row in zip(predicted, rows, strict=True)]
    statistic = d.squared_residual(residual, total)
    return Score(
        predicted,
        statistic <= THRESHOLD,
        {
            "chi_squared": statistic,
            "degrees_of_freedom": len(rows),
            "threshold_95": THRESHOLD,
            "rate_km_s_Mpc": rate,
            "matter_fraction": parameters[1],
            "ruler_Mpc": ruler,
        },
    )


def report():
    rows, cov = d.observations()
    if len(rows) != 13:
        raise ValueError(
            "This scoring protocol specifies the 13 combined DR2 distances."
        )
    parameters, cal_cov = d.calibration()
    observations = [
        Reading(f"{row.kind}/rd z={row.z:g}", row.value, sqrt(cov[i][i]))
        for i, row in enumerate(rows)
    ]
    return paired_report(
        "desi-acoustic-ruler",
        "https://doi.org/10.1103/tr6y-kpc6",
        "Joint squared residual at most 22.362 for 13 released distances with shared calibration covariance.",
        "Microwave-calibrated flat ΛCDM (late matter plus Λ)",
        "distance / drag ruler",
        observations,
        forecast(rows, cov, *d.local_calibration(parameters, cal_cov)),
        forecast(rows, cov, parameters, cal_cov),
        family="Flat ΛCDM",
    )


def fit_scale(rows, cov, rate, matter):
    """Linear GLS on A = c/(H0 rd) at fixed shape, keeping radial and transverse covariance."""
    shape = d.predictions(rows, (float(d.LIGHT), matter, 1.0))
    data = [row.value for row in rows]
    inv_shape, inv_data = zip(*solve(cov, list(zip(shape, data, strict=True))))
    information = dot(shape, inv_shape)
    amplitude = dot(shape, inv_data) / information
    residual = [amplitude * x - datum for x, datum in zip(shape, data, strict=True)]
    ruler = float(d.LIGHT) / (rate * amplitude)
    return {
        "scale_c_over_H0rd": amplitude,
        "scale_error": 1 / sqrt(information),
        "ruler_Mpc": ruler,
        "bao_error_Mpc": ruler / (amplitude * sqrt(information)),
        "shape_chi_squared": d.squared_residual(residual, cov),
    }


def diagnostics():
    rows, cov = d.observations()
    cmb, cal_cov = d.calibration()
    local, _ = d.local_calibration(cmb, cal_cov)
    fit = fit_scale(rows, cov, *local[:2])
    delta = 1e-5

    def ruler_at(matter):
        return fit_scale(rows, cov, d.LOCAL_RATE, matter)["ruler_Mpc"]

    fit["matter_error_Mpc"] = (
        abs(ruler_at(cmb[1] + delta) - ruler_at(cmb[1] - delta))
        * sqrt(cal_cov[1][1])
        / (2 * delta)
    )
    fit["local_rate_error_Mpc"] = fit["ruler_Mpc"] * d.LOCAL_ERROR / d.LOCAL_RATE
    fit["combined_error_Mpc"] = hypot(
        fit["matter_error_Mpc"], fit["local_rate_error_Mpc"], fit["bao_error_Mpc"]
    )
    matched = cmb[0] * cmb[2] / d.LOCAL_RATE
    cmb_variance = d.propagate(
        [[cmb[2] / d.LOCAL_RATE, 0.0, cmb[0] / d.LOCAL_RATE]], cal_cov
    )[0][0]
    numerical = {}
    for label, params in (("local", local), ("microwave", cmb)):
        usual = d.predictions(rows, params)
        endpoints = [
            d.distance_bounds(str(row.z), row.kind, *map(str, params)) for row in rows
        ]
        with_radiation = d.predictions(rows, params, 0.0001)
        numerical[label] = {
            "max_enclosure_width": float(max(b - a for a, b in endpoints)),
            "max_radiation_change_fraction": max(
                abs(b / a - 1) for a, b in zip(usual, with_radiation, strict=True)
            ),
        }
    return {
        "flux_required_relative_to_calibrators": float(
            d.required_flux("73.50", "67.19")
        ),
        "ruler_preserving_cmb_distances_Mpc": matched,
        "error_preserving_cmb_distances_Mpc": hypot(
            sqrt(cmb_variance), matched * d.LOCAL_ERROR / d.LOCAL_RATE
        ),
        "ruler_fitted_to_desi": fit,
        "numerics": numerical,
    }


if __name__ == "__main__":
    print(json.dumps({"frozen": report(), "diagnostics": diagnostics()}, indent=2))
