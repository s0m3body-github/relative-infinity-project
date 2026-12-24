"""Transfer a galaxy-calibrated electron reservoir to methanol lines and a flight accelerometer."""

import json
from fractions import Fraction as F
from math import hypot, sqrt
from pathlib import Path

from quantum.electron_current.field_analysis import dot, solve
from simulator.comparison import Reading, Score, paired_report, rows

from ..records import HERE as PLASMA
from . import bounds

HERE = Path(__file__).resolve().parent
# Muller et al., Table 3. S is the coefficient of K_mu in red-positive v_i/c.
SLOPE, SLOPE_SE = -1.8, 1.2  # 10^-7


def line_fit(*, shared_rest=False, controls=True):
    """Reconstruct the dated Table 3 regression from Tables 1, 2 and A.1."""
    data = rows(HERE / "methanol.csv")
    design, cov, values = [], [], []
    for i, row in enumerate(data):
        x = [float(row["K_mu"]), 1.0]
        if controls:
            x += [float(row["day"]), float(row["lower_energy_K"])]
        design.append(x)
        values.append(float(row["velocity_km_s"]))
        cov.append(
            [
                (float(row["fit_error_km_s"]) ** 2 if i == j else 0.0)
                + (
                    float(row["rest_error_km_s"]) * float(other["rest_error_km_s"])
                    if i == j or (shared_rest and row["rest_GHz"] == other["rest_GHz"])
                    else 0.0
                )
                for j, other in enumerate(data)
            ]
        )
    n = len(design[0])
    weighted = solve(cov, [x + [y] for x, y in zip(design, values, strict=True)])
    normal = [[dot(a, b) for b in zip(*weighted)] for a in zip(*design)]
    solution = solve(
        [r[:n] for r in normal],
        [[r[-1]] + [float(i == j) for j in range(n)] for i, r in enumerate(normal)],
    )
    coeff = [s[0] for s in solution]
    residuals = [y - dot(x, coeff) for x, y in zip(design, values, strict=True)]
    chi2 = dot(residuals, [w[0] for w in solve(cov, [[v] for v in residuals])])
    reduced = chi2 / (len(data) - n)
    convert = 1e7 / 299792.458
    result = {
        "lines": len(data),
        "coefficient_in_1e-7": coeff[0] * convert,
        "scaled_se_in_1e-7": sqrt(solution[0][1] * reduced) * convert,
        "reduced_chi_squared": reduced,
    }
    if controls:
        result.update(m_s_per_day=1000 * coeff[2], m_s_per_kelvin=1000 * coeff[3])
    return result


def remaining_fraction():
    """Sign-conservative bound near today's mass, conditional on the original high-rate trial."""
    trial = json.loads((PLASMA / "forecasts.json").read_text(), parse_float=F)[
        "galaxy electron"
    ]
    q_min = trial["central"]["q"] - F("1.96") * trial["input_errors"]["q"]
    # One upper endpoint in the direction of a residual high mass, using the
    # less restrictive sign of the central fit. exp(x)-1 <= x/(1-x) for 0<=x<1.
    x = (abs(F(str(SLOPE))) + F("1.96") * F(str(SLOPE_SE))) / 10**7
    return x / ((1 - x) * (q_min - 1))


def report():
    archive = json.loads((HERE / "forecast.json").read_text())
    fitted, errors = archive["high_rate"], archive["external_errors"]

    def score(s, se):
        residual = s - SLOPE
        combined = hypot(se, SLOPE_SE)
        return Score(
            [s],
            abs(residual) <= 1.96 * combined,
            {
                "external_se_in_1e-7": se,
                "combined_se_in_1e-7": combined,
                "residual_in_combined_errors": residual / combined,
            },
        )

    result = paired_report(
        "methanol-electron-history",
        "Muller et al. (2021), Tables 1–3 and A.1, PKS 1830−211 southwest absorber.",
        "Signed velocity slope within 1.96 combined measurement and external calibration errors.",
        "Constant electron and proton masses",
        "coefficient of K_mu in v/c, 10^-7",
        [
            Reading(
                "ALMA at z=0.88582, slope after date and lower-level energy controls",
                SLOPE,
                SLOPE_SE,
            )
        ],
        score(fitted["absorber_log_q"] * 1e7, errors["absorber_log_q"] * 1e7),
        score(0.0, 0.0),
        family="Molecular spectroscopy",
    )
    obs, se, upper, beta = bounds.flight_limit()
    red = archive["fixed_mass_ruler"]["red-giant electron"]
    result.update(
        physical_delta_mu=fitted["absorber_delta_mu"],
        physical_delta_mu_external_se=errors["absorber_delta_mu"],
        line_reconstruction={
            k: line_fit(**kwargs)
            for k, kwargs in (
                ("published_weights", {}),
                ("shared_rest_frequency", {"shared_rest": True}),
                ("without_date_or_energy", {"controls": False}),
            )
        },
        flight_check={
            "trial_eta": fitted["eta"],
            "trial_external_se": errors["eta"],
            "reference_eta": 0.0,
            "observed_eta": obs,
            "observed_se": se,
            "trial_minus_observed": fitted["eta"] - obs,
            "reference_minus_observed": -obs,
            "upper_eta": upper,
            "beta_upper": beta,
            "original_case": "microscope-material-fall",
        },
        max_remaining_excess_fraction=float(remaining_fraction()),
        red_giant_allows_zero=abs(red["predicted_minus_galaxy_Mpc"])
        <= 1.96 * red["external_error_Mpc"],
    )
    return result
