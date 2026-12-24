"""Paired forecasts, common-calibration covariance and conditional mixed-phase limits."""

from fractions import Fraction
from math import sqrt
from statistics import NormalDist

from simulator.evidence import Reading, Score, paired_report, rms

from . import phases


def report():
    singles, joint = phases.load_data()
    shape = [phases.mixed_phase(d.amplitude, d.amplitude, 1) for d in joint]
    fitted = phases.forecast(singles, joint)
    reference = [p + q for p, q in zip(fitted.phase_q2, fitted.phase_q4, strict=True)]
    readings = [
        Reading(f"Q3 phase, both neighbors at {r.amplitude:g}", r.phase, r.error)
        for r in joint
    ]

    def assess(forecast, prediction):
        residual = [r.phase - p for r, p in zip(joint, prediction, strict=True)]
        return phases.contrast(residual, forecast.covariance, shape)

    def score(prediction):
        chi2 = assess(fitted, prediction)["chi2_zero"]
        return Score(
            prediction, chi2 <= 14.06714045, {"chi2": chi2, "degrees_of_freedom": 7}
        )

    result = paired_report(
        "simultaneous-qubit-phase",
        "https://doi.org/10.1038/s41567-026-03466-2",
        "Predict the seven simultaneous phases from the separate drives. Require chi-squared "
        "at most 14.067 for seven readings, conditional on independent reported fits and "
        "linear interpolation in microwave power.",
        "Additive microwave-induced phase on the spectator spin",
        "rad/gate",
        readings,
        score(list(fitted.predictions)),
        score(reference),
        family="Dispersive spin control",
    )
    half = phases.forecast(singles, joint, service=0.5)
    alternate = [
        phases.equal_slots(p, q)
        for p, q in zip(fitted.phase_q2, fitted.phase_q4, strict=True)
    ]
    result["equal_slot_trial"] = {
        "chi2": assess(half, alternate)["chi2_zero"],
        "rmse_rad": rms([p - d.phase for p, d in zip(alternate, joint)]),
    }
    # Bonferroni simultaneous marginal coverage for all 25 reported means.
    # Summing weighted marginal half-widths avoids assuming their correlations.
    n = len(joint) + sum(len(records) for records in singles.values())
    quantile = NormalDist().inv_cdf(1 - 0.05 / (2 * n))
    mixed_intervals, service_intervals = [], []
    for i, (d, point) in enumerate(
        zip(joint, result["comparison"]["points"], strict=True)
    ):
        control_width = quantile * sum(
            sum(
                w * r.error
                for w, r in zip(phases.interpolation(track, d.amplitude, 2), track)
            )
            for track in singles.values()
        )
        observed_width = quantile * d.error
        prediction = fitted.predictions[i]
        width = observed_width + control_width
        point.update(
            amplitude=d.amplitude,
            q2_alone_rad=fitted.phase_q2[i],
            q4_alone_rad=fitted.phase_q4[i],
            total_conditional_se_rad=sqrt(fitted.covariance[i][i]),
            simultaneous_marginal_half_width_rad=width,
            equal_slots_rad=alternate[i],
            equal_slots_minus_observed=alternate[i] - d.phase,
        )
        if d.amplitude > 0:
            residual = d.phase - prediction
            mixed_intervals.append(
                ((residual - width) / shape[i], (residual + width) / shape[i])
            )
            if (
                prediction > control_width
            ):  # positive denominator throughout this interval
                service_intervals.append(
                    (
                        (d.phase - observed_width) / (prediction + control_width),
                        (d.phase + observed_width) / (prediction - control_width),
                    )
                )
    result["residual_covariance_rad2"] = fitted.covariance
    result["shared_error_witnesses"] = {}
    for label, service in (("additive", Fraction(1)), ("equal_slots", Fraction(1, 2))):
        lower, upper, multiples = phases.shared_error_witness(service)
        result["shared_error_witnesses"][label] = {
            "necessary_marginal_error_multiple": float(lower),
            "sufficient_marginal_error_multiple": float(upper),
            "signed_adjustments_in_sheet_order": list(map(float, multiples)),
        }
    result["marginal_95_sensitivity"] = {
        "normal_quantile": quantile,
        "marginal_inputs": n,
        "mixed_phase_at_0_30_rad": [
            max(x[0] for x in mixed_intervals),
            min(x[1] for x in mixed_intervals),
        ],
        "simultaneous_fraction_of_additive": [
            max(x[0] for x in service_intervals),
            min(x[1] for x in service_intervals),
        ],
    }
    residuals = [d.phase - p for d, p in zip(joint, fitted.predictions, strict=True)]
    linear = phases.forecast(singles, joint, exponent=1)
    power, models = phases.power_forecast(singles, joint)
    result["calibration_sensitivity"] = {
        "local_power_interpolation": assess(fitted, fitted.predictions),
        "local_voltage_interpolation": assess(linear, linear.predictions),
        "global_single_drive_power_laws": assess(power, power.predictions),
        "single_drive_power_law_fits": {
            k: {
                "coefficient": m.coefficient,
                "exponent": m.exponent,
                "chi2": m.chi2,
                "dof": len(singles[k]) - 2,
            }
            for k, m in models.items()
        },
    }
    result["descriptive_alternatives"] = {
        "offset_on_nonzero_simultaneous_pulses_rad": phases.contrast(
            residuals, fitted.covariance, [float(d.amplitude > 0) for d in joint]
        ),
        "relative_change_of_additive_phase": phases.contrast(
            residuals, fitted.covariance, fitted.predictions
        ),
    }
    result["low_to_high_excess_forecasts"] = {
        key: phases.forecast_high(residuals, fitted.covariance, x, (1, 2, 3), (4, 5, 6))
        for key, x in (
            ("mixed_power", shape),
            ("activation_offset", [float(d.amplitude > 0) for d in joint]),
            ("fractional_gain", fitted.predictions),
        )
    }
    return result
