"""Published strontium clock gradients in 10^-19 per cm, with independently measured gravity."""

import csv
from math import hypot, sqrt
from pathlib import Path

from gravity.static_fields.finite_gravity import rational
from simulator.comparison import Reading, Score, paired_report


LIGHT_SPEED = 299792458


def madison_archive():
    """Reconstruct both summaries of the same observations from Zheng et al., Fig. 3."""
    heights = []
    runs = []
    with Path(__file__).with_name("Fig3.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        next(reader)  # Figure panel and column names
        next(reader)  # Units
        for height, shift, error, run, slope, slope_error in reader:
            if height:
                heights.append((float(height), float(shift), float(error)))
            runs.append((int(run), float(slope), float(slope_error)))
    weight = sum(1 / error**2 for _, _, error in runs)
    mean = sum(y / error**2 for _, y, error in runs) / weight
    reduced = sum(((y - mean)/error)**2 for _, y, error in runs) / (len(runs) - 1)
    height_slope = (sum(x*y/error**2 for x, y, error in heights)
                    / sum((x/error)**2 for x, _, error in heights))
    return {
        "runs": len(runs),
        "weighted_gradient": mean,
        "reduced_chi_squared": reduced,
        "scaled_statistical_error": sqrt(reduced / weight),
        "heights_cm": [x for x, _, _ in heights],
        "height_fit_through_zero": height_slope,
        "archive": "https://doi.org/10.5281/zenodo.8184043",
    }


def gradient_report(case, source, acceleration, readings):
    # For L=-mc² f sqrt(1-v_local²/c²), initial local release acceleration
    # is -c² times the proper-height gradient of log f. Both papers report
    # the redshift with the sign of the downward acceleration.
    acceleration = rational(acceleration)
    predicted = float(acceleration * 10**17 / LIGHT_SPEED**2)
    residuals = [(predicted - p.value) / p.standard_error for p in readings]
    largest = max(map(abs, residuals))
    common = Score([predicted] * len(readings), largest <= 1,
                   {"largest_residual_in_total_errors": largest})
    result = paired_report(
        case, source,
        "Each published reduction must be within one quoted total standard uncertainty. "
        "The two reductions at one site share data and systematic errors.",
        "GR stationary redshift from local free fall", "fractional frequency gradient (1e-19/cm)",
        readings, common, common, family="GR",
    )
    result["calibration"] = {"signed_local_gravity_m_s2": float(acceleration),
                             "clock_response_gain": 1, "speed_of_light_m_s": LIGHT_SPEED}
    return result


def boulder():
    return gradient_report(
        "boulder-strontium-clock-gradient", "https://doi.org/10.1038/s41586-021-04349-7",
        "-9.796", [Reading("14 in-cloud gradient runs", -9.8, 2.3),
                   Reading("two regions, 92-hour comparison", -12.8, 2.7)],
    )


def madison():
    result = gradient_report(
        "madison-strontium-clock-gradient", "https://doi.org/10.1038/s41467-023-40629-8",
        "-9.803", [Reading("14 blinded runs, after unblinding", -12.4, hypot(.7, 2.5)),
                   Reading("four height differences, same data", -11.9, 2.6)],
    )
    result["archive_reduction"] = madison_archive()
    result["primary_error_budget"] = {"statistical": .7, "systematic": 2.5}
    return result
