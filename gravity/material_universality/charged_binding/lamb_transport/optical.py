"""Complementary 1S–3S orbital response and the published Paris low-pressure repeats."""

import csv
from math import sqrt

from ..dynamics import short_range
from ..rydberg_transport.response import blind_tests
from .extract import DATA
from .response import blind_extension
from .spin import spin_gain

PARIS = "https://theses.hal.science/tel-01757067v2"


def three_s_gain(profile):
    shifts = [
        short_range((3, 0), 1 / b) - short_range((1, 0), 1 / b)
        for b in profile["inverse_ranges"]
    ]
    return (
        2
        * sum(c * w for c, w in zip(profile["weights"], shifts, strict=True))
        / profile["threshold"]
    )


def comparison():
    six, seven = blind_tests()[1], blind_extension()
    small, large = (sum(spin_gain(p)) / 2 for p in (seven, six))
    ratio = small / large
    a, b = three_s_gain(six), three_s_gain(seven)
    with (DATA / "paris_low_pressure.csv").open(newline="") as stream:
        first, last = csv.DictReader(stream)
    covariance = float(first["light_se_khz"]) * float(last["light_se_khz"])
    variance = (
        float(first["corrected_se_khz"]) ** 2
        + float(last["corrected_se_khz"]) ** 2
        - 2 * covariance
    )
    return {
        "observed_khz": float(last["corrected_offset_khz"])
        - float(first["corrected_offset_khz"]),
        "se_khz": sqrt(variance),
        "shared_light_variance_khz2": covariance,
        "six_gain": float(a),
        "seven_orbital_null_gain": float(b),
        "york_null_gain": float((b - ratio * a) / (1 - ratio)),
    }


def report():
    from simulator.evidence import Reading, Score, paired_report

    d = comparison()
    observed = [
        Reading(
            "Later minus earlier low-pressure F=1 line", d["observed_khz"], d["se_khz"]
        )
    ]

    def score(prediction):
        pull = (prediction - observed[0].value) / observed[0].standard_error
        return Score(
            [prediction],
            abs(pull) <= 1.96,
            {
                "signed_pull": pull,
                "shared_light_variance_khz2": d["shared_light_variance_khz2"],
            },
        )

    return paired_report(
        "hydrogen-3s-low-pressure-repeat",
        PARIS,
        "Repeated pressure after velocity and shared light corrections, within 1.96 combined fit errors.",
        "GR local position invariance and stationary hydrogen spectrum",
        "kHz",
        observed,
        score(0.0),
        score(0.0),
        family="GR",
    )
