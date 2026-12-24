"""North–south spin drift measured by Gravity Probe B, with one corrected pooled score."""

import csv
import json
from fractions import Fraction as F
from pathlib import Path

from gravity.orbits.finite_frame_dragging import projected_drift
from gravity.orbits.mercury.orbit import field_ppn
from simulator.evidence import Reading, Score, paired_report

from .material.orbit import flight_bounds
from .material.rotor import fixture
from .transport import MEAN_AXIS, PERIOD, axis_estimates, period_bounds, rate

DATA = Path(__file__).parent / "data"


def report():
    with (DATA / "gyroscopes.csv").open() as f:
        rows = {r["record"]: r for r in csv.DictReader(f)}
    pooled = rows["Joint"]
    obs = Reading(
        "Four gyros, corrected joint north–south drift",
        float(pooled["north_south_mas_year"]),
        float(pooled["standard_error_mas_year"]),
    )
    gamma = field_ppn()[1]
    rotor = fixture()
    coupling = rotor["twist_charge"] / rotor["spin"]
    if coupling != 1 or rotor["glued_vertex_impulse"] != 0:
        raise ArithmeticError(
            "The material action must transmit its full angular momentum across the cut"
        )
    h = rate(gamma=gamma)
    reference = float(rows["Mission GR"]["north_south_mas_year"])

    def score(p):
        z = (p - obs.value) / obs.standard_error
        return Score([p], abs(z) <= 1.96, {"signed_standard_errors": z})

    result = paired_report(
        "gpb-geodetic-drift",
        "Everitt et al. (2011) Table II and Li et al. (2007) and Shestople et al. (2015) orbit determination",
        "Predict the pooled corrected north–south drift within 1.96 reported standard errors.",
        "GR mission prediction for the flight orbit",
        "mas per Julian year",
        [obs],
        score(h),
        score(reference),
        family="Transport of a material gyroscope",
    )
    cal = rate(gamma=0, extra=F(1, 2))
    bounds = period_bounds()
    coarse = flight_bounds(4096)
    resolved = flight_bounds(2**27, flat_reference=True)
    west_lo, west_hi, _ = projected_drift(
        "5.86029e33", 1000 * MEAN_AXIS, "16.84126106", ".001"
    )
    west_prediction = float((west_lo + west_hi) / 2)
    west_observed = float(pooled["west_east_mas_year"])
    west_standard = float(rows["Mission GR"]["west_east_mas_year"])
    result.update(
        material_transport={
            "angular_momentum_coupling": int(coupling),
            "coarse_uncorrected_mas_year": float(sum(coarse) / 2),
            "flat_referenced_flight_mas_year": float(sum(resolved) / 2),
            "west_east": {
                "observed": west_observed,
                "observed_se": float(pooled["west_east_se_mas_year"]),
                "hajduch": west_prediction,
                "standard": west_standard,
                "hajduch_minus_observed": west_prediction - west_observed,
                "standard_minus_observed": west_standard - west_observed,
                "hajduch_minus_standard": west_prediction - west_standard,
                "arithmetic_bounds_mas_year": [float(west_lo), float(west_hi)],
            },
        },
        individual_gyros={
            k: [float(r["north_south_mas_year"]), float(r["standard_error_mas_year"])]
            for k, r in rows.items()
            if k.startswith("Gyroscope")
        },
        matched_GR_mas_year=rate(gamma=1),
        period_min=float(PERIOD),
        period_print_rounding_mas_year=[
            rate(PERIOD - F(".005")),
            rate(PERIOD + F(".005")),
        ],
        semimajor_axis_controls=axis_estimates(),
        spin_only_extra_coefficient=(obs.value - h) / cal,
        spin_only_measurement_se=obs.standard_error / abs(cal),
        arithmetic_width_mas_year=float(bounds[1] - bounds[0]),
        direct_quadrature=json.loads((DATA / "orbit_check.json").read_text()),
    )
    return result
