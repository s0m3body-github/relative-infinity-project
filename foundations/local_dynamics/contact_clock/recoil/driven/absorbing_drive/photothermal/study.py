"""Transfer heater and optical calibrations to a graphene coating and audit the readout."""

import json
from fractions import Fraction as Q
from pathlib import Path
from statistics import mean

from gravity.static_fields.finite_gravity import rational
from simulator.comparison import Reading, Score, paired_report

from ..forecast import retention_window
from ..material import CONTROL, FORECAST, START, WIDTH

HERE = Path(__file__).parent
SOURCE = "https://doi.org/10.1038/s41377-023-01167-6"
INPUT_POWERS = tuple(map(Q, ("0.032", "0.0505", "0.0723", "0.098", "0.1252")))
LASER_W = Q("0.034")
PRINTED_ABSORPTANCE = Q("0.8674")
PRINTED_SLOPE = Q("0.00359")  # W/K
REPORTED_YIELD = Q("0.896")
REPORTED_ERROR = Q("0.0444")


def line(x, y):
    mx, my = mean(x), mean(y)
    m = sum((a - mx) * (b - my) for a, b in zip(x, y, strict=True)) / sum(
        (a - mx) ** 2 for a in x
    )
    return m, my - m * mx


def interpolate(x, y, target):
    i = next(i for i in range(len(x) - 1) if x[i] <= target <= x[i + 1])
    return y[i] + (target - x[i]) * (y[i + 1] - y[i]) / (x[i + 1] - x[i])


def audit():
    data = json.loads((HERE / "figure-s10.json").read_text())
    temperatures = list(map(Q, data["electric_rises_K"]))
    plotted = list(map(Q, data["electric_plotted_powers_W"]))
    rise = Q(data["laser_rise_K"])
    rlo, r, rhi = map(Q, data["reflectance_pct"])
    tlo, t, thi = map(Q, data["transmittance_pct"])
    absorption = 1 - (r + t) / 100

    radius, thickness = Q("2.5"), Q("0.8")  # mm, main Methods and supplement
    share = radius / (2 * radius + 2 * thickness)
    received = [p * share for p in INPUT_POWERS]
    plotted_slope, plotted_offset = line(temperatures, plotted)
    slope, offset = line(temperatures, received)
    zero_slope = sum(x * y for x, y in zip(temperatures, received)) / sum(
        x * x for x in temperatures
    )
    transfers = {}

    def compare(rise_prediction, yield_fraction):
        return {
            "predicted_rise_K": rise_prediction,
            "measured_rise_K": rise,
            "residual_K": rise_prediction - rise,
            "heat_yield": yield_fraction,
        }

    for key, absorptance, conductance in (
        ("printed", PRINTED_ABSORPTANCE, PRINTED_SLOPE),
        ("spectrum_only", absorption, PRINTED_SLOPE),
        ("geometry_only", PRINTED_ABSORPTANCE, slope),
        ("spectrum_and_geometry", absorption, slope),
        ("zero_intercept", absorption, zero_slope),
    ):
        p = LASER_W * absorptance
        transfers[key] = compare(p / conductance, rise * conductance / p)
    power = LASER_W * absorption
    # Keep both coefficients of the heater fit when transferring between lit steps.
    transfers["affine_in_calibrated_range"] = compare(
        (power - offset) / slope, (slope * rise + offset) / power
    )
    # Keep the empirical offset locally by interpolating between the bracketing heater shots.
    transfers["interpolated"] = compare(
        interpolate(received, temperatures, power),
        interpolate(temperatures, received, rise) / power,
    )

    return {
        "geometric_heater_share": share,
        "plotted_heater_shares": [
            p / q for p, q in zip(plotted, INPUT_POWERS, strict=True)
        ],
        "spectrum_absorptance": absorption,
        "spectrum_absorptance_bounds": (1 - (rhi + thi) / 100, 1 - (rlo + tlo) / 100),
        "plotted_heater_slope_W_K": plotted_slope,
        "plotted_heater_intercept_W": plotted_offset,
        "geometric_heater_slope_W_K": slope,
        "geometric_heater_intercept_W": offset,
        "zero_intercept_heater_slope_W_K": zero_slope,
        "laser_rise_K": rise,
        "laser_rise_stroke_range_K": list(map(Q, data["laser_rise_stroke_range_K"])),
        "rise_implied_by_published_yield_K": REPORTED_YIELD
        * LASER_W
        * PRINTED_ABSORPTANCE
        / PRINTED_SLOPE,
        "yield_using_implied_rise_and_both_alternatives": REPORTED_YIELD
        * slope
        / PRINTED_SLOPE
        * PRINTED_ABSORPTANCE
        / absorption,
        "electric_20_to_80_s": list(map(Q, data["electric_20_to_80_s"])),
        "laser_20_to_80_s": Q(data["laser_20_to_80_s"]),
        "transfers": transfers,
    }


def reservoir(pulse, heat_yield, delay, elapsed):
    """Finite passive example. A material excitation leaves after a fixed delay in arm times."""
    eta, lag, time = map(rational, (heat_yield, delay, elapsed))
    if not 0 <= eta <= 1 or lag < 0:
        raise ValueError(
            "A passive example needs a heat fraction in [0,1] and a nonnegative delay."
        )
    deposited = pulse.cumulative(START + time)
    heat = eta * deposited
    escaped = (1 - eta) * pulse.cumulative(START + time - lag)
    return {
        "deposited": deposited,
        "heat": heat,
        "stored": deposited - escaped,
        "escaped": escaped,
    }


def report():
    prediction = 100.0
    observed, error = float(100 * REPORTED_YIELD), float(100 * REPORTED_ERROR)
    score = Score(
        [prediction],
        abs(prediction - observed) <= error,
        {"residual_percentage_points": prediction - observed},
    )
    result = paired_report(
        "graphene-photothermal-yield",
        SOURCE,
        "Unit conversion of absorbed power to measured heat on the supported coating within the authors' propagated 4.44 percentage points.",
        "Steady linear heat balance with unit conversion and equal electrical and optical thermal gain",
        "percent of absorbed power",
        [
            Reading(
                "Gu and Zhong, 980 nm graphene dispersion on filter paper",
                observed,
                error,
            )
        ],
        score,
        score,
        family="Photothermal energy balance",
    )
    result.update(
        uncertainty_kind="Propagated measurement uncertainty, supplementary Eq. S15.",
        scope="Transfer of unit heat conversion to a supported coating in steady illumination. The pulse-retention interval concerns a freestanding sheet and frame.",
    )
    return result


if __name__ == "__main__":
    differences = {}
    for name, pulse in (("symmetric", CONTROL), ("later", FORECAST)):
        differences[name] = {
            gate: reservoir(pulse, REPORTED_YIELD, 1, t)["stored"]
            - reservoir(pulse, REPORTED_YIELD, 0, t)["stored"]
            for gate, t in (("midpoint", WIDTH / 2), ("deadline", retention_window()))
        }
    print(
        json.dumps(
            {
                "published": report(),
                "figure": audit(),
                "possible_storage_difference": differences,
            },
            default=str,
            indent=2,
        )
    )
