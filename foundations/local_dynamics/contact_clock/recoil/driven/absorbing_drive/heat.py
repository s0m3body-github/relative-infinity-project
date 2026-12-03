"""Predict heat gates and reduce independent whole-reservoir calorimetry in fJ."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from gravity.static_fields.finite_gravity import rational

from .forecast import port_corners, rate_storage_test, retention_window
from .material import CONTROL, FORECAST, INPUT, START, WIDTH, sheet

PULSES = {"symmetric": CONTROL, "later": FORECAST}


def fraction_window(pulse, elapsed_ps, timing_error_ps, empty_arm_ps):
    """Local time starts when the first light arrives at the sheet."""
    elapsed, error, arm = map(rational, (elapsed_ps, timing_error_ps, empty_arm_ps))
    if arm <= 0 or error < 0:
        raise ValueError(
            "The arm time must be positive and the timing error nonnegative."
        )
    return tuple(
        pulse.cumulative(START + (elapsed + shift) / arm) for shift in (-error, error)
    )


def design():
    arm = Q(3, 100) * 10**12 / 299792458
    width = WIDTH * arm
    heat = sheet(Q(INPUT["sheet_transmission"])).absorbed
    witness = rate_storage_test(FORECAST, Q(1, 64))
    timing_error = Q(1, 10)
    result = {
        "status": "unmeasured design for a 3 cm empty arm",
        "empty_arm_ps": arm,
        "pulse_width_ps": width,
        "midpoint_ps": width / 2,
        "deadline_ps": arm * retention_window(),
        "illustrative_timing_error_ps": timing_error,
        "full_nominal_fJ_per_pJ_transmitted": 1000 * heat,
        "old_midpoint_request_fJ_per_pJ_transmitted": 1000
        * witness["midpoint_requested"],
        "midpoint_supply_cap_fJ_per_pJ_transmitted": 1000
        * witness["midpoint_available"],
        "old_request_over_supply": witness["midpoint_requested"]
        / witness["midpoint_available"],
    }
    for label, pulse in PULSES.items():
        midpoint = pulse.cumulative(START + WIDTH / 2)
        result[label] = {
            "midpoint_fraction": midpoint,
            "midpoint_nominal_fJ_per_pJ_transmitted": 1000 * heat * midpoint,
            "fraction_at_midpoint_with_timing_error": fraction_window(
                pulse, width / 2, timing_error, arm
            ),
        }
    return result


def bounds(values):
    if not isinstance(values, (list, tuple)) or len(values) != 2:
        raise ValueError("Supply the lower and upper energy in a two-element array.")
    low, high = map(rational, values)
    if low > high:
        raise ValueError("Interval endpoints are reversed.")
    return low, high


def allowance(value):
    value = rational(value)
    if value < 0:
        raise ValueError("An energy allowance must be nonnegative.")
    return value


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def normalized(interval, full):
    # The excess energy of a dark-subtracted reading can have either sign.
    endpoints = [energy / deposit for energy in interval for deposit in full]
    return min(endpoints), max(endpoints)


def score(record, empty_arm_ps):
    """Input endpoints must already include apparatus and calibration uncertainty."""
    label = record["pulse"]
    if label not in PULSES:
        raise ValueError(f"Unknown pulse {label!r}.")
    arm, elapsed, timing = map(
        rational, (empty_arm_ps, record["elapsed_ps"], record["timing_error_ps"])
    )
    predicted = fraction_window(PULSES[label], elapsed, timing, arm)
    full = bounds(record["deposit_full_fJ"])
    if full[0] <= 0:
        raise ValueError("Full-pulse deposited energy needs a positive lower bound.")
    transmitted = bounds(record["transmitted_full_fJ"])
    if transmitted[0] <= 0:
        raise ValueError("Full-pulse transmitted energy needs a positive lower bound.")
    ports = port_corners()
    epsilon = Q(INPUT["finite_recoil_E_over_each_rest_energy_at_most"])
    recoil = max(p.incident - 1 for p in ports) ** 2 * epsilon / 2
    least_deposit = min(p.absorbed for p in ports) - recoil
    expected_full = (
        transmitted[0] * least_deposit,
        transmitted[1] * max(p.absorbed for p in ports),
    )
    deposit = bounds(record["deposit_to_gate_fJ"])
    read_low, read_high = bounds(record["read_fJ"])
    stored = (
        read_low - allowance(record["post_in_fJ_max"]),
        read_high + allowance(record["post_out_fJ_max"]),
    )
    optical_fraction = normalized(deposit, full)
    stored_fraction = normalized(stored, full)
    deficit = difference(deposit, stored)
    result = {
        "run": record["run"],
        "pulse": label,
        "elapsed_ps": elapsed,
        "forecast_fraction": predicted,
        "fraction_recoil_allowance": recoil / least_deposit,
        "optical_fraction": optical_fraction,
        "port_forecast_minus_full_deposit_fJ": difference(expected_full, full),
        "stored_at_gate_fJ": stored,
        "stored_fraction": stored_fraction,
        "shape_minus_optical_fraction": difference(predicted, optical_fraction),
        "deposit_minus_stored_fJ": deficit,
        "deposit_minus_stored_fraction": normalized(deficit, full),
        "forecast_minus_stored_fraction": difference(predicted, stored_fraction),
    }
    if "inward_to_gate_fJ_max" in record:
        inward = allowance(record["inward_to_gate_fJ_max"])
        # All gross escape by an earlier time fits in the terminal shortfall plus inflow.
        upper = deficit[1] + inward
        feasible = upper >= 0 and elapsed - timing >= 0
        result["earlier_deficit_fraction"] = (
            normalized((-inward, upper), full) if feasible else None
        )
        result["covers_retention_deadline"] = (
            feasible and elapsed - timing >= arm * retention_window()
        )
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--records", type=Path, help="Calibrated gate records as described in heat.md."
    )
    records = ap.parse_args().records
    if records:
        inputs = json.loads(records.read_text(), parse_float=str)
        output = [score(row, inputs["empty_arm_ps"]) for row in inputs["records"]]
    else:
        output = design()
    print(json.dumps(output, indent=2, default=str))
