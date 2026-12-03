"""Predict heat gates and reduce independent whole-reservoir calorimetry in fJ."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from gravity.static_fields.finite_gravity import rational

from ..contact import HALF_WIDTH
from ..source import A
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
    arm_mm = 30
    arm = Q(arm_mm * 10**9, 299792458)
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
        "first_end_return_ps": 2 * (A - HALF_WIDTH) * arm,
        "first_centre_return_ps": 2 * HALF_WIDTH * arm,
        "deadline_round_trip_clearance_mm": arm_mm * retention_window() / 2,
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
        raise ValueError("Supply lower and upper endpoints in a two-element array.")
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
    return (
        a[0] - b[1] if b[1] is not None else None,
        a[1] - b[0] if b[0] is not None else None,
    )


def normalized(interval, full):
    # The excess energy of a dark-subtracted reading can have either sign.
    low, high = interval
    return (
        min(low / d for d in full) if low is not None else None,
        max(high / d for d in full) if high is not None else None,
    )


def read_control(control, latest_gate):
    """Bound gross nuisance input from the quiet start through the actual heat read."""
    read_low, read_high = bounds(control["read_ps"])
    if read_low < latest_gate:
        raise ValueError("The earliest read must cover the latest possible gate.")
    if rational(control["monitored_through_ps"]) < read_high:
        raise ValueError("The return controls must cover the latest possible read.")
    other = allowance(control["other_inward_fJ_max"])
    gate_cap = other
    paths = {}
    for name, path in control["paths"].items():
        earliest = rational(path["earliest_ps"])
        if earliest > read_high:
            paths[name] = Q(0)
            continue
        if "collection_min" not in path or "registered_fJ_max" not in path:
            raise ValueError(
                f"Return path {name!r} can arrive by readout and needs a measured cap."
            )
        collection = rational(path["collection_min"])
        if not 0 < collection <= 1:
            raise ValueError("The monitored fraction must be positive and at most one.")
        paths[name] = allowance(path["registered_fJ_max"]) / collection
        if earliest <= latest_gate:
            gate_cap += paths[name]
    return {
        "read_ps": (read_low, read_high),
        "path_caps_fJ": paths,
        "other_inward_fJ_max": other,
        "inward_through_gate_fJ_max": gate_cap,
        "inward_through_read_fJ_max": other + sum(paths.values()),
        "post_drive_fJ_max": allowance(control["post_drive_fJ_max"]),
    }


def guard_channel(path):
    """Least registered early escape and largest boundary loss after the cut, in fJ."""
    total = allowance(path["total_fJ_max"])
    tag = rational(path["early_fJ_min"]) - allowance(path["early_background_fJ_max"])
    leak = allowance(path["late_to_early_max"])
    collection = allowance(path.get("post_collection_min", 0))
    if max(leak, collection) > 1:
        raise ValueError(
            "Gate transmission and collection fractions must lie in [0, 1]."
        )
    if tag > total:
        raise ValueError(
            "The corrected early tag exceeds the entire registered energy allowance."
        )
    # Even a perfectly accepted early signal contributes at most its own energy.
    early = Q(0) if leak == 1 else max(Q(0), (tag - leak * total) / (1 - leak))
    post = (total - early) / collection if collection else None
    return early, post


def outward_control(control, gate, read):
    """Sum disjoint outgoing paths. A complete late cap needs coverage through readout."""
    first, last = bounds(control["calibrated_gate_ps"])
    if first > gate[0] or last < gate[1]:
        raise ValueError(
            "The outgoing calibration must cover the entire gate timing interval."
        )
    paths = {name: guard_channel(path) for name, path in control["paths"].items()}
    early = sum((x for x, _ in paths.values()), Q(0))
    post = None
    if "post_other_fJ_max" in control:
        other = allowance(control["post_other_fJ_max"])
        if read is not None and "covered_through_ps" in control:
            covers_read = rational(control["covered_through_ps"]) >= read[1]
            late_caps = [y for _, y in paths.values()]
            if covers_read and None not in late_caps:
                post = other + sum(late_caps)
    return {
        "path_pre_min_post_max_fJ": paths,
        "pre_out_fJ_min": early,
        "post_out_fJ_max": post,
    }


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
    if "read_fJ" in record:
        read_low, read_high = bounds(record["read_fJ"])
    elif "outward_control" in record:
        read_low = read_high = None
    else:
        raise ValueError(
            "Supply a whole-assembly reading or a timed outgoing measurement."
        )
    post_caps = []
    gate_caps = []
    if "post_in_fJ_max" in record:
        post_caps.append(allowance(record["post_in_fJ_max"]))
    if "inward_to_gate_fJ_max" in record:
        gate_caps.append(allowance(record["inward_to_gate_fJ_max"]))
    control = None
    read = bounds(record["read_ps"]) if "read_ps" in record else None
    if "read_control" in record:
        control = read_control(record["read_control"], elapsed + timing)
        read_low_ps, read_high_ps = control["read_ps"]
        if read is None:
            read = control["read_ps"]
        else:
            read = bounds((max(read[0], read_low_ps), min(read[1], read_high_ps)))
        input_through_read = (
            control["post_drive_fJ_max"] + control["inward_through_read_fJ_max"]
        )
        post_caps.append(input_through_read)
        gate_caps.append(control["inward_through_gate_fJ_max"])
    if read is not None and read[0] < elapsed + timing:
        raise ValueError("The earliest heat read must cover the latest possible gate.")
    if not post_caps and "outward_control" not in record:
        raise ValueError(
            "Supply a post-gate input bound or return controls through readout."
        )
    out_caps = []
    if "post_out_fJ_max" in record:
        out_caps.append(allowance(record["post_out_fJ_max"]))
    guard = None
    pre_out = Q(0)
    if "outward_control" in record:
        guard = outward_control(
            record["outward_control"], (elapsed - timing, elapsed + timing), read
        )
        pre_out = guard["pre_out_fJ_min"]
        if guard["post_out_fJ_max"] is not None:
            out_caps.append(guard["post_out_fJ_max"])
    stored_high = (
        read_high + min(out_caps) if read_high is not None and out_caps else None
    )
    stored_low = (
        read_low - min(post_caps) if read_low is not None and post_caps else None
    )
    stored = stored_low, stored_high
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
    if guard is not None:
        result["outward_control"] = guard
        result["gate_deficit_fraction"] = normalized(deficit, full)
    if gate_caps:
        inward = min(gate_caps)
        gross_caps = []
        if deficit[1] is not None:
            gross_caps.append(deficit[1] + inward)
        if control is not None:
            # Lost energy after the gate can only increase the shortfall at readout.
            # The one monitor integral covers returns on both sides of the gate.
            if read_low is not None:
                gross_caps.append(deposit[1] - read_low + input_through_read)
            result["read_control"] = control
        upper = min(gross_caps) if gross_caps else None
        feasible = elapsed - timing >= 0 and (upper is None or pre_out <= upper)
        energy_cap = deposit[1] + inward - pre_out
        if stored_high is not None:
            energy_cap = min(energy_cap, stored_high)
        if guard is not None:
            gate_low = pre_out - inward
            if deficit[0] is not None:
                gate_low = max(gate_low, deficit[0])
            gate_high = min(deficit[1], upper) if upper is not None else None
            feasible = feasible and (gate_high is None or gate_low <= gate_high)
            result["gate_balance_consistent"] = feasible
            result["gate_deficit_fraction"] = (
                normalized((gate_low, gate_high), full) if feasible else None
            )
        result["balance_stored_fraction"] = (
            normalized((stored[0], energy_cap), full) if feasible else None
        )
        result["earlier_deficit_fraction"] = (
            normalized((-inward, upper), full) if feasible else None
        )
        result["covers_retention_deadline"] = (
            feasible
            and upper is not None
            and elapsed - timing >= arm * retention_window()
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
