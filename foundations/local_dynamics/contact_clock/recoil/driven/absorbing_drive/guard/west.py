"""Reproduce the optical-minus-electrical guard trace in West et al., Fig. 9."""

import json
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, floor
from pathlib import Path
from statistics import mean

from foundations.finite_math.relative_infinity_exponential import exp_interval
from simulator.comparison import Reading, Score, paired_report

DATA = Path(__file__).with_name("west-figure9.json")


def response(decay, time, stop, anchor):
    """Response to a square power input, divided by its pre-cut value at anchor."""
    if time == anchor:
        return Q(1), Q(1)
    lo, hi = decay
    on, off = min(time, stop), max(0, time - stop)
    return (
        lo**off * (1 - hi**on) / (1 - lo**anchor),
        hi**off * (1 - lo**on) / (1 - hi**anchor),
    )


def concavity_check(points, stop, pair_error):
    """Test the rise from zero for all pairs during steady input, with arbitrary gain."""
    pre = {t: p["difference_px"] for t, p in points.items() if t <= stop}
    pairs = list(combinations(sorted(pre), 2))
    # A concave rise from zero requires t * rise(s) >= s * rise(t).
    required, s, t = max(
        ((s * pre[t] - t * pre[s]) / (2 * (s + t)), s, t) for s, t in pairs
    )
    delays = []
    for first, last in pairs:
        early_high, late_low = pre[first] + pair_error, pre[last] - pair_error
        shortfall = first * late_low - last * early_high
        if shortfall > 0:
            # Shifting the common onset replaces first and last by first-d, last-d.
            delays.append((shortfall / (late_low - early_high), (first, last)))
    delay, delay_pair = max(delays, default=(Q(0), None))
    return {
        "marker_pair_s": (s, t),
        "marker_allowance_required_px": max(Q(0), required),
        "observed_ratio_upper": (pre[s] + pair_error) / (pre[t] - pair_error),
        "concave_ratio_lower": Q(s, t),
        "delay_pair_s": delay_pair,
        "common_onset_delay_required_s": delay,
    }


def report():
    data = json.loads(DATA.read_text())
    anchor, stop = data["anchor_s"], data["drive_stop_s"]
    b = Q(data["separate_guard_cooling_per_s"])
    _, qlo, qhi = exp_interval(-b, Q("1e-18"))
    grid = 10**16
    decay = Q(floor(qlo * grid), grid), Q(ceil(qhi * grid), grid)
    markers = {}
    for t, _, laser, _, heater, baseline in data["markers"]:
        markers[t] = Q(heater) - Q(laser), Q(baseline) - Q(laser)
    amplitude, raw_anchor = markers[anchor]
    error = 2 * data["reading_sensitivity_px_per_centre"]
    points = {}
    for t, (difference, laser_rise) in markers.items():
        points[t] = {
            "difference_px": difference,
            "observed": difference / amplitude,
            "reading_interval": (
                (difference - error) / (amplitude + error),
                (difference + error) / (amplitude - error),
            ),
            "laser_rise_ratio": laser_rise / raw_anchor,
            "excess_share_of_laser_rise": difference / laser_rise,
            "finite": response((1 - b, 1 - b), t, stop, anchor),
            "smooth": response(decay, t, stop, anchor),
        }
    after = points[max(points)]
    return {
        "points": points,
        "concavity": concavity_check(points, stop, error),
        "anchor_s": anchor,
        "stop_s": stop,
        "cooling_rate_per_s": b,
        "allowance_per_centre_px": error / Q(2),
        "four_run_mean_percent": mean(
            map(Q, data["reported_excess_collected_percent"])
        ),
        "reported_standard_error_percentage_points": Q(
            data["reported_standard_error_percentage_points"]
        ),
        "corrected_ratio": after["observed"],
        "raw_laser_ratio": after["laser_rise_ratio"],
        "cooling_prediction": after["smooth"],
        "plot_reading_interval": after["reading_interval"],
    }


def measurement():
    audit = report()
    points, anchor = audit["points"], audit["anchor_s"]
    times = [t for t in points if t != anchor]
    observations = [
        Reading(
            f"{t} s, relative to the 28 s paired rise", float(points[t]["observed"])
        )
        for t in times
    ]
    diagnostics = {}

    def score(law):
        ratios = {t: mean(p[law]) for t, p in points.items()}
        differences = {t: p["difference_px"] for t, p in points.items()}
        # All readings reuse one true calibration amplitude. Two ordinate errors
        # enter each paired difference. Find the smallest allowance for one centre.
        worst, first, second = max(
            (
                abs(ratios[j] * differences[i] - ratios[i] * differences[j])
                / (2 * (ratios[i] + ratios[j])),
                i,
                j,
            )
            for i, j in combinations(points, 2)
        )
        missed = []
        e = 2 * audit["allowance_per_centre_px"]
        allowed_min, allowed_max = differences[anchor] - e, differences[anchor] + e
        for t in times:
            low, high = points[t]["reading_interval"]
            pred_low, pred_high = points[t][law]
            if pred_low > high or pred_high < low:
                missed.append(t)
            allowed_min = max(allowed_min, (differences[t] - e) / pred_high)
            allowed_max = min(allowed_max, (differences[t] + e) / pred_low)
        diagnostics[law] = {
            "individually_outside_at_s": missed,
            "most_conflicting_times_s": [first, second],
        }
        return Score(
            [float(ratios[t]) for t in times],
            allowed_min <= allowed_max,
            {
                "individually_outside_count": len(missed),
                "minimum_common_marker_allowance_px": float(worst),
            },
        )

    out = paired_report(
        "laser-calorimeter-guard",
        "https://doi.org/10.6028/jres.076A.002",
        "All six optical-minus-heater guard readings with one common 28 s calibration and a two-pixel reading allowance per ordinate.",
        "Continuous passive cooling with the separately measured R1 decay rate",
        "fraction of paired 28 s guard rise",
        observations,
        score("finite"),
        score("smooth"),
        family="Laser calorimetry",
    )
    out.update(
        trace_diagnostics=diagnostics,
        pre_shutoff_shape={
            name: float(value) if isinstance(value, Q) else value
            for name, value in audit["concavity"].items()
        },
        calibration="The final pre-shutoff point at 28 s sets one gain. The 30 s shutoff and separate receiver cooling rate of 0.02/s come from section 9.",
        finite_update="One-second additive heat input and loss of 0.02 of stored excess per step. This models the instrument.",
        uncertainty_kind="Two native scan pixels per marker centre are a graphical sensitivity. Pointwise experimental errors and the uncertainty of the installed cooling rate are unavailable.",
    )
    return out


if __name__ == "__main__":
    print(json.dumps(measurement(), indent=2))
