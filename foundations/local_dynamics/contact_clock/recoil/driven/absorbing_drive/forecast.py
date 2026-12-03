"""Transfer a frozen optical calibration to a second time profile and one falling clock."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from itertools import pairwise, product
from pathlib import Path

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval

from ..contact import DISTANCE, HALF_WIDTH
from ..echo import R, rational_terms
from ..reflection import difference_rational
from ..source import A
from ..study import outward
from .material import (
    CONTROL,
    FORECAST,
    INPUT,
    PROTOCOL,
    START,
    WIDTH,
    Ports,
    ledger,
    sheet,
)
from .recoil import budget, scattering_state


def cubic_mean(pulse, values):
    m1, m2, m3 = (3**k * pulse.unit_moment(k) for k in range(1, 4))
    weights = (1, m1, (m2 - m1) / 2, (m3 - 3 * m2 + 2 * m1) / 6)
    total = 0
    for w in weights:
        total += w * values[0]
        values = [b - a for a, b in pairwise(values)]
    return total


def kernels(pulse, gap, radius):
    """Absorption of one beam and reflection of a half beam, summed over both sides."""
    if radius**2 != 1 + gap**2 or not (0 < gap and START + WIDTH + 2 * gap < 1):
        raise ValueError("Both returning optical intersections must be inside the arm.")
    times = [START + WIDTH * Q(i, 3) for i in range(4)]
    absorbed = [sum(rational_terms(t, gap, radius)) for t in times]
    reflected = [
        k + difference_rational(t, gap, radius) for t, k in zip(times, absorbed)
    ]
    b = gap + radius
    result = []
    for values, argument in ((absorbed, 2 / ((1 + radius) * b)), (reflected, 1 / b)):
        base = cubic_mean(pulse, values)
        logarithm = log_interval(argument, Q(1, 10**18))
        result.append(tuple(base + 4 * logarithm[k] for k in ("low", "high")))
    return tuple(result)


def coefficients(pulse):
    outer, _ = kernels(pulse, A, R)
    absorbed, reflected = kernels(pulse, HALF_WIDTH, DISTANCE)
    return outer, absorbed, tuple(2 * x for x in reflected)


def combine(coeff, ports):
    outer, absorbed, reflected = coeff
    return tuple(
        outer[i] + ports.absorbed * absorbed[i] + ports.reflected * reflected[i]
        for i in (0, 1)
    )


def port_corners():
    t, dt, rmax = map(
        Q,
        (
            INPUT["sheet_transmission"],
            INPUT["reported_absolute_accuracy"],
            INPUT["reflection_fraction_cap"],
        ),
    )
    return [
        Ports.from_powers(ti, ri) for ti, ri in product((t - dt, t + dt), (0, rmax))
    ]


def retention_window():
    return 2 - DISTANCE - (START + HALF_WIDTH)


def rate_storage_test(pulse, eta):
    """Finite time at which the old positive storage term exceeds all extinguished light."""
    if eta <= 0:
        raise ValueError("This test concerns a positive stored-energy response.")
    loss_cap = max(p.incident - 1 for p in port_corners())
    strength = eta * A**3 / HALF_WIDTH**2
    rising = WIDTH * Q(pulse.alpha - 1, pulse.alpha + pulse.beta - 2)
    elapsed = min(rising / 2, strength / (2 * loss_cap))
    middle = START + WIDTH / 2
    return {
        "witness_after_local_onset": elapsed,
        "witness_requested": strength * pulse.rate(START + elapsed),
        "witness_available": loss_cap * pulse.cumulative(START + elapsed),
        "midpoint_requested": strength * pulse.rate(middle),
        "midpoint_available": loss_cap * pulse.cumulative(middle),
    }


def packet_check(pulse, cells):
    if type(cells) is not int or cells <= 0:
        raise ValueError("A positive number of emission bins is required.")

    def response(t, p):
        outer = sum(rational_terms(t, A, R))
        inner = sum(rational_terms(t, HALF_WIDTH, DISTANCE))
        return (
            outer
            + p.absorbed * inner
            + 2 * p.reflected * (inner + difference_rational(t, HALF_WIDTH, DISTANCE))
        )

    nodes = [START + WIDTH * Q(k, 3) for k in range(4)]
    worst = 0
    for port in port_corners():
        a, b, c, d = (response(t, port) for t in nodes)
        second = c - 2 * b + a
        third = d - 3 * c + 3 * b - a
        worst = max(
            worst,
            9 * max(abs(second - third), abs(second + 2 * third)) / (8 * cells**2),
        )
    port = sheet(Q(INPUT["sheet_transmission"]))
    exact = cubic_mean(pulse, [response(t, port) for t in nodes])
    total = 0
    for i in range(cells):
        left, right = (START + WIDTH * Q(k, cells) for k in (i, i + 1))
        w = pulse.cumulative(right) - pulse.cumulative(left)
        centroid = (pulse.cumulative_time(right) - pulse.cumulative_time(left)) / w
        total += w * response(centroid, port)
    return {"bins": cells, "signed_error": total - exact, "worst_bound": worst}


def enclosure(coeff, recoil_error):
    t = Q(INPUT["sheet_transmission"])
    corners = port_corners()
    predictions = [combine(coeff, p) for p in corners]
    lo = min(p[0] for p in predictions)
    hi = max(p[1] for p in predictions)
    nominal = sheet(t)
    k = combine(coeff, nominal)
    # One unit in the last place encloses the root midpoint's effect on both weights.
    padding = Q(1, 10**23) * (1 + max(map(abs, coeff[1])) + max(map(abs, coeff[2])))
    return {
        "transparent": coeff[0],
        "absorbed_sheet_unit": coeff[1],
        "reflected_sheet_unit": coeff[2],
        "nominal": (k[0] - padding, k[1] + padding),
        "port_interval": (lo, hi),
        "finite_recoil_interval": (lo - recoil_error, hi + recoil_error),
        "nominal_per_unit_incident": (t * (k[0] - padding), t * (k[1] + padding)),
        "per_unit_incident_finite_recoil_interval": (
            min(p[0] / port.incident for p, port in zip(predictions, corners))
            - recoil_error,
            max(p[1] / port.incident for p, port in zip(predictions, corners))
            + recoil_error,
        ),
    }


def calculate():
    first, second = coefficients(CONTROL), coefficients(FORECAST)
    delta = [(b[0] - a[1], b[1] - a[0]) for a, b in zip(first, second)]
    err = budget(Q(INPUT["finite_recoil_E_over_each_rest_energy_at_most"]))
    return {
        "reference": enclosure(first, err),
        "forecast": enclosure(second, err),
        "forecast_minus_reference": enclosure(delta, 2 * err),
    }


def report():
    cal = sheet(Q(INPUT["sheet_transmission"]))
    times = (START + HALF_WIDTH, START + WIDTH / 2 + HALF_WIDTH, Q(1, 2), 1)
    forecasts = calculate()
    epsilon = Q(INPUT["finite_recoil_E_over_each_rest_energy_at_most"])
    return {
        "frozen_protocol_sha256": hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
        "energy_in_units_of_transmitted_E": {
            "absorbed_each_sheet": cal.absorbed,
            "returned_to_center_per_side": cal.reflected,
            "incident_each_side": cal.incident,
            "retained_sheet_port_interval": [
                min(p.absorbed for p in port_corners()),
                max(p.absorbed for p in port_corners()),
            ],
        },
        "sufficient_hold_after_first_absorption_in_T": retention_window(),
        "final_sheet_at_maximum_recoil": scattering_state(
            1, cal.absorbed, cal.reflected, epsilon
        ),
        "recoil_coefficient_error_per_pulse": budget(epsilon),
        "pulses": {
            name: {
                "raw_emission_moments": [pulse.moment(i) for i in range(4)],
                "previous_rate_storage_on_optical_ports": rate_storage_test(
                    pulse, Q(1, 64)
                ),
                "ledger": {str(t): ledger(t, pulse, cal) for t in times},
                "packet_check": {
                    k: str(v) if k != "signed_error" else outward(v, v)
                    for k, v in packet_check(pulse, 128).items()
                },
            }
            for name, pulse in (("reference", CONTROL), ("forecast", FORECAST))
        },
        "clock_rounded_outward": {
            name: {k: outward(*v) for k, v in values.items()}
            for name, values in forecasts.items()
        },
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path)
    target = ap.parse_args().out
    content = json.dumps(report(), indent=2, default=str) + "\n"
    if target:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content)
    else:
        print(content, end="")
