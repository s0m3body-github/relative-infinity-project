"""One reflection in each freely falling arm, to first order in a supplied wave.

Time is in units of L/c. The signed result is (T_arm1 - T_arm2)/(2 L/c) per
unit of incident amplitude. The laser phase convention is returning arm 2
minus returning arm 1 at the common beam splitter. All calculations are rational.
"""

import json
from fractions import Fraction as Q

from gravity.static_fields.finite_gravity import rational


def pulse(t):
    u = rational(t) / 2
    return 140 * u**3 * (1 - u) ** 3 if 0 <= u <= 1 else Q(0)


def pulse_rate(t):
    u = rational(t) / 2
    return 210 * u**2 * (1 - u) ** 2 * (1 - 2 * u) if 0 <= u <= 1 else Q(0)


def integrate(function, start, end):
    """Closed seven-node Newton–Cotes rule, exact through polynomial degree seven."""
    a, b = map(rational, (start, end))
    weights = (41, 216, 27, 272, 27, 216, 41)
    return (
        (b - a)
        * sum(w * function(a + (b - a) * i / 6) for i, w in enumerate(weights))
        / 840
    )


def response(arm, transverse):
    """Signed readout in two charts for an orthogonal equal-arm Michelson.

    transverse contains the xx, xy and yy coefficients. An identity matrix is
    an equal response control; plus and cross are the vacuum tensor inputs.
    """
    x, y = map(rational, arm)
    xx, xy, yy = map(rational, transverse)
    if x * x + y * y != 1:
        raise ValueError("The first arm must be a unit direction in the wave plane")
    first = xx * x * x + 2 * xy * x * y + yy * y * y
    second = xx * y * y - 2 * xy * x * y + yy * x * x
    projection = (first - second) / 2

    tt = projection * integrate(pulse, 0, 2) / 2
    moving_mirror = projection * pulse(1)
    outbound = -integrate(lambda t: t * pulse_rate(t), 0, 1)
    inbound = integrate(lambda t: (2 - t) * pulse_rate(t), 1, 2)
    propagation = projection * (outbound + inbound) / 2
    return dict(
        tt=tt,
        moving_mirror=moving_mirror,
        light_propagation=propagation,
        sum_in_second_chart=moving_mirror + propagation,
    )


def checks():
    for power in range(8):
        assert integrate(lambda t: t**power, 1, 2) == Q(2 ** (power + 1) - 1, power + 1)
    assert pulse(0) == pulse(2) == pulse_rate(0) == pulse_rate(2) == 0
    plus = (1, 0, -1)
    near = (Q(120, 169), Q(119, 169))
    turned = tuple(reversed(near))
    records = {}
    for name, direction, expected in (
        ("aligned", (1, 0), Q(1)),
        ("below_45_degrees", near, Q(239, 28561)),
        ("above_45_degrees", turned, -Q(239, 28561)),
    ):
        result = response(direction, plus)
        assert result["tt"] == result["sum_in_second_chart"] == expected
        assert result["moving_mirror"] == Q(35, 16) * expected
        assert result["light_propagation"] == -Q(19, 16) * expected
        assert response(direction, (1, 0, 1))["tt"] == 0
        records[name] = result

    # Rotate the empty coordinate axes while holding the physical preparation fixed.
    a, b = Q(3, 5), Q(4, 5)
    x, y = near
    changed_axes = (a * x + b * y, -b * x + a * y)
    changed_components = (a * a - b * b, -2 * a * b, b * b - a * a)
    assert response(changed_axes, changed_components) == records["below_45_degrees"]
    assert response(near, (0, 1, 0))["tt"] == Q(28560, 28561)
    return records


if __name__ == "__main__":
    print(json.dumps(checks(), indent=2, default=str))
