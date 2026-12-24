"""Beat frequency of a symmetric pair of vacuum coupling capacitors.

Lengths are proper metres. Gamma is the axial derivative of the upward
potential gradient in s^-2. Frequencies are compared with a central clock.
"""

from fractions import Fraction
from math import ceil

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


C_LIGHT = 299792458


def integrated_lapse(left, right, gradient, acceleration=0):
    """Integral of 1 + (a*x + Gamma*x^2/2)/c^2 along one proper gap."""
    left, right, gradient, acceleration = map(
        rational, (left, right, gradient, acceleration)
    )
    if left >= right:
        raise ValueError("Gap endpoints must be ordered")
    check_points = [left, right]
    if gradient > 0 and left < -acceleration / gradient < right:
        check_points.append(-acceleration / gradient)
    if any(
        C_LIGHT**2 + acceleration * x + gradient * x * x / 2 <= 0 for x in check_points
    ):
        raise ValueError("A static gap needs positive lapse throughout")
    first = (right**2 - left**2) / 2
    second = (right**3 - left**3) / 3
    return right - left + (acceleration * first + gradient * second / 2) / C_LIGHT**2


def capacitance_ratio(
    distance, gap, gradient, *, compliance=0, acceleration=0, cuts=()
):
    """Central-clock parallel capacitance divided by its flat value.

    Each cut is a fraction of the physical gap and carries no surface charge.
    Compliance is the static relative plate displacement per unit stretching
    acceleration gradient, in s^2. Positive potential curvature compresses it.
    """
    distance, gap, gradient, compliance = map(
        rational, (distance, gap, gradient, compliance)
    )
    stretch_inverse = 1 + compliance * gradient
    if gap <= 0 or distance < 0 or compliance < 0 or stretch_inverse <= 0:
        raise ValueError("Require positive gap, stable support and nonnegative offset")
    width = gap / stretch_inverse
    if width >= 2 * distance:
        raise ValueError("Use spatially separated capacitors")
    fractions = [Fraction(0), *map(rational, cuts), Fraction(1)]
    if any(b <= a for a, b in zip(fractions, fractions[1:])):
        raise ValueError("Supply increasing internal cut fractions")
    ratio = Fraction(0)
    for center in (-distance, distance):
        edges = [center + (f - Fraction(1, 2)) * width for f in fractions]
        electrical_length = sum(
            integrated_lapse(a, b, gradient, acceleration)
            for a, b in zip(edges, edges[1:])
        )
        ratio += gap / (2 * electrical_length)
    return ratio


def slope(mode_ratio, distance, gap, compliance=0):
    """Derivative of fractional beat shift with respect to Gamma at zero."""
    r, d, s, chi = map(rational, (mode_ratio, distance, gap, compliance))
    if not 0 < r < 1 or not 0 < s < 2 * d or chi < 0:
        raise ValueError("Require a split doublet and two separate positive gaps")
    return r * (1 + r) / 2 * (chi - (d * d + s * s / 12) / (2 * C_LIGHT**2))


def beat_shift_bounds(mode_ratio, capacitance_factor, tolerance):
    """Enclose (beat - flat beat)/flat beat in the specified circuit."""
    r, factor, tol = map(rational, (mode_ratio, capacitance_factor, tolerance))
    if not 0 < r < 1 or factor <= 0 or tol <= 0:
        raise ValueError("Require a split doublet, positive capacitance and tolerance")
    odd_squared = 1 / (1 + (1 / r**2 - 1) * factor)
    scale = ceil(1 / (tol * (1 - r)))
    low, high = root_bounds(odd_squared, scale)
    interval = (r - high) / (1 - r), (r - low) / (1 - r)
    assert interval[1] - interval[0] <= tol
    return interval


def main():
    # The parent circuit's rational normal-mode example and illustrative geometry.
    r, d, s = map(Fraction, ("19/20", "0.01", "0.0001"))
    gamma, field_error = map(Fraction, ("-3.11e-6", "0.01e-6"))
    tolerance = Fraction("1e-48")
    cuts = [Fraction(1, 5), Fraction(2, 3)]
    geometric_time_squared = (d * d + s * s / 12) / (2 * C_LIGHT**2)
    assert r * (1 + r) / 2 == Fraction(741, 800)
    assert slope(r, d, s, 2 * geometric_time_squared) == -slope(r, d, s)

    intervals = []
    for distance, chi in ((d, 0), (d / 2, 0), (d, 2 * geometric_time_squared)):
        assert capacitance_ratio(distance, s, 0, compliance=chi) == 1
        factor = capacitance_ratio(distance, s, gamma, compliance=chi)
        assert factor == capacitance_ratio(
            distance, s, gamma, compliance=chi, cuts=cuts
        )
        if not chi:
            assert factor == 1 / (
                1 + gamma * (distance**2 + s * s / 12) / (2 * C_LIGHT**2)
            )
        lo, hi = beat_shift_bounds(r, factor, tolerance)
        intervals.append((lo, hi))
        sensitivity = slope(r, distance, s, chi)
        linear = gamma * sensitivity
        assert max(abs(lo - linear), abs(hi - linear)) < Fraction("1e-46")
        print(f"d = {float(distance):g} m, compliance = {float(chi):.6g} s^2")
        print(f"  fractional beat shift {float((lo+hi)/2):+.8e} (rounded)")
        print(f"  numerical enclosure width <= {float(tolerance):g}")
        print(
            f"  gradient-only linear uncertainty {float(abs(sensitivity)*field_error):.3g}"
        )

    outer, inner, flexible = intervals
    assert flexible[1] < 0 < inner[0] <= inner[1] < outer[0]
    min_error = (outer[0] - inner[1]) / 2
    assert min_error > Fraction("6.00e-28")
    print(f"  half the rigid-layout separation {float(min_error):.6g} (rounded)")
    excess_cycles = 10**6 * (outer[0] + outer[1]) / 2
    print(f"  excess rigid beat cycles in one second {float(excess_cycles):+.7g}")

    # Reversing the central acceleration exchanges the two parallel gaps.
    for a in (-10, 10):
        assert capacitance_ratio(d, s, gamma, acceleration=a, cuts=cuts) == (
            capacitance_ratio(d, s, gamma, acceleration=-a)
        )
        assert capacitance_ratio(d, s, 0, acceleration=a) == 1 / (
            1 - (a * d / C_LIGHT**2) ** 2
        )
    # Recover the original beat for a unit capacitance ratio.
    assert beat_shift_bounds(r, 1, Fraction(1, 1000)) == (0, 0)


if __name__ == "__main__":
    main()
