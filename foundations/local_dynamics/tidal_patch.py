"""Finite transport and a one-clock encounter in a prescribed vacuum wave patch."""

from fractions import Fraction as F

from gravity.field_equations.hajduch import pi_bounds
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


def tidal_action(plus, cross, arm):
    """Transverse acceleration per unit affine length squared in the central frame."""
    a, b = map(rational, (plus, cross))
    x, y = map(rational, arm)
    return (a * x + b * y, b * x - a * y)


def transport(vector, increment):
    """Action of an oriented link on null-frame components (w,x,y,z)."""
    w, x, y, z = map(rational, vector)
    bx, by = map(rational, increment)
    return (
        w,
        x + w * bx,
        y + w * by,
        z + bx * x + by * y + w * (bx * bx + by * by) / 2,
    )


def rectangle(plus, cross, arm, span):
    """Transport increments on the outward, forward, return and backward sides."""
    acceleration = tidal_action(plus, cross, arm)
    increment = tuple(rational(span) * a for a in acceleration)
    zero = (0, 0)
    return (zero, increment, zero, zero)


def around(vector, links):
    for increment in links:
        vector = transport(vector, increment)
    return vector


def loop_record(links):
    """Screen part of (H-H⁻¹)/2 on the central unit four-velocity."""
    central = (1, 0, 0, F(1, 2))
    forward = around(central, links)
    reverse = around(central, [(-bx, -by) for bx, by in reversed(links)])
    return tuple((forward[i] - reverse[i]) / 2 for i in (1, 2))


def recover_wave(arm, span, record):
    """Invert one two-component loop record assuming symmetric traceless curvature."""
    x, y = map(rational, arm)
    bx, by = map(rational, record)
    denominator = rational(span) * (x * x + y * y)
    if not denominator:
        raise ValueError("A loop requires a nonzero arm and span.")
    return ((x * bx - y * by) / denominator, (y * bx + x * by) / denominator)


def encounter(plus, cross, length_per_cycle, tolerance):
    """Bound cycles to first encounter for initially parallel fall on the focusing eigenaxis."""
    a, b, length, tol = map(rational, (plus, cross, length_per_cycle, tolerance))
    if length <= 0 or tol <= 0:
        raise ValueError(
            "Reference length per cycle and absolute tolerance must be positive."
        )
    norm_squared = a * a + b * b
    if norm_squared == 0:
        return None
    scale = 16
    while True:
        k_min, k_max = root_bounds(norm_squared, scale)
        frequency_min = root_bounds(k_min, scale)[0]
        frequency_max = root_bounds(k_max, scale)[1]
        if frequency_min > 0:
            pi_min, pi_max = pi_bounds(scale)
            lo = pi_min / (2 * length * frequency_max)
            hi = pi_max / (2 * length * frequency_min)
            if hi - lo <= tol:
                return lo, hi
        scale *= 2


def free_fall_step(separation, slope, curvature, span):
    """Symmetric finite endpoint rule on one principal axis, with slope dX/du."""
    x, p, k, h = map(rational, (separation, slope, curvature, span))
    t = h * h * k / 4
    if t == 1:
        raise ValueError("Singular finite step on the stretching axis.")
    return (((1 + t) * x + h * p) / (1 - t), (h * k * x + (1 + t) * p) / (1 - t))


def checks():
    a, b = F(-7, 100), F(6, 25)
    span = F(2, 5)
    arm = (F(1, 2), F(1, 2))
    other = (F(-1, 2), 1)
    links = rectangle(a, b, arm, span)
    record = loop_record(links)
    inferred = recover_wave(arm, span, record)
    assert record == (F(17, 500), F(31, 500))
    assert inferred == (a, b)
    predicted = tuple(span * entry for entry in tidal_action(*inferred, other))
    assert (
        predicted
        == loop_record(rectangle(a, b, other, span))
        == (F(11, 100), F(-1, 50))
    )
    parallel = rectangle(a, b, arm, span / 2)
    assert loop_record(parallel + parallel) == record
    reverse = [(-x, -y) for x, y in reversed(links)]
    assert loop_record(reverse) == tuple(-entry for entry in record)
    vector = (2, 1, -3, F(7, 5))
    w, x, y, z = around(vector, links)
    assert x * x + y * y - 2 * w * z == 10 - 4 * F(7, 5)
    assert around((w, x, y, z), reverse) == vector

    # A rational rotation of the two physical screen axes also rotates the output.
    def rotate(v):
        x, y = v
        return ((3 * x - 4 * y) / 5, (4 * x + 3 * y) / 5)

    aligned = (F(1, 4), 0)
    arm_before = (F(1, 3), F(-2, 7))
    rotated = loop_record(rectangle(a, b, rotate(arm_before), span))
    assert rotated == rotate(loop_record(rectangle(*aligned, arm_before, span)))
    for axis, eigenvalue in [
        ((F(3, 5), F(4, 5)), F(1, 4)),
        ((F(-4, 5), F(3, 5)), F(-1, 4)),
    ]:
        assert tidal_action(a, b, axis) == tuple(eigenvalue * i for i in axis)

    # A frame change at each intermediate corner cancels on the closed path.
    corner_frames = [(0, 0), (1, 0), (-1, 2), (F(1, 3), -1), (0, 0)]
    reframed = [
        tuple(step[k] + end[k] - start[k] for k in range(2))
        for step, start, end in zip(links, corner_frames, corner_frames[1:])
    ]
    assert loop_record(reframed) == record

    # Opposite ordered pulses give the same integrated loop records and different fall.
    k = F(1, 4)
    assert loop_record(rectangle(k, 0, arm, 1) + rectangle(-k, 0, arm, 1)) == (0, 0)
    assert loop_record(rectangle(-k, 0, arm, 1) + rectangle(k, 0, arm, 1)) == (0, 0)
    focus = free_fall_step(1, 0, -k, 1)
    stretch = free_fall_step(1, 0, k, 1)
    first_focus = free_fall_step(*focus, k, 1)
    first_stretch = free_fall_step(*stretch, -k, 1)
    assert (first_focus[0], first_stretch[0]) == (F(191, 255), F(319, 255))
    assert free_fall_step(*focus, -k, -1) == (1, 0)
    refined = free_fall_step(*free_fall_step(1, 0, -k, F(1, 2)), -k, F(1, 2))
    assert refined != focus
    print("Two ordered histories, final separations:", first_focus[0], first_stretch[0])

    tol = F(1, 10**9)
    lo, hi = encounter(*inferred, 1, tol)
    assert F("3.141592653") < lo <= hi < F("3.141592654")
    assert encounter(*aligned, 1, tol) == (lo, hi)
    assert encounter(0, 0, 1, tol) is None
    # Non-square curvature, and the inverse scaling of accumulated cycles.
    one = encounter(F(1, 7), F(1, 9), 1, tol)
    two = encounter(F(1, 7), F(1, 9), 2, tol / 2)
    assert one == tuple(2 * endpoint for endpoint in two)
    print("First loop record:", record, "\nRecovered (+,×):", inferred)
    print("Second loop, predicted and transported:", predicted)
    print("Exact first-contact enclosure in cycles:", lo, hi)
    print("Outward decimal enclosure: [3.141592653, 3.141592654] cycles")
    print("Flat patch with the same central clock history: no contact.")


if __name__ == "__main__":
    checks()
