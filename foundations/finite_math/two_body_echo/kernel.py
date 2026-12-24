"""A finite spherical mean-value test for a weak, additive, central potential."""

from gravity.static_fields.finite_gravity import rational


def grid_values(radii, values):
    r, u = list(map(rational, radii)), list(map(rational, values))
    if len(r) < 3 or len(r) != len(u) or r[0] <= 0 or r[1] <= r[0]:
        raise ValueError(
            "Supply at least three positive radii and their potential values"
        )
    step = r[1] - r[0]
    if any(y - x != step for x, y in zip(r, r[1:])):
        raise ValueError("The radial grid must have a constant positive spacing")
    return r, [x * y for x, y in zip(r, u, strict=True)]


def shell_average(radii, values, centre, half_cells):
    """External spherical average for piecewise affine p(s)=sK(s).

    The solid-angle weight is s ds/(2*r*R) with R the shell radius.
    Trapezoids integrate p exactly on each finite segment.
    """
    r, p = grid_values(radii, values)
    low, high = centre - half_cells, centre + half_cells
    if half_cells <= 0 or low < 0 or high >= len(p):
        raise ValueError("The entire external averaging interval must lie on the grid")
    twice_sum = p[low] + p[high] + 2 * sum(p[low + 1 : high])
    return twice_sum / (4 * half_cells * r[centre])


def linear_extension(radii, left_value, right_value):
    r = list(map(rational, radii))
    if len(r) < 2 or r[0] <= 0 or any(b <= a for a, b in zip(r, r[1:])):
        raise ValueError("Require increasing positive radii")
    p0, p1 = r[0] * rational(left_value), r[-1] * rational(right_value)
    return [(p0 + (p1 - p0) * (s - r[0]) / (r[-1] - r[0])) / s for s in r]


def maximum_error(radii, values):
    """Pointwise bound from worst second difference and the two fixed endpoints."""
    r, p = grid_values(radii, values)
    curvature = max(abs(p[i - 1] - 2 * p[i] + p[i + 1]) for i in range(1, len(p) - 1))
    return [curvature * i * (len(p) - 1 - i) / (2 * x) for i, x in enumerate(r)]
