"""Exterior forces under spherical redistribution on a finite radial grid."""

from foundations.finite_math.two_body_echo.kernel import grid_values, linear_extension
from gravity.static_fields.finite_gravity import rational


def force_equivalent_table(radii, left_value, right_value, one_cell_shift):
    """Reconstruct the table from two boundary values and a constant shell offset."""
    radii = list(radii)
    r, _ = grid_values(radii, [0] * len(radii))
    spacing = r[1] - r[0]
    quadratic = 2 * rational(one_cell_shift) / (3 * spacing**2)
    remaining = linear_extension(
        r,
        rational(left_value) - quadratic * r[0] ** 2,
        rational(right_value) - quadratic * r[-1] ** 2,
    )
    return [v + quadratic * x**2 for x, v in zip(r, remaining, strict=True)]


def release_coefficient(
    total_mass, first_radius, first_accel, second_radius, second_accel
):
    """Infer the linear pair-force coefficient from two isolated relative release accelerations."""
    m, r, a, s, b = map(
        rational, (total_mass, first_radius, first_accel, second_radius, second_accel)
    )
    if min(m, r, s) <= 0 or r == s:
        raise ValueError(
            "Use positive total mass and two distinct positive separations"
        )
    return (s**2 * b - r**2 * a) / (m * (s**3 - r**3))
