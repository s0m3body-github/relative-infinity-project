"""Leading gravitational work of two material clocks in an empty radar chart."""

from fractions import Fraction as Q
from gravity.static_fields.finite_gravity import rational


def triple(values):
    result = tuple(map(rational, values))
    if len(result) != 3:
        raise ValueError("A local direction or velocity needs three components")
    return result


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def velocity(values, maximum=1):
    v = triple(values)
    square = dot(v, v)
    if square >= 1 or square > maximum**2:
        raise ValueError("Velocity lies outside the specified material domain")
    return v


def weight(a, b, rule="relative"):
    """Proper-time pair weight. The two inputs are velocities in units of c."""
    a, b = velocity(a), velocity(b)
    ga2 = 1 / (1 - dot(a, a))
    gb2 = 1 / (1 - dot(b, b))
    if rule == "relative":
        return 2 * ga2 * gb2 * (1 - dot(a, b)) ** 2 - 1
    if rule == "external":
        return (2 * ga2 - 1) * (2 * gb2 - 1)
    raise ValueError("Choose relative motion or the external reference")


def current_strength(rule):
    """Recover the mixed velocity coefficient from a finite sign reversal.

    For collinear ±z the relative-weight difference is exactly
    8 z²/(1-z²)². The externally referenced weights agree for both signs.
    """
    z = Q(1, 3)
    v = (z, 0, 0)
    difference = weight(v, (-z, 0, 0), rule) - weight(v, v, rule)
    return difference * (1 - z * z) ** 2 / (2 * z * z)


def guide_motion(wave_energy, tension_energy, direction_cosine):
    """Coefficients of V²/2 in the translating fixed-occupation guide action, c=1."""
    ew, et, cosine = map(rational, (wave_energy, tension_energy, direction_cosine))
    if min(ew, et) <= 0 or abs(cosine) > 1:
        raise ValueError("Use positive rest energies and a physical direction cosine")
    return ew * (1 + cosine**2), et * (1 - cosine**2)


def inertia(material, pairs, axis, rule="relative"):
    """Directional inertia of weak point pairs whose static support balances stress.

    Energies and inertias use c=1. Each pair supplies its positive binding
    magnitude and unit direction. Returned terms are through first binding order.
    """
    material = rational(material)
    axis = triple(axis)
    if dot(axis, axis) != 1:
        raise ValueError("Momentum must be projected on a unit axis")
    binding = stress = Q(0)
    for magnitude, direction in pairs:
        magnitude, direction = rational(magnitude), triple(direction)
        if magnitude < 0 or dot(direction, direction) != 1:
            raise ValueError("Use positive binding work and unit pair directions")
        binding += magnitude
        stress += magnitude * dot(direction, axis) ** 2
    if material <= binding:
        raise ValueError("The chosen source needs positive total work")
    k = current_strength(rule)
    interaction = (7 - 2 * k) * binding - stress
    return dict(
        rest_work=material - binding,
        support_stress=stress,
        interaction=interaction,
        inertia=material + stress + interaction,
    )
