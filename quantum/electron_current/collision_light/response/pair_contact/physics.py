"""Equal-position angular algebra and finite feasibility tests for the measured counts."""

from itertools import combinations
from math import pi, sqrt
from ...angular import cg


def angular_factor(atom_l, projectile_l, total):
    """Coefficient of Y_LM in the product of coupled harmonics at equal directions."""
    return sqrt(
        (2 * atom_l + 1) * (2 * projectile_l + 1) / (4 * pi * (2 * total + 1))
    ) * cg(atom_l, 0, projectile_l, 0, total)


def spin_density(spin, amplitude):
    if spin not in (0, 1):
        raise ValueError("Two electrons have singlet or triplet spin")
    return 2 * abs(amplitude) ** 2 if spin == 0 else 0.0


def optical_window(summed, ratio, shape):
    """All positive Q allowed by S=(1+s/p)(p/Q)Q on the supplied marginal intervals."""
    if (
        any(a > b for a, b in (summed, ratio, shape))
        or min(summed[0], ratio[0]) < 0
        or shape[0] <= 0
    ):
        raise ValueError(
            "Ordered physical bands with a positive normalized 2p count are required"
        )
    return summed[0] / ((1 + ratio[1]) * shape[1]), summed[1] / (
        (1 + ratio[0]) * shape[0]
    )


def intersections(c, r, d, s):
    difference = d - c
    distance = abs(difference)
    if distance == 0 or distance > r + s + 1e-14 or distance < abs(r - s) - 1e-14:
        return []
    along = (distance**2 + (r - s) * (r + s)) / (2 * distance)
    height = sqrt(max(0, (r - along) * (r + along)))
    unit = difference / distance
    return [c + unit * (along + 1j * height), c + unit * (along - 1j * height)]


def witness(annuli, tolerance=1e-13):
    """A closed feasible region contains a boundary vertex or a whole boundary circle."""
    if not annuli:
        return 0j
    if any(lo > hi or hi < 0 for _, lo, hi in annuli):
        return None
    circles = [(c, r) for c, a, b in annuli for r in (max(0, a), b)]
    candidates = [c + r for c, r in circles]
    for (c, r), (d, s) in combinations(circles, 2):
        candidates.extend(intersections(c, r, d, s))
    return next(
        (
            z
            for z in candidates
            if all(
                lo - tolerance <= abs(z - c) <= hi + tolerance for c, lo, hi in annuli
            )
        ),
        None,
    )
