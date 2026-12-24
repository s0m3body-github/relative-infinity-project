"""Finite equal-exterior sources with different rigid rotational inertia."""

from fractions import Fraction


def shell_monomial(powers):
    """Moment of six axis sites (1/15 each) and eight cube sites (3/40 each) on the unit sphere."""
    if len(powers) != 3 or any(k < 0 for k in powers):
        raise ValueError("Three nonnegative Cartesian powers are required")
    if any(k % 2 for k in powers):
        return Fraction(0)
    axes = sum(all(k == 0 for j, k in enumerate(powers) if j != i) for i in range(3))
    return axes * Fraction(2, 15) + Fraction(3, 5) * Fraction(1, 3) ** (
        sum(powers) // 2
    )


def spin_acceleration(radius):
    """Leading z acceleration in units GM/d³ with a unit dumbbell along x, initially at rest."""
    polar = 1 + 2 * Fraction(radius) ** 2 * shell_monomial((2, 0, 0))
    return 3 * Fraction(3, 5) * Fraction(4, 5) / polar
