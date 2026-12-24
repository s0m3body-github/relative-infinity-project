"""Local light charges on the two radial branches of an untrapped sphere."""

from gravity.static_fields.finite_gravity import rational


def light_charge(direction, frequency, radial_speed, radial_gradient):
    """Signed outward area advance per affine interval, normalized by the clock."""
    if direction not in (-1, 1):
        raise ValueError("A radial ray must be ingoing or outgoing.")
    frequency, speed, gradient = map(
        rational, (frequency, radial_speed, radial_gradient)
    )
    if frequency <= 0 or gradient <= abs(speed):
        raise ValueError("Require positive frequency in the untrapped exterior.")
    return frequency * (gradient + direction * speed)


def transfer(direction, frequency, start, end):
    """Frequency at the next relay under empty-link conservation of this charge."""
    return light_charge(direction, frequency, *start) / light_charge(direction, 1, *end)


def null_hessians(h00, h01, h11):
    """Return Hess R on the outward and inward unit-frequency directions."""
    return h00 + 2 * h01 + h11, h00 - 2 * h01 + h11
