"""Sound travel and photon diffusion on a supplied finite early-plasma history."""

from fractions import Fraction

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


def propagate(steps):
    """Each step gives conformal duration, sound speed and increase of diffusion length² per duration."""
    sound = variance = Fraction(0)
    for step in steps:
        duration, speed, diffusion = map(rational, step)
        if min(duration, speed, diffusion) < 0:
            raise ValueError(
                "The duration and both transport coefficients must be nonnegative."
            )
        sound += speed * duration
        variance += diffusion * duration
    return sound, variance


def damping_ratio_bounds(new_ruler, old_ruler):
    """Uniform faster history, fixed opacity, sound speed and endpoints."""
    k = rational(new_ruler) / rational(old_ruler)
    return root_bounds(1 / k, 10**14)
