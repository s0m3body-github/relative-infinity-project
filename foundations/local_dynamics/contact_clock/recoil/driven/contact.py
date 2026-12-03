"""A driven compact stress with three finite energy reservoirs and two local links."""

from fractions import Fraction as Q

from .echo import clock
from .recoil_bound import error_budget
from .source import CENTER, A, profile

HALF_WIDTH = Q(20, 99)
DISTANCE = Q(101, 99)  # Clock to either end, in empty arm lengths.
RESPONSE = Q(1, 64) * A**3


def resolved_news(u, mu):
    """Extra angular wave amplitude derivative from the finite driven links."""
    if abs(mu) > 1:
        raise ValueError("Direction cosine must be in [-1,1]")
    time = u - HALF_WIDTH
    half_delay = mu * HALF_WIDTH
    if half_delay:
        average = (
            profile(time + half_delay, 1)
            - 2 * profile(time, 1)
            + profile(time - half_delay, 1)
        ) / half_delay**2
    else:
        average = profile(time, 3)
    return (1 - mu**2) * RESPONSE * average


def finite_contact():
    """Full returning gate sees the enclosed energy distribution through two moments."""
    b, r = HALF_WIDTH, DISTANCE
    assert r**2 == 1 + b**2
    weights = tuple(Q(i) / b**2 for i in (1, -2, 1))
    potential = -2 / (r * (r + 1))
    gradient = 2 * (r**2 + r + 1) / (r**3 * (r + 1))
    delay = CENTER + b  # A local signal reaches even the farthest reservoir.
    shift = -RESPONSE * (potential + (2 - delay) * gradient)
    low, high = clock()["bounds"]
    recoil_error = error_budget(Q(1, 10**9))["clock_bound"]
    return {
        "half_width": b,
        "signal_delay": b,
        "reservoir_weights": weights,
        "echo_change": shift,
        "leading_bounds": [low + shift, high + shift],
        "lower_at_fixed_recoil": low + shift - recoil_error,
        "upper_at_fixed_recoil": high + shift + recoil_error,
        "minimal_lower_at_fixed_recoil": low - recoil_error,
        "complete_broadside_gate_change": RESPONSE * (profile(1, 1) - profile(0, 1)),
        "extra_news_at_time_1_over_2_direction_1_over_3": resolved_news(
            Q(1, 2), Q(1, 3)
        ),
    }
