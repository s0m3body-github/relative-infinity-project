"""First-order clock counts for two additive ways mass could occupy nearby capacity."""

import json
from fractions import Fraction as F

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.compact_binary.strong_fall.moving_shell.study import stored
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational


def surface_load(shell_radius, clock_radius, power):
    """Uniform spherical average of 1/distance**power, in wide-shell radius units."""
    radius, r = map(rational, (shell_radius, clock_radius))
    if radius <= 0 or r < 0 or power not in (1, 2):
        raise ValueError("Use a positive shell radius, nonnegative station radius and power 1 or 2.")
    if power == 1:
        return I(1 / max(radius, r))
    if r == 0:
        return I(1 / radius**2)
    if r == radius:
        raise ValueError("The inverse-square surface integral diverges on an ideal thin wall.")
    factor = 2 * r * radius
    ratio = (radius + r) / abs(radius - r)
    bounds = log_interval(ratio, factor * F(1, 10**22))
    return I(bounds["low"] / factor, bounds["high"] / factor)


def experiment():
    rules = {}
    for name, power in (("inverse_distance", 1), ("inverse_square", 2)):
        states = {}
        for size, radius in (("wide", F(1)), ("tight", F(1, 2))):
            load = {site: surface_load(radius, r, power) for site, r in (
                ("centre", 0), ("halfway", radius / 2),
                ("nine_tenths", 9 * radius / 10), ("friend", 2),
            )}
            # Identical static clocks: received pulses per friend's cycle are
            # 1 + epsilon*(load_friend - load_emitter) at first order.
            states[size] = dict(loads=load, centre_per_friend_shift_per_epsilon=load["friend"] - load["centre"])
        change = (states["tight"]["centre_per_friend_shift_per_epsilon"]
                  - states["wide"]["centre_per_friend_shift_per_epsilon"])
        rules[name] = dict(**states, tight_minus_wide_counts_per_epsilon=change)
    return dict(preparation="same shell mass; radii 1 and 1/2; fixed outer station at 2",
                normalization="epsilon is the wide-shell central fractional slowdown relative to infinity",
                rules=rules)


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, default=stored))
