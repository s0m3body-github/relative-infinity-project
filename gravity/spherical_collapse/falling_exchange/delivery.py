"""A finite-size guarantee for a detectable period-two pulse at the distant receiver."""

from fractions import Fraction as F

from gravity.spherical_collapse.exterior.interval import I


def certificate(surface):
    """Transport a compact envelope from just outside the late emitter to a radius-100 detector."""
    width = F(1, 256)
    if not F(1, 2) < surface.low <= surface.high < 1:
        raise ValueError(
            "This launch requires an exposed exterior below the nominal horizon."
        )
    fastest = 1 + 1 / I(surface.low).sqrt()
    launch = I(surface.low + width / 4, surface.high + fastest.high * 5 * width / 4)
    if launch.high >= 1:
        raise ValueError(
            "This particular compact preparation extends beyond the nominal horizon."
        )
    receiver = I(100 + width / 4, 100 + F(11, 10) * 5 * width / 4)
    # B=[4y(1-y)]^4 on [0,1]. Its first three derivatives in optical time.
    b1, b2, b3 = 16 / width, 224 / width**2, 2688 / width**3
    f1 = 1 + b1
    f2 = 6 + 4 * b1 + b2
    f3 = 49 + 37 * b1 + 9 * b2 + b3
    third = F(22, 8) + F(15, 4) * f1 + 3 * f2 + 3 * f3
    norm_floor = I(width * F(3, 4) ** 8 / 12).sqrt().low
    # T<100; sqrt(total grid length with endpoints)<11 on [1/2,102].
    divisions = 1
    while True:
        h = F(1, divisions)
        discretization = 100 * 11 * h * h * third / (6 * norm_floor)
        if h <= width / 4 and discretization < F(1, 20):
            break
        divisions *= 2
    slots = 1
    while F(600 * divisions, slots) >= F(1, 20):
        slots *= 2
    load_error = F(600 * divisions, slots)
    return {
        "cells_per_Rs": divisions,
        "slots_per_bank": slots,
        "launch_radius": launch,
        "receiver_radius": receiver,
        "relative_spatial_error": discretization,
        "relative_occupancy_error": load_error,
        "delivery_probability_low": 1 - (discretization + load_error) ** 2,
    }
