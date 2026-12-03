"""Numerical evaluation of elapsed proper time and of the reduced boundary action."""

from math import fsum, pi, sqrt

from .layers import bend, density, rates, response
from .study import EMPTY, GAUSS


def bisect(fn, left, right):
    if fn(left) > 0 or fn(right) < 0:
        raise ValueError("The chosen endpoints do not bracket an increasing root")
    for _ in range(56):
        middle = (left + right) / 2
        if middle == left or middle == right:
            break
        if fn(middle) < 0:
            left = middle
        else:
            right = middle
    return (left + right) / 2


def integrate(fn, start, end, panels):
    step = (end - start) / panels
    return step * fsum(
        w * fn(start + (i + t) * step) for i in range(panels) for t, w in GAUSS
    )


def at_radius(x, lam, mu):
    return bisect(
        lambda s: density(s, lam) - 2 * (s - x) * response(s, lam) - 8 * pi * mu,
        2.85,
        3.28,
    )


def clock(lam, mu, panels=72):
    speed = sqrt(at_radius(1, lam, mu) - 1)

    def rate(v):
        z = v * v
        s = bisect(
            lambda y: density(y, lam) - 2 * z * response(y, lam) - 8 * pi * mu,
            2.85,
            3.28,
        )
        h, hp, k = rates(s, lam)
        return 1 - 2 * h / (k + h - 2 * z * hp)

    return 2 * integrate(rate, 0, speed, panels)


def leg(x0, x1, lam, mu, orientation=1, panels=12):
    """Action and time on a monotone leg with nonzero radial velocity.

    The mass-independent zero of cut momentum is at signed speed
    sqrt(max(3-x, 0)). It cancels between consecutive segments.
    """
    if orientation not in (-1, 1) or orientation * (x0 - x1) <= 0:
        raise ValueError("Order the endpoints along the oriented ray")

    def velocity(x):
        return orientation * sqrt(at_radius(x, lam, mu) - x)

    def momentum(x):
        u = velocity(x)
        reference = orientation * sqrt(max(3 - x, 0))
        return u * response(x + u * u, lam) - bend(x, reference, u)

    action = -integrate(momentum, x0, x1, panels)
    duration = -integrate(lambda x: 1 / (2 * velocity(x)), x0, x1, panels)
    return action, duration


def family():
    lam = bisect(lambda c: clock(c, 0) - EMPTY, 0.125, 0.135)
    return dict(
        lambda_empty=lam,
        clocks=[
            dict(mass_length=mu, clock=clock(lam, mu))
            for mu in (0, 0.001, 0.01, 0.02, 0.03, 0.04)
        ],
    )


if __name__ == "__main__":
    import json

    print(json.dumps(family(), indent=2))
