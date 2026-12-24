"""A lossless local shear port with one physical return path."""

from gravity.static_fields.finite_gravity import rational


def advance(incident, returning, reflection, transmission):
    x, m, r, k = map(rational, (incident, returning, reflection, transmission))
    if r * r + k * k != 1 or r == -1:
        raise ValueError(
            "Use a unit real scattering matrix with a regular steady limit"
        )
    return r * x + k * m, k * x - r * m


def delayed(signal, index, time, reflection):
    """Output at a point within clock interval index; no earlier perturbation at launch.

    signal(j,s) evaluates bin j, including its polynomial continuation to its
    endpoints. Time is in physical loop periods. The return route takes one period.
    """
    r = rational(reflection)
    if not -1 < r <= 1:
        raise ValueError("The calibrated lossless port requires -1 < r <= 1")
    now = r * signal(index, time)
    past = sum(
        (-r) ** (j - 1) * signal(index - j, time - j) for j in range(1, index + 1)
    )
    return now + (1 - r * r) * past
