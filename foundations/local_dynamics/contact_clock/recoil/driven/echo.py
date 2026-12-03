"""The drive-on minus drive-off proper return time in units G E/c^5 (E per beam)."""

from fractions import Fraction as Q

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.static_fields.finite_gravity import rational

from .source import (
    CENTER,
    START,
    WIDTH,
    A,
    cumulative,
    cumulative_moment,
    moment,
    polynomial_integral,
    profile,
)

R = Q(25, 24)  # sqrt(1+A*A)
B = A + R


def rational_terms(tau, separation=A, radius=R):
    """Parts for a unit emission at tau. The logs are common to every emission."""
    arrival = separation + radius
    u = 2 - tau
    k = 3 - tau
    v = u - arrival
    d = u - 1
    e1 = 1 / radius - separation / radius**2
    e2 = -separation / radius**3
    e1_prime = -1 / radius**3 + 2 * separation / radius**4
    e2_prime = 3 * separation / radius**5
    b_prime = 1 / radius
    light = 4 * ((k - separation) * (1 / radius - 1) / separation + separation / radius)
    clock = -2 * (-d + e1 * v + e2 * v * v / 2)
    motion = -2 * (
        d
        + d * d / 2
        + 2 * (u * (b_prime / arrival - 1) - (b_prime - 1))
        + e1_prime * v * v / 2
        - e1 * v * b_prime
        + e2_prime * v**3 / 6
        - e2 * v * v * b_prime / 2
    )
    return light, clock, motion


def clock(tidal_contact=0, drive=True, tolerance=Q(1, 10**13)):
    eta = rational(tidal_contact)
    if not drive:
        return {"bounds": (Q(0), Q(0))}
    parts = [
        polynomial_integral(
            lambda t, i=i: profile(t) * rational_terms(t)[i], START, START + WIDTH, 11
        )
        for i in range(3)
    ]
    correction = eta * A**3 * (-5 + 3 * moment(1))
    logarithm = log_interval(2 / ((1 + R) * B), rational(tolerance) / 4)
    base = sum(parts) + correction
    return {
        "bounds": (base + 4 * logarithm["low"], base + 4 * logarithm["high"]),
        "rational_light_clock_motion": parts,
        "log_argument": 2 / ((1 + R) * B),
        "tidal_contact_addition": correction,
        "emission_moments": [moment(k) for k in range(4)],
    }


def vacuum_cut(terms=24):
    """Harmonic-gauge field momentum on a transverse vacuum cut before the clock responds."""
    y = Q(7, 18)
    r = Q(35, 72)
    t = Q(7, 8)
    distance = t - CENTER
    ratio = (WIDTH / 2) / distance
    estimate = sum(
        (k + 1) * moment(k, CENTER) / distance ** (k + 2) for k in range(terms + 1)
    )
    tail = (
        ratio ** (terms + 1)
        * (terms + 2 - (terms + 1) * ratio)
        / (distance * (1 - ratio)) ** 2
    )
    static_gradient = -2 / y**2 - 2 * y / r**3  # central mass 2m, each end mass m
    stress = 2 * static_gradient / y**2
    values = [4 * static_gradient * x for x in (estimate - tail, estimate + tail)]
    return {
        "time": t,
        "radius": y,
        "density": (min(values), max(values)),
        "traction": stress,
        "integrated_traction_41_over_48_to_7_over_8": stress / 48,
    }


def centroid_bound(cells):
    """Second-order bound for replacing each bin by its energy centroid."""
    if type(cells) is not int or cells <= 0:
        raise ValueError("Use a positive number of emission bins")
    nodes = [sum(rational_terms(START + WIDTH * Q(i, 3))) for i in range(4)]
    d2 = nodes[2] - 2 * nodes[1] + nodes[0]
    d3 = nodes[3] - 3 * nodes[2] + 3 * nodes[1] - nodes[0]
    # The second derivative in normalized width s is affine; extremes are endpoints.
    second = 9 * max(abs(d2 - d3), abs(d2 + 2 * d3))
    return second / (8 * cells**2)


def binned_rational(cells):
    if type(cells) is not int or cells <= 0:
        raise ValueError("Use a positive number of emission bins")
    total = Q(0)
    for i in range(cells):
        a, b = START + WIDTH * Q(i, cells), START + WIDTH * Q(i + 1, cells)
        weight = cumulative(b) - cumulative(a)
        centroid = (cumulative_moment(b, 1) - cumulative_moment(a, 1)) / weight
        total += weight * sum(rational_terms(centroid))
    return total


def third_witness():
    centers = [Q(i, 32) for i in (5, 7, 9, 11)]
    weights = (Q(1, 4), Q(-3, 4), Q(3, 4), Q(-1, 4))
    return {
        "centers": centers,
        "signed_weights": weights,
        "moment_differences": [
            sum(w * x**k for w, x in zip(weights, centers)) for k in range(4)
        ],
        "reading_difference": sum(
            w * sum(rational_terms(x)) for w, x in zip(weights, centers)
        ),
    }
