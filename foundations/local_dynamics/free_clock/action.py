"""Nonlinear hinge action for a material clock with fixed outer edge intervals."""

import cmath as cm
import json
from fractions import Fraction as F
from math import acos, pi, sqrt
from .refinement import field, root


def composition_defect():
    """Two equal single-sided turns, area one. Both results are exact."""
    sin, cos = F(3, 5), F(4, 5)
    sinh, cosh = F(9, 40), F(41, 40)
    return 2 * sin * (1 - cos), 2 * sinh * (cosh - 1)


def correction(a, x=None, cut=False):
    """Scalar beyond Regge. The original, fixed external boundary is common."""
    if x is None:
        s = 1 - a / 4
        area = cm.sqrt(-a * s) / 2
        hinges = 4
    else:
        d = (a + x - 1) / 2
        s = x - d * d / a
        area = cm.sqrt(d * d - a * x) / 2
        hinges = 8
    deficit = 2 * pi - 3 * cm.acos((s - 4) / (2 * s - 4))
    total = hinges * area * (cm.sin(deficit) - deficit)
    if x is None:
        return total
    u = x - 4
    v = a - 2 * d * d / (x + u)
    w = x - 2 * u * u / (x + u)
    boost = -4 * cm.asinh(d * (1 - 2 * u / (x + u)) / cm.sqrt(-v * w))
    spatial = cm.sqrt(8 * (4 * x - 8)) / 4
    pieces = 2 if cut else 1
    return total + 6 * spatial * (pieces * cm.sinh(boost / pieces) - boost)


def balance(a, x, lam, mu, cut=False):
    # Complex-step derivatives of the explicit scalar, on the real regular chart.
    h = 1e-20
    da, dx = field(a, x, lam, mu, "Regge")
    return (
        da + correction(a + 1j * h, x, cut).imag / h,
        dx + correction(a, x + 1j * h, cut).imag / h,
    )


def coarse(q, lam, mu):
    s = 1 - q / 4
    d = 2 * pi - 3 * acos((s - 4) / (2 * s - 4))
    area_prime = (q / 2 - 1) / (4 * sqrt(-q * s))
    volume = 8 * sqrt(-q * (3 * s - 8)) / 12
    vol_prime = volume * (5 + 1.5 * q) / (2 * (-q) * (3 * s - 8))
    return (
        4 * area_prime * d
        + correction(q + 1e-20j).imag / 1e-20
        - lam * vol_prime
        + 4 * pi * mu / sqrt(-q)
    )


def comparison():
    q0, mu = -33 / 4, 1 / 25
    a0 = q0 / 4
    lam = coarse(q0, 0, 0) / (coarse(q0, 0, 0) - coarse(q0, 1, 0))
    from .radial_bound import certificate as radial_certificate
    from .mass_bound import certificate

    cap = certificate()
    if F(cap["mass_upper"]) >= F(1, 25):
        raise ArithmeticError("Mass enclosure too wide to classify the requested clock")
    # A smaller control load on the continuous four-cell branch.
    lo, hi = q0, -8.19
    for _ in range(50):
        q = (lo + hi) / 2
        if coarse(q, lam, 0.001) > 0:
            lo = q
        else:
            hi = q
    assert abs(coarse(q, lam, 0.001)) < 1e-12

    def cut_branch(guess):
        x0, l = root(lambda x, l: balance(a0, x, l, 0, True), guess)
        start = a0, x0
        residuals = list(balance(a0, x0, l, 0, True))
        for j in range(1, 41):
            start = root(lambda a, x: balance(a, x, l, j / 1000, True), start)
            residuals.extend(balance(*start, l, j / 1000, True))
        a, x = start
        trial = root(lambda a, x: balance(a, x, l, mu, True), (a - 0.003, x + 0.003))
        return dict(
            empty=2 * sqrt(-a0),
            loaded=2 * sqrt(-a),
            lambda_empty=l,
            empty_radial=x0,
            loaded_half_squared=a,
            loaded_radial=x,
            restart_difference=abs(2 * sqrt(-trial[0]) - 2 * sqrt(-a)),
            max_residual=max(map(abs, residuals)),
        )

    return dict(
        four=dict(
            empty=sqrt(-q0),
            loaded=None,
            mass_requested=mu,
            mass_upper=cap["mass_upper"],
            intervals=cap["boxes"],
            lambda_empty=lam,
            control_mass=0.001,
            control_loaded=sqrt(-q),
        ),
        eight_uncut=radial_certificate(),
        cut_positive_volume=cut_branch((3.01, 0.16)),
        cut_negative_volume=cut_branch((2.875, -1.56)),
    )


if __name__ == "__main__":
    print(json.dumps(comparison(), indent=2))
