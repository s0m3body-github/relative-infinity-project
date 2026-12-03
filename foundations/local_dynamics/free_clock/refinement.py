"""Re-solve the halved timelike edge with its four new radial edges independently varied."""

from fractions import Fraction as F
from math import acos, asinh, pi, sin, sinh, sqrt

from .volume import loaded_clock, volume_audit


def midpoint_weights(x):
    """Two independent evaluations of W², and det[d(deficit,boost)/d(a,x)]²."""
    from gravity.static_fields.finite_gravity import rational

    x = rational(x)
    a, d = 1 - x, F(8)
    if a >= 0 or 3 * x <= d:
        raise ValueError("Use a regular timelike midpoint with a positive spatial link")
    u = x - d / 2
    z = u / (x + u)
    dz = (d / 2) / (x + u) ** 2
    delta_x_squared = 9 * dz**2 / (1 - z**2)
    darea_da_squared = x * x / (16 * (-a * x))
    boost_a_squared = 4 * (1 - 2 * u / (x + u)) ** 2 / (-a * (x - 2 * u**2 / (x + u)))
    darea_dx_squared = d / (4 * (4 * x - d))
    return (
        64 * darea_da_squared * delta_x_squared,
        36 * darea_dx_squared * boost_a_squared,
        delta_x_squared * boost_a_squared,
    )


def curl_squared():
    """Exact (d_x R_a - d_a R_x)^2 at a=-33/16, x=49/16; its sign is positive."""
    x = F(49, 16)
    z = (x - 4) / (2 * x - 4)
    cos_deficit = 4 * z**3 - 3 * z
    wt, ws, _ = midpoint_weights(x)
    assert wt == ws
    return wt * (1 - cos_deficit) ** 2


def field(a, x, lam, mu, law):
    """Two sums of interior edge residuals at boundary b=1, d=8."""
    d = 8.0
    cross = (a + x - 1) / 2
    s = x - cross**2 / a
    z = (s - d / 2) / (2 * s - d / 2)
    deficit = 2 * pi - 3 * acos(z)
    u = x - d / 2
    # Minkowski inner product of projected tip and third ring vertex, normalized.
    ax = a - 2 * cross**2 / (x + u)
    xx = x - 2 * u * u / (x + u)
    tilt = cross * (1 - 2 * u / (x + u)) / sqrt(-ax * xx)
    boost = -4 * asinh(tilt)
    if law == "Hajduch":
        kt, ks = sin(deficit), sinh(boost)
    elif law == "Regge":
        kt, ks = deficit, boost
    else:
        raise ValueError("Specify the Hajduch or Regge hinge response")
    va = -cross / a + cross**2 / a**2
    vx = 1 - cross / a
    volume = d / 6 * sqrt(-a * (3 * s - d))
    grad_a = volume / 2 * (1 / a + 3 * va / (3 * s - d))
    grad_x = volume / 2 * 3 * vx / (3 * s - d)
    area_factor = 4 * sqrt(cross * cross - a * x)
    return (
        8 * (cross - x) / area_factor * kt - lam * grad_a + 8 * pi * mu / sqrt(-a),
        8 * (cross - a) / area_factor * kt
        + 3 * d / sqrt(d * (4 * x - d)) * ks
        - lam * grad_x,
    )


def root(fn, initial):
    """Local numerical two-variable Newton solve for the regular branch."""
    a, x = initial
    h = 1e-6
    for _ in range(24):
        r, s = fn(a, x)
        if max(abs(r), abs(s)) < 5e-14:
            return a, x
        da = [(v - w) / (2 * h) for v, w in zip(fn(a + h, x), fn(a - h, x))]
        dx = [(v - w) / (2 * h) for v, w in zip(fn(a, x + h), fn(a, x - h))]
        det = da[0] * dx[1] - da[1] * dx[0]
        a, x = a - (dx[1] * r - dx[0] * s) / det, x - (-da[1] * r + da[0] * s) / det
    raise ArithmeticError("Symmetric patch root has not converged")


def comparison(law):
    q0, mu = F(-33, 4), F(1, 25)
    a0 = float(q0 / 4)
    x0 = 1 - a0
    z = (x0 - 4) / (2 * x0 - 4)
    delta = 2 * pi - 3 * acos(z)
    lam = float(volume_audit()["curved_lambda"][0])
    if law == "Regge":
        lam *= delta / sin(delta)
    coarse = float(loaded_clock(q0, mu, law)[1][0])
    x_fit, lambda_fit = root(lambda x, l: field(a0, x, l, 0, law), (x0, lam))
    residue = list(field(a0, x_fit, lambda_fit, 0, law))

    def solve(l, m, start):
        a, x = root(lambda a, x: field(a, x, l, m, law), start)
        residue.extend(field(a, x, l, m, law))
        return 2 * sqrt(-a), a, x

    held_empty = solve(lam, 0, (a0, x0))
    held = solve(lam, float(mu), (a0, x0))
    matched = solve(lambda_fit, float(mu), (a0, x_fit))
    other = solve(lambda_fit, float(mu), (a0 - 0.12, x0 + 0.10))
    return dict(
        law=law,
        empty_time=2 * sqrt(-a0),
        coarse_time=coarse,
        coarse_lambda=lam,
        inherited_radial_residual=field(a0, x0, lam, 0, law)[1] / 4,
        fine_held_empty_time=held_empty[0],
        fine_held_time=held[0],
        fine_lambda=lambda_fit,
        fine_empty_radial_squared=x_fit,
        fine_matched_time=matched[0],
        fine_loaded_half_edge=matched[1],
        fine_loaded_radial_squared=matched[2],
        alternate_start_difference=abs(other[0] - matched[0]),
        max_residual=max(map(abs, residue)),
    )


if __name__ == "__main__":
    import json

    print(json.dumps([comparison(law) for law in ("Hajduch", "Regge")], indent=2))
    print("Exact squared curl", curl_squared())
