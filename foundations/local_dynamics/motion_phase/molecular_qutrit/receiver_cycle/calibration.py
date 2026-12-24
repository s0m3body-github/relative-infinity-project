"""Finite calibration of an echo rotated before a fixed real-linear receiver."""

from fractions import Fraction as F
from ..phase_scan.receiver import modulus


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def sub(a, b):
    return tuple(i - j for i, j in zip(a, b, strict=True))


def axes(points):
    base = tuple(F(a + b, 2) for a, b in zip(points[0], points[180], strict=True))
    return base, sub(points[0], base), sub(points[90], base)


def errors(radii):
    if radii is None:
        return F(0), F(0)
    if min(radii.values()) < 0:
        raise ValueError("Negative reading radius")
    half = F(radii[0] + radii[180], 2)
    return half, half + radii[90]


def opposite(points):
    """Residual for the reserved 270-degree reading."""
    base, _, v = axes(points)
    return sub(points[270], sub(base, v))


def reference(thermal, science0, thermal_radii=None, science_radius=0):
    """Real coordinate and outward error. Both physical reference axes are sampled."""
    base, u, v = axes(thermal)
    w = sub(science0, base)
    eu, ev = errors(thermal_radii)
    if science_radius < 0:
        raise ValueError("Negative science radius")
    ew = science_radius + eu
    scale = det(u, v)
    vnorm = modulus(v)[1]
    dscale = eu * vnorm + ev * modulus(u)[1] + eu * ev
    if abs(scale) <= dscale:
        raise ValueError("Reference axes do not resolve two dimensions")
    x = F(det(w, v), scale)
    dnum = ew * vnorm + ev * modulus(w)[1] + ew * ev
    return x, (dnum + abs(x) * dscale) / (abs(scale) - dscale)


def both(thermal, science, thermal_radii=None, science_radii=None):
    """Return x, y, squared fit residual and outward error on each coordinate."""
    _, u, v = axes(thermal)
    _, h, k = axes(science)
    col = u + v
    quad = v + tuple(-i for i in u)
    measured = h + k
    scale = dot(col, col)
    et = modulus(errors(thermal_radii))[1]
    es = modulus(errors(science_radii))[1]
    lo, hi = modulus(col)
    if scale <= et**2:
        raise ValueError("Rotated thermal echo does not resolve a response")
    # Rationalization preserves a positive lower bound even below the root grid.
    gain_lower = max(lo - et, (scale - et**2) / (hi + et))
    x = F(dot(col, measured), scale)
    y = F(dot(quad, measured), scale)
    residual = tuple(
        s - a * x - b * y for s, a, b in zip(measured, col, quad, strict=True)
    )
    dnum = hi * es + modulus(measured)[1] * et + et * es
    dscale = 2 * hi * et + et * et
    radius = (dnum + max(abs(x), abs(y)) * dscale) / gain_lower**2
    return x, y, dot(residual, residual), radius


def line_radius_sq(baseline, rising, falling):
    """Squared half-width of the thinnest strip covering three complex readings."""
    u, v = sub(rising, baseline), sub(falling, baseline)
    edge = sub(u, v)
    longest_sq = max(dot(u, u), dot(v, v), dot(edge, edge))
    return F(det(u, v) ** 2, 4 * longest_sq) if longest_sq else F(0)
