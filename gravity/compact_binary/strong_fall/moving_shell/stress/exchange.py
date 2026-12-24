"""Finite traction, timelike-source reconstruction and the angular work of radiation."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb

from cosmology.expansion_rate.acoustic.recombination.collision import directions
from gravity.orbits.geodetic.transport import cross
from gravity.static_fields.finite_gravity import rational

SPACE = range(3)
SPACETIME = range(4)
SIGN = (1, -1, -1, -1)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cell_work(points, labels):
    """Eight pi G times the affine cell work, and its physical gradient."""
    if len(points) != 4 or len(labels) != 4 or any(len(p) != 3 for p in points):
        raise ValueError(
            "A tetrahedron has four three-dimensional positions and field marks"
        )
    points = [tuple(map(rational, p)) for p in points]
    labels = tuple(map(rational, labels))
    edges = [tuple(v - u for u, v in zip(points[0], p)) for p in points[1:]]
    duals = [cross(edges[(i + 1) % 3], edges[(i + 2) % 3]) for i in SPACE]
    det = dot(edges[0], duals[0])
    if not det:
        raise ValueError("Degenerate tetrahedron")
    g = tuple(
        sum((labels[k + 1] - labels[0]) * duals[k][i] for k in SPACE) / det
        for i in SPACE
    )
    return abs(det) * dot(g, g) / 6, g


def traction(gradient, normal):
    """4 pi G times the oriented binding traction per unit physical area."""
    g, n = tuple(map(rational, gradient)), tuple(map(rational, normal))
    if len(g) != 3 or dot(n, n) != 1:
        raise ValueError("Use a three-dimensional field and a unit normal")
    return tuple(dot(g, n) * x - dot(g, g) * y / 2 for x, y in zip(g, n, strict=True))


def dyad(velocity):
    v = tuple(map(rational, velocity))
    if len(v) != 3 or dot(v, v) >= 1:
        raise ValueError("Use a subluminal three-velocity")
    u = (1, *v)
    return tuple(tuple(F(a * b) / (1 - dot(v, v)) for b in u) for a in u)


def coasting_dyads():
    velocities = [(0, 0, 0)]
    for axis in SPACE:
        for speed in (F(1, 3), F(-1, 3)):
            velocities.append(tuple(speed * (j == axis) for j in SPACE))
    for pair in combinations(SPACE, 2):
        velocities.append(tuple(F(j in pair, 3) for j in SPACE))
    return list(map(dyad, velocities))


def source_rank():
    rows = [
        [d[i][j] for i, j in combinations_with_replacement(SPACETIME, 2)]
        for d in coasting_dyads()
    ]
    rank = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[pivot], rows[rank] = rows[rank], rows[pivot]
        for i in range(rank + 1, len(rows)):
            ratio = rows[i][col] / rows[rank][col]
            rows[i] = [a - ratio * b for a, b in zip(rows[i], rows[rank], strict=True)]
        rank += 1
    return rank


def kernel(t, s):
    trace_t, trace_s = (sum(SIGN[i] * a[i][i] for i in SPACETIME) for a in (t, s))
    return (
        2
        * sum(
            SIGN[i] * SIGN[j] * t[i][j] * s[i][j] for i in SPACETIME for j in SPACETIME
        )
        - trace_t * trace_s
    )


def mean_flux(moment):
    """Flux in units G/c^5, by integrating the transverse shear over 14 rays."""
    j = tuple(tuple(map(rational, row)) for row in moment)
    if len(j) != 3 or any(len(row) != 3 for row in j) or j != tuple(zip(*j)):
        raise ValueError("Use a symmetric three-dimensional source moment")
    flux = F(0)
    for w, p in directions():
        # ||P J P||² - tr(P J)²/2. Idempotence reduces the integrand to degree four.
        pj = [[sum(p[i][k] * j[k][a] for k in SPACE) for a in SPACE] for i in SPACE]
        trace = sum(pj[i][i] for i in SPACE)
        square = sum(pj[i][a] * pj[a][i] for i in SPACE for a in SPACE)
        flux += w * (square - trace**2 / 2) / 2
    return flux


def eccentric_numerator(e):
    """True-anomaly integral of the radial and tangential work, before the period factor."""
    e = rational(e)
    if not 0 <= e < 1:
        raise ValueError("Use a bound Kepler orbit")
    cos_moment = (1, 0, F(1, 2), 0, F(3, 8))
    tangential = sum(comb(4, k) * e**k * cos_moment[k] for k in range(5))
    radial = sum(
        comb(2, k) * e**k * (cos_moment[k] - cos_moment[k + 2]) for k in range(3)
    )
    return tangential + e**2 * radial / 12


def quadrupole_coefficient():
    # A circular source has squared trace-free moment 2 in these units.
    return mean_flux(((1, 0, 0), (0, -1, 0), (0, 0, 0))) / 2
