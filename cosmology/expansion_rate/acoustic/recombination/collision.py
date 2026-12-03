"""Exact polarized dipole scattering on six axial and eight diagonal directions."""

from fractions import Fraction as F
from itertools import product

from gravity.static_fields.finite_gravity import rational

AXES = range(3)


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in AXES) for i in AXES)


def trace(m):
    return sum(m[i][i] for i in AXES)


def material_factors(q, alpha=1):
    q, alpha = rational(q), rational(alpha)
    if min(q, alpha) <= 0:
        raise ValueError("Both material ratios must be positive.")
    return q * alpha**2, alpha**2 / q**2


def drag(photon, body, ratio, depth):
    """Implicit local slip relaxation, in units of the photon enthalpy."""
    photon, body, ratio, depth = map(rational, (photon, body, ratio, depth))
    if ratio <= 0 or depth < 0:
        raise ValueError("Use positive baryon loading and nonnegative optical depth.")
    impulse = depth * (photon - body) / (1 + depth * (1 + 1 / ratio))
    return photon - impulse, body + impulse / ratio


def directions():
    rays = [(tuple(int(i == k) for i in AXES), F(1, 15)) for k in AXES]
    rays += [((1, y, z), F(3, 40)) for y, z in product((-1, 1), repeat=2)]
    for ray, weight in rays:
        norm = sum(x * x for x in ray)
        p = tuple(
            tuple(int(i == j) - F(ray[i] * ray[j], norm) for j in AXES) for i in AXES
        )
        # Opposite directions have identical polarization projectors.
        yield weight, p
        yield weight, p


def scatter(integrated):
    """Return weighted outgoing coherency tensors for an incident polarization sum."""

    def projected(p, i, j):
        return sum(p[i][a] * integrated[a][b] * p[b][j] for a in AXES for b in AXES)

    return [
        tuple(tuple(F(3, 2) * w * projected(p, i, j) for j in AXES) for i in AXES)
        for w, p in directions()
    ]


def shear():
    rays = list(directions())
    # S is the quadrupole produced by streaming along z from a tightly coupled dipole.
    angular = [1 - p[2][2] - F(1, 3) for _, p in rays]
    source = matrix(
        lambda i, j: sum(
            a * w * p[i][j] / 2 for a, (w, p) in zip(angular, rays, strict=True)
        )
    )
    first = scatter(source)
    retained = sum(m[2][2] for m in first) / source[2][2]
    # Solving (I - K)X = S on the traceless tensor subspace sums all subsequent collisions.
    base = sum(w * a * a for a, (w, _) in zip(angular, rays, strict=True))
    correction = sum(a * trace(m) for a, m in zip(angular, first, strict=True)) / (
        1 - retained
    )
    full = base + correction
    return {
        "retained_tensor": retained,
        "isotropic_quadrupole": base,
        "polarized_quadrupole": full,
        "shear_coefficient": 9 * full,
    }


if __name__ == "__main__":
    import json

    print(json.dumps(shear(), default=str, indent=2))
