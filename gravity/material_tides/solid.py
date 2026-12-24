"""Static free surface and exterior potential of a weak self-gravitating elastic sphere."""

from fractions import Fraction as F
from gravity.static_fields.finite_gravity import rational


def radial_solution(l):
    """Two regular solid harmonics, their normalized normal traction and free tangential traction."""
    if not isinstance(l, int) or l < 2:
        raise ValueError("Shape degrees start at two")
    # r^(l-1), r^(l+1) radial amplitudes. Unit surface displacement; zero shear traction.
    a = F(l * (l + 2), 2 * l + 1)
    b = 1 - a
    shear = 2 * F(l - 1, l) * a + 2 * F(l + 2, l + 1) * b
    pressure = F(2 * (2 * l + 3), l) * b
    normal = 2 * ((l - 1) * a + (l + 1) * b) - pressure
    return a, b, normal, shear


def love(l, rigidity):
    """Height and potential response with dimensionless rigidity mu/(rho*g*R)."""
    rigidity = rational(rigidity)
    if rigidity < 0:
        raise ValueError("Rigidity must be nonnegative")
    s = F(3, 2 * l + 1)
    h = 1 / (1 - s + rigidity * radial_solution(l)[2])
    return h, s * h


def reference_love(l, rigidity):
    """Classical homogeneous incompressible elastic Love solution."""
    if not isinstance(l, int) or l < 2:
        raise ValueError("Shape degrees start at two")
    factor = 1 + F(2 * l * l + 4 * l + 3, l) * rational(rigidity)
    return F(2 * l + 1, 2 * (l - 1)) / factor, F(3, 2 * (l - 1)) / factor


def rigidity_from_k2(k):
    k = rational(k)
    if not 0 < k <= F(3, 2):
        raise ValueError("Incompatible with nonnegative homogeneous rigidity")
    return (F(3, 2) / k - 1) / radial_solution(2)[2] * (1 - F(3, 5))


def layer_height(l, radii, density_jumps, displacements):
    """Exterior tidal potential at the surface divided by surface g, for density-sheet motions."""
    rs, ds, hs = [
        list(map(rational, data)) for data in (radii, density_jumps, displacements)
    ]
    if (
        not isinstance(l, int)
        or l < 2
        or not rs
        or len(rs) != len(ds)
        or len(rs) != len(hs)
    ):
        raise ValueError(
            "Supply one density jump and one harmonic displacement at each radius"
        )
    if min(rs) <= 0 or any(b <= a for a, b in zip(rs, rs[1:])):
        raise ValueError("Layer radii must be positive and increasing")
    unit = [r / rs[-1] for r in rs]
    mass = sum(d * r**3 for r, d in zip(unit, ds))
    if mass <= 0:
        raise ValueError("Total mass must be positive")
    return (
        F(3, 2 * l + 1)
        * sum(d * r ** (l + 2) * h for r, d, h in zip(unit, ds, hs))
        / mass
    )
