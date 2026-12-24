"""First variation of the complete flat rotor action in a weak external vacuum tide."""

from fractions import Fraction as F

from gravity.static_fields.finite_gravity import rational

from ..transport import cross
from .rotor import add, elements, rotating_data, rotation_cut, times


def apply(field, x):
    return tuple(sum(a * b for a, b in zip(row, x, strict=True)) for row in field)


def tidal_torque(field, masses):
    """Newtonian point limit with acceleration equal to field times displacement."""
    values = (times(m, cross(x, apply(field, x))) for m, x in masses)
    return tuple(map(sum, zip(*values, strict=True)))


def zonal_hessian(n, pole):
    """Hessian of the external oblate potential in units GM J2 R² / r⁵.

    n is the radial unit vector and pole is the source spin axis. Differentiate
    U₂ = -GM J₂ R² [3(p·r)²/r⁵ - 1/r³]/2, with acceleration equal to grad U.
    """
    z = sum(a * b for a, b in zip(n, pole, strict=True))
    return tuple(
        tuple(
            -(
                6 * pole[i] * pole[j]
                - 30 * z * (pole[i] * n[j] + n[i] * pole[j])
                + (3 - 15 * z * z) * (i == j)
                + (105 * z * z - 15) * n[i] * n[j]
            )
            * F(1, 2)
            for j in range(3)
        )
        for i in range(3)
    )


def response(cosine=F(3, 5), sine=F(4, 5), radius=F(1), gamma=1):
    """Force and torque per coordinate time, to first order in the trial field amplitude.

    g00=-1+2u, gij=(1+2 gamma u)deltaij; u=grad.x+x.E.x/2. Uniform barycentric
    second moments integrate a quadratic exactly on each unperturbed line and face.
    """
    cosine, sine, radius, gamma = map(rational, (cosine, sine, radius, gamma))
    if cosine**2 + sine**2 != 1 or radius <= 0:
        raise ValueError("The rotor needs a unit orientation and a positive radius")
    dt, _, _, tension, _, _ = rotating_data()
    dt *= radius
    tension /= radius
    ch, sh = F(153, 185), F(104, 185)

    def cut(t, s):
        return rotation_cut(t, cosine * ch - sine * s, sine * ch + cosine * s, radius)

    lo, hi = cut(-dt / 2, -sh), cut(dt / 2, sh)
    nodes = (*lo, *hi)
    field = ((2, 0, 0), (0, -1, 0), (0, 0, -1))
    gradient = (F(2, 5), F(1, 3), F(-1, 7))
    force = (0, 0, 0)
    torque = (0, 0, 0)
    energy = 0
    potential_work = 0
    for part in elements(lo, hi, [F(1), 0, F(1)], tension, exact=True):
        w = (part.stress[0][0] + gamma * sum(part.stress[i][i] for i in (1, 2, 3))) / dt
        energy += part.stress[0][0] / dt
        x = [nodes[j][1:] for j in part.indices]
        k = len(x)
        total = tuple(map(sum, zip(*x)))
        mean = times(F(1, k), total)
        force = add(force, times(w, add(gradient, apply(field, mean))))
        moments = [total, *x]
        torque = add(torque, times(w, cross(mean, gradient)))
        for v in moments:
            coeff = w / (k * (k + 1))
            ev = apply(field, v)
            torque = add(torque, times(coeff, cross(v, ev)))
            potential_work += coeff * sum(a * b for a, b in zip(v, ev)) / 2
    return {
        "acceleration": times(1 / energy, force),
        "gradient": gradient,
        "torque": torque,
        "energy": energy,
        "tidal_action_per_time": potential_work,
    }
