"""Static shells in the contact clock's physical volume, in units with G = c = 1."""

from fractions import Fraction as F
from itertools import accumulate, pairwise
from math import isqrt

from foundations.local_dynamics.contact_clock.law import rate, shell
from gravity.spherical_collapse.exterior.interval import I


def rate_and_draw(u, stages):
    """Clock fraction and minus its derivative for a finite sequence of equal transfers."""
    if type(stages) is not int or stages < 1:
        raise ValueError("The number of transfers must be a positive integer.")
    u = F(u)
    if abs(u) >= 2 * stages:
        raise ValueError("Both ends must be able to run.")
    f = rate(u / stages) ** stages
    return f, f / (1 - (u / (2 * stages)) ** 2)


def saturation_count(max_load, tolerance):
    u, eps = F(max_load), F(tolerance)
    if u < 0 or eps <= 0:
        raise ValueError("Use a nonnegative load and a positive tolerance.")
    square = u * u * (1 + eps) / (4 * eps)
    n = isqrt(square.numerator // square.denominator)
    return max(1, n + int(n * n < square))


def white_dwarf_square(charge, core_radius, ambient):
    """Moment bound from filling a sphere up to the cumulative active-density ceiling."""
    scale = charge / core_radius
    return ambient * ambient + F(12, 5) * ambient * scale + F(51, 35) * scale * scale


def cube_root(interval):
    """Outward cube root on the same integer grid as gravity's square-root bounds."""
    if interval.low < 0:
        raise ValueError("Use a nonnegative volume.")

    def down(k):
        x = k * I.unit**2
        lo, hi = 0, 1 << ((x.bit_length() + 2) // 3)
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if mid**3 <= x:
                lo = mid
            else:
                hi = mid
        return lo

    a, b = down(interval.a), down(interval.b)
    return I.raw(a, b + (b**3 < interval.b * I.unit**2))


def equilibrium(radii, charges, stages, ambient=0, boundary=None):
    """Construct exact equilibrium examples for E_i(V) = B_i + K_i/V.

    Return the original work and both first variations independently of the moment identity.
    Coordinate volumes absorb the common 4 pi / 3 into the units of pressure.
    """
    r, dq = tuple(map(F, radii)), tuple(map(F, charges))
    if (
        not r
        or len(r) != len(dq)
        or r[0] <= 0
        or min(dq) <= 0
        or any(a >= b for a, b in pairwise(r))
    ):
        raise ValueError("Shells need ordered positive radii and positive charges.")
    if boundary is not None and boundary <= r[-1]:
        raise ValueError("The reference shell must enclose the matter.")
    U = F(ambient)
    enclosed = list(accumulate(dq))
    q = enclosed[-1]
    conductances = [shell(a, b) for a, b in pairwise(r)]
    # A finite terminal contact C=r_last implements the isolated monopole.
    conductances.append(r[-1] if boundary is None else shell(r[-1], F(boundary)))
    u = [U] * len(r)
    outside = U
    for i in reversed(range(len(r))):
        u[i] = outside + enclosed[i] / conductances[i]
        outside = u[i]
    f, a = zip(*(rate_and_draw(ui, stages) for ui in u), strict=True)
    inner = (F(0), *r[:-1])
    volumes = [(ro**3 - ri**3) / fi**3 for ro, ri, fi in zip(r, inner, f, strict=True)]
    qinner = [F(0), *enclosed[:-1]]
    # P/f² is the pressure conjugate to the coordinate volume.
    pressures = [F(0)] * len(r)
    pressure_out = F(0)
    for i in reversed(range(len(r))):
        pressure_out += (enclosed[i] ** 2 - qinner[i] ** 2) / (6 * r[i] ** 4)
        pressures[i] = pressure_out * f[i] ** 2
    energy = [
        qi / ai - 3 * p * v
        for qi, ai, p, v in zip(dq, a, pressures, volumes, strict=True)
    ]
    cold = [ei - p * v for ei, p, v in zip(energy, pressures, volumes, strict=True)]
    if min(cold) <= 0:
        raise ValueError("This witness would require negative bare energy.")
    stiffness = [p * v * v for p, v in zip(pressures, volumes, strict=True)]
    e = [b + k / v for b, k, v in zip(cold, stiffness, volumes, strict=True)]
    p = [k / v**2 for k, v in zip(stiffness, volumes, strict=True)]
    drops = [x - y for x, y in pairwise([*u, U])]
    flux = [c * d for c, d in zip(conductances, drops, strict=True)]
    field = sum(c * d * d / 2 for c, d in zip(conductances, drops, strict=True))
    field_residual, radius_residual = [], []
    for i, ro in enumerate(r):
        coming_in = flux[i - 1] if i else 0
        field_residual.append(
            flux[i] - coming_in - a[i] * (e[i] + 3 * p[i] * volumes[i])
        )
        p_out = p[i + 1] / f[i + 1] ** 2 if i + 1 < len(r) else 0
        radius_residual.append(
            (flux[i] ** 2 - coming_in**2) / (2 * ro**2)
            - 3 * ro**2 * (p[i] / f[i] ** 2 - p_out)
        )
    return {
        "charge": q,
        "loads": u,
        "rates": f,
        "energy": e,
        "pressures": p,
        "volumes": volumes,
        "field_energy": field,
        "enclosed_charges": enclosed,
        "ambient": U,
        "boundary": boundary,
        "stages": stages,
        "work": field + sum(fi * ei for fi, ei in zip(f, e, strict=True)),
        "mean_square": sum(qi * ui**2 for qi, ui in zip(dq, u, strict=True)) / q,
        "bare_energies": cold,
        "field_residual": field_residual,
        "radius_residual": radius_residual,
    }


def translating_inertia(state):
    """Bound the kinetic coefficient of one isolated spherical scalar field and its matter."""
    if state["boundary"] is not None or state["ambient"] != 0:
        raise ValueError("Rigid translation here includes the isolated exterior field.")
    body = sum(
        (e + p * v) / f**3
        for e, p, v, f in zip(
            state["energy"],
            state["pressures"],
            state["volumes"],
            state["rates"],
            strict=True,
        )
    )
    lower = upper = body
    for q, (u, v), (f, g) in zip(
        state["enclosed_charges"],
        pairwise([*state["loads"], F(0)]),
        pairwise([*state["rates"], F(1)]),
        strict=True,
    ):
        # The monopole contributes q/3 times the integral of the inverse fourth
        # power of the rate between the two loads. Its endpoints enclose the integral.
        lower += q * (u - v) / (3 * g**4)
        upper += q * (u - v) / (3 * f**4)
    return lower, upper


def binding_coefficient(quadratic, kinetic=1):
    """Coefficient of negative gravitational binding fraction in passive to inertial mass."""
    return 2 * (3 + 2 * F(quadratic) + (F(kinetic) - 1) / 3)
