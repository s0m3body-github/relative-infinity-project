"""The finite, additive volume freedom of the existing four-simplex edge law."""

from fractions import Fraction as F
from gravity.field_equations.hajduch import mass_at_edge
from gravity.static_fields.finite_gravity import rational
from gravity.field_equations.hajduch_star_geometry import star_cells, face_determinant
from gravity.static_fields.compare_static_gravity import root_bounds


def material_readout():
    """Compare every material density-matrix entry after a common action phase per step."""
    from gravity.material_universality.exchange_clock.stream import step
    from quantum.electron_current.hajduch_electron_current import conj, mul, norm, phase

    initial = [(F(1, 2), F(0)), (F(0), F(0))] * 4
    contacts = [phase(F(-1, 7))] * 4
    relative = phase(F(1, 3))
    standard = shifted = initial
    for _ in range(3):
        standard = step(standard, contacts)
        shifted = [mul(relative, v) for v in step(shifted, contacts)]
    difference = F(0)
    for i in range(len(standard)):
        for j in range(len(standard)):
            a = mul(standard[i], conj(standard[j]))
            b = mul(shifted[i], conj(shifted[j]))
            difference += norm((a[0] - b[0], a[1] - b[1]))
    return difference


def volume_audit():
    # Fixed tip-to-ring and ring-to-ring squared lengths in one common unit.
    b, d = F(1), F(8)

    def invariants(q):
        s = b - q / 4
        determinant = -q * (3 * s - d)
        log_gradient = (d - 3 * b + 3 * q / 2) / (2 * determinant)
        v2 = d * d * determinant / 144
        z = (s - d / 2) / (2 * s - d / 2)
        sine_squared = (1 - z * z) * (1 - 4 * z * z) ** 2
        curvature_squared = (b - q / 2) ** 2 * sine_squared / (-q * s)
        lambda_squared = curvature_squared / (v2 * log_gradient**2)
        return log_gradient, lambda_squared

    flat, curved = F(-8), F(-33, 4)
    flat_gradient, flat_lambda = invariants(flat)
    curved_gradient, curved_lambda = invariants(curved)
    assert flat_lambda == 0 and curved_gradient < 0
    det = lambda face, q: face_determinant(face, q, b, d)
    additive = all(
        4 * det(child, q) == det(star_cells(False)[i % 4], q)
        for q in (flat, curved)
        for i, child in enumerate(star_cells(True))
    )
    return dict(
        additive=additive,
        log_volume_gradient=flat_gradient,
        gradient_without_area_term=-flat_gradient,
        fixed_geometry_density_change=material_readout(),
        curved_lambda_squared=curved_lambda,
        curved_lambda=root_bounds(curved_lambda, 10**18),
        clock_flat=root_bounds(-flat, 10**18),
        clock_curved=root_bounds(-curved, 10**18),
    )


def effective_mass(q, empty_edge, law, scale=10**30):
    """Gm/c² in boundary units with the common volume term eliminated by the empty clock."""
    q, empty_edge = map(rational, (q, empty_edge))
    if not F(-10) <= q <= empty_edge <= F(-8):
        raise ValueError("Use the increasing mass branch of the four-cell patch")
    m0, m1 = mass_at_edge(q, 1, 8, law, scale)
    a0, a1 = mass_at_edge(empty_edge, 1, 8, law, scale)
    # B = sqrt(-q) dV/dq is negative. Its positive ratio is algebraic.
    w = lambda x: 3 * (1 - x / 4) - 8
    ratio = (5 + 2 * w(q)) / (5 + 2 * w(empty_edge))
    r0, r1 = root_bounds(w(empty_edge) / w(q), scale)
    return m0 - a1 * ratio * r1, m1 - a0 * ratio * r0


def loaded_clock(empty_edge, mass, law):
    q0, mu = map(rational, (empty_edge, mass))
    if not F(-10) < q0 <= F(-8) or law not in ("Hajduch", "Regge") or mu < 0:
        raise ValueError("Use a positive mass and a regular unloaded edge")
    lo, hi = F(-10), q0
    if mu == 0:
        return (q0, q0), root_bounds(-q0, 10**18)
    if effective_mass(lo, q0, law)[0] <= mu:
        raise ValueError("The mass is outside the certified bracket")
    # Search interior thirds. Distinct masses imply that at least one sign
    # will resolve on increasing root/angle precision, even at an exact root.
    scale = 10**23
    while hi - lo > F(1, 10**13):
        for p in ((2 * lo + hi) / 3, (lo + 2 * hi) / 3):
            lower, upper = effective_mass(p, q0, law, scale)
            if lower > mu:
                lo = p
                break
            if upper < mu:
                hi = p
                break
        else:
            scale *= 10
    return (lo, hi), (root_bounds(-hi, 10**18)[0], root_bounds(-lo, 10**18)[1])
