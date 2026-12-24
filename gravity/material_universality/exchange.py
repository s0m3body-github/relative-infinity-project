"""Finite line-source and collision constraints in a local inertial chart, c = 1."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, pairwise

from gravity.orbits.geodetic.material.rotor import ZERO, add, dot, sub, times
from gravity.quantum_exchange.source_constraints import rank
from gravity.static_fields.finite_gravity import rational

PAIRS = tuple(combinations_with_replacement(range(4), 2))


def line_certificate(momentum):
    """Solve for the ten symmetric source components using displacements zero on the line."""
    p = tuple(map(rational, momentum))
    if len(p) != 4 or p[0] <= 0 or dot(p, p) > 0:
        raise ValueError("A future timelike or null momentum is required")
    # These three covectors span the annihilator of the line, including for a null track.
    normals = [
        (-p[j], *(p[0] if a == j else F(0) for a in range(1, 4))) for j in range(1, 4)
    ]
    rows = []
    for n in normals:
        for j in range(4):
            rows.append(
                [
                    n[a] * int(b == j) + (n[b] if a == j and a != b else F(0))
                    for a, b in PAIRS
                ]
            )
    pp = [p[a] * p[b] for a, b in PAIRS]
    eta = [(-1 if a == 0 else 1) * int(a == b) for a, b in PAIRS]

    def residual(candidate):
        return max(
            abs(sum(x * y for x, y in zip(row, candidate, strict=True))) for row in rows
        )

    dimension = rank(rows)
    return {
        "constraint_rank": dimension,
        "free_components": len(PAIRS) - dimension,
        "pure_line_residual": residual(pp),
        "trace_load_residual": residual(eta),
    }


def scatter(mass, species, outgoing_direction, energy=1):
    """An on-shell photon and initially resting massive body scatter elastically."""
    mass, energy = map(rational, (mass, energy))
    direction = tuple(map(rational, outgoing_direction))
    if (
        mass <= 0
        or energy <= 0
        or len(direction) != 3
        or sum(n * n for n in direction) != 1
    ):
        raise ValueError(
            "Positive mass and photon energy and a unit direction are required"
        )
    initial = (mass, 0, 0, 0)
    light = (energy, energy, 0, 0)
    final_energy = mass * energy / (mass + energy * (1 - direction[0]))
    ray = times(final_energy, (1, *direction))
    recoil = add(initial, sub(light, ray))
    assert dot(ray, ray) == dot(light, light) == 0 and dot(recoil, recoil) == -(mass**2)
    # Orientation +1 is outgoing. Negative signs are supplied for incoming legs.
    return (
        (species, -1, initial),
        ("photon", -1, light),
        (species, 1, recoil),
        ("photon", 1, ray),
    )


def junction_matrix(events, species):
    return [
        [sum(sign * p[mu] for name, sign, p in event if name == s) for s in species]
        for event in events
        for mu in range(4)
    ]


def virtual_work(event, weights, displacement, *, subdivide=False):
    """Vary squared track intervals at a contact, directly and on split edges.

    Each leg uses an affine interval of one, including null legs; p = dx/dlambda.
    Each internal displacement of the split track cancels when endpoints are joined.
    """
    work = F(0)
    for i, (species, sign, p) in enumerate(event):
        ends = (displacement, ZERO) if sign == 1 else (ZERO, displacement)
        if subdivide:
            middle = (F(i + 1, 7), F(2 - i, 5), F(1, 3), F(-2, 9))
            intervals = [(F(2, 7), ends[0], middle), (F(5, 7), middle, ends[1])]
        else:
            intervals = [(F(1), *ends)]
        for affine, start, stop in intervals:
            ds = 2 * dot(times(affine, p), sub(stop, start))
            work += weights[species] * ds / (2 * affine)
    return work


def junctions():
    a = scatter(2, "A", (0, 1, 0))
    b = scatter(3, "B", (0, 0, 1))
    species = ("A", "B", "photon")
    rows = junction_matrix((a, b), species)
    weights = {"A": F(21, 20), "B": F(1), "photon": F(1)}
    shifted = tuple(
        sum(v * weights[s] for v, s in zip(row, species, strict=True))
        for row in rows[:4]
    )
    shift = (0, 1, 0, 0)
    return {
        "constraint_rank": rank(rows),
        "one_contact_rank": rank(rows[:4]),
        "forward_rank": rank(junction_matrix((scatter(2, "A", (1, 0, 0)),), species)),
        "universal_residual": max(abs(sum(row)) for row in rows),
        "shifted_residual": shifted,
        "shifted_vertex_work": virtual_work(a, weights, shift),
        "subdivided_vertex_work": virtual_work(a, weights, shift, subdivide=True),
        "species": species,
        "matrix": rows,
    }


def closed_work(active, passive):
    """Mechanical work around a two-position rectangle, in units of G m1 m2."""
    g1, g2 = map(rational, active)
    b1, b2 = map(rational, passive)
    path = ((0, 4), (1, 4), (1, 5), (0, 5), (0, 4))
    total = F(0)
    for (x, y), (xx, yy) in pairwise(path):
        change = F(1, yy - xx) - F(1, y - x)
        total += (b1 * g2 if x != xx else b2 * g1) * change
    return total


def connected_metric_ratios():
    """Both materials exchange momentum with light; normalize on the light sector."""
    proof = junctions()
    if (
        proof["constraint_rank"] != len(proof["species"]) - 1
        or proof["universal_residual"] != 0
    ):
        raise ArithmeticError("The collision constraints do not fix a common coupling")
    # Each active coupling is one in photon units. Mechanical closure then fixes
    # the ratio of passive responses. Choose body B as the acceleration reference.
    work_a = closed_work((1, 1), (1, 0))
    work_b = closed_work((1, 1), (0, 1))
    if work_a == 0:
        raise ArithmeticError("This path cannot determine the passive response")
    return (-work_b / work_a, F(1))


def metric_eotvos():
    left, right = connected_metric_ratios()
    return 2 * (left - right) / (left + right)
