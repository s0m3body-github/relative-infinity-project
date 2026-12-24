"""Finite endpoint lengths and timelike areas. Units c=1 and signature (-,+,+,+)."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, sqrt

from gravity.static_fields.finite_gravity import rational

from ..transport import cross

ZERO = (0, 0, 0, 0)
PAIRS = tuple(combinations(range(4), 2))
FAST_ROTATION = (F(140, 221), F(84, 205), F(187, 205))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def times(k, a):
    return tuple(k * x for x in a)


def dot(a, b):
    return -a[0] * b[0] + sum(a[i] * b[i] for i in range(1, 4))


def magnitude(x, exact):
    if x <= 0:
        raise ValueError(
            "A massive track or a timelike area is degenerate or spacelike"
        )
    if not exact:
        return sqrt(x)
    q = rational(x)
    root = F(isqrt(q.numerator), isqrt(q.denominator))
    if root * root != q:
        raise ValueError(
            "This exact-rational fixture requires square Gram determinants"
        )
    return root


@dataclass
class Slab:
    action: object
    incoming: list
    outgoing: list
    stress: list  # twice the metric derivative, integrated over this material slab


@dataclass
class Element:
    indices: tuple
    action: object
    gradients: tuple
    stress: tuple


def elements(lower, upper, masses, tension, *, exact=False):
    """Raise vertex momenta and vary the metric on each material line or face."""
    if len(lower) != len(upper) or len(masses) != len(lower) or not lower:
        raise ValueError("The cuts and material masses must have matching vertices")
    if tension and len(lower) < 2:
        raise ValueError("A binding strip needs at least two material vertices")
    if tension < 0 or any(m < 0 for m in masses):
        raise ValueError("Masses and tension must be nonnegative")
    nodes = (*lower, *upper)
    n = len(lower)
    for i, mass in enumerate(masses):
        if not mass:
            continue
        d = sub(upper[i], lower[i])
        tau = magnitude(-dot(d, d), exact)
        if d[0] <= 0:
            raise ValueError("Massive tracks must be future-directed")
        p = times(mass / tau, d)
        stress = tuple(tuple(p[j] * d[k] for k in range(4)) for j in range(4))
        yield Element((i, n + i), -mass * tau, (times(-1, p), p), stress)
    if not tension:
        return
    for i in range(n - 1):
        a, b, c, d = i, i + 1, n + i + 1, n + i
        for origin, j, k in ((a, b, c), (a, c, d), (a, b, d), (b, c, d)):
            v, w = sub(nodes[j], nodes[origin]), sub(nodes[k], nodes[origin])
            vv, vw, ww = dot(v, v), dot(v, w), dot(w, w)
            twice_area = magnitude(vw * vw - vv * ww, exact)
            factor = tension / (4 * twice_area)  # two triangulations at half weight
            pv = times(factor, sub(times(ww, v), times(vw, w)))
            pw = times(factor, sub(times(vv, w), times(vw, v)))
            stress = tuple(
                tuple(
                    factor
                    * (
                        ww * v[l] * v[h]
                        + vv * w[l] * w[h]
                        - vw * (v[l] * w[h] + w[l] * v[h])
                    )
                    for h in range(4)
                )
                for l in range(4)
            )
            yield Element(
                (origin, j, k),
                -tension * twice_area / 4,
                (times(-1, add(pv, pw)), pv, pw),
                stress,
            )


def evaluate(lower, upper, masses, tension, *, exact=False):
    """Variation of the slab. The equations match momenta on successive material cuts."""
    n = len(lower)
    grad = [ZERO] * (2 * n)
    stress = [[0 for _ in range(4)] for _ in range(4)]
    action = 0
    for part in elements(lower, upper, masses, tension, exact=exact):
        action += part.action
        for i, p in zip(part.indices, part.gradients, strict=True):
            grad[i] = add(grad[i], p)
        for i, row in enumerate(part.stress):
            for j, value in enumerate(row):
                stress[i][j] += value
    return Slab(action, [times(-1, v) for v in grad[:n]], grad[n:], stress)


def charges(nodes, momenta):
    """Four-momentum and all six components of orbital angular momentum, including boosts."""
    paired = list(zip(nodes, momenta, strict=True))
    p = tuple(sum(v[i] for _, v in paired) for i in range(4))
    j = tuple(sum(x[a] * v[b] - x[b] * v[a] for x, v in paired) for a, b in PAIRS)
    return p, j


def intrinsic_spin(p, j):
    """Pauli–Lubanski vector from total momentum and orbital Lorentz charges."""
    boost = j[:3]
    angular = (j[5], -j[4], j[3])
    return (
        sum(x * y for x, y in zip(p[1:], angular, strict=True)),
        *sub(times(p[0], angular), cross(p[1:], boost)),
    )


def edge_loads(stress):
    """dS/d(squared edge length) in the four tangent coordinates of a simplex."""
    loads = {(0, i + 1): sum(row) / 2 for i, row in enumerate(stress)}
    loads.update({(i + 1, j + 1): -stress[i][j] / 2 for i, j in PAIRS})
    return loads


def rotation_cut(t, cosine, sine, radius=1):
    return [(t, r * cosine, r * sine, 0) for r in (-radius, 0, radius)]


def boost_x(p):
    """Rational Lorentz frame change with velocity 3/5."""
    t, x, y, z = p
    return ((5 * t + 3 * x) * F(1, 4), (3 * t + 5 * x) * F(1, 4), y, z)


def max_jump(before, after):
    return max(
        abs(a - b)
        for x, y in zip(before, after, strict=True)
        for a, b in zip(x, y, strict=True)
    )


def rotating_data(chord_speed=F(185, 697), sin_half=F(104, 185), cos_half=F(153, 185)):
    # m=R=1. These exact timelike chords also give rational triangle areas.
    if (
        sin_half**2 + cos_half**2 != 1
        or not 0 < chord_speed < 1
        or min(sin_half, cos_half) <= 0
    ):
        raise ValueError("Invalid rotation or endpoint speed")
    dt = 2 * sin_half / chord_speed
    sine = 2 * sin_half * cos_half
    cosine = 1 - 2 * sin_half**2
    v = sine / dt
    fe = magnitude(1 - chord_speed**2, True)
    fs = magnitude(1 - v * v, True)
    tension = 2 * chord_speed**2 / (fe * (1 + fs - v * v / fs))
    if tension <= 0:
        raise ValueError("This rotating branch needs positive binding tension")
    return dt, cosine, sine, tension, fe, fs


def fixture(mass=1, radius=1, *, rotation=()):
    """An exactly stationary freely rotating two-panel strip and its cut/source identities."""
    mass, radius = map(rational, (mass, radius))
    if mass <= 0 or radius <= 0:
        raise ValueError("Positive endpoint mass and radius required")
    dt, cs, sn, tension, fe, fs = rotating_data(*rotation)
    dt *= radius
    tension *= mass / radius
    prev = rotation_cut(-dt, cs, -sn, radius)
    mid = rotation_cut(F(0), F(1), F(0), radius)
    nxt = rotation_cut(dt, cs, sn, radius)
    masses = [mass, 0, mass]
    left = evaluate(prev, mid, masses, tension, exact=True)
    slab = evaluate(mid, nxt, masses, tension, exact=True)
    ends = evaluate(mid, nxt, masses, 0, exact=True)
    sheet = evaluate(mid, nxt, [0, 0, 0], tension, exact=True)
    pi, ji = charges(mid, slab.incoming)
    po, jo = charges(nxt, slab.outgoing)
    spin_index = PAIRS.index((1, 2))
    endpoint_spin = charges(nxt, ends.outgoing)[1][spin_index]
    sheet_spin = charges(nxt, sheet.outgoing)[1][spin_index]
    twist = (2 * mass * radius**2 * sn / fe + tension * radius**3 * sn * cs / fs) / dt
    energy = po[0]
    # A translated, boosted chart on the future slab; vary the transformed vertices again.
    shift = (F(3, 5), F(1, 3), F(-1, 4), 2)

    def rechart(cut):
        return [add(boost_x(x), shift) for x in cut]

    transformed = evaluate(rechart(mid), rechart(nxt), masses, tension, exact=True)
    trans_p, trans_j = charges(rechart(nxt), transformed.outgoing)
    # Spatial cut through the central string vertex exposes the load exchanged by the halves.
    half0 = evaluate(prev[:2], mid[:2], masses[:2], tension, exact=True)
    half1 = evaluate(mid[:2], nxt[:2], masses[:2], tension, exact=True)
    open_flux = max(abs(v) for v in sub(half0.outgoing[1], half1.incoming[1]))
    end_left = evaluate(prev, mid, masses, 0, exact=True)
    double_end_left = evaluate(prev, mid, [2 * v for v in masses], tension, exact=True)
    double_end_right = evaluate(mid, nxt, [2 * v for v in masses], tension, exact=True)
    trace = sum(slab.stress[k][k] for k in range(1, 4))
    end_trace = sum(ends.stress[k][k] for k in range(1, 4))
    # Independent virtual work from a general affine displacement versus edge-length loading.
    matrix = ((1, -2, 0, 1), (3, 2, 1, -1), (0, 1, -2, 0), (2, -1, 0, 1))

    def displacement(x):
        return tuple(sum(a * b for a, b in zip(row, x)) for row in matrix)

    vertex_work = sum(
        dot(p, displacement(x)) for p, x in zip(slab.outgoing, nxt)
    ) - sum(dot(p, displacement(x)) for p, x in zip(slab.incoming, mid))
    basis = [ZERO] + [tuple(int(i == j) for i in range(4)) for j in range(4)]
    loads = edge_loads(slab.stress)
    edge_work = sum(
        load * 2 * dot(d, displacement(d))
        for (i, j), load in loads.items()
        for d in [sub(basis[i], basis[j])]
    )
    return {
        "dt": dt,
        "tension": tension,
        "energy": energy,
        "endpoint_spin": endpoint_spin,
        "sheet_spin": sheet_spin,
        "twist_charge": twist,
        "spin": jo[spin_index],
        "max_vertex_impulse": max_jump(left.outgoing, slab.incoming),
        "unbound_vertex_impulse": max_jump(end_left.outgoing, ends.incoming),
        "open_cut_flux": open_flux,
        "charge_jump": max(max_jump([pi], [po]), max_jump([ji], [jo])),
        "boost_error": max_jump([boost_x(po)], [trans_p]),
        "intrinsic_spin_frame_error": max_jump(
            [boost_x(intrinsic_spin(po, jo))], [intrinsic_spin(trans_p, trans_j)]
        ),
        "unequal_source_impulse": max_jump(
            double_end_left.outgoing, double_end_right.incoming
        ),
        "glued_vertex_impulse": max_jump(
            [boost_x(p) for p in left.outgoing], transformed.incoming
        ),
        "metric_work_error": edge_work - vertex_work,
        "spatial_trace_on_shell": trace / dt,
        "full_weight": (slab.stress[0][0] + trace) / (dt * energy),
        "endpoint_only_weight": (ends.stress[0][0] + end_trace) / (dt * energy),
        "no_sheet_stress_weight": (slab.stress[0][0] + end_trace) / (dt * energy),
        "metric_edge_loads": loads,
        "end_clock_interval": dt * fe,
        "sheet_energy": sheet.stress[0][0] / dt,
        "analytic_energy": 2 * mass / fe + tension * radius * (1 + 1 / fs),
    }
