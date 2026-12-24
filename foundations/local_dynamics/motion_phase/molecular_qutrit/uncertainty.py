"""Simultaneous repeat-error allowances conditional on the deposited references."""

from fractions import Fraction as F
from statistics import mean, variance

from gravity.static_fields.compare_static_gravity import root_bounds
from quantum.electron_current.hajduch_electron_current import norm
from .records import components, folder

GRID = 10**8


def root_up(x):
    return root_bounds(x, GRID)[1]


def echo_errors(rows):
    # 84 native output channels, 83 with n=5 and one with n=4.
    # Upward critical t values at two-sided alpha = 0.05/84.
    critical = {4: F("15.40"), 5: F("9.86")}
    return {
        k: critical[len(v)] * root_up(variance(v) / len(v)) for k, v in rows.items()
    }


def bands(rows, state, route):
    rec = rows[folder(state, route)]
    q = {k: mean(v) for k, v in rec.items()}
    center = components(q, route)
    # The affine reconstruction preserves exactly which native measurement is
    # reused. Sum its absolute coefficient times its simultaneous allowance.
    per_p = [F(0)] * 3
    per_z = {pair: [F(0), F(0)] for pair in center[1]}
    for k, err in echo_errors(rec).items():
        moved = components({**q, k: q[k] + err}, route)
        for i in range(3):
            per_p[i] += abs(moved[0][i] - center[0][i])
        for pair in per_z:
            for t in (0, 1):
                per_z[pair][t] += abs(moved[1][pair][t] - center[1][pair][t])
    return center, (per_p, per_z)


def shared(rows, state):
    a, ea = bands(rows, state, "A")
    b, eb = bands(rows, state, "B")
    va = list(a[0]) + list(a[1][0, 2])
    vb = list(b[0]) + list(b[1][0, 2])
    wa = list(ea[0]) + ea[1][0, 2]
    wb = list(eb[0]) + eb[1][0, 2]
    return [(v, w, da + db) for v, w, da, db in zip(va, vb, wa, wb, strict=True)]


def native_population(rows, state):
    """Same logical p0-p2 measured directly on different native transitions."""
    a = rows[folder(state, "A")]
    b = rows[folder(state, "B")]
    ea, eb = echo_errors(a)["1122"], echo_errors(b)["0011"]
    return mean(a["1122"]), mean(b["0011"]), ea + eb


def duplicated_distance_floor(rows, state):
    """Trace-distance floor using only the 30 directly duplicated native means.

    Five inputs, two routes, and three shared quantities (p0-p2, Re02, Im02).
    Allocate two-sided failure probability 0.05/30 to each native mean.
    """
    a, b = (rows[folder(state, route)] for route in ("A", "B"))
    checks = [
        (a["1122"], b["0011"], -1),
        (a["1221_Re"], b["0110_Re"], 1),
        (a["1221_Im"], b["0110_Im"], 1),
    ]
    limits = []
    for x, y, sign in checks:
        if len(x) != 5 or len(y) != 5:
            raise ValueError("Duplicated measurements require five repeats")
        err = F("7.53") * (root_up(variance(x) / 5) + root_up(variance(y) / 5))
        # Each native observable has spectral range two in normalized units.
        limits.append((abs(mean(x) + sign * mean(y)) - err) / 2)
    return max(0, *limits)


def psd(p, z):
    """All principal minors of a three-dimensional Hermitian matrix."""
    a, b, c = z[0, 1], z[1, 2], z[0, 2]
    from quantum.electron_current.hajduch_electron_current import mul, conj

    det = (
        p[0] * p[1] * p[2]
        + 2 * mul(mul(a, b), conj(c))[0]
        - p[0] * norm(b)
        - p[1] * norm(c)
        - p[2] * norm(a)
    )
    return (
        min(p) >= 0
        and all(p[i] * p[j] >= norm(v) for (i, j), v in z.items())
        and det >= 0
    )


def target_status(training, target, pair):
    """Necessary condition under all simultaneous measurement intervals.

    Weyl: if a possible true matrix is positive then the observed matrix
    plus the spectral error bound times identity must also be positive.
    """
    (p, z), (dp, dz) = training
    (_, w), (_, dw) = target
    z = {**z, pair: w[pair]}
    dz = {**dz, pair: dw[pair]}
    err = root_up(sum(x * x for x in dp) + 2 * sum(norm(v) for v in dz.values()))
    if psd(p, z):
        return "center feasible"
    if not psd([x + err for x in p], z):
        return "excluded"
    return "unresolved"


def distance_limits(a, b):
    """Necessary lower and sufficient upper bounds on central trace distance."""
    from .completion import disk, distance2

    p, z = a
    q, w = b
    direct2 = distance2(z[0, 2], w[0, 2])
    # Trace distance bounds every population and every balanced quadrature
    # difference after allowing for the average population on that pair.
    lower = max(max(abs(x - y) for x, y in zip(p, q)), root_bounds(direct2, GRID)[0])
    da, db = disk(p, z, (1, 2)), disk(q, w, (0, 1))
    if da.radius2 is None or db.radius2 is None:
        return lower, None
    m12 = root_up(da.radius2) + root_up(distance2(da.center, w[1, 2]))
    m01 = root_up(db.radius2) + root_up(distance2(db.center, z[0, 1]))
    fro2 = sum((x - y) ** 2 for x, y in zip(p, q)) + 2 * (
        direct2 + m12 * m12 + m01 * m01
    )
    return lower, min(1, root_up(F(2, 3) * fro2))
