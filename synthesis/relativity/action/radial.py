"""Direct radial quadrature for a family of conservative two-body mass shells."""

from decimal import Decimal as D, localcontext
from itertools import product
from functools import lru_cache
import sys
from rip_queue.progress import report

LAWS = ("alternate", "exponential", "dressed", "reference")
FRACTIONS = (1, 5, 10, 20, 35, 48, 50, 52, 75, 90, 99)
ECC = (2, 5, 9, 10, 20, 35, 50, 61, 80)
MESH = (16, 32, 64, 128, 256)
SCALES = (10**4, 10**5, 10**6, 10**7)
GRID = tuple(product(LAWS, FRACTIONS, ECC))


def leading(eta, law):
    # L1 = A v^4 + B u v^2 + C u v_r^2 - Q u^2 in reduced variables.
    free = (1 - 3 * eta) / 8
    B = 1.5 + eta
    C = 0.0
    if law != "instant":
        B -= eta / 2
        C += eta / 2
    if law == "external":
        B -= 4 * eta
    if law not in ("relative", "instant", "external", "linear"):
        raise ValueError(law)
    return 4 * free + 2 * B + C - (0 if law == "linear" else 0.5)


def deformation(a):
    b = 1 - a
    return (4 - a * b) - b * (1 + b) - a * a / 2


def mass_coefficient(a):
    eta = a * (1 - a)
    return (7 + eta) / 4 + (15 - eta) / 12 - eta / 2


def nonlinear(eta, law):
    # Terms f2'(0) and f3(0) of the radial momentum polynomial.
    if law == "alternate":
        return 15, 8.5
    if law == "exponential":
        return 16, 28 / 3
    if law == "dressed":
        return 15 - 6 * eta, 8.5
    if law == "reference":
        return 15 - 6 * eta, 8.5 - 5 * eta
    raise ValueError(law)


def second(a, e, law):
    eta = a * (1 - a)
    d = 1 - e * e
    slope, cubic = nonlinear(eta, law)
    shift = 6 - (15 - eta) * d / 3 - 2 * deformation(a) * e * e
    return (13.5 + 1.5 * cubic - 3 * shift) / d**2 - slope / (4 * d)


@lru_cache(maxsize=32)
def midpoints(n, precision):
    # cos((j+1/2)*pi/n), using half angles and a rotation. n is a power of 2.
    if n not in MESH:
        raise ValueError(n)
    with localcontext() as ctx:
        ctx.prec = precision
        c = D(0)
        for _ in range(n.bit_length() - 2):
            c = ((1 + c) / 2).sqrt()
        s = (1 - c * c).sqrt()
        x, y = ((1 + c) / 2).sqrt(), ((1 - c) / 2).sqrt()
        nodes = []
        for _ in range(n):
            nodes.append(x)
            x, y = x * c - y * s, y * c + x * s
        return tuple(nodes)


def integral(law, fraction, ecc, scale, n):
    # Units GM=c=1, energy above rest per reduced mass. y=-2E.
    a = D(fraction) / 100
    b = 1 - a
    eta = a * b
    seed = D(ecc) / 100
    y = D(1) / scale
    E = -y / 2
    h = 1 + eta * E
    w = 1 + E + eta * E**2 / 2
    p0 = (w * w - 1) / h**2
    p0e = 2 * w / h - 2 * p0 * eta / h
    f1 = 2 * (2 * w * w - 1) / h
    f1e = 8 * w - f1 * eta / h
    # Compute independently from the spatial scale and lapse expansions.
    if law == "exponential":
        f2 = 8 * w * w - 2
        f2e = 16 * w * h
        f3 = D(28) / 3
    else:
        f2 = (15 * w * w - 3) / 2
        f2e = 15 * w * h
        f3 = D(17) / 2
        if law in ("reference", "dressed"):
            f2 /= h
            f2e = (f2e - eta * f2) / h
        if law == "reference":
            f3 -= 5 * eta
    j2 = (1 - seed * seed) / y
    # Factor out the small third root before the turning-point substitution.
    z = D(0)
    for _ in range(10):
        z -= (z * (z * (p0 * z + f1) + f2 - j2) + f3) / (
            3 * p0 * z * z + 2 * f1 * z + f2 - j2
        )
    if abs(z * (z * (p0 * z + f1) + f2 - j2) + f3) > D("1e-36"):
        raise ArithmeticError("inner root")
    A = (-f1 / p0 - z) / 2
    er = (1 + f3 / (p0 * z * A * A)).sqrt()
    if not 0 < z < A * (1 - er):
        raise ArithmeticError("turning points")
    angle = period = first = D(0)
    for node in midpoints(n, 48):
        R = A * (1 - er * node)
        factor = 1 / (-p0 * (1 - z / R)).sqrt()
        angle += factor / R
        time = factor * (p0e * R + f1e + f2e / R) / 2
        period += time
        first += node * time
    freq = n / period
    x = freq ** (D(2) / 3)
    et = -2 * first / period
    eT = et * (1 + (b * (1 + b) + a * a / 2) * x)
    advance = j2.sqrt() * angle / n - 1
    k0 = 3 * x / (1 - eT * eT)
    return dict(
        period=float((1 - freq / (y * y.sqrt())) / y),
        apsis=float(advance * (1 - eT * eT) / x),
        projection=float((1 - x * (A + eta / 2)) / x),
        deformation=float((er / eT - 1) / x),
        second=float((advance - k0) / x**2),
    )


def packet(law, fraction, ecc):
    if (law, fraction, ecc) not in GRID:
        raise ValueError("unregistered orbit")
    a = fraction / 100
    expected = dict(
        period=(15 - a * (1 - a)) / 8,
        apsis=leading(a * (1 - a), "relative"),
        projection=mass_coefficient(a),
        deformation=deformation(a),
        second=second(a, ecc / 100, law),
    )
    rows = []
    with localcontext() as ctx:
        ctx.prec = 48
        for i, scale in enumerate(SCALES):
            values = [integral(law, fraction, ecc, scale, n) for n in MESH]
            rows.append(dict(scale=scale, values=values))

    def estimate(level):
        xs = [v["values"][level] for v in rows]
        return {
            k: (1000 * xs[-1][k] - 110 * xs[-2][k] + xs[-3][k]) / 891 for k in expected
        }

    # Richardson on scales with a factor ten between them.
    last, prior = estimate(-1), estimate(-2)
    return dict(
        key=[law, fraction, ecc],
        expected=expected,
        rows=rows,
        limit={k: abs(last[k] - v) for k, v in expected.items()},
        refined={k: abs(last[k] - prior[k]) for k in expected},
    )


def series(law, fraction):
    rows = []
    for i, e in enumerate(ECC):
        rows.append(packet(law, fraction, e))
        report(i + 1, len(ECC), "eccentricities")
    return rows


def reduce(packets):
    todo = set(GRID)
    cells = []
    for p, files in packets:
        rows = files["radial.json"]
        if len(rows) != len(ECC):
            raise ValueError("incomplete series")
        for r, e in zip(rows, ECC):
            key = (p["law"], p["fraction"], e)
            if list(key) != r["key"] or key not in todo:
                raise ValueError("unmatched orbit")
            todo.remove(key)
            cells.append(r)
    if todo:
        raise ValueError("incomplete orbit grid")

    def worst(col):
        return {k: max(r[col][k] for r in cells) for k in cells[0][col]}

    return dict(
        count=len(cells),
        limit=worst("limit"),
        refined=worst("refined"),
        closest={r["key"][0]: r for r in cells if r["key"][1:] == [52, 9]},
    )


def main():
    from rip_queue.science import evidence, verdict

    action, *args = sys.argv[1:]
    if action == "trial":
        evidence("radial", series(args[0], int(args[1])))
    elif action == "reduce":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("action-radial")
        evidence("orbits", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
