"""Common circular acceptance on scalar counts, with interval bounds on stored waves."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from math import comb, factorial
import sys
import numpy as np
from flint import arb, arb_poly, ctx
from . import radial_detector as r
from .data import save, sha
from .g_return import jsonable

ROOT = r.ROOT
P = arb_poly
cg = r.p.cs.fr.fa.readout.cg


def CAP():
    return arb("0.004") / (2 * arb.pi())


def norm(p):
    return sum(map(abs, p.coeffs()), arb(0))


def outward(a, side):
    return float(
        np.nextafter(float(a.lower() if side < 0 else a.upper()), side * np.inf)
    )


def born(data, l, x, depth):
    """Expand j_l(qr)/q^l and 1/q² on the full angular interval |z| <= 1."""
    ki = arb(float(data["ki"]))
    k = ki * arb(float(data["speeds"][l + 1]))
    q2 = P([ki * ki + k * k]) - x * (2 * ki * k)
    u = abs(q2[1]) / q2[0]
    if not u < 1:
        raise ArithmeticError("Forward singularity beyond expansion")
    edge = list(map(arb, map(float, data["edge"])))
    w = list(map(arb, map(float, data["overlaps"][l + 1])))
    rs = [x * x for x in edge]
    a = [t * x**l for t, x in zip(w, edge)]

    # For j1 the factorial numerator at order n is 2(n+1).
    def value(n):
        return arb((-1) ** n * (2 * n + 2 if l else 1)) / factorial(2 * n + 1 + 2 * l)

    steps = max(154, int(float((max(rs) * norm(q2)).sqrt())) + 94)
    power = []
    for n in range(steps):
        power.append(value(n) * sum(a))
        a = [s * y for s, y in zip(a, rs)]
    if not max(rs) * norm(q2) / (2 * steps) ** 2 < arb("0.5"):
        raise ArithmeticError("Series ratio")
    tail = 2 * abs(value(steps)) * sum(map(abs, a)) * norm(q2) ** steps
    mom = P(power)(q2)
    inv = P([(-q2[1] / q2[0]) ** n / q2[0] for n in range(depth)])
    error = (tail + norm(mom) * u**depth) / (q2[0] - abs(q2[1]))
    z = mom * inv
    # In m=1 remove sin(theta) until after the amplitude is squared.
    factors = (
        [P([-2])]
        if not l
        else [
            (P([ki]) - x * k) * (-2 * arb(3).sqrt()),
            P([-2 * (arb(3) / 2).sqrt() * k]),
        ]
    )
    return [(z * t, error * norm(t)) for t in factors]


def harmonics(data, x):
    seq = [P([1]), x]
    for j in range(1, 113):
        seq.append(((x * seq[-1]) * (2 * j + 1) - seq[-2] * j) * (arb(1) / (j + 1)))
    ki = arb(float(data["ki"]))
    for h, (j, a, ll) in enumerate(data["labels"].tolist()):
        speed = arb(float(data["speeds"][a]))
        fac = (arb((2 * j + 1) * (2 * ll + 1)) / (4 * ki**2 * speed)).sqrt()
        phase = 1j ** (j - ll - 1)
        for m in range(a):
            if ll < m:
                continue
            root = fac * arb(cg(a - 1, m, ll, -m, j))
            if m:
                angular = seq[ll].derivative() * (
                    root / (x[1] * arb(ll * (ll + 1)).sqrt())
                )
            else:
                angular = seq[ll] * root
            yield h, a - 1 + m, phase, angular


def intensities(data, c, d, depth=64):
    x = P([c, d])
    if np.any(data["inc"]):
        raise ValueError("This trial must have coherent events")
    allborn = born(data, 0, x, depth) + born(data, 1, x, depth)
    powers = [P([1]), P([1]), (P([1]) - x * x) * 2]
    base = [[[P([]), P([])] for s in range(2)] for i in range(3)]
    modes = []
    for h, i, phase, angular in harmonics(data, x):
        if data["labels"][h, 0] in range(1, 17):
            modes.append((h, i, phase, angular))
        for s in range(2):
            for value, sign in [(data["cols"][h, s], 1), (data["cols"][h, 2], -1)]:
                t = phase * value
                base[i][s][0] += angular * arb(float(sign * t.real))
                base[i][s][1] += angular * arb(float(sign * t.imag))
    for i, (b, e) in enumerate(allborn):
        for s in range(2):
            base[i][s][int(i > 0)] += b
    errors = [arb(0), arb(0)]
    counts = [P([]), P([])]
    mass = list(map(arb, map(float, data["mass"])))
    for event, w in enumerate(mass):
        amp = [[list(q) for q in t] for t in base]
        for h, i, phase, angular in modes:
            for s in range(2):
                v = phase * data["delta"][event, h, s]
                amp[i][s][0] += angular * arb(float(v.real))
                amp[i][s][1] += angular * arb(float(v.imag))
        for i, t in enumerate(amp):
            idx = int(i > 0)
            for s, parts in enumerate(t):
                weight = (
                    w / sum(mass) * arb(float(data["speeds"][i + 1])) * (1 + 2 * s) / 4
                )
                for m, part in enumerate(parts):
                    reduced = part.truncate(depth)
                    err = norm(part - reduced)
                    if m == idx:
                        err += allborn[i][1]
                    errors[idx] += (
                        norm(powers[i]) * weight * err * (2 * norm(reduced) + err)
                    )
                    counts[idx] += powers[i] * reduced * reduced * weight
    return counts, errors


def rings(c, h, v, n):
    """Azimuthal means of powers of z=(cos(theta)-c)/h at u=(1-cos(alpha))/v."""
    a = P([0, -c * v / h])
    b2 = P([0, 2 * v, -v * v]) * ((1 - c * c) / h**2)
    p = [P([1]), a]
    for m in range(2, n + 1):
        p.append(
            (a * p[-1] * (2 * m - 1) - (a * a - b2) * p[-2] * (m - 1)) * (arb(1) / m)
        )
    return p


def bern(poly, n):
    a = poly.coeffs()
    return [
        sum((a[k] * comb(i, k) / comb(n, k) for k in range(min(i + 1, len(a)))), arb(0))
        for i in range(n + 1)
    ]


def range_ratio(num, den):
    n = max(128, num.degree(), den.degree())
    a, b = bern(num, n), bern(den, n)
    if not all(v > 0 for v in b):
        raise ArithmeticError("Nonpositive control denominator")
    t = [u / v for u, v in zip(a, b)]
    return [min(outward(v, -1) for v in t), max(outward(v, 1) for v in t)]


def angular(counts, errors, c, h, v):
    terms = rings(c, h, v, max(p.degree() for p in counts))
    # Add a uniform remainder only after angular averaging. Its sign can vary with azimuth.
    q = [
        sum((b * t for t, b in zip(terms, p.coeffs())), P([])) + P([arb(0, e.upper())])
        for p, e in zip(counts, errors)
    ]
    uniform = [p.integral()(1) for p in q]
    return dict(
        range=range_ratio(*q),
        uniform=float(uniform[0] / uniform[1]),
        edge=float(q[0](1) / q[1](1)),
        counts=list(map(float, uniform)),
    )


def points(data, x):
    """Independent double-precision count integral with directly sampled harmonics."""
    from scipy.special import eval_legendre, lpmv, spherical_jn

    ki = float(data["ki"])
    val = np.zeros((len(x), 2))
    for a, l, m in ((1, 0, 0), (2, 1, 0), (2, 1, 1)):
        k = ki * data["speeds"][a]
        q = np.sqrt(ki**2 + k**2 - 2 * ki * k * x)
        z = spherical_jn(l, q[:, None] * data["edge"]) @ data["overlaps"][a]
        if l:
            z = (
                z
                * 1j
                * np.sqrt(3)
                * ((ki - k * x) if not m else k * np.sqrt((1 - x * x) / 2))
                / q
            )
        b = -2 * z / q**2
        factors = []
        ix = np.flatnonzero(data["labels"][:, 1] == a)
        for j, _, ell in data["labels"][ix].tolist():
            h = (
                eval_legendre(ell, x)
                if not m
                else (
                    np.zeros(len(x))
                    if not ell
                    else -lpmv(1, ell, x) / np.sqrt(ell * (ell + 1))
                )
            )
            fac = (
                np.sqrt((2 * j + 1) * (2 * ell + 1) / (4 * ki * k))
                * 1j ** (j - ell - 1)
                * cg(l, m, ell, -m, j)
            )
            factors.append(fac * h)
        factors = np.array(factors).T
        for spin, weight in enumerate([0.25, 0.75]):
            col = data["cols"][ix, spin] - data["cols"][ix, 2]
            amp = b[:, None] + factors @ (col[:, None] + data["delta"][:, ix, spin].T)
            val[:, l] += (
                weight
                * (1 + m)
                * k
                / ki
                * (abs(amp) ** 2 @ data["mass"])
                / sum(data["mass"])
            )
    return val


def direct_check(data, angle, ref):
    a = np.deg2rad(angle)
    u, w = np.polynomial.legendre.leggauss(12)
    z = 1 - float(CAP()) * (1 + u) / 2
    phi = np.arange(48) * np.pi / 24
    x = np.cos(a) * z[:, None] + np.sin(a) * np.sqrt(1 - z * z)[:, None] * np.cos(phi)
    y = w @ points(data, x.ravel()).reshape(12, 48, 2).mean(axis=1) / 2
    err = max(abs(y - ref["counts"]))
    if err > 1.0e-10:
        raise ArithmeticError(("Independent cap integral", y, err))
    return err


def study(k, n, angle):
    r.verify("aperture")
    doc, data = r.load(k, n)
    t = doc["tests"][r.NAME]
    with ctx.workprec(384):
        rad = arb.pi() / 180
        cap = (1 - CAP()).acos()
        c = (rad * angle).cos()
        h = (rad * (angle + cap / rad + 1)).cos()
        h = max(abs(c - h), abs(c - (rad * (angle - 1) - cap).cos()))
        counts, errors = intensities(data, c, h)
        vals = np.array([float(p(0)) for p in counts])
        if max(errors) > arb("1e-12"):
            raise ArithmeticError(errors)
        at = next(
            i
            for i, row in enumerate(r.rows())
            if row["angle"] == angle and row["channel"] == "s_over_p"
        )
        error = max(abs(vals - t["counts"][at]))
        if error > 1.0e-10:
            raise ArithmeticError((error, vals, t["counts"][at]))
        result = dict(
            code=sha(__file__),
            source=doc["amplitudes"],
            protocol=sha(ROOT / "aperture.sha256"),
            angle=angle,
            half_angle=float(cap / rad),
            point_error=error,
            center=vals[0] / vals[1],
            errors=[outward(x, 1) for x in errors],
            detector=angular(counts, errors, c, h, CAP()),
            both=angular(counts, errors, c, h, 1 - (cap + rad).cos()),
        )
        result["independent"] = direct_check(data, angle, result["detector"])
        result["offsets"] = {
            str(v): float(counts[0](z) / counts[1](z))
            for v in (-2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2)
            for z in [(((angle + arb(v)) * rad).cos() - c) / h]
        }
        return result


if __name__ == "__main__":
    for key in sys.argv[1:]:
        report = study(key[0], int(key[1:]), 40)
        print(key, report, flush=True)
        save(ROOT / ("aperture-" + key + ".json"), jsonable(report))
