"""Contract all the magnetic amplitudes with bounds on a continuous ring of rays."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from math import comb
import sys
import numpy as np
from flint import arb, arb_mat, ctx
from . import radial_aperture as a, radial_library as lib
from .data import save, sha
from .g_return import jsonable

P, r, ROOT = a.P, a.r, a.ROOT
ANGLE = 40
DEPTH = 64
N = 128


def bern_matrix(polys, n):
    if any(p.degree() > n for p in polys):
        raise ValueError("Degree")
    return arb_mat([a.bern(p, n) for p in polys])


def guard(m, scale, err, tail):
    if (
        m > 2000
        or not 0 <= tail < 1.0e-12
        or not 0 <= err < 1.0e-11
        or not 0 <= scale < 1.0e5
    ):
        raise ValueError("Unbounded numerical error")
    # At most 4 operations in a feature, 1 per product and at most m
    # additions along a dot product path. Products contributing to each
    # feature have sum of absolute values below 12. Allow twice the
    # double spacing and extra headroom for computing the bound.
    return 32 * ((2 * m + 16) * 2.0**-52 * scale + m * err) + 2 * tail + 1.0e-18


def matrices(t, c, h):
    """E=S-.464P. Use the same polynomial for every event's complex load."""
    x = P([c, h])
    powers = [P([1]), P([1]), (P([1]) - x * x) * 2]
    base = [[[P([]), P([])] for s in range(2)] for i in range(3)]
    ang = [{}, {}, {}]
    ids = {row[0]: j for j, row in enumerate(lib.keys(t))}
    for j, i, phase, angular in a.harmonics(t, x):
        if j in ids:
            ang[i][ids[j]] = (phase, angular)
        for s in range(2):
            for value, sign in [(t["cols"][j, s], 1), (t["cols"][j, 2], -1)]:
                z = phase * value
                base[i][s][0] += angular * arb(float(sign * z.real))
                base[i][s][1] += angular * arb(float(sign * z.imag))
    v = a.born(t, 0, x, DEPTH) + a.born(t, 1, x, DEPTH)
    polys = {(): P([])}
    tail = arb(0)
    for i, (b, e) in enumerate(v):
        scale = arb(float(t["speeds"][i + 1])) * (arb("-.464") if i else 1)
        fields = ang[i]
        for s in range(2):
            factor = powers[i] * (scale * (1 + 2 * s) / 4)
            parts = base[i][s]
            parts[int(i > 0)] += b
            for m, u in enumerate(parts):
                z = u.truncate(DEPTH)
                err = a.norm(u - z) + (e if m == int(i > 0) else 0)
                reach = a.norm(z) + 3 * sum(a.norm(q) for _, q in fields.values())
                tail += a.norm(factor) * err * (2 * reach + err)
                parts[m] = z
                polys[()] += factor * z * z
            real, imag = parts

            def add(tag, poly):
                polys[tag] = polys.get(tag, P([])) + poly

            for j, (phase, poly) in fields.items():
                p, q = int(phase.real), int(phase.imag)
                add(("r", s, j), factor * poly * 2 * (real * p + imag * q))
                add(("i", s, j), factor * poly * 2 * (imag * p - real * q))
                for k, (ph, other) in fields.items():
                    if k > j:
                        continue
                    sign = phase * ph.conjugate()
                    if sign.imag:
                        raise ArithmeticError("Unexpected magnetic phase")
                    add(
                        ("q", s, k, j),
                        factor * poly * other * (int(sign.real) * (2 if k != j else 1)),
                    )
    return polys, tail


def basis(t):
    with ctx.workprec(384):
        rad = arb.pi() / 180
        c = (ANGLE * rad).cos()
        edge = arb("3.1") * rad
        v = 1 - edge.cos()
        h = max(abs(c - (ANGLE * rad + s * edge).cos()) for s in (-1, 1))
        polys, tail = matrices(t, c, h)
        d = max(p.degree() for p in polys.values())
        if d > N:
            raise ValueError(d)
        moments = a.rings(c, h, v, d)
        # Pad every row in the common monomial basis before averaging.
        m = arb_mat(
            [p.coeffs() + [arb(0)] * (d + 1 - p.length()) for p in polys.values()]
        )
        controls = (m * bern_matrix(moments, N)).tolist()
        s = np.array([[float(v) for v in row] for row in controls])
        err = max(
            (
                abs(x - arb(float(y))).upper()
                for row, b in zip(controls, s)
                for x, y in zip(row, b)
            ),
            key=float,
        )
        scale = float(1.001 * np.max(abs(s).sum(axis=0)))
        e = a.outward(err, 1)
        tail = a.outward(tail, 1)
        meta = dict(
            size=len(s),
            degree=d,
            order=N,
            tail=tail,
            scale=scale,
            conversion=e,
            guard=guard(len(s), scale, e, tail),
        )
        return list(polys), s, meta


def features(tags, z, inc):
    v = np.empty((len(z), len(tags)))
    for i, tag in enumerate(tags):
        if not tag:
            v[:, i] = 1.0
        elif tag[0] == "q":
            _, s, j, k = tag
            v[:, i] = (
                z[:, s, j].real * z[:, s, k].real + z[:, s, j].imag * z[:, s, k].imag
            )
            if j == k:
                v[:, i] += inc[:, s, j]
        else:
            p, s, j = tag
            v[:, i] = z[:, s, j].real if p == "r" else z[:, s, j].imag
    return v


def contract(tags, m, z, inc):
    if not np.max(abs(z)) < 2.1 or not np.max(abs(inc)) < 1.1:
        raise ValueError("Response bound")
    out = np.empty((len(z), m.shape[1]))
    for i in range(0, len(z), 2048):
        sl = slice(i, i + 2048)
        u = np.zeros(z[sl].shape, float)
        if i < len(inc):
            u[: len(inc[sl])] = inc[sl]
        out[sl] = features(tags, z[sl], u) @ m
    if not np.isfinite(out).all():
        raise ArithmeticError("Nonfinite coefficient")
    return out


def study(k, n):
    doc, t = r.load(k, n)
    tags, m, meta = basis(t)
    print(k, n, meta, flush=True)
    y, z, inc = lib.load(k, n, ["counts", "delta", "inc"])
    coeff = contract(tags, m, z, inc)
    v = coeff[:, 0] - (y[:, 61, 0] - 0.464 * y[:, 61, 1])
    meta["central"] = max(abs(v))
    if meta["central"] > 1.0e-10:
        raise ArithmeticError(("Central", meta["central"]))
    # The mean of Bernstein coefficients integrates a uniform solid-angle cap.
    with ctx.workprec(384):
        c = (arb.pi() * 40 / 180).cos()
        h = c - (arb.pi() * arb("43.1") / 180).cos()
        counts, errors = a.intensities(t, c, h)
        cap = a.angular(counts, errors, c, h, 1 - (arb.pi() * arb("3.1") / 180).cos())
    test = t["mass"] @ coeff[t["ids"]]
    meta["uniform"] = abs(
        float(np.mean(test)) - (cap["counts"][0] - 0.464 * cap["counts"][1])
    )
    if meta["uniform"] > 1.0e-10:
        raise ArithmeticError(meta)
    path = ROOT / f"ring-{k}{n}.npy"
    np.save(path, coeff)
    meta.update(
        code=sha(__file__),
        algebra=sha(a.__file__),
        library=sha(ROOT / f"library-{k}{n}.json"),
        data=sha(path),
        trial=test,
    )
    print(k, n, meta["central"], meta["uniform"], test.min(), test.max(), flush=True)
    save(path.with_suffix(".json"), jsonable(meta))


if __name__ == "__main__":
    for key in sys.argv[1:]:
        study(key[0], int(key[1:]))
