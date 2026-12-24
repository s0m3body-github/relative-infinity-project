"""Minimum angular support for a shared rotating ray distribution at 20° and 40°."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from flint import arb, ctx
from . import radial_aperture as a, radial_linked as link
from .data import save, sha
from .g_return import jsonable

P, r, ROOT = a.P, a.r, a.ROOT


def ray(theta20, theta40):
    rad = arb.pi() / 180
    s, c = (20 * rad).sin_cos()
    x, y = (theta20 * rad).cos(), (theta40 * rad).cos()
    u = 2 * c * x - y
    v = (x - u * c) / s
    if not u * u + v * v < 1:
        raise ValueError("No physical ray")
    return dict(
        radius=a.outward(u.acos() / rad, 1),
        tilt=float((u * u + v * v).sqrt().acos() / rad),
        azimuth=float((-v / u).atan() / rad),
        theta20=float(theta20),
        theta40=float(theta40),
    )


def root(poly, c, h, angle, sign):
    rad = arb.pi() / 180
    lo, hi = arb(angle - 2), arb(angle + 2)
    for i in range(50):
        mid = (lo + hi) / 2
        if sign * poly(((mid * rad).cos() - c) / h) > 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def study():
    r.verify("short")
    doc, t = r.load("H", 4)
    q = doc["tests"][r.NAME]["counts"][96][1]
    with ctx.workprec(384):
        rad = arb.pi() / 180
        reach = arb("3.1")

        def center(angle):
            return (angle * rad).cos(), (angle * rad).cos() - (
                (angle + reach) * rad
            ).cos()

        x, h = center(20)
        y, k = center(40)
        (_, p), (es, ep) = a.intensities(t, x, h, depth=96)
        (s, v), (ds, dv) = a.intensities(t, y, k)
        f = p - arb(".429") * arb(float(q))
        g = s - v * arb(".464")
        df = ep
        dg = ds + dv * arb(".464")
        if not df + dg < arb("1e-12"):
            raise ArithmeticError("Wide series")
        # A monotonic polynomial lower envelope suffices. Apply the error once.
        poly = f.derivative()(P([-1, 2]))
        slope = min(a.outward(v, -1) for v in a.bern(poly, poly.degree()))
        if slope <= 0:
            raise ArithmeticError("Use subdivisions")
        theta20 = root(f, x, h, 20, -1)
        theta40 = root(g, y, k, 40, 1)

        def value(theta, c, h):
            return ((theta * rad).cos() - c) / h

        move = arb("1e-7")
        w = ray(theta20 + move, theta40 - move)
        before = value(theta20 + move, x, h)
        after = value(theta40 - move, y, k)
        test = [p(before) / arb(float(q)), s(after) / v(after)]
        if not (
            p(before) + df < arb(".429") * arb(float(q))
            and g(after) + dg < 0
            and p(before) - df > arb(".413") * arb(float(q))
            and s(after) - ds > arb(".380") * (v(after) + dv)
        ):
            raise ArithmeticError("No simultaneous witness")
        # Taylor coefficients of the penetrating ray in x40. Match slopes at the two edges.
        mult = (
            -2
            * x
            * h
            * g.derivative()(value(theta40, y, k))
            / (k * f.derivative()(value(theta20, x, h)))
        )
        if not mult > 0:
            raise ArithmeticError("No separating slope")
        scale = arb(str(round(float(mult), 9)))

        def proof(cut):
            u = (cut * rad).cos()
            a0 = ((40 + cut) * rad).cos()
            a1 = ((40 - cut) * rad).cos()
            z = P([a0, a1 - a0])
            p20 = f((z + u) * (1 / (2 * x * h)) - x / h)
            excess = g((z - y) * (1 / k)) + scale * p20
            low = []
            for piece in range(16):
                section = excess(P([arb(piece) / 16, arb(1) / 16]))
                low.append(
                    min(
                        a.outward(v - dg - scale * df, -1)
                        for v in a.bern(section, section.degree())
                    )
                )
            return min(low)

        cut = arb(str(np.floor(w["radius"] * 1000) / 1000)) - arb(".001")
        margin = proof(cut)
        if margin <= 0:
            raise ArithmeticError((w, margin, scale))
        # Coplanar rays have equal angular errors at both settings.
        a20 = link.extrema(f * scale, x, h, df * scale, 20, 8192)
        a40 = link.extrema(g, y, k, dg, 40, 8192)
        same = float(np.nextafter(min(a20[0] + a40[0]), -np.inf))
        return dict(
            code=sha(__file__),
            algebra=sha(a.__file__),
            source=doc["amplitudes"],
            protocol=sha(ROOT / "short.sha256"),
            slope=slope,
            in_plane=same,
            certified=a.outward(cut, -1),
            lower=margin,
            upper=w["radius"],
            trial=w,
            readings=list(map(float, test)),
            Q=q,
            multiplier=float(scale),
            errors=[a.outward(t, 1) for t in (df, dg)],
            cap=float((1 - a.CAP()).acos() / rad),
        )


if __name__ == "__main__":
    out = study()
    save(ROOT / "short.json", jsonable(out))
    print(out)
