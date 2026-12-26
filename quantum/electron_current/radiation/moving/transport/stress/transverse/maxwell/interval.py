"""Static signed interval of the two eigenchannels in a conformal metric."""
from math import hypot, sqrt
from flint import arb, ctx
import numpy as np

from ...clock import neutral, poles
from ...clock.response import certificate
from ...spectrum import Ring

Q = 2.59951690178
RATIOS = {"left": .9, "mid": 1., "right": 1.1}
GRIDS = ((32, 4), (64, 4), (96, 4), (64, 8))


def reading(q, xi, form=neutral.triangle):
    """First-order energy shifts, normalized only after taking the signed difference."""
    energies, shifts = [], []
    for factor in (1.01, .99):
        s = poles.root(factor*poles.base())
        e = hypot(sqrt(s), q/2)
        p, norm = poles.loop(s)
        terms = [(a*a+xi*q*q/2)*form(a, b, s, np.array([q]))[0]
                 for a, b in ((poles.A, poles.B), (poles.B, poles.A))]
        energies.append(e)
        shifts.append(float((sum(terms)-p/norm)/e))
    gap = energies[1]-energies[0]
    return dict(q=q, xi=xi, energies=energies, shifts=shifts, gap=gap,
                levels=[x/e for x, e in zip(shifts, energies)],
                beat=(shifts[1]-shifts[0])/gap, mean=sum(shifts)/sum(energies))


def enclosure(q, pair):
    """Closed triangle using 4 pi times the pole integral and its derivative."""
    a, b = arb(".2"), arb(".8")
    energies, shifts = [], []
    for level in pair:
        s = level.mass**2
        t = s-a*a-b*b
        det = 4*a*a*b*b-t*t
        p = certificate.integral(s, a, b)
        norm = (2+t*p)/det
        e = (s+q*q/4).sqrt()
        shift = -p/norm
        for u, v in ((a, b), (b, a)):
            x = q/(2*u)
            bubble = 1/(u*u) if q.is_zero() else x.asinh()/(x*u*u*(1+x*x).sqrt())
            leg = ((s+v*v-u*u)*p+(s+u*u-v*v+q*q/2)*bubble)/((det+v*v*q*q)*norm)
            shift += (u*u+q*q/4)*leg
        shifts.append(shift/e)
        energies.append(e)
    gap = energies[1]-energies[0]
    if not gap > 0:
        raise ArithmeticError("unresolved moving gap")
    return (shifts[1]-shifts[0])/gap, [u/v for u, v in zip(shifts, energies)]


def bracket():
    """Report exact endpoints on a fixed decimal grid and outward interval signs."""
    with ctx.workprec(192):
        pair = certificate.levels(".20")
        scale = 10**14
        lo, hi = 0, 259951690178000

        def value(i):
            return enclosure(arb(i)/scale, pair)[0]

        if not value(lo) > 0 > value(hi):
            raise ArithmeticError("unbracketed transfer")
        while hi-lo > 1:
            mid = (lo+hi)//2
            test = value(mid)
            if test > 0:
                lo = mid
            elif test < 0:
                hi = mid
            else:
                raise ArithmeticError("increase precision")
        q = arb(lo).union(arb(hi))/scale
        beat, levels = enclosure(q, pair)
        if not (all(r > 0 for r in levels) and beat.contains(0) and value(lo) > 0 > value(hi)):
            raise ArithmeticError("lost signs")
        return dict(bits=ctx.prec, lo=lo, hi=hi, denominator=scale, width=(hi-lo)/scale,
                    mid=(lo+hi)/(2*scale), signs=[str(value(i)) for i in (lo, hi)],
                    levels=[str(v) for v in levels], beat=str(beat))


def continuum():
    cert = bracket()
    points, flags = {}, []
    settings = [(key, cert["mid"]*factor, .5) for key, factor in RATIOS.items()]
    for law, xi in (("bare", 0.), ("half", .5)):
        settings.extend([(law, Q, xi), (law+"0", 0., xi)])
    for tag, q, xi in settings:
        point = reading(q, xi)
        independent = reading(q, xi, neutral.parameters)
        if abs(point["beat"]-independent["beat"]) >= 1e-7:
            flags.append("triangle-"+tag)
        if q == 0 and abs(point["beat"]-1) >= 1e-7:
            flags.append("forward-"+tag)
        points[tag] = dict(closed=point, integrated=independent)
    return dict(bracket=cert, points=points, flags=flags)


def spectrum(tag, n, periods, channel):
    q = RATIOS[tag]*bracket()["mid"]
    ring = Ring(q, n, periods)
    ring.lam *= channel/100
    flat = ring.solve(0., "half")
    samples, slopes = [], []
    drift = abs(flat["even"]-flat["odd"])
    for eps in (.002, .001, .0005):
        a, b = [ring.solve(sign*eps, "half") for sign in (1, -1)]
        samples.extend((a, b))
        drift = max(drift, abs(a["even"]-b["odd"]), abs(a["odd"]-b["even"]))
        slopes.append(((a["even"]-a["odd"])-(b["even"]-b["odd"]))/(2*eps))
    coarse, fine = [(4*b-a)/3 for a, b in zip(slopes, slopes[1:])]
    spectra = [flat, *samples]
    margin = min(row["margin"] for row in spectra)
    isolation = min(row["threshold"]-max(row["even"], row["odd"]) for row in spectra)
    flags = [label for label, good in (("parity", drift < 1e-9), ("level", fine > 0),
             ("stability", margin > 0), ("bound", isolation > 0)) if not good]
    return dict(q=q, n=n, periods=periods, pitch=ring.h, strength=ring.lam, channel=channel,
                flat=flat, samples=samples, slopes=slopes, coarse=coarse, fine=fine,
                margin=margin, isolation=isolation, exchange=drift, flags=flags)
