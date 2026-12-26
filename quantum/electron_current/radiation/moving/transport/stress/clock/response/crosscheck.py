"""Independent quadratures, free-sign linear programmes and the supplied integer check."""
from math import hypot, pi, sqrt
from pathlib import Path
import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, linprog
from flint import arb, ctx
from .. import poles
from . import certificate as c, receiver

INTERVALS = Path(__file__).with_name("intervals.json")


def supplied():
    receipt = json.loads(INTERVALS.read_bytes())
    ctx.prec = 192
    pairs = [c.levels(a) for a in c.MASSES]
    targets = []
    for a, pair in zip(c.MASSES, pairs):
        targets.append(arb(a))
        for r in pair:
            targets.extend([r.mass, r.x, r.y, r.row[2]])
        targets.append(2*arb.pi()/(pair[1].mass-pair[0].mass))
    targets.extend([c.density(pairs[-1], 1, 0), pairs[-1][0].x/pairs[-1][1].x-1])
    targets.extend(c.optimum([p[j] for p in pairs])[0] for j in (0, 1))
    for k in (1, 2, 3):
        factor, values = c.critical(k, pairs)
        targets.append(factor)
        for a, v in zip(c.MASSES, values):
            targets.extend([arb(a), v])
    for i in (1, 2):
        targets.extend([arb(c.MASSES[i]), c.response_matrix([pairs[0], pairs[i]]).det()])
    boxes = receipt["boxes"]
    if len(boxes) != len(targets):
        raise ValueError("unparsed reference output")
    flags = [i for i, ((lo, hi), v) in enumerate(zip(boxes, targets))
             if not arb(lo).union(arb(hi)).overlaps(v)]
    return dict(checker=receipt["checker"], comparisons=len(boxes), flags=flags)


def spatial_pole(p, strength, a, b, order):
    kinetic, weight = poles.spatial(p, a, b, order)
    def residual(s):
        return np.sum(weight/(kinetic-s))-1/strength
    return sqrt(brentq(residual, 0., p*p+(a+b)**2-1e-10, xtol=2e-15, rtol=1e-15))


def integral(fn):
    return quad(fn, 0., 1., epsabs=1e-12, epsrel=2e-13)[0]/(4*pi)


def quadrature():
    strength = 1/integral(lambda z: 1/(.2**2*z+.8**2*(1-z)-.98**2*z*(1-z)))
    rows, flags = [], []
    for a in map(float, c.MASSES):
        pair = []
        for j in c.SIGNS:
            lam = strength*(1+j*.01)
            masses = [spatial_pole(0., lam, a, .8, n) for n in (320, 640)]
            s = masses[-1]**2
            def inv(z):
                return (a*a*z+.8**2*(1-z)-s*z*(1-z))**-2
            den = 2*s*integral(lambda z: z*(1-z)*inv(z))
            x = integral(lambda z: z*inv(z))/den
            y = integral(lambda z: (1-z)*inv(z))/den
            pair.append(dict(coarse=masses[0], mass=masses[-1], x=x, y=y))
        rows.append(dict(levels=pair, period=2*pi/(pair[1]["mass"]-pair[0]["mass"])))
    programs = []
    for j in range(2):
        matrix = np.array([[pair["levels"][j][k] for k in ("x", "y")] for pair in rows])
        # Each sign of each residual is constrained. Do not use the solver's
        # default nonnegative bounds on u and v.
        inequality = np.c_[np.vstack([matrix, -matrix]), -np.ones(6)]
        result = linprog([0., 0., 1.], inequality, [1.]*3+[-1.]*3,
                         bounds=[(None, None), (None, None), (0., None)], method="highs")
        if not result.success:
            raise ArithmeticError(result.message)
        residuals = 1-matrix@result.x[:2]
        programs.append(dict(weights=result.x[:2].tolist(), error=result.fun,
                             residuals=residuals.tolist()))
    return dict(strength=strength, pairs=rows, programs=programs, flags=flags)


def moving(order):
    """Fixed momentum in the frame of the static source. Change the Hamiltonian inputs."""
    rows, flags = {}, []
    for key in ("tuned20", "tuned35", "forward20", "forward35", "third80",
                "common80", "scale20", "scale35", "scale80"):
        a, slopes = receiver.settings(key)
        records = []
        for p in (0., .2, .5):
            readings = []
            for eps in receiver.STEPS:
                (a2, *b2), scale = receiver.perturb(a, slopes, eps)
                readings.append([spatial_pole(p, poles.base()*scale*(1+j*.01),
                                              sqrt(a2), sqrt(b), order)
                                 for j, b in zip(c.SIGNS, b2)])
            slopes_p = [receiver.normalized(v)[-1] for v in zip(*readings)]
            records.append(dict(p=p, energies=readings[0], slopes=slopes_p))
        rest = records[0]
        for r in records:
            mass = np.array(rest["energies"])
            predicted = rest["slopes"]*(mass/np.hypot(mass, r["p"]))**2
            r["scalar_error"] = float(np.max(abs(predicted-r["slopes"])))
            r["uniform_difference"] = np.subtract(r["slopes"], rest["slopes"]).tolist()
            r["dispersion_error"] = max(abs(e-hypot(m, r["p"]))
                                        for e, m in zip(r["energies"], mass))
            if r["dispersion_error"] > 1e-9 or r["scalar_error"] > 1e-6:
                flags.append([key, r["p"]])
        rows[key] = records
    return dict(order=order, cases=rows, flags=flags)
