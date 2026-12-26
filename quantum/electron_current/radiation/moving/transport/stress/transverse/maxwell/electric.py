"""Separate Maxwell and matter projections. No trace input to direct()."""
from math import pi, sqrt
from functools import lru_cache

from flint import arb, ctx
import numpy as np
from scipy.special import roots_legendre

from .. import coulomb

MASSES = (1, 2, 3, 5, 7, 8, 9)
ORDERS = (96, 192, 384)


def grid(m):
    beta = m*(1-m)
    zero = 2/sqrt(beta)
    return (.05, .25, .5, 1., 1.5, 2., 3.5, 8., 12., 4/(1+sqrt(1+4*beta)),
            zero*(1-1e-5), zero, zero*(1+1e-5))


@lru_cache(None)
def rule(order):
    x, w = roots_legendre(order)
    return (x+1)/2, w/2


def direct(m, z, order):
    """Point self terms in position space, interference in momentum space."""
    if not (0 < m < 1 and z > 0):
        raise ValueError("positive masses and transfer required")
    x, weights = rule(order)
    u2 = x*x
    ml = mt = sl = st = 0.
    for c in (m, 1-m):
        t = (c*z/2)**2
        radial = (1-t*u2)/(1+t*u2)**2
        ml += c/2*(weights@((1-u2)*radial))
        mt += c/4*(weights@((1+u2)*radial))
        subtracted = -pi*z*x/(2*(1+t)**2)
        sl += weights@((.5-u2)*subtracted)
        st += weights@(u2/2*subtracted)

    # Prolate coordinates about 0 and q. Duffy triangles at both foci.
    r, y = x[:, None], x[None, :]
    area = np.outer(weights, weights)*r
    cl = ct = 0.
    for u, w in ((r, r*y), (r*y, r)):
        lam = 1/(1-u)
        for v in (1-w, w-1):
            kz = z/2*(1+lam*v)
            perp = z*z/4*(lam*lam-1)*(1-v*v)
            density = 16/(4+perp+(kz-m*z)**2)**2
            factor = -4/(pi*z)*area*density/(1-(v/lam)**2)
            parallel = kz*(z-kz)
            cl += np.sum(factor*(parallel+perp)/2)
            ct -= np.sum(factor*parallel/2)
    scale = 4/(m*(1-m)*z*z)
    photon = scale*((cl-ct)+(sl-st))
    return {k: float(v) for k, v in dict(crossL=cl, crossT=ct, selfL=sl, selfT=st,
            matterL=ml, matterT=mt, balance=cl+sl+ml, photon=photon,
            total=photon+scale*(ml-mt), noSelf=scale*((cl-ct)+(ml-mt))).items()}


def projections(mass, z):
    """Analytic projections in beta D units. Evaluate the removable point by series."""
    m = arb(str(mass))
    beta = m*(1-m)
    fractions = (m, 1-m)
    x = [z*c/2 for c in fractions]
    h = [(1-v.atan()/v)/v**2 for v in x]
    f = [1/(1+v*v) for v in x]
    ml = sum(c*a for c, a in zip(fractions, h))
    matter = 2*sum(c*(3*a-b) for c, a, b in zip(fractions, h, f))/z**2
    own = arb.pi()*sum(a*a for a in f)/(4*z)
    nu = (4-beta*z*z)/(2*z)
    if abs(nu) < arb(".001"):
        # atan series with a geometric tail bound, also valid for balls containing zero.
        g = sum((-nu**2)**j/(2*j+3) for j in range(10))+arb(0, "1e-60")
    else:
        g = (1-nu.atan()/nu)/nu**2
    photon = own-6*ml/z**2+4*nu*g/z**3
    printed = own-6*ml/z**2+4*g/z**3
    return dict(nu=nu, photon=photon, printedPhoton=printed, matter=matter,
                total=photon+matter, printed=printed+matter, noSelf=photon+matter-own)


def reference(m, z):
    if not (0 < m < 1 and z > 0):
        raise ValueError("positive masses and transfer required")
    with ctx.workprec(192):
        result = projections(m, arb(str(z)))
        return {k: float(v) if k == "nu" else float(v)/(m*(1-m)) for k, v in result.items()}


def asymptotics(mass):
    with ctx.workprec(192):
        m = arb(str(mass))
        beta = m*(1-m)
        points = []
        for exponent in (3, 5, 7):
            z = arb(10)**(-exponent)
            ref = projections(mass, z)
            points.append(dict(z=float(z), slope=float((ref["total"]-(1-beta))/z),
                          printed=float(z**2*ref["printed"]), noSelf=float(z*ref["noSelf"]),
                          photon=float(ref["photon"]/beta), total=float(ref["total"]/beta)))
        return points


def trial(tenth, order):
    m = tenth/10
    points = []
    for z in grid(m):
        reading = direct(m, z, order)
        ref = reference(m, z)
        trace = coulomb.compare(z, m)["direct"] if z < 4 else None
        points.append(dict(z=z, reading=reading, reference=ref, trace=trace))
    return dict(m=m, order=order, points=points, flags=[])


def limits():
    rows, flags = {}, []
    for tenth in MASSES:
        m = tenth/10
        series = asymptotics(m)
        last = series[-1]
        if max(abs(last["slope"]+pi/8), abs(last["noSelf"]+pi/2),
               abs(last["printed"]+2)) >= 1e-5:
            flags.append(str(tenth))
        rows[str(tenth)] = dict(series=series, xi=1/(4*m*(1-m)))
    return dict(masses=rows, flags=flags)
