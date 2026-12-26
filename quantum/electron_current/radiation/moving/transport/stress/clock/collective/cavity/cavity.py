"""Motion of a finite spherical layer at fixed material number."""
from functools import lru_cache
from math import pi
import numpy as np
from scipy.optimize import brentq
from scipy.special import beta, roots_legendre
from ..signals import odd

RADII = (6, 8, 12)
VARIANTS = ("free", "shared")
ORDERS = (48, 96)
GAIN = .001
NORM = 1/(2*beta(.5, 7))


@lru_cache(None)
def nodes(n):
    z, w = roots_legendre(n)
    return (z+1)/2, w/2


def rule(a, n):
    t, w = nodes(n)
    return a-2+4*t, 4*w


def shape(a, r):
    y = (r-a)/2
    z = np.maximum(0., 1-y*y)
    # Radial probability density and its two translation derivatives divided by r.
    return NORM*z**6, NORM*6*y*z**5/r, NORM*(30*y*y-3*z)*z**4/r


def gradient(k, r):
    return (np.cos(k*r)-np.sinc(k*r/pi))/r


def zero(a, n):
    r, w = rule(a, n)
    g = shape(a, r)[0]
    return brentq(lambda x: w@(g*gradient(x, r)), 3/a, 6/a, xtol=2e-15)


def material(kind, variant, held):
    row, m, q, mu, u = odd.model(kind, 3, "base", "fine", variant == "shared")
    c = q@u
    return dict(m=m, q=q, mu=mu, u=u, c=c, weight=7*GAIN*c[held]**2,
                mass=m[held], g=row["g"], held=held)


def solution(a, radii, mu, omega, order=48):
    """Split the outgoing Green kernel at its derivative jump."""
    k = np.sqrt(complex(omega**2-mu**2))
    t, w = nodes(order)
    r = np.atleast_1d(radii)
    middle = np.clip(r, a-2, a+2)
    result = np.zeros(len(r), complex)
    for left, right, inner in ((np.full_like(middle, a-2), middle, True),
                                (middle, np.full_like(middle, a+2), False)):
        live = right > left
        span = right[live]-left[live]
        s = left[live, None]+span[:, None]*t
        near, far = (s, r[live, None]) if inner else (r[live, None], s)
        kernel = near*np.sinc(k*near/pi)*np.exp(1j*k*far)
        result[live] += span*((shape(a, s)[1]*kernel)@w)
    return result


def reaction(a, mat, omega, n):
    r, w = rule(a, n)
    h = shape(a, r)[1]
    result = np.array([w@(h*solution(a, r, mu, omega, n)) for mu in mat["mu"]])
    return mat["weight"]@result


def radiation(a, mat, omega, n):
    r, w = rule(a, n)
    g, h, h2 = shape(a, r)
    rows = []
    for mass, weight in zip(mat["mu"], mat["weight"]):
        if omega <= mass:
            continue
        k = np.sqrt(omega**2-mass**2)
        factor = r*np.sinc(k*r/pi)
        slope = (w*h)@factor
        curvature = (w*h2)@factor
        # Independently translate the normalized material density.
        def shifted(x):
            return w@(g*np.sinc(k*(r+x)/pi))
        estimates = []
        for d in (.004, .002):
            estimates.append(np.array([(shifted(d)-shifted(-d))/(2*d),
                                       (shifted(d)-2*shifted(0.)+shifted(-d))/d**2]))
        derivative = (4*estimates[1]-estimates[0])/3
        error = max(abs(derivative-[slope, curvature]))
        rows.append(dict(mu=mass, k=k, weight=weight, first=slope, second=curvature,
                         derivative=derivative.tolist(), error=error, flux=weight*omega*k/2))
    return dict(channels=rows, power=sum(r["flux"]*r["first"]**2 for r in rows))


def harmonic(arm):
    rows = arm["channels"]
    c = sum(r["flux"]*r["first"]*r["second"]/4 for r in rows)
    d = sum(r["flux"]*r["first"]**2 for r in rows)
    alpha = -c/d if d else 0.
    floor = sum(r["flux"]*(alpha*r["first"]+r["second"]/4)**2 for r in rows)
    common = next(r for r in rows if r["mu"] == 0.)
    return dict(alpha=alpha, floor=floor, single=-common["second"]/(4*common["first"]),
                circular=sum(r["flux"]*(r["second"]/4)**2 for r in rows))


def trial(kind, variant, held, a, n):
    mat = material(kind, variant, held)
    root = zero(a, n)
    rad = {key: radiation(a, mat, root*factor, n)
           for key, factor in (("lower", .98), ("center", 1.), ("upper", 1.02), ("double", 2.))}
    high = harmonic(rad["double"])
    eq = reaction(a, mat, 0., n).real
    load = reaction(a, mat, root, n)
    spring = mat["mass"]*root**2+load.real
    locations = np.array([1., 2., 30.])
    static = solution(a, locations, 0., 0., n).real
    field = solution(a, locations, 0., root, n)
    signed = np.array([solution(a, locations, m, root, n).real for m in mat["mu"]])
    flags = []
    err = max(c["error"] for arm in rad.values() for c in arm["channels"])
    if err > 1e-8 or abs(root*load.imag/2-rad["center"]["power"]) > 1e-14:
        flags.append("translation")
    if min(rad[k]["power"] for k in ("lower", "upper")) <= 0 or spring <= eq:
        flags.append("stability")
    if max(abs(static[2]), abs(static[1]-2*static[0]), abs(field[2])) > 1e-10:
        flags.append("node")
    if a == 8 and (root >= min(mat["mu"][mat["mu"] > 0]) or abs(field[1]) < 1e-4 or
                   rad["center"]["power"] > 1e-22 or not 0 < high["floor"] <= high["circular"]):
        flags.append("carrier")
    if a == 6 and variant == "free" and rad["center"]["power"] <= 1e-12:
        flags.append("open")
    return dict(kind=kind, variant=variant, held=held, a=a, n=n, root=root, mass=mat["mass"],
                mu=mat["mu"].tolist(), weights=mat["weight"].tolist(), static=static.tolist(),
                signed=signed.tolist(), real=load.real, imag=load.imag, equilibrium=eq,
                spring=spring, margin=spring-eq, radiation=rad, harmonic=high, error=err, flags=flags)
