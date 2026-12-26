"""Static local closure of the direct density ladder. Keep the two vertices reciprocal."""
from functools import lru_cache
from math import pi, sqrt

import numpy as np
from scipy.optimize import brentq

from .. import neutral, poles
from ..response import source

MODES = ("original", "fixed", "induced")
ROOT = .060329374990165
TRANSFERS = {"zero": 0., "left": .9*ROOT, "mid": ROOT, "right": 1.1*ROOT, "old": 2.59951690178}


def screen(c, g, squared):
    coupling = g*c.contact
    return np.linalg.solve(np.eye(len(squared))-coupling/(4*pi*squared), coupling)


def margin(c, g, r=0.):
    x = r/(2*c.particles)
    weight = np.divide(np.arcsin(x), x, out=np.ones_like(x), where=x != 0)
    root = np.sqrt(weight/(4*pi*c.particles**2*np.sqrt(1-x*x)))
    return float(np.linalg.eigvalsh(np.eye(len(x))-g*c.contact*np.outer(root, root))[0])


@lru_cache(None)
def prepare(count):
    c = source.catalogue(count)
    a, b = neutral.channels(c, neutral.bubble(c.particles, 0.))
    g = 2/(1+sqrt(1+4*a*b))
    w = screen(c, g, c.particles**2)
    derivative = np.array([-w[i]*w[j]/(4*pi*c.particles**4) for i, j in c.legs])
    return c, g, w, derivative


def response(count, q, mode):
    if mode not in MODES or q < 0:
        raise ValueError("unknown probe")
    c, g, _, d = prepare(count)
    if mode == "original":
        g = 1.
    if mode != "induced":
        d = np.zeros_like(d)
    k = np.array([q])
    exchange = neutral.direct(c, k, g)[0]
    legs = neutral.vertices(c, k)[0]
    strength = np.tile(c.strengths, count)
    energies = np.hypot(c.masses, q/2)
    norm = np.array([poles.loop(s*s, *c.particles[[i, j]])[1]
                     for (i, j), s in zip(c.legs, c.masses)])
    contact = -1/(2*energies*strength**2*norm)
    full = legs+contact[:, None]*d
    # Row s is the response to a positive source s. No mean normalization yet.
    field = -full@exchange
    binding = field@d.T
    one = field@legs.T
    v = one+binding*contact
    ratio = source.ratios(energies, v)
    return dict(count=count, q=q, mode=mode, g=g, energies=energies.tolist(),
                vertex=full.tolist(), contact=contact.tolist(), field=field.tolist(),
                binding=binding.tolist(), one_end=one.tolist(), potential=v.tolist(),
                ratios=ratio, reciprocal=float(abs(v-v.T).max()),
                direct=float(abs(v+full@neutral.block(c, k, g)[0]@full.T).max()),
                leg_error=float(abs(legs-neutral.vertices(c, k, neutral.parameters)[0]).max()))


def probe(count, point):
    group = {mode: response(count, TRANSFERS[point], mode) for mode in MODES}
    flags = []
    for mode, r in group.items():
        if max(r["reciprocal"], r["direct"], r["leg_error"]) >= 1e-9:
            flags.append(mode+"-closure")
        if point == "zero" and mode == "induced":
            if np.min(r["binding"]) <= 0 or np.max(r["potential"]) >= 0:
                flags.append("sign")
            if np.any(abs(np.array(r["ratios"])-1) <= .01):
                flags.append("unit")
    return dict(groups=group, flags=flags)


def perturbed(count, delta):
    """Update bubbles and then solve every charged pole. No recalibration."""
    c, g, _, _ = prepare(count)
    squared = c.particles**2+delta
    if np.min(squared) <= 0:
        raise ValueError("nonpositive leg")
    w = screen(c, g, squared)
    masses = np.sqrt(squared)
    return np.array([sqrt(poles.root(w[i, j], masses[i], masses[j])) for i, j in c.legs])


def variation(count, held):
    c = prepare(count)[0]
    ref = response(count, 0., "induced")
    direction = np.array(ref["field"][held])
    measured = [perturbed(count, x*direction) for x in (0., -2e-6, 2e-6, -1e-6, 1e-6)]
    flat, a, b, d, e = measured
    coarse, fine = (b-a)/4e-6, (e-d)/2e-6
    extrapolated = (4*fine-coarse)/3
    error = float(abs(extrapolated-ref["potential"][held]).max())
    flat_error = float(abs(flat-c.masses).max())
    return dict(count=count, held=held, direction=direction.tolist(),
                samples=[z.tolist() for z in measured], measured=extrapolated.tolist(),
                predicted=ref["potential"][held], error=error, flat=flat_error,
                flags=[k for k, v in (("pole", flat_error >= 1e-10), ("energy", error >= 1e-6)) if v])


def stability(count):
    c, g, w, d = prepare(count)
    direct, crit = neutral.margins(c), neutral.critical(c)
    mass = brentq(lambda r: margin(c, g, r), 0., 2*min(c.particles)-1e-12)
    gains = [g, 1., *[crit["factor"]*t for t in (.5, .99, 1., 1.01)]]
    margins = [margin(c, gain) for gain in gains]
    scaled = d@(2*c.particles**2)/np.tile(c.strengths, count)
    slope = -4*(1-g)/g
    match = float(abs(w[:count, -2:]-c.contact[:count, -2:]).max())
    ratios = source.ratios(c.masses, -np.array(crit["residue"])*np.outer(c.masses, c.masses))
    flags = []
    if not margins[0] > margins[1] > 0:
        flags.append("binding")
    if not (margins[0] > direct["static"] > 0 and direct["pole"] < mass < 2*min(c.particles)
            and margins[-3] > 0 > margins[-1] and abs(margins[-2]) < 1e-10):
        flags.append("stability")
    if match >= 1e-10 or d.max() >= 0 or abs(scaled-slope).max() >= 1e-10:
        flags.append("matching")
    if count == 2 and np.max(abs(np.array(ratios)-[-15.008166, -35.294059])) >= 1e-5:
        flags.append("critical")
    return dict(g=g, mass=mass, direct=direct, gains=gains, margins=margins, critical=ratios,
                match=match, derivative=d.tolist(), scaled=scaled.tolist(), expected=slope,
                flags=flags)
