"""Separate responses to the average and difference of the two channels."""
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from .. import doublet, medium
from ... import poles

BASE = Path(__file__).parents[1]
PARENT = BASE/"doublets.json"
SIZES = ((10, 2), (30, 8), (100, 8))


@lru_cache(None)
def archive():
    return json.loads(PARENT.read_bytes())["results"]


def split(q):
    swapped = q.copy()
    swapped[:, -4:] = q[:, [-3, -4, -1, -2]]
    return (q+swapped)/2, (q-swapped)/2


def model(kind, n, case, grid, shared=False):
    row = archive()[f"{kind}-{n}-{case}-{grid}"]
    if row["flags"] or row["conversion"] != doublet.ETAS[case]:
        raise ValueError("unresolved parent")
    lam = poles.base()*(1+row["conversion"]*np.array([1., -1.]))
    gaps, modes = doublet.system(n, row["g"], lam, "both" if shared else "free")
    return row, np.array(row["masses"]), np.array(row["charges"]), gaps, modes


def radius(mean, beat):
    """First equality of the strict 1% test on either side. Cap the scan at one."""
    if np.min(mean[..., 0]) <= 0 or np.max(abs(beat[..., 0]/mean[..., 0]-1)) >= .01:
        return 0.
    edge = 1.
    for curve in (mean, beat-.99*mean, beat-1.01*mean):
        for c, b, a in curve.reshape(-1, 3):
            disc = b*b-4*a*c
            if disc < 0:
                continue
            t = -.5*(b+np.copysign(np.sqrt(disc), b))
            if a:
                edge = min(edge, abs(t/a))
            if t:
                edge = min(edge, abs(c/t))
    return float(edge)


def coefficients(m, p):
    def pairs(sign):
        return (p[:, 1::2]+sign*p[:, ::2])/(m[1::2]+sign*m[::2])[None, :, None]/m[:, None, None]
    return pairs(1), pairs(-1)


def trial(kind, n, case, grid):
    row, m, q, gaps, u = model(kind, n, case, grid)
    eta = row["conversion"]
    even, odd = split(q)
    x, y = even@u, odd@u
    factors = {"zero": 0., "unit": 1., "tenth": .1, "root": np.sqrt(eta), "eta": eta}
    flags, records = [], {}
    for r, a in SIZES:
        key = f"{r}-{a}"
        w = (n+4)*medium.radial(gaps, r, a)
        cross = (x*w)@y.T
        p = np.stack([(x*w)@x.T, cross+cross.T, (y*w)@y.T], axis=-1)
        mean, beat = coefficients(m, p)
        samples, closure = {}, 0.
        for name, strength in factors.items():
            direct = []
            for t in (strength, -strength):
                z = (even+t*odd)@u
                energy = (z*w)@z.T
                direct.append((energy[:, 1::2]-energy[:, ::2])/(m[1::2]-m[::2])/m[:, None])
                closure = max(closure, np.max(abs(direct[-1]-beat@[1., t, t*t])))
                if t >= 0:
                    force = (z*(w*(1+gaps*r)))@z.T
                    v = doublet.shifts(m, energy, force)
                    samples[name] = dict(t=t, ratio=v["ratio"], mixed=v["mixed"],
                                         value=v["value"], worst=v["worst"], force=v["force"])
            measured = (direct[0]+direct[1])/2-beat[..., 0]
            closure = max(closure, np.max(abs(measured-strength**2*beat[..., 2])))
            samples[name]["quadratic"] = np.max(abs(measured))
        old = row["variants"]["free"]["samples"][key]
        parent = abs(old["ratio"]-samples["unit"]["ratio"])
        if closure > 1e-6 or parent > 1e-6:
            flags.append("quadratic-"+key)
        boundary = radius(mean, beat)
        at = [boundary**i for i in range(3)]
        if 0 < boundary < 1:
            edge = max(np.max(abs((beat@(np.array(at)*[1., s, 1.]))/
                                  (mean@(np.array(at)*[1., s, 1.]))-1)) for s in (-1., 1.))
            if abs(edge-.01) >= 1e-7:
                flags.append("edge-"+key)
        records[key] = dict(radius=boundary, closure=closure, parent=parent, samples=samples,
                            shared=row["variants"]["both"]["samples"][key]["ratio"],
                            coefficients=p.tolist())
    return dict(kind=kind, n=n, conversion=eta, grid=grid, masses=m.tolist(), results=records, flags=flags)
