"""Separate the regulator derivative from receiver effects. Fold the actual force."""
from math import pi, sqrt
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from .. import neutral, poles
from . import source, receiver, certificate

FIRST = Path(__file__).with_name("results.json")
STEPS = (0., -.01, .01, -.005, .005)


def slope(a, length, pitch, comoving=False):
    """Implicit derivative of the finite rank-one pole without eigendecomposition."""
    lam = receiver.calibrate((length, pitch))
    diag, f = receiver.kinetic(length, pitch, a*a, .8**2)
    w = f*f
    if comoving:
        dd, logw = 2*diag, 0.
    else:
        t = 2*pi*np.arange(len(w))/(2*(len(w)-1))
        k = receiver.PAIR.symbol(t)/pitch
        u, v = np.hypot(a, k), np.hypot(.8, k)
        du, dv = a*a/u, .8**2/v
        dd = 2*(u+v)*(du+dv)
        logw = -(du/u**2+dv/v**2)/(1/u+1/v)
    masses, changes = [], []
    for j in (1, -1):
        target = 1/(lam*(1+j*.01))
        s = brentq(lambda x: np.sum(w/(diag-x))-target, 0., diag[0]-1e-10,
                   xtol=2e-15, rtol=1e-15)
        d = diag-s
        ds = np.sum(w/d*(dd/d-2-logw))/np.sum(w/d**2)
        masses.append(sqrt(s))
        changes.append(ds/(2*sqrt(s)))
    return source.ratio(masses, changes)


def regulator():
    series, flags = {}, []
    for m in certificate.MASSES:
        key = "scale"+m[-2:]
        a = float(m)
        samples = []
        for length in (256, 512, 1024):
            for pitch in (1., .5, .25, .125, .0625):
                fixed = slope(a, length, pitch)
                moving = slope(a, length, pitch, True)
                samples.append(dict(length=length, pitch=pitch, fixed=fixed, moving=moving))
                if abs(moving-1.) > 1e-8:
                    flags.append(key)
        series[key] = samples
    return dict(series=series, flags=flags)


def overlap(a, masses):
    kinetic, weight = poles.spatial(0., a, poles.B, 640)
    v = np.sqrt(weight)/(kinetic-masses[:, None]**2)
    v /= np.linalg.norm(v, axis=1)[:, None]
    return v[0]@v[1]


def stored(gap, omega, projector, area):
    # Subtract a multiple of the identity from the Hamiltonian. This keeps
    # very small differences of shifts out of the much larger rest phases.
    h = np.diag([0., gap])
    x = np.array([[0., 1.], [1., 0.]])
    u = expm(-1j*(np.kron(h, np.eye(2))+area*np.kron(projector, x)))
    gate = u[1::2, ::2]
    records = []
    for t in (0., pi/(2*omega)):
        waves = np.vstack([np.ones(4), np.exp(1j*(np.arange(4)*pi/2-gap*t))])/sqrt(2)
        records.append(np.sum(abs(gate@waves)**2, axis=0).tolist())
    return records


def measure(m, shifts, cross):
    p = .5*np.array([[1., cross], [cross, 1.]])
    omega = m[1]-m[0]
    delta = shifts[1]-shifts[0]
    records = [stored(omega+eps*delta, omega, p, pi/2) for eps in STEPS]
    advance = [receiver.phase(*v) for v in records]
    base, lo, hi, left, right = advance
    mean = sum(shifts)/sum(m)
    estimates = [(hi-lo)/(.02*base*mean), (right-left)/(.01*base*mean)]
    D = (4*estimates[1]-estimates[0])/3
    inactive = max(abs(receiver.contrast(v)) for q, area in ((p, 0.), (np.eye(2), pi/2))
                   for v in stored(omega+.01*delta, omega, q, area))
    return dict(measured=records, mean=mean, steps=estimates, read=D,
                static=source.ratio(m, shifts), inactive=inactive,
                fringe=min(abs(receiver.contrast(v)) for row in records for v in row))


def localized(length, pitch):
    c = source.catalogue(2)
    m = c.masses.reshape(2, 2)
    old = json.loads(FIRST.read_bytes())["results"]["folded"]
    count = round(length/pitch)
    k = 2*pi*np.arange(count//2+1)/length
    g = neutral.vertices(c, k)
    kernel = neutral.kernel(g, neutral.block(c, k))[:, 0]
    envelope = np.exp(-16*k*k)*2/length
    envelope[[0, -1]] /= 2

    def fold(r):
        energy = (envelope*np.cos(k*r))@kernel
        force = (envelope*k*np.sin(k*r))@kernel
        return energy.reshape(2, 2), force.reshape(2, 2)

    errors, flags, matches = [], [], []
    for i in range(2):
        def difference(r):
            u, _ = fold(r)
            return u[i, 1]/m[i, 1]-u[i, 0]/m[i, 0]
        r = brentq(difference, 16., 32., xtol=1e-12)
        u, f = fold(r)
        d = [source.ratio(x, y) for x, y in zip(m, u)]
        if abs(d[i]-1) > 1e-7 or abs(d[1-i]-1) < .01:
            flags.append("transfer")
        matches.append(dict(distance=r, ratios=d, right=f.tolist(), shifts=u.tolist()))
    cross = [overlap(a, pair) for a, pair in zip((.20, .35), m)]
    observations = []
    for index, r in enumerate(old["distances"]):
        u, f = fold(r)
        errors.extend(np.max(abs(v.ravel()-old[label][index][0]))
                      for v, label in ((u, "shifts"), (f, "right")))
        row = []
        for i in range(2):
            observation = measure(m[i], u[i], cross[i])
            if (abs(observation["read"]/observation["static"]-1) >= .001 or
                    observation["inactive"] >= 1e-9 or observation["fringe"] <= .95):
                flags.append([r, i])
            row.append(dict(distance=r, shifts=u[i].tolist(), right=f[i].tolist(), **observation))
        observations.append(row)
    if max(errors) > 1e-12:
        flags.append("archive")
    return dict(grid=[length, pitch], matches=matches, observations=observations,
                error=max(errors), overlap=cross, flags=flags)
