"""An instantaneous mixed rung carrying the relative momentum transfer."""
from math import pi, sqrt

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.special import roots_legendre

from .. import neutral, poles
from ..dressing import contact
from ..response import source

GRIDS = {"coarse": (96, .18), "medium": (192, .18),
         "fine": (384, .18), "wide": (384, .32)}


def grid(key):
    order, scale = GRIDS[key]
    t, w = roots_legendre(order)
    p = scale*np.tan(pi*t/2)
    return p, w*scale*(1+(p/scale)**2)/8


def largest(h):
    """The kernel is strictly positive. Retain the Perron vector for the pole."""
    u = np.sqrt(np.diag(h))
    u /= np.linalg.norm(u)
    for _ in range(60):
        w = h@u
        value = float(u@w)
        if np.linalg.norm(w-value*u) <= 5e-14*value:
            return value, u
        u = w/np.linalg.norm(w)
    raise ArithmeticError("unresolved positive mode")


class Ladder:
    def __init__(self, count, key, local=False, change=None):
        self.c = source.catalogue(count)
        self.n = count
        self.p, self.w = grid(key)
        self.k = np.subtract.outer(self.p, self.p) if not local else np.zeros((1, 1))
        x = np.zeros(count+4) if change is None else np.asarray(change)
        self.m = self.c.particles*np.exp(x[:-2])
        self.lam = self.c.strengths*np.exp(2*x[-2:])
        self.bubbles = [neutral.bubble(m, self.k) for m in self.m]
        self.a = sum(self.bubbles[:-2])
        self.b = sum(z*l*l for z, l in zip(self.bubbles[-2:], self.lam))

    def free(self, i, j, total):
        a, b = self.m[i], self.m[j]
        k = self.p+total*b/(a+b)
        u, v = np.hypot(total-k, a), np.hypot(k, b)
        return (u+v)**2, np.sqrt(self.w*(1/u+1/v)), u, v

    def calibrate(self):
        d, w, _, _ = self.free(0, self.n, 0.)
        scale = np.outer(w/np.sqrt(d-poles.M0**2), w/np.sqrt(d-poles.M0**2))
        def error(g):
            return largest(scale*(g*poles.base()/(1-g*g*self.a*self.b)))[0]-1
        return brentq(error, .5, 1., xtol=2e-15, rtol=2e-15)

    def state(self, i, j, g, total=0., *, independent=False):
        den = 1-g*g*self.a*self.b
        if den.min() <= 0:
            raise ValueError("lost positive rung")
        kernel = g*self.lam[j-self.n]/den
        d, w, u, v = self.free(i, j, total)
        interaction = np.outer(w, w)*kernel
        def error(s):
            if independent:
                # The zero of I-D^-1/2(V+sI)D^-1/2 has a bounded spectrum.
                z = 1/np.sqrt(d)
                h = interaction*np.outer(z, z)
                h.flat[::len(z)+1] += s/d
                last = len(z)-1
                return float(eigvalsh(h, subset_by_index=[last, last])[0]-1)
            z = 1/np.sqrt(d-s)
            return largest(interaction*np.outer(z, z))[0]-1
        threshold = (self.m[i]+self.m[j])**2+total**2
        s = brentq(error, 0., threshold-1e-10, xtol=3e-15, rtol=2e-15)
        if independent or total:
            return sqrt(s)
        z = 1/np.sqrt(d-s)
        _, mode = largest(interaction*np.outer(z, z))
        psi = z*mode
        psi /= np.linalg.norm(psi)
        projection = np.outer(psi, psi)*interaction
        # The slope of the squared pole includes both normalization factors.
        external = np.zeros(self.n+4)
        for f, energy in ((i, u), (j, v)):
            de = self.m[f]**2/energy
            external[f] = psi**2 @ (2*(u+v)*de+(d-s)*de/(energy**2*(1/u+1/v)))
        response = projection*g*g/den
        internal = []
        for f, (m, loop) in enumerate(zip(self.m, self.bubbles)):
            db = -(loop+1/(4*pi*m*m))/(1+(self.k/(2*m))**2)
            weight = self.b if f < self.n else self.a*self.lam[f-self.n]**2
            internal.append(np.sum(response*weight*db))
        for t in (0, 1):
            derivative = 4*self.a*self.lam[t]**2*self.bubbles[self.n+t]
            internal.append(np.sum(response*derivative)+2*(self.n+t == j)*projection.sum())
        internal = np.array(internal)/(2*sqrt(s))
        return sqrt(s), external/(2*sqrt(s))-internal, internal

    def energies(self, g, total=0., independent=False):
        return np.array([self.state(i, j, g, total, independent=independent)
                         for i, j in self.c.legs])


def rest(count, key, local=False):
    model = Ladder(count, key, local)
    g = model.calibrate()
    samples = [model.state(i, j, g) for i, j in model.c.legs]
    masses, charges, rung = map(np.array, zip(*samples))
    legs = charges[:, :-2]/(2*model.m**2)
    field = -legs@contact.screen(model.c, g, model.m**2)
    potential = field@legs.T
    ratios = np.array(source.ratios(masses, potential))
    frozen = (charges+rung)[:, :-2]/(2*model.m**2)
    fixed = -frozen@contact.screen(model.c, g, model.m**2)@frozen.T
    flat = masses-model.c.masses
    scale = np.max(abs(charges.sum(axis=1)-masses))
    margin = contact.margin(model.c, g)
    flags = []
    if margin <= 0 or rung[:, :-2].max() >= 0 or field.max() >= 0:
        flags.append("sign")
    if np.min(np.abs(ratios-1)) < .01:
        flags.append("unit-forward")
    if scale >= 1e-6:
        flags.append("scale-derivative")
    if local:
        ref = contact.response(count, 0., "induced")
        if np.max(abs(flat)) >= 1e-8 or np.max(abs(potential-ref["potential"])) >= 1e-7:
            flags.append("local")
    return dict(count=count, grid=key, local=local, masses=masses.tolist(), g=g,
                flat_change=flat.tolist(), charges=charges.tolist(), margin=margin,
                scale_error=scale, kernel_log_leg_max=rung[:, :-2].max(),
                binding_contraction=rung.tolist(), field=field.tolist(),
                potential=potential.tolist(), ratios=ratios.tolist(),
                frozen_ratios=source.ratios(masses, fixed), flags=flags)


def motion(count, key, total):
    rows = {}
    for local in (True, False):
        model = Ladder(count, key, local)
        g = model.calibrate()
        rest_mass = np.array([model.state(i, j, g)[0] for i, j in model.c.legs])
        moving = model.energies(g, total)
        error = moving-np.hypot(rest_mass, total)
        name = "local" if local else "internal"
        rows[name] = dict(rest=rest_mass.tolist(), moving=moving.tolist(), error=error.tolist())
    control = rows["local"]["error"]
    return dict(count=count, grid=key, total=total, rows=rows, local_error=control,
                flags=["local-dispersion"] if max(map(abs, control)) >= 1e-7 else [])


def perturb(count, held):
    key = "medium"
    ref = rest(count, key)
    m2 = source.catalogue(count).particles**2
    field = np.array(ref["field"][held])
    # The first direction is the original sourced density perturbation.
    # The second independently varies the bare strengths as well.
    directions = (np.r_[field/(2*m2), 0., 0.], -np.array(ref["charges"][held]))
    trials = []
    for direction in directions:
        h = 2e-4/max(1., np.max(abs(direction)))
        def value(t):
            model = Ladder(count, key, change=t*direction)
            return model.energies(ref["g"], independent=True)
        samples = np.array([value(t) for t in (-h, h, -h/2, h/2)])
        a, b, d, e = samples
        actual = (4*(e-d)/h-(b-a)/(2*h))/3
        expected = np.array(ref["charges"])@direction
        trials.append(dict(h=h, direction=direction.tolist(), samples=samples.tolist(),
                           actual=actual.tolist(), expected=expected.tolist(),
                           error=np.max(abs(actual-expected))))
    error = max(t["error"] for t in trials)
    return dict(count=count, held=held, trials=trials, max_error=error,
                flags=["perturbation"] if error >= 1e-6 else [])
