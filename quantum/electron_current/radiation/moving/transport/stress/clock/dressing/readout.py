"""Switched detector on both standing momenta with all finite relative waves."""
from math import pi
import numpy as np
from scipy.linalg import eigh

from ..response import receiver
from ..beat import inner, peak, propagate
from . import components as c
from .contact import TRANSFERS

STEPS = (0., -4e-5, 4e-5, -2e-5, 2e-5)
GRIDS = ((96, 4), (144, 4), (192, 4), (96, 8))
CASES = {s: (s, .20) for s in ("half", "lapse", "strain", "frozen")}
CASES.update({s+name: (s, m) for s in ("original", "fixed", "induced")
              for name, m in (("20", .20), ("35", .35))})


def matrices(mode, q, m, n, r):
    return [c.Sector(q, n, r, m, j).matrices(mode) for j in (1, -1)]


def solve(pair, eps, initial=None):
    """Odd parity at eps is the reflection of even parity at -eps in this tangent."""
    energies, waves = [], []
    for i, (flat, d) in enumerate(pair):
        s, u = eigh(flat+eps*d/2)
        if not (s[0] > 0 and s[1] > s[0]):
            raise ValueError("lost isolated positive branch")
        overlap = u[0, 0] if initial is None else u[:, 0]@initial[i][:, 0]
        if abs(overlap) < 1e-8:
            raise ValueError("lost phase reference")
        u[:, 0] *= np.sign(overlap)
        energies.append(np.sqrt(s))
        waves.append(u)
    return np.concatenate(energies), waves


def tangent(flat, pair):
    """First-order free propagation of the sudden preparation before the gate.

    In a four-phase fringe, variation of the same gate at both times cancels.
    Keep the relative-mode amplitudes populated by the perturbation.
    """
    energy, waves = flat
    n = len(waves[0])
    t = pi/(2*(energy[n]-energy[0]))
    states = np.zeros((2*n, 8), complex)
    for j in (0, 1):
        m = slice(j*n, (j+1)*n)
        e = energy[m]
        u = waves[j]
        h = (u.T@(pair[j][1]@u[:, 0]))/(2*(e+e[0]))
        phases = np.exp(.5j*j*pi*np.arange(4))/np.sqrt(2)
        states[j*n, :4] = np.exp(-1j*e[0]*t)*phases
        integral = (-1j*t*h*np.exp(-.5j*(e+e[0])*t)*np.sinc((e-e[0])*t/(2*pi)))
        states[m, 4:] = np.outer(integral, phases)
    eye = np.eye(n)
    cross = waves[0].T@waves[1]
    gate = pi/4*np.block([[eye, cross], [cross.T, eye]])
    plus, minus = [propagate(np.diag(energy)+sign*gate, 1., states) for sign in (1, -1)]
    blank = (plus-minus)/2
    z = receiver.contrast(inner(blank[:, :4], blank[:, :4]).real)
    dz = receiver.contrast(2*inner(blank[:, :4], blank[:, 4:]).real)
    if abs(z) < .95:
        raise ArithmeticError("unresolved linear fringe")
    return float(4/pi*(dz/z).imag)


def inactive():
    pair = matrices("half", TRANSFERS["mid"], .2, 48, 4)
    flat = solve(pair, 0.)
    active = solve(pair, STEPS[2], flat[1])
    errors, flags = {}, []
    for mode, area, identity, target in (("blank", 0., False, 0.), ("identity", pi/2, True, 1.)):
        trial = receiver.trial(flat, active, area, identity)
        error = peak(np.asarray(trial["records"])-target)
        errors[mode] = dict(error=error, records=trial["records"])
        if error >= 1e-9 or max(abs(receiver.contrast(x)) for p in trial["records"] for x in p) >= 1e-9:
            flags.append(mode)
    return dict(controls=errors, flags=flags)


def normalized(samples):
    center, a, b, d, e = samples
    if abs(center) < 1e-12:
        raise ValueError("unresolved mean or interval")
    # Twice the even branch derivative, i.e. even minus odd.
    x, y = (b-a)/(4e-5*center), (e-d)/(2e-5*center)
    return float((4*y-x)/3)


def run(name, tag, n, r):
    mode, m = CASES.get(name, (name, .20))
    q = TRANSFERS[tag]
    prediction = c.static(q, n, r, mode, m)
    pair = matrices(mode, q, m, n, r)
    flat = solve(pair, 0.)
    observations = []
    for eps in STEPS:
        active = solve(pair, eps, flat[1]) if eps else flat
        observations.append(dict(eps=eps, **receiver.trial(flat, active)))
    analytic = tangent(flat, pair)
    fringe = min(abs(receiver.contrast(x)) for row in observations for p in row["records"] for x in p)
    balance = max(row["audit"][k] for row in observations for k in ("norm", "balance"))
    values = [row["masses"] for row in observations]
    mean = normalized([a+b for a, b in values])
    stationary = normalized([b-a for a, b in values])
    sudden, dressed = [normalized([receiver.phase(*row["records"][j]) for row in observations])
                        for j in (0, 1)]
    flags = [label for label, good in (("fringe", fringe > .95), ("balance", balance < 1e-8),
             ("stationary", abs(stationary-prediction["beat"]) < 1e-5),
             ("mean", abs(mean-prediction["mean"]) < 1e-5),
             ("dressed", abs(dressed-prediction["beat"]) < 1e-5),
             ("sudden", abs(sudden-prediction["beat"]) < 1e-5),
             ("analytic", abs(sudden-analytic) < 1e-5)) if not good]
    return dict(mode=mode, m=m, n=n, periods=r, q=q, duration=pi/(2*(values[0][1]-values[0][0])),
                prediction=prediction, observations=observations, fringe=fringe, balance=balance,
                mean=mean, stationary=stationary, sudden=sudden, dressed=dressed,
                analytic=analytic, flags=flags)
