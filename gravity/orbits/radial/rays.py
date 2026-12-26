"""Null paths in the prescribed static exterior. No emission or collapse law."""
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from .stations import rule

GM = 1.3271244e20
C = 299792458
RADIUS = 695700000
AU = 149597870700


def projection(model, u):
    """Radial Ricci contraction at q=E=1 in units of 1/q²."""
    f, h, a, b = model.field(u)
    if model.ruler == "inverse":
        ap = (a*a/2 if model.clock == "checks" else
              sum(w**3*u/(2*(1-(w*u/2)**2)**2) for w in model.weights))
        return float(-2*u**4*(a*a+ap))
    # dR/ds = (1-uB)/f, B = 1/(1+u/2)
    return float(2*u**3*(1-u*b)*(a-1/(1-u*u/4))/(f*h)**2)


def travel(model, power):
    u = 2-10.**(-power)
    # Integrate in log distance to the edge, with inward orientation.
    stop = math.log(u/(2-u))

    def rate(t, affine):
        dr = .5*math.exp(-t)
        f, h, _, _ = model.field(1/(.5+dr))
        return dr*h*(f if affine else 1/f)

    def integral(affine):
        return quad(rate, 0, stop, args=(affine,), epsabs=1e-11, epsrel=1e-11)[0]

    return dict(u=u, affine=integral(True), time=integral(False), ricci=projection(model, u))


def propagate(model):
    def slope(u):
        _, _, a, b = model.field(u)
        return u*(a+b)-1

    def impact(u):
        f, h, _, _ = model.field(u)
        return float(h/(u*f))

    turn = brentq(slope, 0., 1.5, xtol=2e-15)
    throat = None
    if model.ruler == "inverse":
        throat = brentq(lambda u: u*model.field(u)[3]-1, 0., 1.5, xtol=2e-15)
    return dict(critical_u=turn, impact=impact(turn), throat_u=throat,
                outside=impact(min(turn, .3)), inside=impact(min(turn, 1.3)),
                edge_lapse=model.edge_lapse, travel=[travel(model, j) for j in (1, 2, 3)])


def bend(model, x, order, receiver_load=0.):
    """Source at infinity, outgoing receiver. x=q/b on the weak branch."""
    if not 0 < x <= .02 or not 0 <= receiver_load < 2:
        raise ValueError("outside weak-ray protocol")

    def arc(stop):
        nodes, weights = rule(order)
        y = x*np.sin(stop*(1+nodes)/2)
        u = y
        for _ in range(16):
            f, h, _, _ = model.field(u)
            u = y*h/f
        f, h, a, b = model.field(u)
        t = u*(a+b)
        if np.max(abs(u*f/h-y)) > 1e-15 or np.max(t) >= 1:
            raise ValueError("failed outer branch inversion")
        return float(stop/2*np.dot(weights, t/(1-t)))

    angle = 2*arc(math.pi/2)
    if receiver_load:
        f, h, a, b = model.field(receiver_load)
        if receiver_load*(a+b) >= 1 or receiver_load*f > x*h:
            raise ValueError("receiver beyond ray domain")
        angle -= arc(math.asin(receiver_load*f/(x*h)))
    return angle


def coefficients(xs, angles):
    # Interpolate (angle-4x)/x² in x/x_max, then take value and slope at 0.
    ys = [(a-4*x)/x**2 for a, x in zip(angles, xs, strict=True)]
    c = np.linalg.solve(np.vander(xs/xs[0], increasing=True), ys)
    return [float(c[0]), float(c[1]/xs[0])]


def fit(model, order, first):
    xs = 2.**(-np.arange(first, first+7))
    return coefficients(xs, [bend(model, x, order) for x in xs])


def samples(model):
    xs = 2.**(-np.arange(7, 15))
    series = [[bend(model, x, order) for x in xs] for order in (64, 128)]
    return dict(angles=series, fits=[coefficients(xs[i:i+7], a[i:i+7])
                                     for a in series for i in (0, 1)])


def solar(model):
    q = GM/C**2
    unit = 180/math.pi*3600*1e6
    out = {}
    for key, load in (("infinity", 0.), ("au", q/AU)):
        def angle(delta):
            return unit*bend(model, q/(RADIUS*(1+delta)), 128, load)

        out[key] = dict(uas=angle(0.), narrow=[angle(1e-8), angle(-1e-8)],
                        wide=[angle(1e-6), angle(-1e-6)])
    return out
