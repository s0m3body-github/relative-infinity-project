"""Interference recoil. An independent stationary transfer and two dynamical controls."""
from dataclasses import replace
from math import pi, sqrt
import numpy as np

from simulator.present.field import reference
from .push import drive, layers, ledger, step
from .shape import witnessed
from .radar import fit


def scatter(k, a, u, g, n):
    """Even and odd half-line solutions on exact constant-density sublayers."""
    k = np.asarray(k)
    if np.any(k == 0):
        raise ValueError("use nonzero incident frequencies")
    h = 1/n
    y = np.array([np.ones_like(k), np.zeros_like(k)])
    dy = y[::-1].copy()
    for x in (np.arange(48*n)+.5)*h:
        rho = 2*a*a/(1+sqrt(1-4*a*a)*np.cosh(2*a*x/u))
        p = g*rho-k*k
        q = np.sqrt(abs(p))*h
        c = np.where(p > 0, np.cosh(q), np.cos(q))
        s = h*np.where(p > 0, np.sinh(q), np.sin(q))/np.where(q > 0, q, 1)
        s = np.where(q == 0, h, s)
        y, dy = c*y+s*dy, p*s*y+c*dy
    even, odd = np.exp(-2j*k*48)*(1j*k*y+dy)/(1j*k*y-dy)
    return (even+odd)/2, (even-odd)/2


def forecast(a, u, g, length, n):
    # Signed spectrum of the circularly polarized pulse. The negative tail
    # experiences the conjugate scattering amplitudes.
    k = (np.arange(-32*n, 32*n)+.5)/(8*n)
    z = (k-pi/4)*length/(2*pi)
    envelope = length*(6*np.sinc(z)+4*(np.sinc(z-1)+np.sinc(z+1))
                       +np.sinc(z-2)+np.sinc(z+2))/16
    energy = length*35*(pi/4)**2/128+5*pi*pi/(8*length)
    weights = (k*envelope)**2/(16*pi*n*energy)
    r, t = scatter(k, a, u, g, n)
    return dict(kick=float(weights@(-2*(r.conj()*t).imag)),
                reflection=float(weights@abs(r)**2), norm=float(weights.sum()),
                flux=float(np.max(abs(abs(r)**2+abs(t)**2-1))),
                quadrature=float(np.max(abs((r.conj()*t).real))))


def pair(c, group):
    x, previous, now = layers(c)
    factors = dict(even=1, odd=-1, plus=1j, minus=-1j)

    def beams(state, t):
        p, right = state
        left = drive(replace(c, mode="left"), x, t)
        signal = (np.stack([right, left]) if group == "distinct"
                  else right+factors[group]*left)
        return p, signal/sqrt(2)

    return beams(previous, -c.h), beams(now, 0.)


def evolve(c, before, now):
    if now[1].ndim == 1:
        return step(c, before, now)
    # Independent channels excite one density. A phase difference cannot
    # change the sum of their individual intensities.
    p, fields = now
    total = np.sqrt((abs(fields)**2).sum(axis=0))
    body = step(c, (before[0], total), (p, total))[0]
    light = ((np.roll(fields, 1, axis=1)+np.roll(fields, -1, axis=1))
             /(1+.5*c.h**2*c.g*abs(p)**2)-before[1])
    return body, light


def account(c, before, now):
    if now[1].ndim == 1:
        return ledger(c, before, now)
    # Use the actual acceleration of the coupled field in the time difference.
    p, a = now
    dp, da = [(b-z)/(2*c.h) for b, z in zip(evolve(c, before, now), before)]

    def parts(y, dt, speed):
        dx = (y-np.roll(y, 1, axis=-1))/c.h
        energy = .5*c.h*(abs(dt)**2+speed**2*abs(dx)**2).sum()
        momentum = -.5*c.h*(dt.conj()*(dx+np.roll(dx, -1, axis=-1))).real.sum()
        return float(energy), float(momentum)

    matter, recoil = parts(p, dp, c.u)
    light, beam = parts(a, da, 1)
    rho = abs(p)**2
    potential = .5*c.h*(rho*(1-rho+rho**2+c.g*(abs(a)**2).sum(axis=0))).sum()
    return dict(E=float(matter+light+potential), P=recoil+beam, recoil=recoil,
                Q=float(c.h*(p.conj()*dp).imag.sum()), beam=beam, light=light)


def collide(c, group):
    before, now = pair(c, group)
    start = account(c, before, now)
    data = []
    level = reference(0., c.u, c.a)["threshold"]
    for tick in range(1, 168*c.n+1):
        before, now = now, evolve(c, before, now)
        if tick >= 136*c.n:
            data.extend(witnessed(before[0], now[0], level, tick, c.n))
    panel = fit(data, 136, 168)
    end = account(c, before, now)
    return dict(kick=(end["recoil"]-start["recoil"])/c.energy,
                beam=(end["beam"]-start["beam"])/c.energy,
                start_P=start["P"], start_light=start["light"],
                drift={k:(end[k]-start[k])/c.energy for k in ("E", "P", "Q")},
                radar={k:panel[k] for k in ("v", "rate", "width", "spread")} if panel else None)
