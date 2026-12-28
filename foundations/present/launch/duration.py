"""Same impulse budget spread across a longer incoming packet."""
from math import pi, sqrt
import numpy as np
from simulator.present.field import profile, reference
from .push import densities, exterior, integrate, ledger, step
from .radar import fit, reports
from .shape import witnessed


def start(c, kind):
    length, k = c.length, pi/4
    radius = max(256, 2*length+144)
    x = np.arange(-radius*c.n, radius*c.n)*c.h
    norm = sqrt(c.energy/(35*k*k*length/128+5*pi*pi/(8*length)))

    def pulse(y):
        z = np.zeros_like(y, dtype=complex)
        support = abs(y) < length/2
        w = y[support]
        z[support] = norm*np.cos(pi*w/length)**4*np.exp(1j*k*w)
        return z

    def state(t):
        # The far exponential tail has negligible squared amplitude.
        with np.errstate(over="ignore"):
            p = profile(x, t, 0., c.u, c.a)
        right = pulse(x+(length/2+20)-t)
        if kind in ("plus", "minus", "left"):
            left = pulse(-x+(length/2+20)-t)
            if kind == "left":
                return p, left
            return p, (right+(1j if kind == "plus" else -1j)*left)/sqrt(2)
        if kind == "linear":
            right = (sqrt(2)*right.real).astype(complex)
        return p, right

    return x, state(-c.h), state(0.)


def observe(c, kind):
    x, previous, now = start(c, kind)
    initial = ledger(c, previous, now)
    time = c.length+112
    level = reference(0., c.u, c.a)["threshold"]
    recorded, original = [], []
    for t in range(1, time*c.n+1):
        previous, now = now, step(c, previous, now)
        if t >= (time-32)*c.n:
            recorded.extend(witnessed(previous[0], now[0], level, t, c.n))
            original.extend(reports(previous[0], now[0], level, t, c.n))
    panels = {}
    for meter, data in [("retained", recorded), ("old", original)]:
        r = fit(data, time-32, time)
        panels[meter] = {k:r[k] for k in ("rate", "width", "v", "spread", "x")} if r else None
    h = panels["retained"]
    centre = h["x"]+16*h["v"] if h else float(x[np.argmax(abs(now[0]))])
    z = densities(c, previous, now)
    end = integrate(c, z)
    within = exterior(c, z, x, centre)
    loss = {k:1-r["core"]["Q"]/initial["Q"] for k, r in within.items()}
    drift = {k:(end[k]-initial[k])/initial["Q" if k == "Q" else "E"] for k in ("E", "P", "Q")}
    return dict(**panels, loss=loss, excess=within["12"]["excess"], drift=drift,
                kick=end["recoil"]-initial["recoil"], start_light=initial["light"],
                start_P=initial["P"], end_beam=end["beam"], residue=end["interaction"])


def score(row, rest, u, meter):
    r, base = row[meter], rest[meter]
    if not r or not base or abs(r["v"]) >= u:
        return None
    f = sqrt(1-(r["v"]/u)**2)
    return dict(v=r["v"], rate=r["rate"]/base["rate"]/f-1, width=r["width"]/base["width"]/f-1)
