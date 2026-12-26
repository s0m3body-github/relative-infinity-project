"""Spectral post-arrival field and independent-copy costs at fixed tolerance."""
from math import ceil, log, log1p, pi, sin, sqrt
from pathlib import Path
import json
import numpy as np
from . import arrival as a

CASES = {"free": 128, "aligned": 2, "shared": 2}
DELAYS = np.arange(513)/4
T = 64.


def trace(mu, tau, delays, cutoff):
    """Mean radial displacement minus its stationary value, after the last front."""
    if mu == 0:
        return np.zeros(len(delays)), 0.
    panels = ceil(cutoff*(2*a.R+2*a.A+T+tau+max(delays))/(2*pi))
    x, w = a.rule(12)
    k = (np.arange(panels)[:, None]+x)*(cutoff/panels)
    omega = np.hypot(mu, k)
    y = tau*omega
    switch = pi/4*(np.sinc((y-pi)/(2*pi))+np.sinc((y+pi)/(2*pi)))
    z = -2*cutoff/(pi*a.A*panels)*w*np.sin(k*a.A)*np.sin(k*a.R)/omega**2
    z *= switch*np.sinc(T*omega/(2*pi))
    output = np.empty(len(delays))
    for j in range(0, len(delays), 32):
        centers = delays[j:j+32]+a.R+a.A+(T+tau)/2
        output[j:j+32] = np.cos(np.outer(centers, omega))@z.ravel()
    tail = pi/(a.A*tau**2*T*cutoff**4*(1-(pi/(tau*cutoff))**2))
    return output, tail


def budget(gap, mass, duration):
    unit = duration*gap*a.GAIN*mass/a.R
    delta = .01*unit
    if not 0 < 2.1*delta < pi:
        raise ValueError("unresolved phase branch")
    eps = sin(delta/2)/sqrt(8.)
    n = ceil(log(320)/(2*eps**2))
    necessary = ceil(log(.19)/log1p(-sin(2.1*delta/2)**2))
    return dict(duration=duration, unit=unit, delta=delta, epsilon=eps, per_setting=n,
                necessary=necessary, sufficient=n*8, exposure=duration*n*8)


def costs(row, j):
    gap = row["windows"]["late"]["pairs"][j]["gap"]
    output = {}
    for key, duration in (("fixed", T), *((str(n), 2*pi*n/gap) for n in (1, 100, 1000))):
        estimate = budget(gap, row["mass"], duration)
        envelope = 0.
        for c, energy in zip(row["coefficients"][j], row["work"]):
            mu = energy["gap"]
            if mu:
                envelope += abs(c)*sqrt(2*energy["bound"]*a.self_green(mu, a.R))*min(1., 2/(mu*duration))
        output[key] = dict(**estimate, envelope=envelope,
                           branch=estimate["unit"]*(abs(row["target"][j])+envelope)+estimate["delta"])
    return output


def trial(kind, variant, held, cutoff):
    tau = CASES[variant]
    key = f"{kind}-{variant}-{tau}-{held}-768"
    row = json.loads(Path(__file__).with_name("arrivals.json").read_text())["results"][key]
    mu = np.array([e["gap"] for e in row["work"]])
    weights = np.array(row["coefficients"])
    radial, tails = zip(*(trace(m, tau, DELAYS, cutoff) for m in mu))
    history = weights@radial
    flags, pairs = [], []
    for j, deviations in enumerate(history):
        worst = int(np.argmax(abs(deviations)))
        delay = DELAYS[worst]
        data = a.response(mu, tau, a.R+a.A+tau+delay, T, 768)
        direct = weights[j]@data-row["target"][j]
        old = [row["windows"][name]["pairs"][j]["beat"][0]-row["target"][j]
               for name in ("late", "later")]
        check = max(abs(direct-deviations[worst]), max(abs(deviations[::256][:2]-old)))
        tail = abs(weights[j])@tails
        if check >= 1e-6 or abs(deviations[worst]) > row["envelope"][j]+1e-6:
            flags.append("verification")
        cost = costs(row, j) if variant == "shared" else {}
        if cost and (max(r["branch"] for r in cost.values()) >= pi or
                     max(r["envelope"] for r in cost.values()) >= .01 or
                     cost["1000"]["sufficient"] >= cost["fixed"]["necessary"]):
            flags.append("duration")
        pairs.append(dict(series=deviations.tolist(), delay=delay, value=deviations[worst],
                          misses=int(np.sum(abs(deviations) >= .01)), direct=direct,
                          old=old, error=check, tail=tail, costs=cost))
    return dict(case=key, variant=variant, cutoff=cutoff, pairs=pairs, flags=flags)
