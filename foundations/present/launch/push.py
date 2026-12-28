"""Two reciprocal fields on the original light cone. No moving profile in the update."""
from dataclasses import dataclass, asdict
from hashlib import sha256
import json
from math import atanh, pi, sqrt
import numpy as np
from simulator.present.field import profile, reference
from .radar import fit, reports


@dataclass(frozen=True)
class Trial:
    n: int
    a: float = .4
    u: float = 1.
    energy: float = .2
    length: int = 56
    mode: str = "right"
    g: float = 10.

    @property
    def h(self):
        return 1/self.n


def charge(u, a):
    return u*sqrt(1-a*a)*atanh(2*a)


def mass(u, a):
    return u*((7/8-a*a/2)*atanh(2*a)+a/4)


def branch(u, q):
    """Rest branch at a specified total charge, for the exterior audit only."""
    low, high = 0., .5-1e-12
    if not 0 < q < charge(u, high):
        return None
    for _ in range(50):
        mid = (low+high)/2
        if charge(u, mid) < q:
            low = mid
        else:
            high = mid
    a = (low+high)/2
    return dict(a=a, mass=mass(u, a), rate=sqrt(1-a*a), width=reference(0., u, a)["width"])


def drive(c, x, t):
    length, k = c.length, pi/4
    if length not in (24, 56) or c.energy < 0:
        raise ValueError("outside pulse protocol")
    norm = sqrt(c.energy/(35*k*k*length/128+5*pi*pi/(8*length)))

    def pulse(y):
        return norm*np.cos(pi*np.clip(y/length, -.5, .5))**4*np.exp(1j*k*y)*(abs(y) < length/2)

    right = pulse(x+48-t)
    if c.mode in ("right", "one-way"):
        return right
    if c.mode == "linear":
        return (sqrt(2)*right.real).astype(complex)
    left = pulse(-x+48-t)
    if c.mode == "left":
        return left
    if c.mode not in ("balanced", "odd"):
        raise ValueError(c.mode)
    return (right+(1 if c.mode == "balanced" else -1)*left)/sqrt(2)


def layers(c):
    x = np.arange(-256*c.n, 256*c.n)*c.h
    return x, *((profile(x, t, 0., c.u, c.a), drive(c, x, t)) for t in (-c.h, 0.))


def step(c, before, now):
    p, light = now
    rho = p.real*p.real+p.imag*p.imag
    force = 1+rho*(3*rho-2)
    if c.mode != "one-way":
        force += c.g*(light.real*light.real+light.imag*light.imag)
    neighbours = np.roll(p, 1)+np.roll(p, -1)
    moving = (2*(1-c.u*c.u)*p+c.u*c.u*neighbours)/(1+(.5*c.h**2)*force)-before[0]
    outgoing = (np.roll(light, 1)+np.roll(light, -1))/(1+(.5*c.h**2*c.g)*rho)-before[1]
    return moving, outgoing


def densities(c, before, now):
    """Central time and space differences, symmetric bond energy on both sides."""
    after = step(c, before, now)
    kinetic, momentum = [], []
    for old, field, new, speed in zip(before, now, after, (c.u, 1)):
        time = (new-old)*(.5/c.h)
        left = (field-np.roll(field, 1))/c.h
        right = np.roll(left, -1)
        kinetic.append(.5*abs(time)**2+.25*speed**2*(abs(left)**2+abs(right)**2))
        momentum.append(-.5*(time.conj()*(left+right)).real)
    rho = abs(now[0])**2
    body = kinetic[0]+.5*rho*(1-rho+rho*rho)
    vertex = .5*c.g*rho*abs(now[1])**2
    q = (now[0].conj()*(after[0]-before[0])).imag*(.5/c.h)
    return dict(E=body+kinetic[1]+vertex, P=momentum[0]+momentum[1], Q=q, matter=body,
                light=kinetic[1], interaction=vertex, recoil=momentum[0], beam=momentum[1])


def integrate(c, density, region=None):
    if region is None:
        region = slice(None)
    return {k:float(v[region].sum()*c.h) for k, v in density.items()}


def ledger(c, before, now):
    return integrate(c, densities(c, before, now))


def exterior(c, fields, x, centre):
    cuts = {}
    for radius in (8, 12, 16):
        core = integrate(c, fields, abs(x-centre) <= radius)
        rest = branch(c.u, core["Q"])
        invariant = core["matter"]**2-c.u**2*core["recoil"]**2
        gap = sqrt(invariant)-rest["mass"] if rest and invariant >= 0 else None
        cuts[str(radius)] = dict(core=core, rest=rest, excess=gap)
    return cuts


def simulate(c):
    x, before, now = layers(c)
    threshold = reference(0., c.u, c.a)["threshold"]
    start, data, interim = ledger(c, before, now), [], []
    for tick in range(1, 168*c.n+1):
        before, now = now, step(c, before, now)
        if tick % (24*c.n) == 0:
            interim.append(ledger(c, before, now))
        if 88*c.n <= tick <= 120*c.n or 136*c.n <= tick:
            data.extend(reports(before[0], now[0], threshold, tick, c.n))
    if not all(np.isfinite(v).all() for v in now):
        raise ArithmeticError("nonfinite solution")
    data.sort(key=lambda t: t.received)
    early, late = fit(data, 88, 120), fit(data, 136, 168)
    z = densities(c, before, now)
    end = integrate(c, z)
    centre = late["x"]+16*late["v"] if late else float(x[np.argmax(abs(now[0]))])
    core = exterior(c, z, x, centre)
    drift = {k:(end[k]-start[k])/start["Q" if k == "Q" else "E"] for k in ("E", "P", "Q")}
    largest = {k:max(abs(row[k]-start[k]) for row in interim)/start["Q" if k == "Q" else "E"]
               for k in drift}
    return dict(case=asdict(c), start=start, end=end, drift=drift, largest=largest, cuts=core,
                early=early, late=late, vertex_peak_sample=max(row["interaction"] for row in interim),
                packets=len(data), endpoints=data[:1]+data[-1:],
                packet_hash=sha256(json.dumps(data).encode()).hexdigest())
