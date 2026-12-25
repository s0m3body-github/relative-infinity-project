"""Proper storage as a control and the local dynamics of a radiating receiver."""
from math import isfinite, sqrt

from .relational import Body, absorb, prepare


def stored(k, mass, boost, delay):
    """Eight returns and the following right hit, with a retained direction."""
    if not isfinite(delay) or delay < 0:
        raise ValueError("nonnegative finite proper duration required")
    bodies, source = prepare(k, mass, boost)
    packet = source.emit(1)
    energy = source.energy+bodies[1].energy
    momentum = source.momentum+bodies[1].p
    emitted = [0., None]
    t = 0.
    hits = []
    for j in range(17):
        side = 1-j%2
        n = 2*side-1
        target = bodies[side]
        flight = (target.x-bodies[1-side].x)/(n-target.speed)
        if flight <= 0:
            raise ValueError("worldlines crossed")
        bodies = [b.fly(flight) for b in bodies]
        t += flight
        hit = bodies[side]
        absorbed = absorb(hit.m, hit.p, n, packet)
        elapsed = None if emitted[side] is None else hit.cycles/hit.hz-emitted[side]
        # The scalar excitation alone cannot supply n. Keep the tag explicitly.
        tagged = (absorbed, n)
        live = Body(sqrt(absorbed.mass2), absorbed.momentum, hit.x, hit.cycles, hit.hz)
        dt = delay*live.energy/live.m
        carried = live.fly(dt)
        spectator = bodies[1-side].fly(dt)
        excitation, direction = tagged
        out = excitation.emit(-direction)
        after = Body(hit.m, carried.p+direction*out, carried.x, carried.cycles, hit.hz)
        bodies[side], bodies[1-side] = after, spectator
        emitted[side] = after.cycles/after.hz
        balance = max(abs(carried.energy+spectator.energy-energy),
                      abs(carried.p+spectator.p-momentum),
                      abs(after.energy+spectator.energy+out-energy),
                      abs(after.p+spectator.p-direction*out-momentum))
        hits.append(dict(side=side, arrival=t, emission=t+dt, impact=hit.x,
                         release=after.x, clock=hit.cycles, emitted_clock=after.cycles,
                         elapsed=elapsed, incident=absorbed.excess/(2*hit.m), out=out,
                         v_store=live.speed, excited_mass=live.m, balance=balance))
        packet = out
        t += dt
    return hits


def reflectivity(omega, g, direct=False):
    """Supported monochromatic power, unit natural frequency and oscillator mass."""
    if g < 0 or omega < 0:
        raise ValueError("nonnegative frequency and coupling required")
    if not g:
        return 0.
    w = omega if direct else 1.
    coupling = g if direct else g*omega
    return coupling**2/((w*(1-omega**2))**2+coupling**2)


def local(a, b, q, velocity, lam, free):
    """Instantaneous rest-frame equation, common radiation and momentum flux.

    Complex quantities represent two real field and oscillator components.
    The moving body has unit bare mass. A fixed body's support takes the force.
    """
    common = lam*velocity/2
    acceleration = -q-lam*(a+b+common)
    force = 2*(common.conjugate()*(b-a)).real
    inertia = 1+(abs(q)**2+abs(velocity)**2)/2
    return acceleration, common, force/inertia if free else 0., force
