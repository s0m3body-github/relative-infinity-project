"""Finite two-body signals and a stationary test limit of simulator.world.

Units c = G = 1. Coordinates label events. Durations come from local cycles.
No observational data or case selectors enter the dynamics.
"""
from dataclasses import dataclass
from math import exp, fsum, isfinite, log, sqrt

from .world import Frame


FLAT = Frame(0.)
LEFT, RIGHT = 5 * 1.0001, 7 * .9998
PARAMETERS = ("coordinate", "nonlinear", "left", "right")


def contraction(energy, p, n):
    """E - n p multiplying the incoming null energy in the mass-shell change."""
    if n not in (-1, 1) or not abs(p) < energy:
        raise ValueError("timelike body and oriented light required")
    return energy - n*p


@dataclass(frozen=True)
class Excitation:
    energy: float
    momentum: float
    base_mass: float
    excess: float  # squared-mass increase, kept separate for weak packets

    @property
    def mass2(self):
        return self.base_mass**2 + self.excess

    def emit(self, direction):
        """Recover the original mass by emitting along the specified ray."""
        return self.excess/(2*contraction(self.energy, self.momentum, direction))


def absorb(m, p, n, k):
    if not (m > 0 and k > 0 and all(map(isfinite, (m, p, k)))):
        raise ValueError("positive finite mass and incoming energy required")
    e = FLAT.energy(m, p)
    return Excitation(e+k, p+n*k, m, 2*k*contraction(e, p, n))


def resonance(m, p, n, rest):
    """Lab energy exciting the same squared-mass gap as a rest-frame line."""
    gap = absorb(m, 0., n, rest).excess
    return gap/(2*contraction(FLAT.energy(m, p), p, n))


@dataclass(frozen=True)
class Body:
    m: float
    p: float
    x: float
    cycles: float
    hz: float

    @property
    def energy(self):
        return FLAT.energy(self.m, self.p)

    @property
    def speed(self):
        return self.p/self.energy

    @property
    def rate(self):
        # dE/dJ at fixed p for m = bare mass + hz*J
        return self.hz*self.m/self.energy

    def fly(self, dt):
        return Body(self.m, self.p, self.x+self.speed*dt, self.cycles+self.rate*dt, self.hz)


@dataclass(frozen=True)
class Hit:
    side: int
    time: float
    position: float
    left: float
    right: float
    p_left: float
    p_right: float
    incoming: float
    excess: float
    outgoing: float
    defect: float


def _flight(t, bodies, side, n, parameter):
    """Find a coincidence in the selected label. Never use a wrapped hand."""
    target = bodies[side]
    gap = n*(target.x - bodies[1-side].x)
    closure = 1 - n*target.speed
    if gap <= 0 or closure <= 0:
        raise ValueError("unreachable contact")
    if parameter == "coordinate":
        return gap/closure
    if parameter in ("left", "right"):
        rate = bodies[int(parameter == "right")].rate
        cycles = gap/(closure/rate)
        return cycles/rate
    if parameter != "nonlinear":
        raise ValueError("need a strictly increasing parameter")
    # t = s+s². Locate the impact in s without first finding its time.
    s = (sqrt(1+4*t)-1)/2
    low, high = 0., 1.
    while closure*high*(1+2*s+high) < gap:
        high *= 2
    for _ in range(60):
        h = (low+high)/2
        if closure*h*(1+2*s+h) < gap:
            low = h
        else:
            high = h
    return high*(1+2*s+high)


def prepare(k, mass, boost):
    """Boost the post-launch state onto the new t=0 slice, including phase."""
    if not (0 < k and 0 < mass and abs(boost) < 1 and
            all(map(isfinite, (k, mass, boost)))):
        raise ValueError("invalid initial state")
    gamma = 1/sqrt((1-boost)*(1+boost))
    p = gamma*boost
    bodies = [Body(1., p, 0., 0., LEFT),
              Body(mass, mass*p, 1/gamma, -boost*RIGHT, RIGHT)]
    # Invert the launch. The parent contains all of the packet four-momentum.
    source = absorb(1., p, 1, k*gamma*(1+boost))
    return bodies, source


def history(k, mass, boost, parameter, turns=8):
    """Alternating hits, with no reset. 'turns' selects a prefix of one history."""
    bodies, source = prepare(k, mass, boost)
    packet = source.emit(1)
    energy = source.energy+bodies[1].energy
    momentum = source.momentum+bodies[1].p
    hits = []
    t = 0.
    for j in range(2*turns):
        side = 1-j%2
        n = 2*side-1
        dt = _flight(t, bodies, side, n, parameter)
        t += dt
        bodies = [b.fly(dt) for b in bodies]
        target = bodies[side]
        excited = absorb(target.m, target.p, n, packet)
        out = excited.emit(-n)
        bodies[side] = Body(target.m, excited.momentum+n*out, target.x,
                            target.cycles, target.hz)
        left, right = bodies
        defect = max(abs(left.energy+right.energy+out-energy),
                     abs(left.p+right.p-n*out-momentum),
                     abs(excited.energy-bodies[side].energy-out),
                     abs(excited.energy**2-excited.momentum**2-excited.mass2))
        hits.append(Hit(side, t, target.x, left.cycles, right.cycles, left.p, right.p,
                        packet, excited.excess, out, defect))
        packet = out
    return hits


def intervals(hits, calibration):
    """Left observer's readings between emission and every subsequent return."""
    cycles = [0.] + [h.left for h in hits if h.side == 0]
    return [(b-a)/calibration for a, b in zip(cycles, cycles[1:])]


def orbital_echo(radius, panels):
    """Separate stationary, negligible-probe limit. Unit mass at the origin.

    Support at r=8 sends successive radial pulses, aimed to meet the receiver
    on a circular orbit. Echo duration is read at the support. The receiver
    counts its own cycles between hits one orbit apart.
    """
    if not (radius > 8 and panels >= 2 and panels % 2 == 0):
        raise ValueError("need an exterior receiver and even Simpson panels")
    f = Frame(1/radius)
    # dH/d(log r) at fixed J vanishes for this local squared speed.
    beta = sqrt(f.u)/(1-f.u/2)
    angular = radius*f.rod*beta/sqrt(1-beta**2)
    omega = f.speed*beta/radius

    def energy(offset):
        r = radius*exp(offset)
        return Frame(1/r).energy(1., angular/r)

    h = .0005
    force = (energy(-2*h)-8*energy(-h)+8*energy(h)-energy(2*h))/(12*h)
    step = (radius-8)/panels
    flight = step/3*fsum(
        (1 if j in (0, panels) else 4 if j%2 else 2)/Frame(1/(8+j*step)).speed
        for j in range(panels+1))
    # Independent areal-radius comparison in the same exterior.
    inner = 8*Frame(1/8).rod
    outer = radius*f.rod
    exact = outer-inner + 2*log((outer-2)/(inner-2))
    from math import tau
    return dict(radius=radius, panels=panels, flight=flight, exact=exact,
                flight_error=abs(flight/exact-1), force_error=abs(force)/f.u,
                orbit_error=abs(omega*outer**1.5-1), omega=omega,
                phase_error=abs(f.clock(beta)/sqrt(1-3/outer)-1),
                support_cycles=LEFT*2*flight*Frame(1/8).clock(),
                receiver_cycles=RIGHT*tau/omega*f.clock(beta))
