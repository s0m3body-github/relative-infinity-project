"""Ideal flat train. Time in microseconds, distance in light-microseconds.

Worldlines use the final rest chart. The nominated inspection chart can
differ from either launch chart. Nothing on board can call the inspector.
"""
from dataclasses import dataclass
from math import asinh, atanh, cosh, isfinite, sinh, sqrt
from typing import NamedTuple


class Event(NamedTuple):
    time: float
    x: float


def ideal(v):
    if not isfinite(v) or abs(v) >= 1:
        raise ValueError("speed must be subluminal")
    return sqrt((1-v)*(1+v))


def boost(event, v):
    f = ideal(v)
    t, x = event
    return Event((t+v*x)/f, (x+v*t)/f)


@dataclass(frozen=True)
class Ramp:
    """Worldline segment in its own inertial launch chart."""
    start: Event
    end: Event
    proper: float
    rapidity: float

    def at(self, fraction):
        if not 0 <= fraction <= 1:
            raise ValueError("point outside ramp")
        dt, dx = travel(self.proper*fraction, self.rapidity*fraction)
        return Event(self.start.time+dt, self.start.x+dx)

    def reading(self, t):
        """Integrate one ideal display, set to zero at the start."""
        if t < self.start.time:
            return t-self.start.time
        if t >= self.end.time:
            return self.proper + (t-self.end.time)/cosh(self.rapidity)
        a = self.rapidity/self.proper
        z = t-self.start.time
        return asinh(a*z)/a if a else z


def travel(proper, eta):
    if not eta:
        return proper, 0.
    return proper*sinh(eta)/eta, proper*2*sinh(eta/2)**2/eta


def ramp(v, x, lead, duration, rigid=False):
    """Stop co-accelerating at a common launch time or common final time."""
    ideal(v)
    eta = atanh(v)
    proper = duration + (eta*x if rigid else 0)
    if min(duration, proper) <= 0 or not all(map(isfinite, (x, lead, duration))):
        raise ValueError("invalid duration or rigid horizon")
    end = boost(Event(-lead if rigid else -lead-v*x, x), v)
    dt, dx = travel(proper, eta)
    return Ramp(Event(end.time-dt, end.x-dx), end, proper, eta)


def panel(rear, front):
    """Local subtractors at the receiver. Inputs are two received tuples of numbers."""
    differences = {k: front[k]-rear[k] for k in rear}
    differences["beat"] = (front["A"]-front["B"])-(rear["A"]-rear["B"])
    return differences


@dataclass(frozen=True)
class Train:
    speed: float = .6
    length: float = 1.
    write: tuple = (.125, .125)
    hold: tuple = (.125, .125)
    duration: float = 4.

    def __post_init__(self):
        ideal(self.speed)
        if (len(self.hold) != 2 or len(self.write) != 2 or
                not all(isfinite(x) and x > 0 for x in
                        (self.length, self.duration, *self.write, *self.hold))):
            raise ValueError("need positive length and local delays")
        for s in (-1, 1):
            self.motion("rigid", s)

    @property
    def initial_b_speed(self):
        return 2*self.speed/(1+self.speed**2)

    def motion(self, kind, side):
        v = -self.speed if kind == "B" else self.speed
        return ramp(v, side*self.length/2, 2*self.length, self.duration, kind == "rigid")

    def phases(self, side):
        """Coasting intercepts read at final-train time zero, before adding elapsed time."""
        x = self.length*side/2
        # Direct displays start at P time zero, T = -v X.
        result = dict(direct=self.speed*x)
        for key in ("A", "B", "rigid"):
            clock = self.motion(key, side)
            v = -self.speed if key == "B" else self.speed
            result[key] = clock.proper - boost(clock.end, -v).time
        # A separate copy of A receives a pulse at T = -3D/4.
        # Centre transmits its reading plus known flight time D/2.
        emission = -1.25*self.length
        transmitted = self.duration+2*self.length+emission+self.length/2
        result["reset"] = transmitted-(emission+self.length/2)
        return result

    def displays(self, side, t):
        return {key: phase+t for key, phase in self.phases(side).items()}

    def point(self, side, stage):
        if side not in (-1, 1):
            raise ValueError("unknown wall")
        i = int(side > 0)
        h = self.length/2
        written = h+self.write[i]
        sent = written+self.hold[i]
        t = dict(hit=h, write=written, send=sent, receive=sent+h, echo=2*h)[stage]
        return Event(t, 0 if stage in ("receive", "echo") else side*h)

    def record(self, side):
        return self.displays(side, self.point(side, "hit").time)

    def compare(self):
        return panel(self.record(-1), self.record(1))

    def slice_difference(self, key, chart_speed):
        """Simultaneous coasting displays in a specified chart, after preparation."""
        ideal(chart_speed)
        return (self.phases(1)[key]-self.phases(-1)[key])-chart_speed*self.length

    def chart(self, speed):
        walls = {str(s): {k: boost(self.point(s, k), speed)
                          for k in ("hit", "write", "send", "receive")} for s in (-1, 1)}
        return dict(walls=walls, echo=boost(self.point(1, "echo"), speed).time,
                    payload=self.compare())

    def observe(self, now):
        """Centre memory at P time now, after local delivery. No access to other sites."""
        local = now*ideal(self.speed)
        result = {}
        if local >= self.length:
            result["echoes"] = (-1, 1)
        for side, port in ((-1, "rear"), (1, "front")):
            if local >= self.point(side, "receive").time:
                result[port] = self.record(side)
        if "rear" in result and "front" in result:
            result["comparison"] = panel(result["rear"], result["front"])
        return result

    def inspect_all_physical_states_now(self, now):
        """Lossless debugger view of the finite model. Include in-flight messages."""
        if not isfinite(now) or now < 0:
            raise ValueError("inspection starts at initialization")
        f, v, h = ideal(self.speed), self.speed, self.length/2
        positions = [v*now+f*s*h for s in (-1, 0, 1)]
        times = [f*now-v*s*h for s in (-1, 0, 1)]
        sites = [self.displays(s, t) for s, t in zip((-1, 0, 1), times)]
        clocks = {k: [z[k] for z in sites] for k in sites[0]}
        walls, flying = {}, []
        for s, t in [(-1, times[0]), (1, times[2])]:
            hit, write, send = [self.point(s, k).time for k in ("hit", "write", "send")]
            stamp = self.displays(s, hit) if t >= hit else None
            walls[str(s)] = dict(latch=stamp, stored=stamp if t >= write else None,
                                 sent=t >= send)
            if t < hit:
                flying.append(("flash", s, s*now, None))
            else:
                for kind, at, contents in [("echo", hit, None), ("radio", send, stamp)]:
                    if t >= at and times[1] < at+h:
                        launch = boost(Event(at, s*h), v)
                        flying.append((kind, s, launch.x-s*(now-launch.time), contents))
        return dict(positions=positions, clocks=clocks, walls=walls, flying=flying,
                    centre=self.observe(now))
