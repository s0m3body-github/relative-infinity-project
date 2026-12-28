"""Passive tagged rays. The observer only receives local records sent back by light."""
from math import atan2
from typing import NamedTuple
import numpy as np


class Return(NamedTuple):
    station: int
    sent: float
    received: float
    enters: bool
    phase: float


def reports(previous, now, threshold, tick, n):
    """Advance the occupancy bit on each light ray. Unit speed, one site per tick.

    Stations at ±192 have filled the line with equally spaced rays. A change of
    bit releases a separate return copy. Its tag travels with it to the station.
    """
    inside = abs(now)**2 >= threshold
    prior = abs(previous)**2 >= threshold
    for direction in (1, -1):
        changed = np.flatnonzero(inside != np.roll(prior, direction))
        for j in changed:
            distance = 192*n+direction*(int(j)-len(now)//2)
            if not 0 < distance < 384*n:
                continue
            yield Return(-direction, (tick-distance)/n, (tick+distance)/n,
                         bool(inside[j]), atan2(now[j].imag, now[j].real))


def samples(records, start, end):
    """Radar reduction at the two stations, with simultaneous phase calibration."""
    tracks = {(station, edge): [] for station in (-1, 1) for edge in (-1, 1)}
    for station, sent, received, enters, phase in records:
        t = (received+sent)/2
        if start <= t <= end:
            x = station*(192-(received-sent)/2)
            edge = station if enters else -station
            tracks[station, edge].append((t, x, phase, sent))
    return tracks


def line(t, x):
    dt = t-t.mean()
    slope = (dt*(x-x.mean())).sum()/(dt*dt).sum()
    return float(slope), float(x.mean()-slope*t.mean())


def fit(records, start, end):
    """A missing ray, duplicate tag or multi-body record can defeat this meter."""
    sides = []
    midpoint = (start+end)/2
    for (station, edge), track in samples(records, start, end).items():
        if len(track) < 8:
            return None
        t, x, angle, tag = np.asarray(sorted(track)).T
        if (t[0]-start > 1 or end-t[-1] > 1 or max(np.diff(t)) > 1
                or len(set(tag)) != len(track)):
            return None
        v, pos = line(t-midpoint, x)
        phases = np.unwrap(angle)
        rate, zero = line(t-midpoint, phases)
        sides.append(dict(station=station, edge=edge, count=len(track), v=v, x=pos, rate=rate,
                          excursion=float(np.max(abs(x-pos-v*(t-midpoint)))),
                          phase_excursion=float(np.max(abs(phases-zero-rate*(t-midpoint))))))
    avg = lambda name: sum(r[name] for r in sides)/4
    width = sum(r["edge"]*r["x"] for r in sides)/2
    return dict(v=avg("v"), rate=avg("rate"), width=width, x=avg("x"), t=midpoint,
                spread=max(abs(r["rate"]-avg("rate")) for r in sides),
                count=sum(r["count"] for r in sides), sides=sides)
