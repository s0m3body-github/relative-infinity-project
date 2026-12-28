"""What if exactly one write is available, or exactly one is prohibited?"""
from fractions import Fraction as F
from .machine import play
from .plans import Planner


def permitted(x):
    return F(x)>0


class Window:
    def __init__(self,stations):
        self.stations = frozenset(stations)

    def run(self,w,h):
        plan = Planner(w,False)
        # Full stock. Every route leaves a full rack after capping child fuel.
        # Build each earlier stage only after fixing the later access rules.
        for remaining in range(1,h+1):
            plan.keep = h-remaining+1 in self.stations
            plan.path(remaining,3*remaining)
        return plan.value(h,3*h)


def shortlist(h):
    """Fixed clock and three states. Only the contact three before the end can write J."""
    rest = (-1,0,0,0)
    active = (0,1,1,1)
    first = (0,0,1,1)
    # After an open first gate, run. Qualify for the last trip by a live hit
    # at h-3, or any live steering at h-2 or h-1.
    gate = [rest,(0,1,1,2)]
    update = [rest,(0,1,2,2),(0,2,2,2)]
    last = [rest,rest,(0,0,0,0)]
    return [[first]]+[[rest,active] for _ in range(h-5)]+[gate,update,update,last]


def challenge(rows,w,base,passive):
    h = len(rows)
    only,without = [],[]
    stations = set(range(1,h+1))
    for t in range(1,h+1):
        only.append(Window([t]).run(w,h))
        without.append(Window(stations-{t}).run(w,h))
    ceiling = play(rows,w)["live"]
    if not all(base<=x<=ceiling for x in only+without):
        raise ArithmeticError("restricted advantage")
    simple = shortlist(h)
    hit = play(simple,w)
    if hit!=play(simple,w,preset=True) or hit["live"]>only[h-4]:
        raise ArithmeticError("clocked controller")
    altered = [list(level) for level in simple]
    altered[h-4] = [(a,c,j,m) for a,c,m,j in altered[h-4]]
    inverted = play(altered,w)["live"]
    value = hit["live"]
    cutoff = (value-passive)/(value-inverted) if inverted<passive<value else None
    return dict(sufficient=[t for t in sorted(stations) if only[t-1]>passive],
                necessary=[t for t in sorted(stations) if without[t-1]==passive],
                only_gains=[float(x-passive) for x in only],
                minus_gains=[float(x-passive) for x in without],
                only_target=only[h-4],without_target=without[h-4],
                simple=value,inverted=inverted,cutoff=cutoff,
                percent_error=(99*value+inverted)/100,bonus=float(value-passive),
                tolerated=float(cutoff) if cutoff is not None else None)
