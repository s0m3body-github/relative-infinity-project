"""Count the local sensory events in a round, including mortality as lost mass."""
from collections import Counter
from functools import lru_cache

# R, T, gate tickets, passive pulse, X, Y. The gate has q tickets out of 16.
D = 2*2*16*2*4*4
WAIT = -1
COMMANDS = (WAIT,0,1)


@lru_cache(None)
def live(pulse, e, m, cost, kind):
    if e <= cost:
        return ()
    e = min(8, e-cost + pulse*(kind == 0)) - 2
    m = min(8, m + pulse*(kind == 1)) - 2
    return tuple((e-x,m-y,a*b) for x,a in ((0,3),(2,1)) for y,b in ((0,1),(1,3))
                 if e > x and m > y)


@lru_cache(None)
def branch(pulse, e, m, q, report, flip, movement, command):
    """Count by reserve pair. Marginalize switch and pulse BEFORE updating K."""
    diagnostic = report >= 0
    mass = Counter()
    for switch in (0,1):
        possible = diagnostic and (report ^ (switch & flip))
        weight = (q if movement else 16-q) if possible else 16*int(not movement)
        if not diagnostic:
            weight *= 2
        if not weight:
            continue
        for k in (0,1):
            for coin in (0,1):
                kind = coin if command == WAIT else command ^ switch ^ k
                for x,y,n in live(pulse,e,m,diagnostic+(command != WAIT),kind):
                    mass[x,y,k] += weight*n
    return tuple((x,y,mass[x,y,0],mass[x,y,1]) for x,y in sorted({p[:2] for p in mass}))
