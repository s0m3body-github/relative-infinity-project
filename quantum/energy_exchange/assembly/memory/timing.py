"""Coarse timing, with a receiver at the antipode. All probability counts are integers."""
from collections import Counter
from itertools import product
from . import order

SHIFTS = (-3, -1, 1, 3)
RANGE = range(-3, 4)
N, STOP = 2048, 1820


def seeds(broken=False):
    for h, d, m, x, y in product((0, 1), repeat=5):
        left = x, y, 1-x, 1-y
        for key in ((0, 1) if broken else (d,)):
            b = (0, 1, 0, 1)
            right = order.encode(left, key, b, (h,)*4)
            case = [(a, c, v, False) for a, c, v in zip(left, right, b)]
            case += [(0, 0, 0, True), (1, 0, 0, True)]
            yield case, d, m, h


def ticks(case, d, m, first, port, shifts, offsets):
    """Each step translates one lane and performs exactly its local contacts."""
    lanes = {1: {}, -1: {}}
    xyz = 4*d
    read = 0
    for j, (a, c, b, tag) in enumerate(case):
        for i, shift in enumerate(shifts):
            length = 24+32*(j*len(shifts)+i)
            for v, loc in ((1, -length+8*a), (-1, length+8*c+offsets[j]+shift)):
                assert loc % N not in lanes[v]
                lanes[v][loc % N] = (b, tag)

    def visit(v, t):
        nonlocal m
        x = (xyz-v*t) % N
        if x in lanes[v]:
            (other, tag) = lanes[v][x]
            lanes[v][x] = m, tag
            m = other

    def detect(v, t):
        nonlocal read
        val, tag = lanes[v].get((N//2-v*t) % N, (0, False))
        if tag and port in (0, v):
            read ^= val

    def state():
        return m, read, lanes[1].copy(), lanes[-1].copy()

    initial = state()
    for t in range(1, STOP+1):
        for v in (first, -first):
            visit(v, t-1)
            visit(v, t)
            detect(v, t)
        # Audit in the free interval after all training departures, before
        # the earliest possible reporter. No interaction depends on this cut.
        if t == 32*4*len(shifts)+12-xyz:
            retained = m
    observed = read
    for t in range(STOP, 0, -1):
        for v in (-first, first):
            detect(v, t)
            visit(v, t)
            visit(v, t-1)
    assert state() == initial
    return retained, observed


def group(m, r, item, d, first, port, shifts, delay):
    """Independent reduction. Sort the four contacts of each pair by time."""
    a, c, b, tag = item
    for s in shifts:
        ta = 2*(4*d-8*a) + (first == -1)
        tb = 2*(8*c-4*d+s+delay) + (first == 1)
        lanes = {1: b, -1: b}
        for _, v in sorted(((ta, 1), (tb, -1), (ta+2, 1), (tb+2, -1))):
            m, lanes[v] = lanes[v], m
        if tag:
            for v, bit in lanes.items():
                if port in (0, v):
                    r ^= bit
    return m, r


def count(first, port=0, shifts=SHIFTS, forced=None, independent=False,
          suppressed=False, broken=False):
    """Propagate every branch of either delay law. Report counts before division."""
    total = retained = read = 0
    for case, d, m, h in seeds(broken):
        states = Counter({(m, 0): 1})
        for j, item in enumerate(case):
            for chunk in ([(s,) for s in shifts] if independent or suppressed else [shifts]):
                delays = RANGE if forced is None else (forced,)
                if suppressed:
                    delays = (-3 if chunk[0] < 0 else 3,)
                after = Counter()
                for (value, bit), multiplicity in states.items():
                    for delay in delays:
                        after[group(value, bit, item, d, first, port, chunk, delay)] += multiplicity
                states = after
            if j == 3:
                factor = 1 if forced is not None or suppressed else 7**(2*len(shifts) if independent else 2)
                retained += factor*sum(n for (v, _), n in states.items() if v == h)
        total += sum(states.values())
        read += sum(n for (_, v), n in states.items() if v == h)
    return dict(histories=total, stored_hits=retained, reader_hits=read, stored=retained/total,
                read=read/total)


def cross(first, offset):
    """Compare explicit transport with the event rule at fixed and changing offsets."""
    flags = []
    hits = kept = checks = 0
    for i, (case, d, m, h) in enumerate(seeds()):
        for shifts in ((0,), SHIFTS):
            for pattern in ((offset,)*6, tuple((offset+(3+offset//7)*j+i) % 7-3 for j in range(6))):
                z = m, 0
                for j, item in enumerate(case):
                    z = group(*z, item, d, first, 0, shifts, pattern[j])
                    if j == 3:
                        value = z[0]
                explicit = ticks(case, d, m, first, 0, shifts, pattern)
                if explicit != (value, z[1]):
                    flags.append([i, shifts, pattern])
                if shifts == (0,) and offset == 0 and pattern == (0,)*6:
                    b, a, c = [tuple(item[k] for item in case[:4]) for k in (2, 0, 1)]
                    hist, old = order.flight(b, a, c, d, m, "normal" if first == 1 else "reverse")
                    assert hist[-1] == value and old == (z[1] if first == 1 else 0)
                if shifts == SHIFTS and pattern == (offset,)*6:
                    kept += value == h
                    hits += z[1] == h
                checks += 1
    return dict(flights=checks, stored=kept/32, read=hits/32, flags=flags)
