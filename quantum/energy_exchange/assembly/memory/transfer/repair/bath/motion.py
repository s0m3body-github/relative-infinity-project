"""An external spin moving freely. Count contacts without assigning it a timetable."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import floor, ceil
from ... import handoff as h, passage as p
from .cycle import EDGES, TIMES

T = 336
assert all((t*T).denominator == 1 for t in (*TIMES, *h.POSITIONS))


@lru_cache(None)
def segments(laps=12):
    # For each physical path, the relevant Pauli letter stays fixed up to its
    # next meeting. Extra boundaries at integer times preserve the initial cuts.
    words = ["XIII", "YIII", "ZIII"]
    pieces = []
    for j in range(laps):
        start = [j*T]*4
        for edge, t in [*zip(EDGES, TIMES), (range(4), F(1))]:
            end = j*T+int(T*t)
            for i in edge:
                mask = sum(1 << k for k, w in enumerate(words) if w[i] in "XY")
                if j and mask & 1:
                    mask |= 8
                pieces.append((start[i], end, int(h.POSITIONS[i]*T), h.SPEEDS[i], mask))
                start[i] = end
            if len(edge) == 2:
                words = [p.push(w, (edge,))[1] for w in words]
        if j == 0:
            assert words[0] == "IXXX"
    if laps % 12 == 0:
        assert words == ["XIII", "YIII", "ZIII"]
    return pieces


def cells(v, laps=12):
    # y is the initial carrier position in units 1/(T*d). On each piece
    # intersections count integers k with lo < y+k*T*d < hi.
    n, d = v.numerator, v.denominator
    length = T*d
    start = [0]*6
    marks = defaultdict(lambda: [0]*6)
    for begin, end, x, u, mask in segments(laps):
        slope = u*d-n
        lo, hi = sorted((x*d+begin*slope, x*d+end*slope))
        a, b = marks[lo % length], marks[hi % length]
        weight = (hi-1)//length-(lo-1)//length
        for i in range(6):
            if i < 4 and not mask >> i & 1:
                continue
            if i == 5 and begin < T:
                continue
            start[i] += weight
            a[i] += 1
            b[i] -= 1
    old = 0
    for new in sorted(marks):
        if new == 0:
            continue
        yield old, new, start[4:], start[:4]
        start = [a+b for a, b in zip(start, marks[new])]
        old = new
    yield old, length, start[4:], start[:4]


def encounters(v, x, laps=12):
    # Independent calendar, with actual times. No coincident triple is used.
    edges, times = h.route(laps=laps)
    events = [(t, i, j) for t, (i, j) in zip(times, edges)]
    for i, (start, speed) in enumerate(zip(h.POSITIONS, h.SPEEDS)):
        a, b = start-x, start-x+(speed-v)*laps
        if a.denominator == 1 or b.denominator == 1:
            raise ValueError("cut contact")
        for winding in range(floor(min(a, b))+1, ceil(max(a, b))):
            events.append(((winding-a)/(speed-v), i, 4))
    last = {}
    for t, i, j in sorted(events):
        if t in (last.get(i), last.get(j)):
            raise ValueError("triple")
        last[i] = last[j] = t
        yield t, i, j


def direct(v, x, laps=12):
    words = ["XIII", "YIII", "ZIII", "IXXX"]
    count = [0, 0]
    hits = [0]*4
    for t, i, j in encounters(v, x, laps):
        if j == 4:
            count[0] += 1
            count[1] += int(t > 1)
        for k in range(4 if t > 1 else 3):
            if j == 4:
                hits[k] += int(words[k][i] in "XY")
            else:
                words[k] = p.push(words[k], [(i, j)])[1]
    return count, hits


def silent(hits):
    return not any(x % 2 for x in hits[:3])


def statistics(v, laps=12, sample=4):
    partition = list(cells(v, laps))
    mass = Counter()
    length = T*v.denominator
    failed = sign = total = shorter = 0
    witness = None
    checked = 0
    for j, (a, b, count, hits) in enumerate(partition):
        point = F(a+b, 2*length)
        if j % max(1, len(partition)//sample) == 0 or (witness is None and not silent(hits)):
            assert direct(v, point, laps) == (count, hits)
            checked += 1
        assert sum(hits[:3]) % 2 == 0
        if not silent(hits):
            failed += b-a
            if witness is None:
                witness = dict(x=str(point), counts=count, hits=hits)
        sign += (b-a)*(hits[3] % 2)
        total += (b-a)*count[0]
        shorter += (b-a)*count[1]
        mass[tuple(hits)] += b-a
    assert sum(mass.values()) == length
    assert total == length*laps*sum(abs(v-u) for u in h.SPEEDS)
    assert shorter == length*(laps-1)*sum(abs(v-u) for u in h.SPEEDS)
    def score(r):
        t = 1-2*r
        mean = [sum(w*t**z[k] for z, w in mass.items())/length for k in range(4)]
        return dict(r=r, retained=[1-r*failed/length, 1-r*sign/length],
                    fresh=[(1+sum(mean[:3]))/4, (1+mean[3])/2])
    return dict(v=str(v), laps=laps, cells=len(partition), checked=checked,
                fail=str(F(failed, length)), sign=str(F(sign, length)), example=witness,
                costs=[str(F(i, length)) for i in (total, shorter)],
                scores=[score(r) for r in (.001, .01, .5)])
