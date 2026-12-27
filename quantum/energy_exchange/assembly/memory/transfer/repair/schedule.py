"""Exact ranking over period masks. The counters and masks are part of the apparatus."""
from fractions import Fraction
from math import prod
from .flight import EDGES

SIZES = [sum(i in e for e in EDGES) for i in range(4)]


def cuts(start, mask):
    return [start, *(j for j in range(start+1, 12) if mask >> (j-start-1) & 1), 12]


def local(start, mask):
    # Reconstruct the local counter readings selected in a complete flight.
    steps = [0]*4
    chosen = [[] for _ in steps]
    for e in EDGES*(12-start):
        for i in e:
            steps[i] += 1
            q, rem = divmod(steps[i], SIZES[i])
            if not rem and (mask >> (q-1)) & 1:
                chosen[i].append(q+start)
    assert all(c == cuts(start, mask)[1:-1] for c in chosen)
    return 6*sum(map(len, chosen))+(3 if start else 6)


def unit(d):
    # One period has 26 participant encounters with 7 independent faults each.
    return (d**182) << 16


def value(piece, length, n, d):
    den = piece["den"]
    total = sum(v*n**int(k)*d**(182*length-int(k)) for k, v in piece["coeff"].items())
    exact = total*((1 << (16*length))//den)
    naive = prod((7*(n/d)**(3*k)-3*(n/d)**(7*k))/4 for k in piece["marginals"])
    return exact, naive


def experiment(start, r, data):
    axes = "X" if start else "XYZ"
    t = 1-2*Fraction(str(r))
    n, d = t.numerator, t.denominator
    whole = unit(d)**(12-start)
    width = 1+len(axes)
    denominator = width*whole
    table = {}
    for i in range(start, 12):
        for j in range(i+1, 13):
            for a in axes:
                piece = data[a+str(j)]["pieces"][i]
                table[i, j, a] = (*value(piece, j-i, n, d), piece["common"])

    def score(mask):
        c = cuts(start, mask)
        edges = list(zip(c, c[1:]))
        values = [[table[i, j, a] for i, j in edges] for a in axes]
        # All-seven common flips survive the two checks and sum to the old sign.
        assert [sum(t[2] for t in v) for v in values] == ([142] if start else [160, 80, 80])
        z = whole+sum(prod(t[0] for t in v) for v in values)
        naive = (1+sum(prod(t[1] for t in v) for v in values))/width
        assert 0 <= z <= denominator
        return z, naive, local(start, mask), [j-i for i, j in edges]

    count = 11-start
    rows = [score(m) for m in range(1 << count)]
    def describe(m):
        z, naive, bits, lengths = rows[m]
        return dict(mask=m, lengths=lengths, bits=bits, exact=z/denominator,
                    above_floor=(z-whole)/denominator, naive=naive)
    def key(m):
        return rows[m][0]
    grid = []
    for k in range(count+1):
        ids = [m for m in range(len(rows)) if m.bit_count() == k]
        evenly = [m for m in ids if max(rows[m][3])-min(rows[m][3]) <= 1]
        best = max(ids, key=key)
        even = max(evenly, key=key)
        grid.append(dict(k=k, best=describe(best), worst=describe(min(ids, key=key)),
                         ties=sum(key(m) == key(best) for m in ids),
                         even=describe(even), gain=(key(best)-key(even))/denominator))
    steps = [(key(m | b)-key(m), m, m | b) for m in range(len(rows))
             for b in (1 << i for i in range(count)) if not m & b]
    diff, m, added = min(steps)
    bias = max(range(len(rows)), key=lambda m: abs(key(m)/denominator-rows[m][1]))
    opt = max(range(len(rows)), key=key)
    # Exact comparisons against ideal every-contact and bare protocols.
    u = Fraction(str(r))
    q = sum(w*u**j*(1-u)**(7-j) for j, w in enumerate((0, 0, 21, 7, 28, 0, 7, 1)))
    def margin(v):
        g = 1-2*v
        target = (1+g**142)/2 if start else (1+g**160+2*g**80)/4
        return float(Fraction(key(opt), denominator)-target)
    return dict(count=len(rows), grid=grid, optimum=describe(opt), bias=describe(bias),
                vs_bare=margin(u), vs_active=margin(q), links=len(steps),
                worse=sum(v < 0 for v, _, _ in steps), equal=sum(v == 0 for v, _, _ in steps),
                least=[diff/denominator, describe(m), describe(added)])
