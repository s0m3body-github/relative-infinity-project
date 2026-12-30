"""Saturating counters. Read only the two actual block majorities."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb

from ..port import wire
from ..port.reverse import reverse_order


MODES = ("off", "iid", "regular", "forward", "reverse")
CAPS = (*range(1, 13), 16, 24, 40)
GAPS = (0, 864, 8640)
PARTS = [f"{mode}-{k}" for k in CAPS for mode in MODES]
A = F(1, 8)
UNIT = 10**12


def z(s):
    return wire.z(A, s)


def q(s):
    return wire.prob(A, s)


def leak(k):
    return q(k)*(z(k+1)-z(k))


def passive(k, length):
    return min(F(1), max(length-k-1, 0)*leak(k))


def word_distance(k, n):
    distance = 0
    for word in product((-1, 1), repeat=n):
        s, prob = 0, F(1)
        for y in word:
            prob *= q(s*y)
            s = max(-k, min(k, s+y))
        j = word.count(1)
        distance += abs(prob-F(7**j+7**(n-j), 2*8**n))
    return distance/2


def tree(k, n, seq, gap, private=False):
    """Enumerate the two physical branches separately on each attempted write."""
    totals = Counter()

    def visit(t, s, latch, vote, changed, steps, p):
        if t == n+len(seq)+gap+n:
            totals["agree"+str(gap)] += p*(latch*vote > 0)
            totals["changed"] += p*changed
            totals["steps"] += p*steps
            return
        bridge = n <= t < n+len(seq)
        for y in (-1, 1):
            sent = seq[t-n] if bridge else 0
            for hit, w in ((False, 1-sent), (True, sent)):
                if not w:
                    continue
                sign = -latch if hit else y
                nxt = max(-k, min(k, s+(y if private else sign)))
                count = vote+y if t < n or t >= n+len(seq)+gap else 0
                first = (1 if count > 0 else -1) if t == n-1 else latch
                visit(t+1, nxt, first, 0 if t == n-1 else count,
                      changed+(y != sign), steps+int(bridge and nxt != s), p*w*q(s*y))

    visit(0, 0, 0, 0, 0, 0, F(1))
    return totals


@lru_cache(None)
def kernel(k, bits, rate):
    scale = 1 << bits
    return tuple((int(scale*(1-rate)*q(s)), int(scale*rate*q(s)))
                 for s in range(-k, k+1))


def majority(k, n, law, bits):
    # Split the mass by emitted votes. Saturation breaks equality of vote and count.
    rates = kernel(k, bits, 0)
    state = {(i, 0): mass for i, mass in enumerate(law) if mass}
    for _ in range(n):
        nxt = Counter()
        for (i, v), mass in state.items():
            up = mass*rates[i][0] >> bits
            nxt[min(2*k, i+1), v+1] += up
            nxt[max(0, i-1), v-1] += mass-up
        state = nxt
    return state


def run(k, n, seq, gaps, bits):
    if n < 1 or n % 2 == 0 or k < 1:
        raise ValueError("positive cap and odd majority blocks required")
    scale = 1 << bits
    law = [0]*(2*k+1)
    law[k] = scale
    # Reflect each negative-majority branch into the positive orientation.
    prefix = majority(k, n, law, bits)
    law = [0]*len(law)
    for (i, v), mass in prefix.items():
        law[i if v > 0 else 2*k-i] += mass
    changed = steps = 0
    row = {}
    for t in range(len(seq)+max(gaps)+1):
        gap = t-len(seq)
        if gap in gaps:
            suffix = majority(k, n, law, bits)
            row["agree"+str(gap)] = F(sum(m for (_, v), m in suffix.items() if v > 0), scale)
        if gap == max(gaps):
            break
        rates = kernel(k, bits, seq[t] if gap < 0 else 0)
        nxt = [0]*len(law)
        for i, mass in enumerate(law):
            if not mass:
                continue
            up, diff = rates[i]
            yes = mass*up >> bits
            nxt[min(2*k, i+1)] += yes
            nxt[max(i-1, 0)] += mass-yes
            if gap < 0:
                changed += mass*diff >> bits
                steps += (yes if i < 2*k else 0)+(mass-yes if i else 0)
        law = nxt
    if sum(law) != scale:
        raise ArithmeticError("lost probability")
    return dict(row, changed=F(changed, scale), steps=F(steps, scale))


def schedules(name):
    if name in ("iid", "off"):
        yield (F(1, 4) if name == "iid" else 0,)*864
    else:
        order = reverse_order(9, 12)
        if name == "regular":
            order = tuple(range(4))*216
        elif name == "forward":
            order = order[::-1]
        elif name != "reverse":
            raise ValueError(name)
        for phase in range(4):
            yield tuple(int(j == phase) for j in order)


def error(k, n, length, gap, bits):
    # In each row, flooring the transition and then the mass costs <=2 units.
    # Up to n+1 vote classes per block step. A cost sums at most length steps.
    return F(2*(2*k+1)*(length+gap+2*n*(n+1)+1)*max(length, 1), 1 << bits)


def trial(part):
    name, size = part.split("-")
    k = int(size)
    rows = []
    for seq in schedules(name):
        x = run(k, 9, seq, GAPS, 112)
        y = run(k, 9, seq, GAPS, 80)
        e, f = (error(k, 9, len(seq), max(GAPS), b) for b in (112, 80))
        if any(abs(x[key]-y[key]) > e+f for key in x) or e*UNIT >= F(1, 2):
            raise ArithmeticError("precision")
        rows.append({key: round(value*UNIT) for key, value in x.items()})
    return rows


def review(rows):
    high = sum(F(comb(9, i)*7**i, 8**9) for i in range(5, 10))
    fixed = high**2+(1-high)**2
    table = {}
    for k in CAPS:
        data = {}
        for gap in GAPS:
            column = "agree"+str(gap)

            def mean(name):
                phases = rows[f"{name}-{k}"]
                return F(sum(v[column] for v in phases), UNIT*len(phases))

            private = mean("off")
            bound = passive(k, 882+gap)
            if abs(private-fixed) > bound+F(1, UNIT):
                raise ArithmeticError("violated passive bound")
            data[str(gap)] = dict(private=float(private), passive_upper=float(bound),
                                  identification={m: float((1+private-mean(m))/2) for m in MODES})
        table[str(k)] = data
    return table
