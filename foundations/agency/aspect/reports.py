"""A local report about one latched output. No access to its provenance."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from . import model
from ..through.relay import cut

PARTS = ("stored", "mixed", "open", "rules", "noise", "small", "five", "six")


def answer(inputs, kind, slot):
    """Hardware slot is fixed within a stable block. Reporters see just these bits."""
    if kind == "select":
        return inputs[slot]
    if kind == "count":
        return int(sum(inputs) > slot)
    raise ValueError(kind)


KINDS = ("select", "count")


def rules(n):
    rows = list(product((0, 1), repeat=n))
    essential = []
    bad = 0
    for kind in KINDS:
        counts = []
        for slot in range(n):
            values = [answer(x, kind, slot) for x in rows]
            counts.append(sum(any(values[j] != values[j ^ (1 << i)] for j in range(len(rows)))
                              for i in range(n)))
        essential.append(counts)
        for x in rows:
            bad += sum(answer(x, kind, k) for k in range(n)) != sum(x)
    return dict(n=n, words=len(rows), essential=essential, mismatches=bad,
                max_changes=max(2*(min(sum(x), sum(y))-sum(a*b for a, b in zip(x, y)))
                                for x in rows for y in rows))


def readings(share, length):
    """Independently change retained copy, indicator and load. Latch their raw returns."""
    single_gaps = errors = 0
    pair, triple = [], []
    for command in (0, 1):
        output = [Counter() for _ in KINDS]
        rows = list(model.histories(F(1, 4), F(share), "loop", 0, command))
        for _, weight, (emission, display, memory) in rows:
            replies = {}
            for mask in range(8):
                # XOR with a local switch out on each route, then identity at home.
                def relay(bit, j):
                    remote = 0b01 if (mask >> j) & 1 else 0b10
                    record = cut.run(0, bit, remote, 0b1010, length)
                    if any(record[:-1]):
                        raise ArithmeticError("early report")
                    return record[-1]
                returned = (relay(memory, 0), relay(display, 1), relay(emission, 2))
                for i, kind in enumerate(KINDS):
                    for k in range(3):
                        bit = answer(returned, kind, k)
                        replies[mask, i, k] = bit
                        output[i][emission, mask, returned, bit] += weight/3
                        errors += mask == 0 and bit != emission
            for i in range(2):
                change = [len({replies[mask, i, k] for mask in (1, 2)}) > 1 for k in range(3)]
                varied = [len({replies[mask, i, k] for mask in (1, 2, 4)}) > 1 for k in range(3)]
                pair.append((i, weight*sum(change)/6))
                triple.append((i, weight*sum(varied)/6))
        expected = Counter()
        for bit, mask in product((0, 1), range(8)):
            mass = F(3 if bit == command else 1, 4)
            word = tuple(bit ^ ((mask >> j) & 1) for j in range(3))
            for report in (0, 1):
                expected[bit, mask, word, report] = mass*word.count(report)/3
        single_gaps += any(t != expected for t in output)
    def total(entries):
        return [str(sum(w for j, w in entries if j == i)) for i in range(2)]
    return dict(length=length, single_gaps=single_gaps, agreement_errors=errors,
                pair=total(pair), triple=total(triple))


def adaptive(n):
    words = list(product((0, 1), repeat=n))
    tables = [[[answer(x, kind, k) for k in range(n)] for x in words] for kind in KINDS]
    def distance(x, a, b):
        counts = []
        for tab in tables:
            dist = [0]*4
            for k, first in enumerate(tab[x]):
                dist[2*first+tab[b if first else a][k]] += 1
            counts.append(dist)
        return sum(abs(i-j) for i, j in zip(*counts))
    tree = max(distance(*path) for path in product(range(len(words)), repeat=3))
    return dict(n=n, trees=len(words)**3, distance=str(F(tree, 2*n)))


def controls(stable, flip):
    """Switch slot to an independent one with probability 1-stable. Disturb both reports."""
    def joint(kind, first, second):
        out = Counter()
        for k, j in product(range(3), repeat=2):
            weight = stable*(k == j)/3+(1-stable)/9
            a, b = answer(first, kind, k), answer(second, kind, j)
            for (p, u), (q, v) in product(model.bits(flip), repeat=2):
                out[a ^ p, b ^ q] += weight*u*v
        return out
    def disagreement(table):
        return table[0, 1]+table[1, 0]
    stable, flip = F(stable), F(flip)
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 0)
    s, c = [joint(kind, x, y) for kind in KINDS]
    distance = sum(abs(s[k]-c[k]) for k in product(range(2), repeat=2))/2
    base = disagreement(joint("select", z, z))
    repeat = disagreement(joint("select", x, x))
    predicted = F(2, 3)*(1-2*base-F(9, 4)*(repeat-base))
    diffs = [disagreement(t)-repeat for t in (s, c)]
    if diffs != [distance, 0]:
        raise ArithmeticError("calibration failed")
    return dict(stable=str(stable), flip=str(flip), distance=str(distance),
                calibrated=str(predicted), base=str(base), repeat=str(repeat))


def probe(key):
    if key in ("stored", "mixed", "open"):
        value = {"stored": 0, "mixed": F(1, 2), "open": 1}[key]
        return [readings(value, d) for d in (4, 10)]
    if key == "noise":
        return [controls(s, e) for s, e in product(map(F, ["0", "1/2", "1"]),
                                                  map(F, ["0", "1/8", "1/4", "1/2"]))]
    if key == "rules":
        return [rules(n) for n in range(2, 9)]
    return [adaptive(n) for n in {"small": (2, 3, 4), "five": (5,), "six": (6,)}[key]]


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2))
