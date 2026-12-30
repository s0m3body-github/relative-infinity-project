"""Two classical rails with one delayed local contact. No inspection at readout."""
from itertools import product


def run(i, j, remote, gate, d):
    """Prepare a fresh line. Least significant table bit is the all-zero input."""
    if d < 1:
        raise ValueError("the turnaround is separated")
    local, outward, home = [None]*(2*d+1), [None]*(d+1), [None]*(d+1)
    local[0], outward[0] = i, j
    record = [0]
    for _ in range(2*d):
        for line in (local, outward, home):
            line[1:] = line[:-1]
            line[0] = None
        if outward[-1] is not None:
            home[0] = (remote >> outward[-1]) & 1
        value = record[-1]
        if local[-1] is not None and home[-1] is not None:
            value = (gate >> (2*local[-1] + home[-1])) & 1
        record.append(value)
    return record


def settings(x):
    z = 1 - x
    return ((x, x), (x, z), (z, z))


def record(x, remote, gate, d, tick=-1):
    return tuple(run(i, j, remote, gate, d)[tick] for i, j in settings(x))


def changes(a, b, c):
    return a ^ b, b ^ c, a ^ c


def roles(r, local, joint):
    doubled = joint + r - local, r + local - joint, joint + local - r
    if any(n < 0 or n % 2 for n in doubled):
        raise ValueError("inconsistent binary counts")
    return tuple(n//2 for n in doubled)


def missing_contrast():
    """Find equal two-controller mixtures when one pair check is omitted."""
    patterns = [(0, 0), (0, 1), (1, 0), (1, 1)]
    found = {}
    for first, second in product(patterns, repeat=2):
        triples = [(0, a, b) for a, b in (first, second)]
        distances = tuple(map(sum, zip(*(changes(*r) for r in triples))))
        benefit = sum(a != b == c for a, b, c in triples)
        for omit in range(3):
            key = omit, distances[:omit] + distances[omit+1:]
            old = found.setdefault(key, (benefit, distances))
            if old[0] != benefit:
                yield omit, (old[1], distances)
