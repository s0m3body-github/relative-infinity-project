"""Prefix-only sequential programs for all four stations. All returns are bits."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product

from .pair import INPUTS, table

SETTINGS = tuple(product(range(2), repeat=4))
ORDERS = tuple(permutations(range(4)))
SEEDS = tuple(product(range(2), repeat=3))


def virtual(settings):
    x, y, z, w = settings
    return (x * (1 - z * w), y)


def handed(fault, seed):
    """The local part of a program. No measurement setting enters here."""
    coin, h, k = seed
    u, b = table(fault, coin)
    return ((u[0], h ^ u[1]), b, (h, k), (h, k ^ u[0]))


def quiet(seed, reverse):
    """Independent B and two equal or two reversed spectator parities."""
    u, a, h, k, b = seed
    return ((u, a), (b, b), (h, k), (h ^ reverse, k ^ u ^ reverse))


def emit(base, past, site, setting, repair):
    current = base[site][setting]
    if not repair:
        return current
    read = {j: (s, o) for j, s, o in past}
    read[site] = setting, current

    # Close a parity only upon receiving its last required setting.
    def sees(j, s):
        return j in read and read[j][0] == s

    if 1 not in read:
        return current
    y = read[1][0]
    checks = []
    if sees(0, 0):
        checks.append(((0, 1), 0))
    if sees(2, 1) and sees(3, 1):
        checks.append(((1, 2, 3), 0))
    if sees(0, 1):
        for j in (2, 3):
            if sees(j, 0):
                checks.append(((0, 1, j), y))
    required = {
        target ^ (sum(read[j][1] for j in group if j != site) % 2)
        for group, target in checks
        if site in group
    }
    if len(required) > 1:
        raise ArithmeticError("conflicting demands")
    return next(iter(required), current)


def record(base, settings, order, repair):
    past = []
    for j in order:
        setting = settings[j]
        past.append((j, setting, emit(base, past, j, setting, repair)))
    return tuple(o for _, _, o in sorted(past))


def mix(t, order, fault):
    return Counter(record(handed(fault, seed), t, order, True) for seed in SEEDS)


def law(t, o, r, v):
    # Twelve nonconstant correlators across all settings, grouped below.
    # Only six survive the projection onto the two kept triples.
    x, y, z, w = t
    a, b, c, d = (1 - 2 * k for k in o)
    parity = (z == 0 and w == 0) * c * d + (x == 0 and z == w == 1) * a * c * d
    corr = (
        (1 - x) * a * b
        + x * (1 - 2 * y) * a * b * ((1 - z) * c + (1 - w) * d)
        + z * w * b * c * d
        + (1 - x) * (1 - z) * (1 - w) * a * b * c * d
    )
    return F(1, 16) * (1 + parity * v + corr * r)


def weights(r, v):
    """Masses of reversed, quiet, local-boundary and repaired programs."""
    p = (1 + v) * F(1, 2)
    if not (0 <= v <= 1 and 0 <= r <= p):
        raise ValueError("outside the convex mixture")
    repaired = max(0, 2 * r - p)
    local = 2 * (r - repaired)
    return 1 - p, p - local - repaired, local, repaired


def verify(t):
    fault = virtual(t)
    changed = Counter()
    histogram = Counter()
    pair = Counter()
    for f, seed in product(INPUTS, SEEDS):
        base = handed(f, seed)
        values = [record(base, t, pi, True) for pi in ORDERS]
        failures = len(set(values)) > 1
        if failures != (fault == f):
            raise ArithmeticError("wrong order dependence")
        changed[f] += failures
        histogram[len(set(values))] += 1
        for i, j in product(range(24), repeat=2):
            if values[i] != values[j]:
                pair[i, j] += 1
    fixed = pair[ORDERS.index((1, 0, 2, 3)), ORDERS.index((0, 2, 3, 1))]
    if max(pair.values()) != len(SEEDS) or fixed != len(SEEDS):
        raise ArithmeticError("fixed order pair")
    for pi in ORDERS:
        local = Counter(
            record(handed(f, s), t, pi, False) for f, s in product(INPUTS, SEEDS)
        )
        checks = [(local, 32, F(1, 2), 1)]
        for reverse in (0, 1):
            h = Counter(
                record(quiet(s, reverse), t, pi, False)
                for s in product(range(2), repeat=5)
            )
            checks.append((h, 32, 0, 1 - 2 * reverse))
        checks.extend((mix(t, pi, f), 8, 1, 1) for f in INPUTS)
        for counts, total, r, v in checks:
            if any(F(counts[o], total) != law(t, o, r, v) for o in SETTINGS):
                raise ArithmeticError((pi, t, r, v))
    return dict(
        blocks=len(ORDERS) * len(checks),
        changed=[changed[f] for f in INPUTS],
        outputs=dict(histogram),
        maxPair=max(pair.values()),
        fixedPairChanges=fixed,
        pairsWithChange=len(pair) // 2,
    )
