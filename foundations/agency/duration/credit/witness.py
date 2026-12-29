"""A preassigned distribution of credit, any history-dependent K-state decoder."""

from dataclasses import dataclass
from itertools import product
from math import exp, fsum, isfinite
from statistics import median

SLOPES = (0.4, 0.7, 1.0)
WIDTHS = (0.1, 0.2, 0.4)
STAKES = (0.25, 0.5, 0.75)
CORNERS = tuple(product((-1, 1), repeat=4))


def credit(index, y, options, mean, ms=0):
    """Minimum probability for this target under independent bounded press errors.

    Evaluate each log mass relative to the true template. The difference is
    affine in the report. log(sum(exp(...))) is convex, hence its maximum
    over the box is attained at a vertex. Score exclusions can only cost credit.
    """
    e = ms / 1000
    if len(y) != 3 or any(not isfinite(z) or z <= 2 * e for z in y):
        return [0.0] * 9
    scaled = [tuple(v / mean - 1 for v in x) for x in options]
    target = scaled[index]
    shifts = CORNERS if ms else ((0, 0, 0, 0),)
    reports = [
        tuple((v + e * (b - a)) / mean - 1 for v, a, b in zip(y, p, p[1:]))
        for p in shifts
    ]
    masses = []
    for c in SLOPES:
        coords = [tuple(c * v for v in x) for x in scaled]
        a, b, d = (c * v for v in target)
        distances = [
            [
                (u - i) ** 2
                + (v - j) ** 2
                + (w - k) ** 2
                - ((u - a) ** 2 + (v - b) ** 2 + (w - d) ** 2)
                for i, j, k in coords
            ]
            for u, v, w in reports
        ]
        for s in WIDTHS:
            largest = 0.0
            coeff = -0.5 / (s * s)
            for differences in distances:
                if min(differences) * coeff > 700:
                    largest = float("inf")
                    break
                largest = max(
                    largest, fsum(exp(delta * coeff) for delta in differences)
                )
            masses.append(1 / largest)
    return masses


def factor(q, r, d, k, b, bonus=0.0):
    if r <= k:
        return 1.0
    stake = b * (r - k) / (d - k)
    return 1 - stake + stake * q / min(1.0, k / r + bonus)


@dataclass(frozen=True)
class Rule:
    states: int
    bonus: float = 0.0
    charge_all: bool = False


RULES = {
    "joint": {
        "one": Rule(1),
        "two": Rule(2),
        "three": Rule(3),
        "four": Rule(4),
        "extra02": Rule(2, 0.02),
        "extra05": Rule(2, 0.05),
        "all_lost": Rule(2, charge_all=True),
    },
    "order": {"order_one": Rule(1), "order_two": Rule(2)},
    "scale": {"scale_one": Rule(1)},
    "reverse": {"reverse": Rule(2)},
    "5ms": {"5ms": Rule(2)},
    "20ms": {"20ms": Rule(2), "20ms_extra05": Rule(2, 0.05)},
}


def group(key, mode):
    if mode == "order":
        return key[0]
    if mode == "scale":
        return key[1]
    return None


def grouped(templates, mode):
    groups = {}
    for key in sorted(templates):
        groups.setdefault(group(key, mode), []).append(key)
    return groups


def observations(block, templates, mode, mean):
    """The remaining choices before each trial, then obligations at a gap."""
    groups = grouped(templates, mode)
    d = len(next(iter(groups.values())))
    ms = {"5ms": 5, "20ms": 20}.get(mode, 0)
    for row in block.rows:
        keys = groups[group(row.key, mode)]
        r = len(keys)
        if r > 1:
            if mode == "reverse":
                options = [templates[i, tuple(2 - v for v in p)] for i, p in keys]
            else:
                options = [templates[k] for k in keys]
            yield r, d, credit(keys.index(row.key), row.y, options, mean, ms), False
        keys.remove(row.key)
    if block.status == "full" and any(groups.values()):
        raise ValueError("unaccounted first presentations")
    if block.status not in ("full", "lost", "gap"):
        raise ValueError("unknown censoring")
    # At a gap the hidden class is unknown. The largest remaining group
    # has the largest stake. Charge one failure for it, then stop. The
    # all-lost diagnostic also charges every opportunity after that.
    sizes = sorted(
        (r for keys in groups.values() for r in range(2, len(keys) + 1)), reverse=True
    )
    for j, r in enumerate(sizes):
        yield r, d, [0.0] * 9, block.status == "gap" and j > 0


def person(blocks, templates, mode="joint"):
    mean = fsum(v for profile in templates.values() for v in profile) / 54
    rules = RULES[mode]
    accounts = {key: [1.0] * 27 for key in rules}
    for block in blocks:
        for r, d, values, optional in observations(block, templates, mode, mean):
            for key, rule in rules.items():
                if optional and not rule.charge_all:
                    continue
                balances = accounts[key]
                for i, q in enumerate(values):
                    for j, b in enumerate(STAKES):
                        balances[3 * i + j] *= factor(
                            q, r, d, rule.states, b, rule.bonus
                        )
    return {k: fsum(v) / 27 for k, v in accounts.items()}


def summary(values):
    """Closed tests of how many exceptions are required. No cross-person product."""
    ordered = sorted(values)
    n = len(ordered)
    if n < 2 or any(x < 0 or not isfinite(x) for x in ordered):
        raise ValueError("invalid cohort")
    passed = sum(fsum(ordered[:j]) >= 60 * j for j in range(1, n + 1))
    return dict(
        mean=fsum(ordered) / n,
        median=median(ordered),
        without_max=fsum(ordered[:-1]) / (n - 1),
        exceptions=passed,
    )
