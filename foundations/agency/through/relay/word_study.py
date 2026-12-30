"""Challenge the sharp pair gap without imposing exchangeability on the LP."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from .batch import submit, tests
from .word import histories, interval, matches, persistent, populations, trace

ALPHABETS = (2, 3, 4, 5, 6, 7, 8)
PARTS = list(map(str, range(len(ALPHABETS))))


def pair_lp(m):
    # Two populations on three transformed words. Compare every pair entry,
    # even though some rows are redundant. No assumption on their fourth port.
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    triples = list(product(range(m), repeat=3))
    num = len(triples)
    ix, jx, value = [], [], []
    target = np.zeros(2*num)
    for k, abc in enumerate(triples):
        for side, sign in ((0, 1), (num, -1)):
            target[side+k] = -sign * int(len(set(abc)) == 1)
            for block, (u, v) in enumerate(combinations(abc, 2)):
                ix.append(block*m*m + u*m + v)
                jx.append(side+k)
                value.append(sign)
            ix.append(3*m*m + int(side > 0))
            jx.append(side+k)
            value.append(1)
    matrix = coo_matrix((value, (ix, jx)), shape=(3*m*m+2, 2*num)).tocsr()
    rhs = np.zeros(matrix.shape[0])
    rhs[-2:] = 1
    fit = linprog(target, A_eq=matrix, b_eq=rhs, method="highs")
    if not fit.success:
        raise ArithmeticError(fit.message)
    return dict(gap=float(-fit.fun), residual=float(max(abs(matrix @ fit.x - rhs))),
                lower=float(min(fit.x)), variables=2*num)


def compare(width):
    high, low = populations(width)
    failures = []
    m = 1 << width
    for i, j in product(range(4), repeat=2):
        laws = [Counter((row[i], row[j]) for row in group) for group in (high, low)]
        if laws[0] != laws[1]:
            failures.append("pair")
    # Any adaptive deterministic second choice is a row-wise selection from
    # these pair tables. Also enumerate every such policy at the first split.
    strategies = 0
    if width == 2:
        for i in range(4):
            for policy in product(range(4), repeat=m):
                first, second = [Counter((r[i], r[policy[r[i]]]) for r in group)
                                 for group in (high, low)]
                strategies += 1
                if first != second:
                    failures.append("adaptive")
    persistent_counts = []
    singles = []
    for group in (high, low):
        counts, per_tick = [], []
        for x in range(2):
            triples = [trace(r, x, width) for r in group]
            counts.append(sum(map(persistent, triples)))
            per_tick.append([sum(len({(v >> t) & 1 for v in abc}) == 1 for abc in triples)
                             for t in range(width)])
            mean = Fraction(sum(map(matches, triples)), len(group))
            if interval(mean, m) != (0, Fraction(1, 3)):
                failures.append("interval")
        persistent_counts.append(counts)
        singles.append(per_tick)
    if singles[0] != singles[1] or persistent_counts != [[len(high)//3]*2, [0, 0]]:
        failures.append("target")
    return dict(flags=failures, size=len(high), second_rules=strategies,
                persistence=persistent_counts, single_read=singles[0], pairs=16)


def evaluate(part):
    if part == "tests":
        return tests(__package__ + ".test_word")
    m = ALPHABETS[int(part)]
    lp = pair_lp(m)
    faults = []
    if abs(lp["gap"] - (0 if m == 2 else 1/3)) > 1e-8 or lp["residual"] > 1e-8 or lp["lower"] < -1e-8:
        faults.append("lp")
    result = dict(flags=faults, alphabet=m, linear_program=lp)
    if m in (2, 4, 8):
        width = m.bit_length()-1
        scored = 0
        for row in product(range(m), repeat=4):
            for x in range(2):
                live = histories(row, x, width)
                if live != trace(row, x, width):
                    faults.append("contact")
                lo, hi = interval(matches(live), m)
                if not lo <= persistent(live) <= hi:
                    faults.append("bounds")
                scored += 1
        result["histories"] = scored
        if width >= 2:
            result["example"] = compare(width)
            faults.extend(result["example"]["flags"])
    return result


def review(rows):
    arms = [rows[k] for k in PARTS]
    return dict(flags=[], tests=rows["tests"]["tests"],
                histories=sum(a.get("histories", 0) for a in arms),
                comparisons={str(a["alphabet"]): a["example"] for a in arms if "example" in a},
                numerical={str(a["alphabet"]): a["linear_program"] for a in arms})


if __name__ == "__main__":
    submit("word", PARTS, ["cut.py", "word.py", "test_word.py"], evaluate, review)
