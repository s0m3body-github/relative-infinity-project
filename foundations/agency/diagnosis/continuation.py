"""Exact messages across one erasure cut, with new observations still possible."""
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as F

from .rates import words, LETTERS, FOUR, LIVE, EVENT, HALF


def observations(world):
    a, d, r, u = world
    x = words((a, d, r/2, u), FOUR)
    y = words((a/4, d, r, u), FOUR)
    return {"".join(LETTERS[i] for i in k): (v, y[k]) for k, v in x.items()}


def groups(raw, encoder):
    masses = defaultdict(lambda: (F(0), F(0)))
    for k, (x, y) in raw.items():
        key = encoder(k)
        a, b = masses[key]
        masses[key] = a+x, b+y
    return masses


def partition(ratios, suffix):
    """First and last ratio in a cell must never require strictly opposed decisions."""
    starts, separating = [0], []
    for j in range(1, len(ratios)):
        i = starts[-1]
        q = bisect_right(suffix, 1/ratios[j])
        if q < len(suffix) and suffix[q] < 1/ratios[i]:
            separating.append(suffix[q])
            starts.append(j)
    for i, t in zip(starts, starts[1:]+[len(ratios)]):
        if bisect_right(suffix, 1/ratios[t-1]) < len(suffix):
            low = suffix[bisect_right(suffix, 1/ratios[t-1])]
            if ratios[i]*low < 1:
                raise ArithmeticError("unsafe interval")
    return starts, separating


def optimize(vectors, original, parity, cuts, arrival):
    """Optimal binary threshold and, independently, shortest lossless interval code."""
    def value(x, y):
        return HALF*((1-arrival)*max(x, y)
                     + arrival*sum(max(x*a, y*b) for a, b in vectors))
    individual = [value(*v) for v in vectors]
    target = sum(individual)
    lengths = [0]
    best = F(0)
    for j in range(1, len(vectors)+1):
        a = b = total = F(0)
        shortest = j
        for i in range(j-1, -1, -1):
            x, y = vectors[i]
            a, b, total = a+x, b+y, total+individual[i]
            score = value(a, b)
            if score == total:
                shortest = min(shortest, lengths[i]+1)
            if j == len(vectors):
                best = max(best, score+value(1-a, 1-b))
        lengths.append(shortest)
    if lengths[-1] != len(cuts):
        raise ArithmeticError("interval optimum")
    if target != sum(value(*pair) for pair in original.values()):
        raise ArithmeticError("raw comparison")
    actual = sum(value(*pair) for pair in parity.values())
    if not actual <= best <= target:
        raise ArithmeticError("comparison")
    return dict(full=target, binary=best, parity=actual, loss=target-best,
                population_loss=float(EVENT*LIVE**4*(target-best)))


def study(world):
    raw = observations(world)
    ratio = {k: b/a for k, (a, b) in raw.items()}
    ordered = sorted(set(ratio.values()))
    example = {v: k for k, v in ratio.items()}
    merged = groups(raw, ratio.get)
    parity = groups(raw, lambda k: k.count("D") % 2)
    vectors = [merged[r] for r in ordered]
    future = {F(1): ()}
    counts, witnesses, sizes = [], [], []
    for depth in range(4):
        starts, tests = partition(ordered, sorted(future))
        counts.append(len(starts))
        sizes.append(len(future))
        codes = [example[ordered[i]] for i in starts]
        separating = [future[r] for r in tests]
        for j, tail in enumerate(separating):
            q = F(1)
            for s in tail:
                q *= ratio[s]
            if not ratio[codes[j]]*q < 1 < ratio[codes[j+1]]*q:
                raise ArithmeticError("missing continuation")
        witnesses.append(dict(starts=starts, examples=codes, tails=separating))
        if depth == 1:
            pair_cuts = starts
        if depth < 3:
            following = dict(future)
            for v, seq in future.items():
                for w, label in example.items():
                    following.setdefault(v*w, seq+(label,))
            future = following
    named = sum(max(v) for v in raw.values())/2
    if named != sum(max(v) for v in parity.values())/2:
        raise ArithmeticError("single parity")
    return dict(counts=counts, distinct=len(ordered), sizes=sizes, witnesses=witnesses,
                single=named, complete=optimize(vectors, raw, parity, pair_cuts, F(1)),
                optional=optimize(vectors, raw, parity, pair_cuts, EVENT*LIVE**4))
