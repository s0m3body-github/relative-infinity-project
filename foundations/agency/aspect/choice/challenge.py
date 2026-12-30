"""Post hoc challenges to the public complete-rating and noncorrection comparisons."""
from copy import deepcopy
from itertools import product
import json
import numpy as np
from . import study as s

PARTS = [f"{k}-{t}" for k in (*s.NAMES, "pool") for t in s.DELAYS]


def possible(x, y):
    if x is None:
        if y is None:
            return -50., 100.
        return -abs(y-50), max(y, 100-y)
    if y is None:
        return sorted([s.change(x, j) for j in (0, 100)])
    return [s.change(x, y)]*2


def extremes(people, time):
    groups = [[], []]
    for person in people:
        cells = [[], []]
        for m, _, x, _, y, _ in s.items(person, time):
            cells[m].append(possible(x, y))
        if list(map(len, cells)) != [2, 2]:
            raise ValueError("unexpected allocation")
        lo, hi = np.mean(cells[1], axis=0)-np.mean(cells[0], axis=0)[::-1]
        groups[person["arm"]].append([lo, hi])
    return (np.mean(groups[1], axis=0)-np.mean(groups[0], axis=0)[::-1]).tolist()


def threshold(sets, q):
    """Smallest mass accepting only with explanation that can erase a positive lower bound."""
    if not q[1] <= q[0]:
        raise ValueError("incompatible with monotonicity")
    def gap(common):
        if common == 0:
            return min(sets[1])-max(sets[0])
        return s.tails(sets[1], common/q[1])[0]-s.tails(sets[0], common/q[0])[1]
    lo, hi = max(0, sum(q)-1), q[1]
    if gap(hi) <= 0:
        return 0.
    if gap(lo) > 0:
        return None
    for _ in range(55):
        mid = (lo+hi)/2
        if gap(mid) > 0:
            hi = mid
        else:
            lo = mid
    return q[1]-hi


def sensitivity(people, time):
    rows = [[(a, s.change(x, y)) for person in people if person["arm"] == i
             for m, a, x, _, y, _ in s.items(person, time)
             if m and x is not None and y is not None and a is not None] for i in range(2)]
    sets = [[v for a, v in group if a] for group in rows]
    return threshold(sets, [len(xs)/len(g) for xs, g in zip(sets, rows)])


def completions(people, time):
    # The published sample denominators and missing correction labels remain separate.
    data = deepcopy(people)
    altered = [item["T1"] for p in data for item in p["items"].values()
               if item["T1"]["manip"] == "Manip"]
    missing = [row for row in altered if row["detect"] == "NA"]
    result = []
    for assignment in product(("Detect", "No detect"), repeat=len(missing)):
        for row, value in zip(missing, assignment):
            row["detect"] = value
        profile = [[s.profile(p, time) for p in data if p["arm"] == arm] for arm in (0, 1)]
        def contrast(index):
            a, b = [s.mean([v[index] for v in group if v[index] is not None]) for group in profile]
            return b-a
        result.append((contrast(0), contrast(3), s.bounds(data, time)["gap"], sensitivity(data, time)))
    def span(column):
        values = [r[column] for r in result]
        return [min(values), max(values)] if None not in values else None
    return dict(manipulated=len(altered), assignments=len(result),
                primary_span=span(0), corrections=span(1), accepted_gap=span(2),
                exceptions_threshold=span(3), threshold_observed=sensitivity(people, time),
                rating_range=extremes(people, time))


def pool(time):
    """Cohort size weights. Permute only whole participant labels within each experiment."""
    rng = np.random.default_rng(90731+s.DELAYS.index(time))
    total, contrast = 0, 0.
    boot = np.zeros(s.DRAWS)
    null = np.zeros(s.DRAWS)
    bounds = np.zeros(2)
    for name in s.NAMES:
        people = s.load(name)
        rows = [(p["arm"], s.profile(p, time)[0]) for p in people]
        a, b = [np.array([x for k, x in rows if x is not None and k == i]) for i in (0, 1)]
        combined = np.r_[a, b]
        weight = len(people)
        total += weight
        bounds += weight*np.array(extremes(people, time))
        contrast += weight*(b.mean()-a.mean())
        for start in range(0, s.DRAWS, 500):
            batch = slice(start, start+500)
            means = [rng.choice(v, size=(500, len(v))).mean(axis=1) for v in (a, b)]
            boot[batch] += weight*(means[1]-means[0])
            sample = rng.permuted(np.broadcast_to(combined, (500, len(combined))), axis=1)
            null[batch] += weight*(sample[:, len(a):].mean(axis=1)-sample[:, :len(a)].mean(axis=1))
    return dict(contrast=float(contrast/total),
                interval=np.quantile(boot/total, [.025, .975]).tolist(),
                shuffle=(1+int((abs(null) >= abs(contrast)-1e-8).sum()))/(1+s.DRAWS),
                rating_range=(bounds/total).tolist())


def probe(key):
    source, time = key.split("-")
    return pool(time) if source == "pool" else completions(s.load(source), time)


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2, allow_nan=False))
