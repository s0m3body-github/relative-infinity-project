"""Bound the randomization p-value on a continuous family of correction-gated gains."""
from collections import defaultdict
from itertools import product
import json
import numpy as np
from . import study as s
from . import exchange as e

REPS = 49999
PARTS = [f"{delay}-{rule}-{seed}" for delay in s.DELAYS for rule in ("mark", "center")
         for seed in (17231, 27077)]+[f"time-{group}" for group in (*s.NAMES, "both")]


def tails(scores):
    low = 1+int(np.count_nonzero(scores <= 0))
    high = 1+int(np.count_nonzero(scores >= 0))
    return min(low, high), min(1., 2*min(low, high)/(len(scores)+1))


def cover(rows, depth):
    # A rectangle's centre is (a,b)/scale. Its half widths are h/scale.
    # Bound how many permutation gaps can be nonpositive, and likewise nonnegative.
    scale = 2**(depth+1)
    if np.max(np.abs(rows)) > 2**60//scale:
        raise ArithmeticError("integer products may overflow")
    base, first, second = rows.T
    radius = np.abs(first)+np.abs(second)
    n = len(rows)+1
    lower, upper, visited, best = 0, 0, 0, None
    for a, b in product((0, scale), repeat=2):
        score = tails(base*scale+a*first+b*second)[0]
        if score > lower:
            lower, best = score, [a/scale, b/scale]
    todo = [(scale//2,)*3]
    while todo:
        a, b, h = todo.pop()
        visited += 1
        center = base*scale+a*first+b*second
        score = tails(center)[0]
        if score > lower:
            lower, best = score, [a/scale, b/scale]
        bound = 1+min(int(np.count_nonzero(center <= h*radius)),
                      int(np.count_nonzero(center >= -h*radius)))
        if bound <= lower:
            continue
        if h == 1:
            upper = max(upper, bound)
        else:
            step = h//2
            todo.extend((a+i*step, b+j*step, step) for i, j in product((-1, 1), repeat=2))
    upper = max(lower, upper)
    return dict(depth=depth, visited=visited, lower=lower, upper=upper, witness=best,
                p_reached=min(1., 2*lower/n), p_bound=min(1., 2*upper/n),
                p_zero=tails(base)[1], p_unit=tails(base+first+second)[1])


def coefficients(blocks, seed, reps):
    rng = np.random.default_rng(seed)
    result = np.zeros((reps, 3), dtype=np.int64)
    for data in blocks.values():
        raw = np.array(data)
        if not np.all(raw == np.rint(raw)) or np.max(abs(raw)) > 300:
            raise ValueError("experiment 2 should supply bounded integer marks")
        block = raw.astype(np.int64)
        x, values = block[:, 0], block[:, 1:]
        if x.min() == x.max():
            continue
        for start in range(0, reps, 2000):
            k = min(2000, reps-start)
            draws = rng.permuted(np.broadcast_to(x, (k, len(x))), axis=1)
            result[start:start+k] += (x-draws)@values
    return result


def records(t):
    for p in s.load("second"):
        pair = []
        for name, (m, a, x, d, y, _) in zip(p["items"], s.items(p, t)):
            if m and None not in (x, y, d) and (d-50)*(x-50) < 0:
                pair.append((int(name), x > 50, abs(d-50), abs(x-50), a, s.change(x, y)))
        if len(pair) == 2:
            pair.sort()
            yield (p["arm"], tuple(v[0] for v in pair), tuple(v[1] for v in pair)), pair


def build(data, model, replacements):
    stream = iter(replacements)
    blocks = defaultdict(list)
    for k, pair in data:
        terms = []
        for _, _, depth, start, accept, shift in pair:
            gate = next(stream) if accept is None else accept
            exposure = (start+(depth if model == "mark" else 25))*gate
            terms.append(np.array([depth, shift, -exposure*(k[0] == 0), -exposure*(k[0] == 1)]))
        blocks[k].append(terms[0]-terms[1])
    return blocks


def time_change(group):
    sample = []
    for key in s.NAMES if group == "both" else (group,):
        for p in s.load(key):
            entries = []
            for item, a, b in zip(p["items"], s.items(p, "T2"), s.items(p, "T3")):
                m, _, x, d, y, _ = a
                z = b[4]
                if m and None not in (x, d, y, z) and (x-50)*(d-50) < 0:
                    entries.append((int(item), x > 50, abs(d-50), s.change(x, y), s.change(x, z)))
            if len(entries) == 2:
                a, b = sorted(entries)
                block = key, p["arm"], (a[0], b[0]), (a[1], b[1])
                sample.append((block, tuple(a[j]-b[j] for j in (2, 3, 4))))
    out = {}
    for mode, weights in (("T2", (1, 0)), ("T3", (0, 1)), ("difference", (-1, 1))):
        rows = [(block, (z, weights[0]*x+weights[1]*y)) for block, (z, x, y) in sample]
        out[mode] = e.contrast(rows, 39141, REPS)
    return out


def probe(part):
    if part.startswith("time-"):
        return time_change(part.split("-")[1])
    delay, model, seed = part.split("-")
    data = list(records(delay))
    unknown = sum(v[4] is None for _, pair in data for v in pair)
    checks = []
    for bits in product((0, 1), repeat=unknown):
        blocks = build(data, model, bits)
        rows = coefficients(blocks, int(seed), REPS)
        row = cover(rows, 7)
        checks.append(dict(accept=bits, **row))
    return dict(n=len(data), trials=REPS, runs=checks, upper=max(x["p_bound"] for x in checks))


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2, allow_nan=False))
