"""Paired display assignment, blocked randomization and interval inversion."""
from collections import defaultdict
from functools import lru_cache
import json
import numpy as np
from . import study as s

BLOCKS = ("full", "omit_item", "omit_arm")
GROUPS = (*s.NAMES, "both")
PARTS = [f"{k}-{t}-{b}" for k in GROUPS for t in s.DELAYS for b in BLOCKS]
OUTCOMES = ("shift", "baseline", "level", "correction", "gain_error", "center_error")


def invert(obs, permuted, distances, alpha=.05):
    # distances = (X-X_perm) dot X, an exact integer for integer display depths.
    n = len(distances)+1
    low = np.count_nonzero(permuted <= obs+1e-8)
    high = np.count_nonzero(permuted >= obs-1e-8)
    p = min(1., 2*(min(low, high)+1)/n)
    change = distances > .5
    k = int(alpha*n/2)-1-int((~change).sum())
    if k < 0:
        return p, None
    critical = np.sort((obs-permuted[change])/distances[change])
    return p, [float(critical[k]), float(critical[-1-k])]


def contrast(sample, seed, draws=s.DRAWS):
    groups = defaultdict(list)
    for k, row in sample:
        groups[k].append(row)
    data = [np.array(rows, dtype=float) for rows in groups.values()
            if len(set(z for z, _ in rows)) > 1]
    result = dict(eligible=len(sample), used=sum(map(len, data)), groups=len(data),
                  slope8=None, p=None, interval8=None)
    if not data:
        return result
    # Block centering supplies the reported slope. Uncentred integer X gives exact tie checks.
    centered = [v-v.mean(axis=0) for v in data]
    x, y = np.concatenate(centered).T
    denom = float(np.sum(x*x))
    result["slope8"] = float(8*np.sum(x*y)/denom)
    raw, response = np.concatenate(data).T
    obs = float(np.sum(raw*response))
    permuted, distances = np.zeros(draws), np.zeros(draws)
    rng = np.random.default_rng(seed)
    for rows in data:
        a, b = rows.T
        for start in range(0, draws, 2000):
            n = min(2000, draws-start)
            z = rng.permuted(np.broadcast_to(a, (n, len(a))), axis=1)
            permuted[start:start+n] += (z*b).sum(axis=1)
            distances[start:start+n] += ((a-z)*a).sum(axis=1)
    if distances.min() < 0:
        raise ArithmeticError("invalid permutation")
    result["p"], interval = invert(obs, permuted, distances)
    result["interval8"] = None if interval is None else [8*w for w in interval]
    return result


@lru_cache(maxsize=1)
def fitted():
    return s.transfer()


def structured(group, time, mode, outcome, sign):
    rows = []
    gains = fitted()[time]["models"]["separate"]["gain"]
    for key in s.NAMES if group == "both" else (group,):
        for person in s.load(key):
            entries = []
            for item, (flag, accept, x, d, y, _) in zip(person["items"], s.items(person, time)):
                if not flag or None in (x, d, y) or (x-50)*(d-50) >= 0:
                    continue
                shift, depth, baseline = s.change(x, y), abs(d-50), abs(x-50)
                values = dict(shift=shift, baseline=baseline, level=shift-baseline)
                if accept is not None:
                    g = gains[person["arm"]]*accept
                    values.update(correction=int(not accept), gain_error=shift-g*(depth+baseline),
                                  center_error=shift-g*(25+baseline))
                if outcome in values:
                    entries.append((int(item), x > 50, depth, values[outcome]))
            if len(entries) != 2:
                continue
            left, right = sorted(entries)
            block = (key, None if mode == "omit_arm" else person["arm"],
                     None if mode == "omit_item" else (left[0], right[0]), (left[1], right[1]))
            rows.append((block, (left[2]+sign*right[2], left[3]+sign*right[3])))
    return rows


def probe(part):
    group, t, mode = part.split("-")
    result = {}
    for sign, view in ((-1, "difference"), (1, "sum")):
        result[view] = {}
        for outcome in OUTCOMES:
            data = structured(group, t, mode, outcome, sign)
            row = contrast(data, 61000+2*PARTS.index(part)+(sign > 0))
            if outcome == "correction":
                row.pop("interval8")
            result[view][outcome] = row
    return result


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2, allow_nan=False))
