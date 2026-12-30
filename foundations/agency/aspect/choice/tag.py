"""Paired response to the size of the false mark, keeping correction in the experiment."""
from collections import Counter
import json
import numpy as np
from . import study as s

PARTS = [*s.NAMES, *(f"{group}-{t}" for group in (*s.NAMES, "both") for t in ("base", *s.DELAYS))]
FIELDS = ("shift", "baseline", "level", "correction", "gain", "center", "gain_error", "center_error")


def entries(person, delay):
    a, b = [(x, d, accepted, y) for m, accepted, x, d, y, _ in s.items(person, delay) if m]
    return a, b


def check(key):
    totals, depths = Counter(), {side: Counter() for side in ("left", "right")}
    for person in s.load(key):
        a, b = entries(person, "T1")
        for x, d, accepted, _ in (a, b):
            totals["altered"] += 1
            if accepted is None:
                totals["unknown_correction"] += 1
            if d is None:
                totals["missing_display"] += 1
                continue
            z = abs(d-50)
            depths["left" if d < 50 else "right"][z] += 1
            if not 15 <= z <= 35:
                totals["out_of_range"] += 1
            if x is None:
                totals["missing_start"] += 1
            elif x == 50:
                totals["tie"] += 1
            elif (d-50)*(x-50) >= 0:
                totals["same_side"] += 1
        if a[1] is not None and b[1] is not None:
            totals["both"] += 1
            totals["equal_depth"] += int(abs(a[1]-50) == abs(b[1]-50))
    return dict(counts=dict(totals), depths={k: dict(sorted(v.items())) for k, v in depths.items()})


def pair(a, b, gain):
    def scores(x, d, accept, y):
        if None in (x, d, y) or x == 50:
            return None
        z, start = abs(d-50), abs(x-50)
        shift = s.change(x, y)
        gate = float(accept) if accept is not None else np.nan
        return np.array([z, shift, start, shift-start, 1-gate,
                         gain*gate*(start+z), gain*gate*(start+25)])
    left, right = scores(*a), scores(*b)
    if left is not None and right is not None:
        return left-right


def estimate(rows, sizes, seed, draws=s.DRAWS):
    n = len(rows)
    if sum(sizes) != n:
        raise ValueError("inconsistent person strata")
    z, y, x, level, correct, gain, center = np.asarray(rows, dtype=float).reshape(-1, 7).T
    out = dict(n=n, informative=int(np.count_nonzero(z)))
    rng = np.random.default_rng(seed)
    for name, response in zip(FIELDS, (y, x, level, correct, gain, center, y-gain, y-center)):
        good = np.isfinite(response)
        num = np.where(good, 10*z*response, 0.)
        den = np.where(good, z*z, 0.)
        if den.sum() == 0:
            out[name] = None
            continue
        observed = num.sum()/den.sum()
        boot, extreme = [], 0
        test = name in ("shift", "baseline", "level", "correction")
        for start in range(0, draws, 500):
            k = min(500, draws-start)
            if test:
                signs = 2*rng.integers(0, 2, (k, n))-1
                exceed = abs((signs*num).sum(axis=1)) >= abs(num.sum())-1e-8
                extreme += int(exceed.sum())
            chunks, pos = [], 0
            for size in sizes:
                if size:
                    chunks.append(pos+rng.integers(0, size, (k, size)))
                pos += size
            idx = np.concatenate(chunks, axis=1)
            u, v = num[idx].sum(axis=1), den[idx].sum(axis=1)
            boot.extend(u[v>0]/v[v>0])
        out[name] = dict(n=int(good.sum()), slope=float(observed),
                         interval=np.quantile(boot, [.025, .975]).tolist(), draws=len(boot),
                         shuffle=(1+extreme)/(1+draws) if test else None)
    return out


def probe(part):
    if part in s.NAMES:
        return check(part)
    group, t = part.split("-")
    delay = "T1" if t == "base" else t
    g = [0., 0.] if t == "base" else s.transfer()[t]["models"]["separate"]["gain"]
    groups = []
    for key in s.NAMES if group == "both" else (group,):
        people = s.load(key)
        for arm in (0, 1):
            pairs = [entries(p, delay) for p in people if p["arm"] == arm]
            groups.append((arm, [(pair(a, b, g[arm]), (a[1] or 0) < 50, (b[1] or 0) < 50)
                                 for a, b in pairs]))
    out = {}
    for mode in ("all", "acknowledge", "explain", "same_side"):
        sets = [[r for r, x, y in data if r is not None and (mode != "same_side" or x == y)]
                for arm, data in groups if mode not in s.LABELS or mode == s.LABELS[arm]]
        values = estimate([r for data in sets for r in data], list(map(len, sets)),
                          27540+10*PARTS.index(part)+len(out))
        if t == "base":
            values = {k: values[k] for k in ("n", "informative", "baseline", "correction")}
        out[mode] = values
    return out


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2, allow_nan=False))
