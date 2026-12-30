"""Exact conditional comparisons, keeping the image schedule fixed."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import exp, log
import csv
import json

from .paths import convolve
from .sources import ROOT

SAMPLES = ("colour", "faces")
BASE = 1024  # exceeds 8 times the combined sample size, so sums have no carry
CHECKS = ("previous", "next", "neighbour", "current")
GROUPS = [m+"-"+b for m in CHECKS for b in ("halves", "interleaved")]+["report-odd", "report-even"]
PARTS = [s+"-"+g+u for s in SAMPLES for g in GROUPS for u in ("", "-wide")]


def hist(items, totals):
    """Row-specific allowed cells, report counts and signed integer scores."""
    items = sorted(items, key=lambda a: (min(a[1], len(a[0])-a[1]), a[0]))
    options = []
    remaining = [Counter() for _ in range(len(items)+1)]
    for i, (ix, k, v) in enumerate(items):
        options.append([(tuple(int(j in pick) for j in range(len(totals))),
                         sum(v[ix.index(j)] for j in pick)) for pick in combinations(ix, k)])
    for i in reversed(range(len(items))):
        remaining[i] = remaining[i+1]+Counter(items[i][0])

    @lru_cache(None)
    def visit(i, left):
        if i == len(items):
            return Counter({0: 1}) if not any(left) else Counter()
        out = Counter()
        for w, shift in options[i]:
            rest = tuple(a-b for a, b in zip(left, w))
            if any(k < 0 or k > remaining[i+1][j] for j, k in enumerate(rest)):
                continue
            for z, count in visit(i+1, rest).items():
                out[z+shift] += count
        return out

    ans = visit(0, totals)
    visit.cache_clear()
    return ans


def summarize(law, obs):
    if not law[obs]:
        raise ArithmeticError("observed table missing")
    n = sum(law.values())
    below = sum(v for x, v in law.items() if x <= obs)
    above = sum(v for x, v in law.items() if x >= obs)
    lo, hi = min(law), max(law)

    def root(mode):
        # Increasing functions of the log odds. Center log weights for stability.
        a, b = -80., 80.
        for _ in range(90):
            t = (a+b)/2
            z = {x: log(c)+t*x for x, c in law.items()}
            base = max(z.values())
            weights = {x: exp(y-base) for x, y in z.items()}
            if mode == "fit":
                f = sum((x-obs)*p for x, p in weights.items())
            elif mode == "lo":
                f = sum(p for x, p in weights.items() if x >= obs)-.025*sum(weights.values())
            else:
                f = .025*sum(weights.values())-sum(p for x, p in weights.items() if x <= obs)
            if f < 0:
                a = t
            else:
                b = t
        return exp((a+b)/2)

    low = 0 if obs == lo else root("lo")
    high = "infinity" if obs == hi else root("hi")
    fit = None if lo == hi else (0 if lo == obs else "infinity" if hi == obs else root("fit"))
    return dict(observed=obs, mean=sum(k*v for k, v in law.items())/n, support=[lo, hi],
                ways=str(n), lower=below/n, upper=above/n, limits=[low, high], fit=fit,
                law={str(k): str(law[k]) for k in sorted(law)})


def scores(y, s, mode):
    d = tuple(1-x for x in s)
    prev, nxt = (0,)+d[:-1], d[1:]+(0,)
    if mode == "joint":
        return tuple(BASE*a+b for a, b in zip(prev, nxt))
    return {"previous": prev, "next": nxt, "current": d, "report": (0,)+y[:-1],
            "neighbour": tuple(a-b if 0 < j < len(y)-1 else 0
                               for j, (a, b) in enumerate(zip(prev, nxt)))}[mode]


def sample(key, wide, root):
    rows = defaultdict(dict)
    with (root/(key+".csv")).open(newline="") as stream:
        for r in csv.DictReader(stream):
            j, code, s = int(r["order"]), int(r["detection_raw"]), int(r["similarity"])
            row = rows[r["id"]]
            if j in row or s not in (0, 1) or code not in range(4):
                raise ValueError("input coding")
            row[j] = int(code == 1 or (wide and code > 1)), s
    if any(set(row) != set(range(1, 9)) for row in rows.values()):
        raise ValueError("order")
    return [tuple(zip(*(row[j] for j in range(1, 9)))) for row in rows.values()]


def run(part, root=ROOT):
    key, mode, split = part.removesuffix("-wide").split("-")
    rows = sample(key, part.endswith("-wide"), root)
    odd, even = tuple(range(0, 8, 2)), tuple(range(1, 8, 2))
    blocks = {"halves": [tuple(range(4)), tuple(range(4, 8))], "interleaved": [odd, even],
              "odd": [odd], "even": [even]}[split]
    laws, obs = [], 0
    for block in blocks:
        for kind in ([None] if mode == "current" else [0, 1]):
            items, totals = [], [0]*len(block)
            for y, s in rows:
                v = scores(y, s, mode)
                ix = tuple(i for i, j in enumerate(block) if kind is None or s[j] == kind)
                if not ix:
                    continue
                items.append((ix, sum(y[block[i]] for i in ix), tuple(v[block[i]] for i in ix)))
                for i in ix:
                    totals[i] += y[block[i]]
                    obs += v[block[i]]*y[block[i]]
            laws.append(hist(items, tuple(totals)))
    if mode == "joint":
        return convolve(laws), obs
    return summarize(convolve(laws), obs)


def combine(rows):
    out = {}
    for g in GROUPS:
        for suffix in ("", "-wide"):
            group = [rows[k+"-"+g+suffix] for k in SAMPLES]
            law = convolve([Counter({int(k): int(v) for k, v in item["law"].items()}) for item in group])
            out[g+suffix] = summarize(law, sum(e["observed"] for e in group))
    return out


if __name__ == "__main__":
    data = {part: run(part) for part in PARTS}
    print(json.dumps(dict(samples=data, combined=combine(data)), indent=2))
