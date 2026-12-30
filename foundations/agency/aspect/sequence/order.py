"""Count every labelled binary panel with given person and position totals."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
import json

# Taya, Gupta, Farber & Mullette-Gillman (2014), Fig. 2A, CC BY.
# Manual transcription grouped by identical paths. DOI 10.1371/journal.pone.0108515.g002
PATHS = {"00000": 20, "00001": 1, "00011": 1, "00101": 1, "00111": 2,
         "01000": 4, "01011": 1, "10011": 1, "11111": 1}
TRIALS = (7, 12, 15, 18, 20)
METRICS = ("forward", "adjacent", "span", "arrow")
PARTS = ["record", *METRICS,
         *[m+str(j) for m in METRICS[:2] for j in range(len(TRIALS))]]


def table():
    return tuple(Counter(PATHS).elements())


def margins(data):
    return tuple(sorted((w.count("1") for w in data), reverse=True)), tuple(col.count("1") for col in zip(*data))


@lru_cache(None)
def words(n, k):
    return tuple("".join(w) for w in product("01", repeat=n) if w.count("1") == k)


@lru_cache(None)
def score(w, metric):
    if "1" not in w:
        return 0
    f, r = len(w)-1-w.index("1"), w.rindex("1")
    return {"forward": f, "adjacent": sum(i == j == "1" for i, j in zip(w, w[1:])),
            "span": r-w.index("1"), "arrow": f-r}[metric]


def union(n, columns):
    # Add a labelled subset at each position. Track how many distinct people it touches.
    hist = Counter({0: 1})
    for k in columns:
        nxt = Counter()
        for seen, num in hist.items():
            for new in range(k+1):
                nxt[seen+new] += num*comb(seen, k-new)*comb(n-seen, new)
        hist = +nxt
    return hist


def distribution(rows, columns, metric):
    positive = tuple(k for k in rows if k)
    @lru_cache(None)
    def visit(i, left):
        if i == len(positive):
            return Counter({0: 1}) if not any(left) else Counter()
        hist = Counter()
        for w in words(len(left), positive[i]):
            rest = tuple(k-int(b) for k, b in zip(left, w))
            if min(rest) < 0 or max(rest) > len(positive)-i-1:
                continue
            shift = score(w, metric)
            for total, cnt in visit(i+1, rest).items():
                hist[shift+total] += cnt
        return hist
    out = visit(0, columns)
    visit.cache_clear()
    return out


def contrast(n, hits, people, opportunities):
    return F(hits-people, opportunities)-F(people, n-opportunities)


def record(data):
    rows, cols = margins(data)
    ever = len(rows)-rows.count(0)
    hits = sum(rows)
    n = len(rows)*len(cols)
    q = sum(score(w, "forward") for w in data)
    bytrial = []
    for j in range(len(cols)):
        prev = [w for w in data if "1" in w[:j]]
        yes = sum(w[j] == "1" for w in prev)
        bytrial.append([[yes, len(prev)], [cols[j]-yes, len(rows)-len(prev)]])
    pop = union(len(rows), cols)
    return dict(people=len(data), ever=ever, positions=cols, hits=hits,
                later=[hits-ever, q], first=[ever, n-q], bytrial=bytrial,
                contrast=str(contrast(n, hits, ever, q)),
                union_lower=str(F(sum(v for k, v in pop.items() if k <= ever), sum(pop.values()))))


@lru_cache(maxsize=256)
def cached(rows, columns, metric):
    return distribution(rows, columns, metric)


def compare(data, metric):
    rows, cols = margins(data)
    score_now = sum(score(w, metric) for w in data)
    hist = cached(rows, cols, metric)
    ways = sum(hist.values())
    if not hist[score_now]:
        raise ArithmeticError("observed table missing")
    upper = metric == "adjacent"
    extreme = sum(v for s, v in hist.items() if (s >= score_now if upper else s <= score_now))
    out = dict(observed=score_now, ways=ways, extreme=extreme, tail=extreme/ways,
               mean=sum(s*v for s, v in hist.items())/ways, law=dict(sorted(hist.items())))
    if metric == "forward":
        people = len(rows)-rows.count(0)
        weights = {s: contrast(len(rows)*len(cols), sum(cols), people, s) for s in hist}
        out["observed_contrast"] = float(weights[score_now])
        out["mean_contrast"] = float(sum(hist[s]*x for s, x in weights.items())/ways)
        out["range_contrast"] = [float(min(weights.values())), float(max(weights.values()))]
    return out


def probe(part):
    data = table()
    if part == "record":
        return {"actual": record(data), "reverse": record([w[::-1] for w in data])}
    if part in METRICS:
        return compare(data, part)
    j, metric = int(part[-1]), part[:-1]
    result = {}
    for w, count in PATHS.items():
        if w[j] == "1":
            continue
        variant = list(data)
        variant[variant.index(w)] = w[:j]+"1"+w[j+1:]
        d = compare(variant, metric)
        result[w] = dict(count=count, ever=record(variant)["ever"], ways=d["ways"],
                         extreme=d["extreme"], tail=d["tail"], observed=d["observed"])
    return result


if __name__ == "__main__":
    print(json.dumps({key: probe(key) for key in PARTS}, indent=2, allow_nan=False))
