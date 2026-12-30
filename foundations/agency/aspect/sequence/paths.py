"""Exact opportunity counts by removing the last column of a binary panel."""
from collections import Counter, defaultdict
from functools import lru_cache
import csv
import json
from math import comb

from . import order
from .sources import ROOT, SOURCES

CUES = ("screen", "room")
PANELS = ("figure", *SOURCES, "colour-wide", "faces-wide", "screen-pooled", "room-pooled",
          "colour-third", "colour-wide-third")
PARTS = [s+d for s in PANELS for d in ("", "-back")]


def count(rows, columns):
    n = len(rows)

    @lru_cache(None)
    def visit(h):
        j = len(h)-1
        if not j:
            return Counter({0: 1})
        # h[k] people need k hits in the j columns left. All needing j must hit.
        x = [0]*j+[h[j]]
        out = Counter()

        def assign(k, left, ways):
            if k == 0:
                if left == 0:
                    g = tuple(h[i]-x[i]+x[i+1] for i in range(j))
                    added = n-g[0]
                    for s, w in visit(g).items():
                        out[s+added] += ways*w
                return
            for take in range(max(0, left-sum(h[1:k])), min(left, h[k])+1):
                x[k] = take
                assign(k-1, left-take, ways*comb(h[k], take))

        assign(j-1, columns[j-1]-h[j], 1)
        return out

    ans = visit(tuple(rows.count(k) for k in range(len(columns)+1)))
    visit.cache_clear()
    return ans


def check(panel):
    r, c = order.margins(panel)
    T = len(c)
    m = sum(k > 0 for k in r)
    cap, seen = [], []
    for j in range(1, T):
        forced = sum(max(0, k-(T-j)-1) for k in r)
        cap.append(min(m, sum(c[:j])-forced))
        seen.append(sum("1" in w[:j] for w in panel))
    cross = sum(w[:i].count("1") for w in panel for i in range(T) if w[i] == "1")
    fixed = sum(comb(k, 2) for k in r)
    if cross != fixed or any(x > y for x, y in zip(seen, cap)):
        raise ArithmeticError("margin identity")
    return dict(after=sum(seen), cap=cap, seen=seen, cross=cross, fixed_cross=fixed, columns=c)


def convolve(laws):
    out = Counter({0: 1})
    for law in laws:
        a = Counter()
        for x, u in law.items():
            for y, v in out.items():
                a[x+y] += u*v
        out = a
    return out


def read(name, root):
    key = name.split("-")[0]
    if key == "figure":
        return {"all": order.table()}, {}
    cue = key in CUES
    schedule = (7, 10, 14) if cue else tuple(range(1, 9))
    records = defaultdict(dict)
    controls = Counter()
    groups = {}
    with (root/(key+".csv")).open(encoding="utf-8-sig", newline="") as stream:
        for rec in csv.DictReader(stream):
            if cue:
                i, j, group = rec["suj"], int(rec["trial"]), rec["group"]
                bit = int(rec["resp"] == "prefiero_la_otra")
                if key == "room":
                    if int(rec["crit"]) != int(j in schedule):
                        raise ValueError("critical trial")
                    controls["coding_difference"] += bit != int(rec["detect"])
                    bit = int(rec["detect"])
                if j not in schedule:
                    controls["other_reports"] += bit
                    controls["other_trials"] += 1
            else:
                i, j, group = rec["id"], int(rec["order"]), "all"
                raw = int(rec["detection_raw"])
                if raw not in (0, 1, 2, 3):
                    raise ValueError("report class")
                controls["possible"] += raw == 2
                controls["unclassified"] += raw == 3
                bit = int(raw == 1 or ("-wide" in name and raw == 2) or ("-third" in name and raw == 3))
            if i in groups and group != groups[i]:
                raise ValueError("group changed")
            groups[i] = group
            if j in records[i] or bit not in (0, 1):
                raise ValueError("non-unique or non-binary data")
            records[i][j] = str(bit)
    by_group = defaultdict(list)
    for i, bits in records.items():
        if set(bits) != set(range(1, 16 if cue else 9)):
            raise ValueError("incomplete trial order")
        group = "all" if name.endswith("-pooled") else groups[i]
        by_group[group].append("".join(bits[j] for j in schedule))
    return by_group, dict(controls)


def summary(law, obs, cells, hits, ever):
    n = sum(law.values())
    if not law[obs]:
        raise ArithmeticError("missing observed panel")
    delta = {x: order.contrast(cells, hits, ever, x) for x in law}
    more = sum(k for x, k in law.items() if x <= obs)
    less = sum(k for x, k in law.items() if x >= obs)
    return dict(ways=str(n), after=obs, earlier=[ever, cells-obs], later=[hits-ever, obs],
                contrast=float(delta[obs]), expected=float(sum(k*delta[x] for x, k in law.items())/n),
                upper=more/n, lower=less/n, numerator=str(more), opposite=str(less))


def run(name, root=ROOT):
    groups, controls = read(name.removesuffix("-back"), root)
    blocks, laws, panel = {}, [], []
    for group, rows in groups.items():
        if name.endswith("-back"):
            rows = [w[::-1] for w in rows]
        panel.extend(rows)
        blocks[group] = dict(n=len(rows), **check(rows))
        laws.append(count(*order.margins(rows)))
    law = convolve(laws)
    r, c = order.margins(panel)
    obs = sum(d["after"] for d in blocks.values())
    result = summary(law, obs, len(r)*len(c), sum(c), len(r)-r.count(0))
    return dict(**result, n=len(r), hits=sum(r), blocks=blocks, controls=controls,
                law={str(x): str(law[x]) for x in sorted(law)})


def combine(entries):
    law = convolve([Counter({int(x): int(y) for x, y in e["law"].items()}) for e in entries])
    earlier, later = [list(map(sum, zip(*(e[key] for e in entries)))) for key in ("earlier", "later")]
    return summary(law, later[1], earlier[1]+later[1], earlier[0]+later[0], earlier[0])


def audit(rows):
    flags = []
    for name in PANELS:
        if rows[name]["ways"] != rows[name+"-back"]["ways"]:
            flags.append(name+" direction")
    if rows["figure"]["law"] != {str(x): str(y) for x, y in order.probe("forward")["law"].items()}:
        flags.append("original figure distribution")
    expected = {"screen": 77, "room": 41, "colour": 41, "faces": 23}
    for key, n in expected.items():
        if rows[key]["n"] != n:
            flags.append(key+" count")
    for key, k in (("colour", 185), ("faces", 110)):
        if rows[key]["hits"] != k:
            flags.append(key+" publication")
    return dict(flags=flags, transfer=combine([rows[k] for k in SOURCES]),
                reverse=combine([rows[k+"-back"] for k in SOURCES]),
                wide=combine([rows[k] for k in (*CUES, "colour-wide", "faces-wide")]),
                third=combine([rows[k] for k in (*CUES, "colour-third", "faces")]),
                both=combine([rows[k] for k in (*CUES, "colour-wide-third", "faces-wide")]))


if __name__ == "__main__":
    results = {name: run(name) for name in PARTS}
    print(json.dumps(dict(results=results, audit=audit(results)), indent=2))
