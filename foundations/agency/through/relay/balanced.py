"""After seeing both directions, challenge count and normalization artifacts."""
from bisect import bisect_right
from fractions import Fraction
import json
from pathlib import Path
from statistics import mean

from rip_queue.science import dataset
from .opto import PANEL, commands, read_session, region

SUBSETS = ("all", "first", "last", "even", "odd")


def distribution(arm, units, start):
    """Count spikes into left-closed bins in a separate scalar pass."""
    ids = set().union(*(arm[u][3] for u in units))
    if ids != set(range(len(ids))) or len(ids) not in (120, 240):
        raise ValueError("unexpected trial coverage")
    edges = [i/1000 for i in range(start, start+161, 10)]
    counts = [[0]*16 for _ in ids]
    for unit in sorted(units):
        t, trial = arm[unit][:2]
        for x, j in zip(t.tolist(), trial.tolist()):
            if edges[0] <= x < edges[-1]:
                counts[j][bisect_right(edges, x)-1] += 1
    out = {}
    for key in SUBSETS:
        keep = counts
        if len(ids) == 240 and key != "all":
            keep = {"first": counts[:120], "last": counts[-120:],
                    "even": counts[::2], "odd": counts[1::2]}[key]
        tab = list(map(sum, zip(*keep)))
        if not sum(tab):
            raise ValueError("no events for a balanced shape")
        out[key] = [Fraction(n, sum(tab)) for n in tab]
    return out


def overlap(c, x):
    return sum(map(min, c, x))


def check(index):
    record = PANEL[index]
    ref = json.loads(Path(__file__).with_name("relayopto.json").read_text())["results"][str(index)]
    source = read_session(dataset("agency-rebound"), record)
    diff = 0.
    scores = {}
    totals = 0
    for (probe, sweep), by_name in source.items():
        name = probe+"/"+sweep
        target = ref["probes"][name]["scores"]
        names, _ = commands(list(by_name))
        arms = [by_name[k] for k in names]
        common = set.intersection(*(set(arm) for arm in arms))
        for label in ("primary", "TH", "MO"):
            units = common if label == "primary" else {
                u for u in common if region({a[u][2] for a in arms}) == label}
            if not units:
                if label in target:
                    raise ValueError("lost matched subset")
                continue
            o = distribution(arms[1], units, 50)
            for i, d in enumerate((75, 125)):
                c = distribution(arms[i+2], units, 50+d)
                e = distribution(arms[0], units, 50+d)
                for k in SUBSETS:
                    delta = overlap(c[k], o[k])-overlap(c[k], e[k])
                    slots = scores.setdefault(label, {}).setdefault(k, [[], []])
                    slots[i].append(delta)
                    if k == "all":
                        totals += 1
                        diff = max(diff, abs(float(delta)-target[label][i]))
    return dict(flags=["shape"] if diff > 1e-14 else [], maximum_gap=diff, cells=totals,
                animal=record["animal"], group=ref["group"],
                scores={label: {k: list(map(float, map(mean, series))) for k, series in group.items()}
                        for label, group in scores.items()})


def audit(panel):
    means = {}
    for group in ("TH", "CT"):
        for label in ("primary", "TH", "MO"):
            subset = [r for r in panel if r["group"] == group and label in r["scores"]]
            animals = sorted({r["animal"] for r in subset})
            scores = {}
            for k in SUBSETS:
                per_animal = [list(map(mean, zip(*(r["scores"][label][k] for r in subset
                                                  if r["animal"] == a)))) for a in animals]
                result = list(map(mean, zip(*per_animal)))
                scores[k] = [*result, result[1]-result[0]]
            means[group+"_"+label] = scores
    return dict(groups=means, maximum_gap=max(r["maximum_gap"] for r in panel),
                cells=sum(r["cells"] for r in panel))
