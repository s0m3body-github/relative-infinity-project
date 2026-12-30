"""Human report comparison. Only the aggregate results leave the analysis."""
from collections import Counter, defaultdict
import csv
import json
from itertools import product
import numpy as np
from .sources import FILES, source

NAMES = tuple(FILES)
LABELS = ("acknowledge", "explain")
DELAYS = ("T2", "T3")
DRAWS = 20_000
PARTS = [f"{s}-{t}" for s, t in product(NAMES, ("audit", "T2", "T3", "trim"))]+["transfer"]


def change(x, y):
    """Positive for movement toward or past the midpoint from the original side."""
    return x-y if x >= 50 else y-x


def read(x, display, accepted, g, mode, cut=False):
    """The register sees the initial mark, the displayed mark and its own correction."""
    if mode not in ("write", "read") or not 0 <= g <= 1:
        raise ValueError("unrecognized update")
    alpha = g if accepted else 0
    retained = x+alpha*(display-x) if mode == "write" else x
    copy = None if cut else display
    if mode == "read" and copy is not None:
        return retained+alpha*(copy-retained)
    return retained


def load(key):
    people = defaultdict(dict)
    for row in csv.DictReader(source(key).splitlines(), delimiter="\t"):
        person = people[row["subject"]]
        arm = ("No talk", "Talk").index(row["cond"])
        if person.setdefault("arm", arm) != arm:
            raise ValueError("assignment changed")
        trials = person.setdefault("items", {})
        item = trials.setdefault(row["q_id"], {})
        if row["time"] in item:
            raise ValueError("duplicate response")
        item[row["time"]] = row
    return list(people.values())


def number(x):
    return None if x == "NA" else float(x)


def items(person, time):
    for item in person["items"].values():
        if "T1" not in item:
            raise ValueError("missing first record")
        start = item["T1"]
        x = number(start["rating"])
        y = number(item[time]["rating"]) if time in item else None
        shown = number(start["rating_1_manip"])
        flag = ("No manip", "Manip").index(start["manip"])
        accept = {"NA": None, "No detect": True, "Detect": False}[start["detect"]]
        diff = number(item[time]["rating_diff_new"]) if time in item else None
        yield flag, accept, x, shown, y, diff


def audit(people):
    out = {}
    for arm, label in enumerate(LABELS):
        group = [p for p in people if p["arm"] == arm]
        rows = [r for p in group for r in items(p, "T1")]
        count = Counter()
        for flag, accepted, x, shown, _, _ in rows:
            if flag:
                count[{None: "unknown", True: "accepted", False: "corrected"}[accepted]] += 1
                count["missing_display"] += int(shown is None)
                count["absent_baseline"] += int(x is None)
            else:
                count["unchanged"] += 1
        check = {}
        for time in DELAYS:
            pairs = [r for p in group for r in items(p, time)]
            valid = [r for r in pairs if r[2] is not None and r[4] is not None]
            errors = [abs(change(x, y)+ref) for _, _, x, _, y, ref in valid if ref is not None]
            check[time] = dict(rows=len(pairs), usable=len(valid), matched=len(errors),
                               disagreements=sum(d > 1e-8 for d in errors),
                               largest=max(errors, default=None), ties=sum(r[2] == 50 for r in valid))
        out[label] = dict(n=len(group), counts=dict(count), response=check)
    return out


def mean(xs):
    return float(np.mean(xs)) if len(xs) else None


def profile(person, time, omit_ties=False, complete=False):
    data = [z for z in items(person, time) if z[2] is not None and z[4] is not None
            and not (omit_ties and z[2] == 50)]
    if complete:
        data = [z for z in data if not z[0] or (z[3] is not None and z[1] is not None)]
    ordinary = [change(x, y) for m, _, x, _, y, _ in data if not m]
    false = [change(x, y) for m, _, x, _, y, _ in data if m]
    exposure = [change(x, read(x, shown, a, 1, "write"))
                for m, a, x, shown, _, _ in data if m and shown is not None and a is not None]
    correction = [int(not a) for m, a, *_ in items(person, "T1") if m and a is not None]
    return (mean(false)-mean(ordinary) if false and ordinary else None,
            mean(false), mean(ordinary), mean(correction), mean(exposure))


def summarize(groups, seed):
    rng = np.random.default_rng(seed)
    a, b = [np.array([x for x in group if x is not None]) for group in groups]
    obs = b.mean()-a.mean()
    combined = np.r_[a, b]
    boot, exceed = [], 0
    for _ in range(DRAWS//500):
        draws = [rng.choice(v, size=(500, len(v))).mean(axis=1) for v in (a, b)]
        boot.extend(draws[1]-draws[0])
        shuffled = rng.permuted(np.broadcast_to(combined, (500, len(combined))), axis=1)
        delta = shuffled[:, len(a):].mean(axis=1)-shuffled[:, :len(a)].mean(axis=1)
        exceed += int((abs(delta) >= abs(obs)-1e-10).sum())
    return dict(n=[len(a), len(b)], means=[float(a.mean()), float(b.mean())],
                contrast=float(obs), interval=np.quantile(boot, [.025, .975]).tolist(),
                shuffle=(1+exceed)/(1+DRAWS))


def estimate(people, time, seed):
    slots = ["difference", "altered", "unchanged", "corrected", "drop_midpoint"]
    profiles = [profile(p, time)[:4]+(profile(p, time, True)[0],) for p in people]
    result = {}
    for j, slot in enumerate(slots):
        groups = [[x[j] for p, x in zip(people, profiles) if p["arm"] == i] for i in range(2)]
        result[slot] = summarize(groups, seed+j)
    return result


def tails(vals, fraction):
    """Lower and upper possible means retaining a fraction, splitting the boundary atom."""
    v = np.sort(vals)
    mass = fraction*len(v)
    if not 0 < mass <= len(v)+1e-9:
        raise ValueError("empty or oversized stratum")
    weights = np.clip(mass-np.arange(len(v)), 0, 1)/mass
    return [float(weights@side) for side in (v, v[::-1])]


def bounds(people, time):
    # Item-weighted, conditional on observed manipulation, acceptance status and both ratings.
    groups = [[(a, change(x, y)) for p in people if p["arm"] == arm
               for m, a, x, _, y, _ in items(p, time)
               if m and a is not None and x is not None and y is not None] for arm in (0, 1)]
    yes = [[v for a, v in g if a] for g in groups]
    q0, q1 = [len(v)/len(g) for v, g in zip(yes, groups)]
    out = {}
    for label, eps in (("monotone", 0), ("exceptions", .05)):
        common = max(0, q1-eps, q0+q1-1)
        if not 0 < common <= min(q0, q1):
            out[label] = None
            continue
        lo0, hi0 = tails(yes[0], common/q0)
        lo1, hi1 = tails(yes[1], common/q1)
        out[label] = dict(min_common=common, span=[lo1-hi0, hi1-lo0])
    return dict(n=list(map(len, groups)), accepted=list(map(len, yes)), rate=[q0, q1],
                observed=[mean(v) for v in yes], gap=mean(yes[1])-mean(yes[0]), bounds=out)


def gain(delta, amount):
    return min(1., max(0., delta/amount))


def transfer():
    report = {}
    for time in DELAYS:
        stats = []
        for key in NAMES:
            for arm in range(2):
                pool = [profile(p, time, complete=True) for p in load(key) if p["arm"] == arm]
                group = [z for z in pool if z[0] is not None and z[4] is not None]
                stats.append(dict(n=len(group), effect=mean([v[0] for v in group]),
                                  distance=mean([v[4] for v in group])))
        own = [gain(row["effect"], row["distance"]) for row in stats[:2]]
        common = gain(sum(r["effect"] for r in stats[:2]), sum(r["distance"] for r in stats[:2]))
        models = {}
        for law, values in (("unchanged", [0, 0]), ("copy", [1, 1]),
                            ("shared", [common]*2), ("separate", own)):
            predicted = [g*r["distance"] for g, r in zip(values, stats[2:])]
            errors = [pred-r["effect"] for pred, r in zip(predicted, stats[2:])]
            models[law] = dict(gain=values, predicted=predicted, residual=errors, mae=mean(np.abs(errors)))
        report[time] = dict(training=stats[:2], transfer=stats[2:], models=models)
    return report


def probe(part):
    if part == "transfer":
        return transfer()
    name, task = part.split("-")
    people = load(name)
    if task == "audit":
        return audit(people)
    if task == "trim":
        return {t: bounds(people, t) for t in DELAYS}
    return estimate(people, task, 30701+100*NAMES.index(name)+10*DELAYS.index(task))


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2, allow_nan=False))
