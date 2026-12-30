"""One target correction per person, exact conditional permutations of tied labels."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb
import json
from . import study as s

TASKS = ("low", "high", "ownlow", "ownhigh", "total")
PARTS = [f"{k}-{task}-{b}" for k in (*s.NAMES, "both") for task in TASKS
         for b in ("full", "omit_item")]


def distribution(x, y):
    """Count distinct allocations of fixed zero/one/two labels to ordered depths."""
    return counts(tuple(sorted(x)), y.count(1), y.count(2))


@lru_cache(maxsize=256)
def counts(x, ones, twos):
    n = len(x)
    zeros = n-ones-twos
    paths = Counter({(0, 0, 0): 1})
    for j, depth in enumerate(x):
        nxt = Counter()
        for (one, two, score), number in paths.items():
            if j-one-two < zeros:
                nxt[one, two, score] += number
            if one < ones:
                nxt[one+1, two, score+depth] += number
            if two < twos:
                nxt[one, two+1, score+2*depth] += number
        paths = nxt
    ans = Counter({k: num for (_, _, k), num in paths.items()})
    if sum(ans.values()) != comb(n, ones)*comb(n-ones, twos):
        raise ArithmeticError("lost assignments")
    return ans


def exact(rows):
    groups = defaultdict(list)
    for k, z, y, x in rows:
        groups[k].append((z, y, x))
    distribution_all = Counter({0: 1})
    den = cross = initial = 0.
    obs = informative = used = active = 0
    for block in groups.values():
        z, y, x = zip(*block)
        if len(set(z)) == 1:
            continue
        active += 1
        used += len(z)
        informative += len(z) if len(set(y)) > 1 else 0
        den += sum(j*j for j in z)-sum(z)**2/len(z)
        stat = sum(i*j for i, j in zip(z, y))
        cross += stat-sum(z)*sum(y)/len(z)
        initial += sum(i*j for i, j in zip(z, x))-sum(z)*sum(x)/len(z)
        obs += stat
        local = distribution(z, y)
        nxt = Counter()
        for a, b in distribution_all.items():
            for value, n in local.items():
                nxt[a+value] += b*n
        distribution_all = nxt
    ways = sum(distribution_all.values())
    if not distribution_all[obs]:
        raise ArithmeticError("observed allocation absent")
    up = sum(n for k, n in distribution_all.items() if k >= obs)
    down = sum(n for k, n in distribution_all.items() if k <= obs)
    return dict(n=len(rows), varied=used, informative=informative, blocks=active,
                slope8=8*cross/den if den else None, initial8=8*initial/den if den else None,
                ways=str(ways), above=str(up), below=str(down), up=up/ways, down=down/ways)


def sample(group, task, mode, keep_missing):
    rows = []
    for key in s.NAMES if group == "both" else (group,):
        for person in s.load(key):
            entries = []
            for item, (m, a, x, d, _, _) in zip(person["items"], s.items(person, "T1")):
                if not m or None in (x, d) or (x-50)*(d-50) >= 0:
                    continue
                entries.append((int(item), x > 50, int(abs(d-50)),
                                None if a is None else int(not a), abs(x-50)))
            if len(entries) != 2:
                continue
            entries.sort()
            ids = tuple(e[0] for e in entries) if mode == "full" else None
            block = (key, person["arm"], ids, tuple(e[1] for e in entries))
            if task == "total":
                z = sum(e[2] for e in entries)
                flags = [e[3] for e in entries]
                x = sum(e[4] for e in entries)
            else:
                index = int(task.endswith("high"))
                flags, x = [entries[index][3]], entries[index][4]
                varying = index if task.startswith("own") else 1-index
                z = entries[varying][2]
                block += (entries[1-varying][2],)
            if None not in flags or keep_missing:
                rows.append((block, z, flags, x))
    return rows


def complete(data, replacements):
    stream = iter(replacements)
    return [(g, z, sum(next(stream) if v is None else v for v in labels), x)
            for g, z, labels, x in data]


def probe(part):
    group, task, mode = part.split("-")
    data = sample(group, task, mode, True)
    observed = exact(complete(sample(group, task, mode, False), ()))
    missing = sum(flags.count(None) for _, _, flags, _ in data)
    cases = [exact(complete(data, bits)) for bits in product((0, 1), repeat=missing)]
    span = {k: [min(c[k] for c in cases), max(c[k] for c in cases)]
            for k in ("slope8", "up", "down", "informative")}
    return dict(observed=observed, assignments=len(cases), span=span)


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2, allow_nan=False))
