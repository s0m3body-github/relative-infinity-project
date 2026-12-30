"""One person's previous answer and confidence as predictors of a later judgment."""
from collections import defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import numpy as np

FILES = {"first": ("szxmt", "cdd3e694228b540186fe0096c98d66457dc90dbf7dcb8c567d27dc52e0fd8b40"),
         "second": ("kg5z6", "454234ffd7c966511782baa5296cbf9da01c49937f9cc7ab35175d3cdc2880ee")}
SIZE = {"first": 60, "second": 110}
NAMES = tuple(SIZE)
MODES = ("audit", "main", "lag2", "weak", "strong", "screen", "limited",
         *(f"shuffle{i}" for i in range(16)))
PARTS = [s+"-"+m for s in NAMES for m in MODES]
ORDER = ("decrease", "increase")
CACHE = Path("build/agency-revision")


def source(name):
    """No personal keys or individual vectors in returned summaries."""
    n = SIZE[name]
    path = Path(__file__).parent/"input"/(name+".csv")
    if not path.exists():
        path = CACHE/(name+".csv")
    buf = path.read_bytes()
    if sha256(buf).hexdigest() != FILES[name][1]:
        raise ValueError("archive changed")
    people = defaultdict(lambda: [[], []])
    for r in csv.DictReader(buf.decode("utf-8-sig").splitlines()):
        people[r["participantID"]][ORDER.index(r["blockType"])].append((
            int(r["trialNumber"]), int(r["hasControlChange"]),
            {"q": 1, "w": 0}[r["selectedAnswer"].lower()], int(r["confidenceRating"]),
            float(r.get("difficultyLevel", 60))))
    pairs = []
    for blocks in people.values():
        for block in blocks:
            block.sort()
            if len(block) != n or [a[0] for a in block] != list(range(block[0][0], block[0][0]+n)):
                raise ValueError("incomplete or duplicated block")
            if any(a[1] not in (0, 1) or a[3] not in range(1, 5) or not np.isfinite(a[4])
                   for a in block):
                raise ValueError("unknown coding")
        if sorted(a[0][0] for a in blocks) != [7, n+13]:
            raise ValueError("practice boundary")
        pairs.append(tuple(np.asarray(x, dtype=float)[:, 1:] for x in blocks))
    return pairs


def eligible(pair):
    return (min(len(set(x[:, 2])) for x in pair) >= 2
            and max(np.mean(x[:, 0] == x[:, 1]) for x in pair) >= .5
            and min(np.min(x[:, 3]) for x in pair) > 2.5)


def audit(people):
    out = {}
    for key, group in (("all", people), ("screen", [p for p in people if eligible(p)])):
        stats = {"people": len(group)}
        for i, label in enumerate(ORDER):
            records = np.stack([p[i] for p in group])
            t, y, _, d = records.transpose(2, 0, 1)
            quartet = t[:, 10:].reshape(len(t), -1, 4) if t.shape[1] == 110 else None
            stats[label] = dict(trials=t.size, changes=int(t.sum()), accuracy=float(np.mean(y == t)),
                                hit=float(y[t == 1].mean()), false_alarm=float(y[t == 0].mean()),
                                errors_in_quartets=int((quartet.sum(2) != 2).sum()) if quartet is not None else None,
                                first_ten_changes=int(t[:, :10].sum()),
                                unbalanced=int((t.sum(1)*2 != t.shape[1]).sum()),
                                difficulty=float(d.mean()))
        out[key] = stats
    return out


def balance(seq):
    # Signed excess of changes remaining under a balanced block with known past stimuli.
    return [(i-2*sum(seq[:i]))/(len(seq)-i) for i in range(len(seq))]


def design(data, direction, mode):
    n = len(data)
    t, y, r, d = data.T
    lag = 2 if mode == "lag2" else 1
    if n == 60:
        schedule = balance(t)
    else:
        schedule = [0.]*10
        for start in range(10, n, 4):
            schedule.extend(balance(t[start:start+4]))
    rows = []
    for i in range(lag, n):
        base = [1., 1-2*direction, i/n, 2*y[i-1]-1]
        if mode != "limited":
            base.extend([2*t[i-1]-1, schedule[i]])
        if n == 110:
            base.extend([(d[i]-60)/30, float(i < 10)])
        sign = 2*t[i]-1
        z = (r[i-lag]-2.5)/1.5
        rows.append([*base, *(a*sign for a in base), z, z*sign])
    return np.array(rows), y[lag:], np.arange(lag, n) < n//2


def combine(pair, mode, person):
    data = []
    for direction, d in enumerate(pair):
        if mode.startswith("shuffle"):
            d = d.copy()
            gen = np.random.default_rng([int(mode[7:]), person, direction, 2431])
            for half in np.split(d, 2):
                for t in (0, 1):
                    for y in (0, 1):
                        ix = (half[:, 0] == t) & (half[:, 1] == y)
                        half[ix, 2] = gen.permutation(half[ix, 2])
        x, y, train = design(d, direction, mode)
        data.append((x, y, train, np.full(len(y), direction)))
    return tuple(np.concatenate(a) for a in zip(*data))


def loss(logit, y):
    return np.logaddexp(0., (1-2*y)*logit)/np.log(2.)


def fit(x, y, penalty):
    w = np.zeros(x.shape[1])
    for _ in range(60):
        p = 1/(1+np.exp(-x@w))
        hess = x.T@((p*(1-p))[:, None]*x) + penalty*np.eye(len(w))
        gradient = x.T@(p-y)+penalty*w
        if np.max(np.abs(gradient)) < 1e-8:
            return w
        update = np.linalg.solve(hess, gradient)
        w -= update
    raise ArithmeticError("fit failed to converge")


def forecast(pair, mode, person):
    x, y, train, direction = combine(pair, mode, person)
    penalty = {"weak": 1., "strong": 16.}.get(mode, 4.)
    losses = []
    for dim in (x.shape[1]-2, x.shape[1]-1, x.shape[1]):
        w = fit(x[train, :dim], y[train], penalty)
        losses.append(loss(x[~train, :dim]@w, y[~train]))
    a, b, c = losses
    contrast = b-c
    # Current true stimulus is the first column of the signed half of the design.
    active = x[~train, (x.shape[1]-2)//2] > 0
    return [a.mean(), b.mean(), c.mean(), contrast.mean(), (a-b).mean(), (a-c).mean(),
            *(contrast[direction[~train] == i].mean() for i in range(2)),
            contrast[active].mean(), contrast[~active].mean(), w[-1]]


def estimate(people, mode):
    rows = np.array([forecast(p, mode, i) for i, p in enumerate(people)
                     if mode != "screen" or eligible(p)])
    if not np.all(np.isfinite(rows)):
        raise ArithmeticError("empty stratum")
    rng = np.random.default_rng(20261230)
    indices = rng.integers(len(rows), size=(10000, len(rows)))
    lows, highs = np.quantile(rows[indices].mean(axis=1), [.025, .975], axis=0)
    names = ("baseline", "common", "interaction", "gain", "common_gain", "both_gain",
             "decrease", "increase", "changed", "unchanged", "coefficient")
    return dict(n=len(rows), positive=int((rows[:, 3] > 0).sum()),
                **{k: [float(m), float(l), float(h)]
                   for k, m, l, h in zip(names, rows.mean(axis=0), lows, highs)})


def trial(part):
    s, mode = part.split("-")
    people = source(s)
    return audit(people) if mode == "audit" else estimate(people, mode)


def review(rows):
    flags, out = [], {}
    for s, n in zip(NAMES, (99, 83)):
        archive = rows[s+"-audit"]
        if archive["screen"]["people"] != n:
            flags.append(s+" screen mismatch")
        if s == "second" and any(archive["all"][k]["errors_in_quartets"] for k in ORDER):
            flags.append("quartet balance")
        if s == "first" and any(archive["all"][k]["unbalanced"] for k in ORDER):
            flags.append("first block balance")
        main = rows[s+"-main"]["gain"]
        if s == "first" and main[1] <= 0:
            flags.append("primary confidence gain unsupported")
        controls = [rows[f"{s}-shuffle{i}"]["gain"][0] for i in range(16)]
        out[s] = dict(primary=main, shuffled_range=[min(controls), max(controls)],
                      shuffles_at_least_as_high=sum(z >= main[0] for z in controls))
    return dict(flags=flags, summary=out)
