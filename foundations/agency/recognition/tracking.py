"""Private probes controlled by the local evidence of a single discrepancy."""
from collections import Counter
from fractions import Fraction as F
import numpy as np
from ..regulation import choice

CHANNELS = ("blind", "whole", "bits", "copy", "zero", "lag")
REGIMES = tuple((b, s) for b in choice.BLOCKS for s in (0, 1))


def check_source():
    h = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
    plus = h[:, 0]
    both = np.kron(plus, plus)
    same = np.array([1., 0., 0., 1.])/np.sqrt(2)
    return bool(np.allclose(plus**2, [.5, .5]) and np.allclose(both**2, [.25]*4)
                and np.allclose(same**2, [.5, 0, 0, .5]))


def observe(last, left, right, expected, enabled):
    # The comparator's only evidence is the return pair and the stored bit.
    found = enabled & (left != right)
    return np.where(found, expected == right, last), found


def run(x, y, imitation, b, side, prior, stop):
    """Each step allows a measurement, parity message, return and stop message."""
    live = np.ones_like(x, dtype=bool)
    used = np.zeros_like(x)
    prior = np.full_like(x, prior)
    for i in range(b):
        # Preallocated alternatives are invisible behind a closed gate.
        z = np.where(live, ((x >> i) & 1) ^ ((y >> i) & 1), 0)
        used += live
        other = np.where(live, (imitation >> i) & 1, 0)
        pair = (other, z) if side else (z, other)
        prior, found = observe(prior, *pair, z, live)
        if stop:
            live = live & ~found
    return prior, used


def weights(q, w, b, kind):
    k = 1 << b
    if kind == "blind":
        return np.ones_like(q)
    if kind == "whole":
        return 1+k*(q == w)
    if kind == "bits":
        table = np.array([3**(b-t.bit_count()) for t in range(k)])
        return table[q ^ w]
    alternative = {"copy": q, "zero": 0, "lag": (q << 1) % k}[kind]
    return (w == alternative).astype(np.int64)


def follow(collisions, block, start, reset=False):
    """Propagate the physical one-bit memory for each of two complementary worlds."""
    failures = [F(0)]*12
    truth = choice.target(block, start)
    for mirror in (0, 1):
        one = F(0)
        for t, c in enumerate(collisions):
            side = ((truth >> t) & 1) ^ mirror
            if reset:
                one = F(0)
            one = c*one+(1-c)*side
            failures[t] += (1-one if side else one)/2
    return dict(error=[str(z) for z in failures], score=str(1-sum(failures)/12))


def seeds(b):
    # The same small register runs continuously, with no reset between words.
    words = []
    for x in range(16):
        history = []
        for _ in range(12):
            q = 0
            for i in range(b):
                q |= (x >> 3) << i
                x = (5*x+1) % 16
            history.append(q)
        words.append(history)
    return words


def guessing(words):
    # Only the complete words seen in earlier epochs are available.
    predicted = []
    for w in words:
        row = []
        for t in range(12):
            candidates = Counter(v[t] for v in words if v[:t] == w[:t])
            guess = min(candidates, key=lambda a: (-candidates[a], a))
            row.append(F(int(guess == w[t])))
        predicted.append(row)
    return predicted


def scores(sources):
    rows = {}
    for key, histories in sources.items():
        rows[key] = {}
        for period, start in REGIMES:
            records = [follow(c, period, start, key == "reset") for c in histories]
            avg = lambda values: str(sum(map(F, values))/len(records))
            rows[key][f"{period}-{start}"] = dict(
                score=avg(z["score"] for z in records),
                error=[avg(z["error"][i] for z in records) for i in range(12)])
    return rows


def experiment(b, kind):
    k, flags = 1 << b, []
    q, w = np.divmod(np.arange(k*k), k)
    mass = weights(q, w, b, kind)
    total = int(mass.sum())
    counts = mass.reshape(k, k)
    if not np.all(counts.sum(axis=1) == total//k):
        flags.append("prior")
    conditional = [F(int(row[i]), int(row.sum())) for i, row in enumerate(counts)]
    c = F(int(mass[q == w].sum()), total)
    half = F(1, k)
    expected = dict(blind=half, zero=half, whole=(1+half)/2, bits=F(3, 4)**b, copy=F(1), lag=half)
    costs = dict(blind=2*(1-half), zero=2*(1-half), whole=F(b, 2)+1-half,
                 bits=4*(1-F(3, 4)**b), copy=F(b), lag=2*(1-half))
    split = q >> 1
    for side in (0, 1):
        for prior in (0, 1):
            single, uncut = run(q, 0, w, b, side, prior, False)
            both, _ = run(split, split ^ q, w, b, side, prior, False)
            gated, used = run(split, split ^ q, w, b, side, prior, True)
            # Replay raw alternatives, with an independent decomposition.
            raw, use = run(q ^ (k-1), k-1, w, b, side, prior, True)
            swapped, _ = run(q, 0, w, b, 1-side, prior, True)
            if (not np.all(single == np.where(q == w, prior, side)) or np.any(uncut != b)
                    or np.any(both != single) or np.any(gated != raw) or np.any(gated != single)
                    or np.any(use != used) or np.any((swapped != gated) != (q != w))):
                flags.append("history")
    cost = F(int(mass@used), total)
    if cost != costs[kind] or c != expected[kind] or not check_source():
        flags.append("formula")
    words = seeds(b)
    rows = scores({"A": [[conditional[0]]*12],
                   "B": [[conditional[u] for u in w] for w in words],
                   "CDE": [[c]*12], "reset": [[c]*12], "locked": [[conditional[0]]*12]})
    extra = {}
    if kind == "zero":
        # Separate control, a predictive imitation that replaces the fixed zero.
        guess = guessing(words)
        extra = dict(matches=[str(sum(u[t] for u in guess)/16) for t in range(12)])
        rows.update(scores({"B-predicted": guess}))
    means = {name: str(sum(F(row["score"]) for row in items.values())/len(items))
             for name, items in rows.items()}
    if means["reset"] != str(1-c/2):
        flags.append("reset")
    return dict(bits=b, channel=kind, collision=str(c), cost=str(cost), flags=flags,
                swapped=str(1-c), scores=means, trials=rows, predictor=extra)
