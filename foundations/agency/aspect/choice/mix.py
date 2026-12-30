"""Paired sensitivity to a continuum of calibrated losses of display precision."""
from collections import defaultdict
from functools import lru_cache
import json
import numpy as np
from . import gain as g
from . import study as s

SCALE = 100000
PARTS = [f"{t}-{m}-{seed}" for t in s.DELAYS for m in ("fixed", "side", "middle")
         for seed in (17231, 27077)]


def depth(model, shown, left):
    return {"mark": shown, "fixed": 25, "side": 21 if left else 19, "middle": 20}[model]


def level(people, time, model):
    effects, exposures = [], []
    for p in people:
        effect = s.profile(p, time, complete=True)[0]
        if effect is None:
            continue
        shifts = []
        for m, a, x, d, y, _ in s.items(p, time):
            if m and None not in (a, x, d, y):
                synthetic = 50+(-1 if d < 50 else 1)*depth(model, abs(d-50), d < 50)
                shifts.append(a*s.change(x, synthetic))
        if not shifts:
            raise ValueError("unscorable display")
        effects.append(effect)
        exposures.append(s.mean(shifts))
    return s.mean(effects), s.mean(exposures)


@lru_cache(maxsize=12)
def calibrate(t, model):
    out = []
    for arm in (0, 1):
        (target, amount), (y, z) = [level([p for p in s.load(k) if p["arm"] == arm], t, model)
                                    for k in s.NAMES]
        gain = round(s.gain(target, amount)*SCALE)
        prediction = z*gain/SCALE
        out.append(dict(training=target, input=amount, fitted=gain, predicted=prediction,
                        observed=y, distance=z, error=prediction-y))
    return out


def encoded(data, t, model, bits, seed, reps):
    # Compute three columns of integer randomization gaps before scaling by fitted gains.
    # Within each arm the first column holds the entire background to keep the permutation order.
    marks = [r["fitted"] for r in calibrate(t, "mark")]
    centers = [r["fitted"] for r in calibrate(t, model)]
    rows = g.coefficients(g.build(data, "mark", bits), seed, reps)
    stream = iter(bits)
    controls = defaultdict(list)
    for k, entries in data:
        terms = []
        for _, left, z, start, accept, shift in entries:
            a = next(stream) if accept is None else accept
            cap = (start+depth(model, z, left))*a
            terms.append(np.array([z, shift, -cap*(k[0] == 0), -cap*(k[0] == 1)]))
        controls[k].append(terms[0]-terms[1])
    other = g.coefficients(controls, seed, reps)
    if not np.array_equal(rows[:, 0], other[:, 0]):
        raise ArithmeticError("different permutations")
    delta = rows[:, 1:]*np.array(marks)-other[:, 1:]*np.array(centers)
    return np.column_stack((other @ [SCALE, *centers], delta))


def probe(part):
    t, model, seed = part.split("-")
    data = list(g.records(t))
    if sum(v[4] is None for _, pair in data for v in pair) != 1:
        raise ValueError("wrong number of missing corrections")
    runs = []
    for value in (0, 1):
        rows = encoded(data, t, model, (value,), int(seed), g.REPS)
        row = g.cover(rows, 7)
        row["p_center"], row["p_mark"] = row.pop("p_zero"), row.pop("p_unit")
        runs.append(dict(accept=value, **row))
    fits = {}
    for key in ("mark", model):
        arms = calibrate(t, key)
        fits[key] = dict(arms=arms, mae=s.mean([abs(v["error"]) for v in arms]),
                         unit_mae=s.mean([abs(v["distance"]-v["observed"]) for v in arms]))
    return dict(models=fits, runs=runs, upper=max(v["p_bound"] for v in runs))


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2, allow_nan=False))
