"""Adversarial replacements and prediction of the schedule alone."""

from itertools import product
import json
from math import fsum, isclose, prod
from pathlib import Path
import sys

from . import prefix, witness

PARTS = [
    n + "-" + m
    for n in prefix.SIZES
    for m in ("ordinary", "timing", "both", "schedule")
]
CAPS = (0, 1, 2, 4, 8, 16)


def replace(factors):
    """Minimum product for each cap, allowing each position its floor value."""
    result = [prod(f for f, z in factors)]
    for ratio in sorted(z / f for f, z in factors):
        result.append(result[-1] * ratio)
    return result


def curve(person, x, mode, bonus):
    mean = fsum(v for profile in x.values() for v in profile) / 54
    products = [[] for _ in range(27)]
    for block in person:
        for r, d, weights, optional in witness.observations(block, x, mode, mean):
            if optional or r <= 2:
                continue
            for entries, (q, b) in zip(
                products, product(weights, witness.STAKES), strict=True
            ):
                entries.append(
                    (
                        witness.factor(q, r, d, 2, b, bonus),
                        witness.factor(0, r, d, 2, b, bonus),
                    )
                )
    table = [replace(p) for p in products]
    lower = [fsum(v) / 27 for v in zip(*table, strict=True)]
    return lower + [lower[-1]] * (18 * len(person) + 1 - len(lower))


def cap_results(people, x, mode, bonus, n):
    curves = [curve(p, x, mode, bonus) for p in people]
    curves.extend([[0.0] * len(curves[0])] * (n - len(curves)))
    by_cap = [witness.summary(v) for v in zip(*curves, strict=True)]
    stop = next(j for j, v in enumerate(by_cap) if v["mean"] < 60)
    if any(v["mean"] >= 60 for v in by_cap[stop:]):
        raise ArithmeticError("nonmonotone challenge")
    return dict(
        first_surviving_cap=stop,
        mean_at=by_cap[stop]["mean"],
        mean_before=by_cap[stop - 1]["mean"] if stop else None,
        thresholds={str(k): by_cap[k]["exceptions"] for k in CAPS},
        base=by_cap[0],
    )


def features(key):
    i, p = key
    return (i, p, p[0], p[1], p[2], p[0] < p[1])


def history(presented, keys, status):
    """Predictor likelihood ratios for 6 features and 4 tilts."""
    if status == "lost":
        return [0] * 24
    left = list(keys)
    evidence = [1.0] * 24
    past = None
    for new in list(presented) + (
        [None] if status == "gap" and len(left) > len(presented) else []
    ):
        if past is not None:
            now = features(new) if new is not None else None
            for h, col in enumerate(zip(*(features(k) for k in left))):
                hits = col.count(past[h])
                for i, tilt in enumerate((0.25, 0.5, 2.0, 4.0)):
                    if hits in (0, len(left)):
                        continue
                    weight = (
                        (tilt if now[h] == past[h] else 1.0) if now else min(1.0, tilt)
                    )
                    evidence[4 * h + i] *= (
                        weight * len(left) / (hits * tilt + len(left) - hits)
                    )
        if new is not None:
            left.remove(new)
            past = features(new)
    return evidence


def cycle():
    keys = sorted(prefix.nominal())
    # Eight repetitions with all six orders of each total together.
    return fsum(v**8 for v in history(keys, keys, "full")) / 24


def predict(blocks, x):
    series = [history([r.key for r in b.rows], sorted(x), b.status) for b in blocks]
    return fsum(prod(v) for v in zip(*series, strict=True)) / 24


def evaluate(part, rda, logs):
    name, what = part.split("-")
    people, x = prefix.cohort(name, rda, logs)
    n = prefix.SIZES[name]
    if what == "schedule":
        return witness.summary(
            [predict(p, x) for p in people] + [0] * (n - len(people))
        )
    return cap_results(
        people,
        x,
        "joint" if what == "ordinary" else "20ms",
        0.05 if what == "both" else 0,
        n,
    )


def collect(parts, reference):
    if set(parts) != set(PARTS):
        raise ValueError("incomplete challenge")
    result = {"cyclic_control": cycle(), "samples": {}}
    for name in prefix.SIZES:
        group = {"schedule": parts[name + "-schedule"]}
        for test, key in (
            ("ordinary", "two"),
            ("timing", "20ms"),
            ("both", "20ms_extra05"),
        ):
            item = dict(parts[name + "-" + test])
            base, expected = item.pop("base"), reference[name][key]
            if (
                base.keys() != expected.keys()
                or base["exceptions"] != expected["exceptions"]
                or any(
                    not isclose(v, expected[k], rel_tol=1e-9) for k, v in base.items()
                )
            ):
                raise ValueError("zero replacements changed the previous result")
            group[test] = item
        result["samples"][name] = group
    return result


if __name__ == "__main__":
    root = Path(sys.argv[1])
    record = json.loads(Path(__file__).with_name("results.json").read_text())
    print(
        json.dumps(
            collect({p: evaluate(p, root, root) for p in PARTS}, record),
            indent=2,
            sort_keys=True,
        )
    )
