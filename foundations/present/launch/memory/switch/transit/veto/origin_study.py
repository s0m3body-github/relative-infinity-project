"""What can moving the boundaries of a meter do on a frozen set of launches?"""
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .origin import affine, measure, sign, sweep, HALF

HERE = Path(__file__).parent
FILES = [*(HERE/f for f in ("__init__.py", "guide.json", "origin-plan.md", "origin-push.json",
                             "origin.py", "test_origin.py")),
         "rip_queue/studies/present-origin.json", "rip_queue/recipes/present-origin-run.json",
         "rip_queue/recipes/present-origin-score.json"]
NOMINAL = [f"{p}_{s}" for p in (64, 96, 128) for s in (99, 100, 101)]
GRADIENT = [f"{p}_gradient{i}_{s}" for p in (64, 96, 128) for s in (99, 100, 101)
            for i in (-1, 1)]
EXTRA = [f"64_{k}{i}" for k in ("affine", "active") for i in (-1, 1)]
CASES = NOMINAL+GRADIENT+EXTRA
PARTS = ["tests", "joint", *CASES]
HARD = ("2073_-46", "2137_46")


def group(rows, name):
    pitch, meter = name.split("_", 1)
    labels, readings, prior = [], [], []
    for i in range(32 if pitch == "64" else 16):
        block = rows[f"{pitch}_{i}"]
        labels.extend(k.split("_", 1)[1] for k in block["keys"])
        item = block["readings"][meter]
        readings.extend(item["momentum"])
        prior.extend(item["separate"])
    if (len(set(labels)) != 64 or len(readings) != 128
            or any(sign(measure(p)) != sign(q) for p, q in zip(readings, prior, strict=True))):
        raise ValueError("history or sign mismatch")
    return labels, readings


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_origin")
    rows = json.loads((HERE/"guide.json").read_text(), parse_float=F)["results"]
    if part == "joint":
        names, groups = zip(*(group(rows, k) for k in NOMINAL))
        if any(labels != names[0] for labels in names):
            raise ValueError("different cohorts")
        out = sweep(groups)
        return dict(flags=[], order=NOMINAL, **out)
    labels, readings = group(rows, part)
    flags = []
    signs = Counter()
    witnesses = 0
    hard = {}
    symmetric = 0
    for i, p in enumerate(readings):
        cases = affine(p)
        witnesses += len(cases)
        signs["".join(sorted({{-1:"-", 0:"0", 1:"+"}[sign(m)] for m in cases}))] += 1
        a, b, d = p
        symmetric += int(a == d)
        if i % 2 and labels[i//2] in HARD:
            gap = min(abs(x-round(x)) for x in p)
            hard[labels[i//2]] = dict(raw=str(a-2*b+d), half_vote=measure(p, HALF),
                                      gap=str(gap), passes=gap > F(1, 1000),
                                      reachable={str(m):list(map(str, v)) for m, v in cases.items()})
    out = sweep([readings])
    if len(hard) != 2 or (part in NOMINAL and symmetric != 128):
        flags.append("cohort")
    return dict(flags=flags, witnesses=witnesses, hard=hard, symmetric=symmetric,
                signs=dict(signs), **out)


def review(rows):
    flags = []
    for name, score in (("64_100", [128, 0, 0]), ("128_100", [126, 0, 2])):
        row = rows[name]
        if row["half"] != score:
            flags.append(["half", name, row["half"]])
        if not all(v["passes"] for v in row["hard"].values()):
            flags.append(["guard", name])
    joint = rows["joint"]
    if joint["max_correct"] == 9*128:
        flags.append("perfect")
    return dict(flags=flags, tests=rows["tests"]["tests"], joint=joint,
                comparisons={k:[rows[k][s] for s in ("zero", "half", "perfect", "safe_fraction",
                                                     "min_correct", "max_correct")] for k in CASES},
                missed_guard=[k for k in NOMINAL if not all(v["passes"]
                              for v in rows[k]["hard"].values())],
                isolated={k:rows[k]["isolated"] for k in CASES if rows[k]["isolated"]},
                witnesses=sum(rows[k]["witnesses"] for k in CASES))


if __name__ == "__main__":
    run("present-origin", PARTS, FILES, evaluate, review)
