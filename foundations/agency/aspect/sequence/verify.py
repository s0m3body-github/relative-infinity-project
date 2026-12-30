"""Replay each published table without the scheduler. No network access."""
from pathlib import Path
import json
import math
import sys
from . import order, paths, carry, joint, swap, mirror, sources

HERE = Path(__file__).parent
PARTS = ("order", "paths", "carry", "joint", "swap", "mirror")


def same(expected, actual, label):
    if isinstance(expected, dict) and isinstance(actual, dict) and expected.keys() == actual.keys():
        for key in expected:
            same(expected[key], actual[key], label+"/"+key)
    elif isinstance(expected, list) and isinstance(actual, list) and len(expected) == len(actual):
        for i, (x, y) in enumerate(zip(expected, actual)):
            same(x, y, label+"/"+str(i))
    elif isinstance(expected, float) and isinstance(actual, float):
        if not math.isclose(expected, actual, rel_tol=1e-12, abs_tol=1e-14):
            raise ValueError(label)
    elif expected != actual:
        raise ValueError(label)


def verify(key, root=sources.ROOT):
    row = json.loads((HERE/(key+".json")).read_text())
    if key in ("paths", "carry", "joint"):
        for name in sources.SOURCES:
            sources.verify(name, (root/(name+".csv")).read_bytes())
    if key == "order":
        data = {part: order.probe(part) for part in order.PARTS}
        for ext in ("png", "tif"):
            for reading in row["results"][ext]["data"]:
                same(order.PATHS, reading["paths"], ext)
        same({"review": ["published total differs from figure"]}, row["flags"], "expected discrepancy")
        audit = {}
        for metric in ("forward", "adjacent"):
            cases = [v for j in range(5) for v in data[metric+str(j)].values() for _ in range(v["count"])]
            for suffix in ("all", "same"):
                tails = [v["tail"] for v in cases if suffix == "all" or v["ever"] == 12]
                audit[metric+"_"+suffix] = dict(cells=len(tails), tail=[min(tails), max(tails)])
        same(row["audit"]["variants"], audit, "sensitivity")
    elif key == "paths":
        data = {p: paths.run(p, root) for p in paths.PARTS}
        same(row["audit"], paths.audit(data), key)
    elif key == "carry":
        data = {p: carry.run(p, root) for p in carry.PARTS}
        same(row["audit"]["combined"], carry.combine(data), key)
    elif key == "joint":
        data = {p: joint.read(p, root) for p in joint.PARTS}
        same(row["audit"]["combined"], joint.review(data), key)
    else:
        mod = swap if key == "swap" else mirror
        data = {p: mod.trial(p) for p in mod.PARTS}
        count = sum(e.get("checks", e.get("budget_checks", 0)) for e in data.values())
        same(row["audit"]["budget_checks"], count, key)
    if key != "order":
        same({}, row["flags"], key+"/flags")
    expected = {p: d["data"] for p, d in row["results"].items() if p not in ("tests", "png", "tif")}
    same(expected, json.loads(json.dumps(data, allow_nan=False)), key)
    return dict(name=key, comparisons=len(data))


if __name__ == "__main__":
    for key in sys.argv[1:] or PARTS:
        if key not in PARTS:
            raise ValueError("unknown table")
        print(verify(key))
