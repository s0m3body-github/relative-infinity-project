"""Verify campaign evidence offline and repeat every dependent calculation."""

from collections import Counter
import hashlib
import json
import math
import sys
import numpy as np
from rip_queue.parallel_reductions import verified_steps
from rip_queue.studies import expand
from .audit import ROOT, HERE, STUDIES
from . import binary, clocks, closure, cross, orbits

BASE = ROOT / "build/brain-compute/results"
DIGESTS = json.loads((HERE / "digests.json").read_text())


def same(x, y, field=""):
    """Match structure, integers, outcomes and counts exactly. Allow floating point roundoff."""
    if isinstance(x, dict) and isinstance(y, dict) and x.keys() == y.keys():
        for k in x:
            same(x[k], y[k], field + "/" + k)
    elif isinstance(x, (list, tuple)) and isinstance(y, list) and len(x) == len(y):
        for i, (a, b) in enumerate(zip(x, y)):
            same(a, b, field + "/" + str(i))
    elif (
        isinstance(x, (float, np.floating))
        and isinstance(y, float)
        and not field.endswith("/tail")
    ):
        if not math.isclose(x, y, rel_tol=1e-11, abs_tol=1e-11):
            raise ValueError(f"{field} differs by {abs(x-y)}")
    elif type(x) != type(y) or x != y:
        raise ValueError("Replay mismatch " + field)


def read(job, digest, rev, base=BASE):
    data = (base / (job + ".json")).read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Digest mismatch " + job)
    packet = json.loads(data)
    run = packet["run"]
    if (run["id"], run["revision"], run["status"]) != (
        job,
        rev,
        "completed",
    ) or not verified_steps(run, packet["receipts"]):
        raise ValueError("Unverified attempt " + job)
    files = {k: v["data"] for k, v in packet["files"].items()}
    if len(files) != 1:
        raise ValueError("Unexpected output " + job)
    record = next(iter(files.values()))
    if isinstance(record, dict):
        inputs = record.get("inputs", {})
    elif (
        run["recipe"] == "action-radial"
        and "radial.json" in files
        and isinstance(record, list)
        and record
        and all(isinstance(row, dict) and "inputs" not in row for row in record)
    ):
        inputs = {}
    else:
        raise ValueError("Unexpected record type " + job)
    if sorted(inputs) != sorted(run.get("after", [])):
        raise ValueError("Missing or repeated input " + job)
    return run, files, packet["receipts"][-1]


def replay(recipe, p, children):
    if recipe == "grsr-orbit-panel":
        return orbits.panel(p["law"], p["case"], children)
    if recipe == "grsr-orbit-score":
        return orbits.combine(p["law"], children)
    if recipe == "grsr-triangles":
        return closure.reduce_panel(p["law"], p["case"], children)
    if recipe == "grsr-interferometry":
        return closure.compare(children)
    if recipe == "grsr-exteriors":
        return cross.join(children)
    if recipe == "grsr-binary-score":
        return binary.combine(children)
    if recipe == "grsr-clock-score":
        return clocks.join(children)
    raise ValueError(recipe)


def grid_key(recipe, p):
    return recipe, json.dumps(p, sort_keys=True)


def verify(name, visitor=None):
    spec = STUDIES[name]
    seen = set()
    hosts = Counter()
    runs = Counter()
    graph = json.loads((ROOT / "rip_queue/studies" / (name + ".json")).read_text())
    expected = Counter(grid_key(r, p) for _, r, p, _ in expand(graph))
    reduced = 0
    seconds = 0.0

    def walk(i, h):
        nonlocal reduced, seconds
        if i in seen:
            raise ValueError("Repeated attempt " + i)
        seen.add(i)
        run, files, receipt = read(i, h, spec["revision"])
        hosts[receipt.get("execution_host") or "brain"] += 1
        seconds += run["cpu"]
        recipe = run["recipe"]
        p = run["parameters"]
        runs[grid_key(recipe, p)] += 1
        result = next(iter(files.values()))
        links = result.get("inputs", {})
        children = [walk(j, value) for j, value in sorted(links.items())]
        if children:
            test = replay(recipe, p, children)
            same(test, {k: v for k, v in result.items() if k != "inputs"})
            reduced += 1
        if visitor is not None:
            visitor(recipe, p, result, children)
        return p, files

    root = walk(spec["evaluation"], DIGESTS[name])[1]
    if len(seen) != spec["jobs"] or runs != expected:
        raise ValueError("Grid mismatch " + name)
    return next(iter(root.values())), dict(
        packets=len(seen), replayed=reduced, hosts=dict(hosts), cpu_s=seconds
    )


if __name__ == "__main__":
    for key in sys.argv[1:] or STUDIES:
        print(key, verify(key)[1], flush=True)
