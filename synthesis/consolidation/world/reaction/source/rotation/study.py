"""One causal kernel per spatial and temporal mesh, shared by every launch."""
from itertools import product
import json
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import combined as c
from . import turn as t

HERE = Path(__file__).parent
FILES = ("protocol.md", "turn.py", "test_turn.py", "study.py", "../combined_results.json",
         "../release.py", "../combined.py", "../links.py", "../directions.py")
SOURCES = {k: sha(HERE/k) for k in FILES}
RES = (32, 64, 96, 128, 192, 256, 384, 512)


def trials():
    yield "tests"
    for n, w in product(RES, (0, 16, 32)):
        if n == 32 and w == 32:
            continue
        if n < 512:
            for step in c.TIMES:
                yield f"{n}-{w}-product-old-axis-{step}"
        for shape, placement, normal, step in product(("product","sphere"), ("pair","four"),
                                                      t.FRACTIONS, c.TIMES):
            if w == 0 and (shape == "sphere" or step != "clock" or n == 512):
                continue
            if placement == "four" and step == "quarter":
                continue
            if n == 512 and (normal == "face" or step != "clock"):
                continue
            yield f"{n}-{w}-{shape}-{placement}-{normal}-{step}"


GRID = dict(part=list(trials()))


def run(key):
    if key == "tests":
        suite = unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_turn", c.__package__+".test_release", c.__package__+".test_tensor"])
        result = unittest.TextTestRunner().run(suite)
        return dict(ok=result.wasSuccessful(), tests=result.testsRun)
    n, w, shape, placement, normal, step = key.split("-")
    n, w, a = int(n), int(w), c.TIMES[step]
    m = t.pair(t.modes(n, w, shape, placement, c.ALPHA), normal)
    dt = 1/(n*a)
    k = t.kernel(m, dt, t.r.cycle_weights(n, a).shape[1])
    weak = t.reference(w, shape, 48)
    h = np.array(t.FRACTIONS[normal])
    factor = h*weak[0]+(1-h)*weak[1]
    result = []
    for mass in t.r.MASSES:
        z = t.response(m, n, a, mass, prepared=k)
        z["target"] = (t.OMEGA**4/(5*mass)*factor).tolist()
        result.append(z)
    return dict(rows=result, dt=dt, angular_error=float(np.max(abs(t.reference(w, shape, 32)-weak))))


def score():
    data, ids = collect("world-turn-run", GRID, lambda x: x["sources"] == SOURCES)
    archive = json.loads((HERE.parent/"combined_results.json").read_bytes())
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    maximum, excluded, summary, limits = {}, {}, {}, {}
    previous = {}
    def check(label, error, threshold=1.e-10):
        maximum[label] = max(maximum.get(label, 0.), abs(error))
        if abs(error) > threshold:
            flags.append([key, label])
    columns = ["energy_rate", "spin_rate", "weak", "principal_J_defect", "end_J_defect",
               "tilted_J_defect", "tilted_mechanical", "forward_J_defect", "reverse_J_defect",
               "omit_cross", "first_rate", "second_rate", "first_reference", "second_reference",
               "peak_J_defect"]
    for (name,), packet in data.items():
        if name == "tests":
            continue
        n, w, shape, placement, normal, step = name.split("-")
        for i, v in enumerate(packet["row"]["rows"]):
            key = name+"-"+str(i)
            check("weak_integral", packet["row"]["angular_error"], 1.e-11)
            if placement == "old":
                for sector, component in zip(t.r.SECTORS, ("first", "second")):
                    k = f"free-{sector}-{n}-{w}-{step}-{i}"
                    base = archive["grid"][k]
                    if base["status"] != v["status"]:
                        flags.append([key, k, v["status"], base["status"]])
                    if v["status"] != "ok":
                        previous[k] = v["status"]
                    elif base["status"] == "ok":
                        for x, y in zip(v[component]["cycles"], base["cycles"], strict=True):
                            check("original", x[0]-y[0])
            if v["status"] != "ok":
                excluded[key] = v["status"]
                if w != "0":
                    flags.append([key, "stability"])
                continue
            for label, x in v["error"].items():
                check(label, x)
            pos, neg, rest = v["positive"], v["negative"], v["tilted_rest"]
            biggest = max(v[k]["change"] for k in ("positive","negative","forward","reverse","tilted_rest"))
            if normal == "body":
                check("body", biggest)
            for record, sign in ((pos, 1), (neg, -1)):
                check("launch", record["injection"][1]-sign)
            rate, angular = pos["rates"][-1]
            if w != "0" and (rate is None or angular is None):
                flags.append([key, "cycle sign"])
            first, second = v["target"]
            summary[key] = [rate, angular, (first+second)/2, pos["change"], pos["final"],
                            rest["change"], rest["induced"], v["forward"]["change"],
                            v["reverse"]["change"], pos["without_cross"], v["first"]["rates"][-1][0],
                            v["second"]["rates"][-1][0], first, second, biggest]
            if n == "512" and i == 0:
                limits[key] = dict(zip(columns, summary[key]))
    if previous != archive["excluded"]:
        flags.append("original point exclusions")
    return dict(sources=SOURCES, inputs=ids, tests=tests, flags=flags, maximum=maximum,
                previous=previous, excluded=excluded, columns=columns, rows=summary, finest=limits)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        key = sys.argv[1]
        row = run(key)
        evidence("reading", dict(parameters=dict(part=key), sources=SOURCES, row=row))
        verdict("diagnostic" if row.get("ok", True) else "gap")
    else:
        z = score()
        evidence("summary", z)
        verdict("gap" if z["flags"] else "diagnostic")
