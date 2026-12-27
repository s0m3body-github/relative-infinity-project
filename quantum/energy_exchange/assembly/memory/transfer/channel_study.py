"""Direct spin-matrix check including coherent reference and measurement costs."""
from itertools import permutations
import json
from math import cos
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .passage_study import FILES as BASE, D
from . import channel as q, passage as p

FILES = [*BASE, *(D/f for f in ("passage_study.py", "passage.json", "channel.py",
                                "test_channel.py")),
         f"rip_queue/studies/memory-channel.json", f"rip_queue/recipes/memory-channel-run.json",
         f"rip_queue/recipes/memory-channel-score.json"]
SCALE = (-.3, -.1, -.03, -.01, 0., .01, .03, .1, .3)
PARTS = ["tests", "orders", "receiver", "interventions", "routes",
         *(s+str(i) for i in range(len(SCALE)) for s in ("angles", "drift", "resource"))]
KINDS = ("ready", "equal", "plus", "opposite", "empty")


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_channel")
    if part == "orders":
        data = [q.source(e) for e in permutations(p.TRI)]
        return dict(series=data, flags=[i for i, z in enumerate(data) if z["error"] > 1e-11])
    if part == "receiver":
        return dict(orders=[dict(edges=e, stats={kind: q.channel(kind, e) for kind in KINDS})
                            for e in permutations(p.TRI)], flags=[])
    if part == "interventions":
        res = {kind: {op: dict(transfer=q.channel(kind, intervention=op),
                                motion=q.whole(kind, op)) for op in ("none", "copy", "flip", "blank")}
               for kind in KINDS}
        return dict(data=res, flags=[])
    if part == "routes":
        archive = json.loads((D/"passage.json").read_text())["results"]
        cases = {tuple(map(tuple, r["edges"])) for k, x in archive.items()
                 if k.startswith("sky") for r in x["witnesses"].values()}
        cases.add(p.PATH)
        error = max(q.edge_check(e) for e in cases)
        return dict(cases=len(cases), error=error, flags=["operators"] if error > 1e-11 else [])
    j = int(part[-1])
    if part.startswith("resource"):
        w = j/8
        data = q.channel("ready", weight=w)
        diff = abs(data["overlap"]-(1+w)/2)
        return dict(weight=w, channel=data, error=diff, flags=["overlap"] if diff > 1e-11 else [])
    if part.startswith("drift"):
        a = SCALE[j]
        calibration = q.whole("equal", angle=a)
        diff = abs(calibration["rate"]-(1+cos(a))/2)
        prob = j/16
        return dict(prob=prob, angle=a, calibration=calibration, dephase=q.whole("equal", noise=prob),
                    coherent=q.channel("ready", noise=prob),
                    error=diff, flags=["basis"] if diff > 1e-11 else [])
    a = SCALE[j]
    return dict(angle=a, grid={str(b): dict(stream=q.whole("equal", error=a, phase=b),
                    channel=q.channel("ready", error=a, phase=b)) for b in SCALE}, flags=[])


def review(rows):
    checks = []
    def visit(data):
        if isinstance(data, dict):
            for k, x in data.items():
                if k in ("negative", "drift", "error"):
                    checks.append(x)
                elif isinstance(x, (list, dict)):
                    visit(x)
        if isinstance(data, list):
            for v in data:
                visit(v)
    visit(rows)
    def score(a):
        return [a["read_x"], a["overlap"], a["return"]]
    return dict(flags=["numeric"] if max(checks) > 1e-10 else [], error=max(checks),
                tests=rows["tests"]["tests"],
                directions=[dict(order=r["edges"], ready=score(r["stats"]["ready"]),
                                 mixed=score(r["stats"]["equal"])) for r in rows["receiver"]["orders"]],
                transfer={k: {op: [v["motion"]["rate"], *score(v["transfer"])]
                              for op, v in data.items()} for k, data in rows["interventions"]["data"].items()},
                angles={k: {b: [v["stream"]["rate"], v["channel"]["overlap"]]
                            for b, v in data["grid"].items()}
                        for k, data in rows.items() if k.startswith("angles")},
                drift={k: [r["prob"], r["dephase"]["rate"], r["coherent"]["overlap"]]
                       for k, r in rows.items() if k.startswith("drift")})


if __name__ == "__main__":
    run("memory-channel", PARTS, FILES, evaluate, review)
