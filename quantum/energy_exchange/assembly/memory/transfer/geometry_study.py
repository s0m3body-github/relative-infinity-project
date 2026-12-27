"""Volumes of collision orders for exchangeable gaps and speed ranks."""
from collections import defaultdict
from fractions import Fraction as F
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .channel_study import FILES as BASE, D
from . import geometry as g
from . import channel as q

FILES = [*BASE, *(D/f for f in ("geometry-first.json", "channel_study.py", "channel.json", "geometry-plan.md",
                                "geometry-push.json", "test_geometry.py", "geometry.py")),
         f"rip_queue/studies/memory-geometry.json", f"rip_queue/recipes/memory-geometry-run.json",
         f"rip_queue/recipes/memory-geometry-score.json"]
PARTS = ["tests", *("speeds"+str(i) for i in range(40))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_geometry")
    return dict(cases=[g.trial(v) for v in g.SPEEDS[int(part[6:])::40]], flags=[])


def review(rows):
    data = [z for key in PARTS[1:] for z in rows[key]["cases"]]
    flags = []
    if sorted(tuple(z["speeds"]) for z in data) != list(g.SPEEDS):
        flags.append("missing speeds")
    totals = defaultdict(F)
    for z in data:
        for name, value in z["scores"].items():
            totals[name] += F(value)/120
    def report(prefix):
        return {key: str(totals[prefix+"/"+key]) for key in (
            "fresh", "donor", "staged", "complete", "unrelated", "left", "right", "both")}
    pos = {"".join(map(str, k)): report("positions/"+"".join(map(str, k))) for k in g.PAIRS}
    average = {k: sum(F(v[k]) for v in pos.values())/10 for k in pos["01"]}
    scores = {k: {name: str(totals["gates/"+k+"/"+name]) for name in (
              "fresh", "donor", "staged", "complete", "unrelated")} for k in g.actions()}
    if not all(str(average[k]) == v for k, v in scores["13.3"].items()):
        flags.append("gate")
    old = json.loads((D/"geometry-first.json").read_text())["audit"]
    if old["positions"] != pos or old["gates"] != scores:
        flags.append("changed results")
    cases = [e for z in data for e in z["independent"]]
    routes = {tuple(map(tuple, r["edges"])) for r in cases}
    error = max((q.edge_check(e) for e in routes), default=0.)
    if error > 1e-10 or sum(F(r["weight"]) for r in cases)/1200 != average["unrelated"]:
        flags.append("independent routes")
    return dict(flags=flags, tests=rows["tests"]["tests"], cells=sum(z["regions"] for z in data),
                independent=cases, channels=len(routes), error=error,
                positions=pos, average={k: str(v) for k, v in average.items()}, gates=scores,
                fixed_left=str((1+average["left"])/2),
                fixed_label=str((2+average["left"]+average["right"])/4),
                stages=[e for z in data for e in z["staged"]])


if __name__ == "__main__":
    run("memory-geometry", PARTS, FILES, evaluate, review)
