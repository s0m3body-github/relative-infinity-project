"""Audit one detector for every speed rank, without conditioning on a successful orbit."""
from fractions import Fraction as F
from itertools import permutations
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .geometry_study import FILES as BASE, D
from . import ring

FILES = [*BASE, *(D/f for f in ("geometry_study.py", "geometry.json", "return-plan.md",
                                "return-push.json", "test_ring.py", "ring.py")),
         f"rip_queue/studies/memory-return.json", f"rip_queue/recipes/memory-return-run.json",
         f"rip_queue/recipes/memory-return-score.json"]
SPEEDS = ((1, 2, 3, 4), (1, 2, 3, 5), (1, 2, 4, 5))
PARTS = ["tests", *(f"s{i}-{j}" for i in range(len(SPEEDS)) for j in range(24))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_ring")
    i, j = map(int, part[1:].split("-"))
    return ring.run_speeds(list(permutations(SPEEDS[i]))[j])


def review(rows):
    summaries, flags = [], []
    for i, speeds in enumerate(SPEEDS):
        data = [rows[f"s{i}-{j}"] for j in range(24)]
        def summarize(group):
            means = {k: str(sum(F(r["scores"].get(k, 0)) for r in group)/len(group))
                     for k in ("ever", "staged", "early", "transient", "donor", "quantum")}
            for kind in ("signed", "unsigned"):
                values = [sum(F(r[kind][t]) for r in group)/len(group) for t in range(64)]
                t = max(range(64), key=lambda x: abs(values[x]))
                means[kind] = dict(lap=t+1, bias=str(values[t]), best=str((1+abs(values[t]))/2),
                                   series=list(map(str, values)))
            return means
        if any(z["volume"] != "1" for z in data):
            flags.append(i)
        summaries.append(dict(speeds=speeds, total=summarize(data),
                          by_speed={str(s): summarize([z for z in data if z["v"][0] == s])
                                    for s in speeds}, cells=sum(z["cells"] for z in data),
                          longest=max(z["longest"] for z in data), error=max(z["error"] for z in data),
                          samples={k: next((f"s{i}-{j}" for j, z in enumerate(data)
                                             if k in z["examples"]), None)
                                   for k in ("ever", "staged", "early", "quantum")}))
    return dict(flags=flags, tests=rows["tests"]["tests"], studies=summaries)


if __name__ == "__main__":
    run("memory-return", PARTS, FILES, evaluate, review)
