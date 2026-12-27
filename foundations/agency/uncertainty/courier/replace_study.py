"""Check every local state contrast over all original positions and speeds."""
from fractions import Fraction as F
import json
from . import replace as r, ballistic_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-inflight"
FILES = [*parent.FILES,parent.__file__,*(D/y for y in ("ballistic.json","speed-plan.md",
        "speed-plan-push.json","replace.py","test_replace.py")),
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = parent.PARTS


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_replace")
    v = int(part[5:])
    old = json.loads((D/"ballistic.json").read_bytes())["results"][part]["tables"]
    totals = {m:{k:F(0) for k in ("both","strong","copy","triple")} for m in old}
    cases = []
    worst = 0.
    for l,h in r.b.cells(v):
        x = (l+h)/2
        row = r.evaluate_cell(v,x)
        worst = max(worst,row["worst"])
        for m,kinds in row["counts"].items():
            for kind in kinds:
                totals[m][kind] += h-l
        for m,y in row["successful"].items():
            cases.append(dict(start=str(x),meter=m,**y))
    flags = [[m,k] for m,u in totals.items() for k,t in u.items()
             if str(t)!=old[m]["mass"][k]]
    return dict(flags=flags+([] if worst<1e-10 else ["spin"]),cases=cases,worst=worst)


def review(rows):
    runs = [y for k,y in rows.items() if k!="tests"]
    reports = [r for y in runs for r in y["cases"]]
    groups = {}
    for trial in reports:
        label = " ".join(str(round(x,4)) for x in [trial["discard"],*trial["bell"]])
        groups[label] = groups.get(label,0)+1
    return dict(flags=[k for k,y in rows.items() if y["flags"]],tests=rows["tests"]["tests"],
                successes=len(reports),outcomes=groups,worst=max(y["worst"] for y in runs))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
