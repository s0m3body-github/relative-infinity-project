"""Compare coherent probes, ordinary parity meters and fixed rotations."""
from pathlib import Path
import json
from . import access as a, meter as m, access_study as source
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-visitors"
FILES = [*source.FILES,source.__file__,*(D/y for y in ("access.json","meter.py","test_meter.py",
                          "joint-plan.md","joint-plan-push.json")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{tag}-{i}-{axis}" for i in range(4) for axis in "XYZ"
         for tag in ("early","plain","fixed")),*(f"gap-{i}-X" for i in range(4))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_meter")
    tag,i,axis = part.split("-")
    record = json.loads((D/"access.json").read_bytes())["audit"]["access"][i][axis]
    i = int(i)
    if tag=="fixed":
        worst = 0.
        for t in range(1,11):
            for letter in "XYZ":
                exact = int(a.initial(i,t,letter)==a.AXES.index(axis))
                worst = max(worst,abs(exact-m.contrast(i,axis,((t,letter),))))
        return dict(error=float(worst),flags=[] if worst<1e-11 else ["local"])
    seq = record[{"early":"general","plain":"read","gap":"separation"}[tag]]
    row = m.check(i,axis,seq)
    if tag!="plain" and max(row["skipped"])>1e-11:
        row["flags"].append("dropped")
    if tag=="plain" and row["plain"]<1-1e-11:
        row["flags"].append("read")
    if tag=="gap" and abs(row["plain"]-.5)>1e-11:
        row["flags"].append("separation")
    return dict(sequence=seq,**row)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = []
    for i in range(4):
        r = rows[f"early-{i}-X"]
        report.append([r["sequence"][-1][0],r["angle"],r["plain"],r["mixed"],r["mixed_return"],r["bell"]])
    return dict(flags=flags,tests=rows["tests"]["tests"],first=report,
                largest=max(r.get("error",0) for r in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
