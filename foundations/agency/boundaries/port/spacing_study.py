"""Hold the original deadlines, adverse layers and all previous bit bounds fixed."""
import json
from pathlib import Path
from . import spacing, marker_study
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-spacing"
PARTS = marker_study.PARTS
FILES = [*(D / p for p in ("spacing-protocol.md","spacing.py","test_spacing.py",
                            "marker_study.py","marker.json")),*marker_study.FILES,
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_spacing",__package__+".test_marker")
    kind,h,r = part.split("-")
    return spacing.trial(kind,int(h),int(r))


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete controls")
    flags = [p for p,row in rows.items() if row["flags"]]
    old = json.loads((D/"marker.json").read_text())
    changed = []
    cells = []
    for h in marker_study.CAPS:
        line = []
        for r in marker_study.RISKS:
            a,b = (rows[f"{kind}-{h}-{r}"] for kind in ("arms","through"))
            prev = old["results"][f"arms-{h}-{r}"]
            if (dict(a,kind="through")!=b or a["mistakes"]!=prev["steps"]
                    or a["bits"]!=prev["low"] or a["length"]!=prev["length"]
                    or a["original"]!=prev["bits"]):
                flags.append([h,r])
            if a["bits"]<a["original"]:
                changed.append([h,r,a["bits"],a["original"]])
            line.append(a["bits"])
        cells.append([h,*line])
    if changed!=old["audit"]["unresolved"]:
        flags.append("original gaps")
    trials = [rows[p] for p in PARTS if p!="tests"]
    return dict(flags=flags,tests=rows["tests"]["tests"],bits=cells,
                recovered=len(changed),trials=sum(x["seeds"] for x in trials),
                mistakes=sum(x["mistakes"] for x in trials),
                dense_failures=sum(x["unguarded"]*x["r"]>x["seeds"] for x in trials),
                dense_protected=sum(x["guarded"]*x["r"]>x["seeds"] for x in trials))


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
